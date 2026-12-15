"""Exchange raw counts and per-cell regulon activities with pySCENIC."""
import csv
import gzip
import json
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import h5py
import loompy
import numpy as np
from scipy import sparse, io


def strings(dataset):
    return dataset.asstr()[:]


def prepare(source, dest, profile=None, tf=None):
    with h5py.File(source) if source.is_file() else sparse_input(source) as data:
        if source.is_file():
            genes = strings(data["var"][data["var"].attrs["_index"]])
            if str(profile) in ("human", "mouse") and "genome" in data["var"]:
                genome = data["var/genome"]
                labels = strings(genome["categories"] if isinstance(genome, h5py.Group) else genome)
                genomes = {str(label).lower() for label in labels}
                mouse = any(token in label for label in genomes for token in ("mm10", "mm39", "grcm", "mouse"))
                human = any(token in label for label in genomes for token in ("hg19", "hg38", "grch", "human"))
                if str(profile) == "human" and mouse and not human:
                    raise ValueError("Mouse genome detected. Select the Mouse (mm10) profile or matching custom references.")
                if str(profile) == "mouse" and human and not mouse:
                    raise ValueError("Human genome detected. Select the Human (hg38) profile or matching custom references.")
            cells = strings(data["obs"][data["obs"].attrs["_index"]])
            matrix = data["layers/counts"]
            if isinstance(matrix, h5py.Group):
                kind = matrix.attrs["encoding-type"]
                reader = {"csr_matrix": sparse.csr_matrix, "csc_matrix": sparse.csc_matrix}[kind]
                matrix = reader(tuple(matrix[k][:] for k in ("data", "indices", "indptr")),
                                shape=tuple(matrix.attrs["shape"])).tocsr()
        else:
            matrix, genes, cells = data
        if tf and not set(tf.read_text().splitlines()).intersection(genes):
            raise ValueError("No transcription factor names match the input gene identifiers.")
        if len(set(genes)) != len(genes) or len(set(cells)) != len(cells):
            raise ValueError("SCENIC requires unique gene and cell identifiers.")
        with loompy.new(str(dest)) as loom:
            for i in range(0, len(cells), 256):
                block = matrix[i:i + 256].T
                loom.add_columns(block.toarray() if sparse.issparse(block) else block, {"CellID": cells[i:i + 256]}, row_attrs={"Gene": genes})


def sparse_input(folder):
    from contextlib import nullcontext
    names = lambda file: np.asarray((folder / file).read_text().splitlines())
    return nullcontext((io.mmread(folder / "counts.mtx").T.tocsr(), names("genes"), names("cells")))


def check_counts(expression, detected_genes=None):
    with h5py.File(expression) as loom:
        matrix = loom["matrix"]
        for key, size in zip(("row_attrs/Gene", "col_attrs/CellID"), matrix.shape):
            labels = strings(loom[key])
            if not size or len(labels) != size or len(set(labels)) != size or "" in labels:
                raise ValueError(f"{key} must contain one unique, nonempty identifier per entry.")
        detected = np.zeros(matrix.shape[0], dtype=bool)
        for i in range(0, matrix.shape[1], 256):
            block = matrix[:, i:i + 256]
            if not (np.isfinite(block).all() and (block >= 0).all() and (block == np.floor(block)).all()):
                raise ValueError("Use the raw RNA count matrix with finite nonnegative integer counts.")
            detected |= (block > 0).any(axis=1)
        if detected_genes is not None:
            genes = strings(loom["row_attrs/Gene"])[detected]
            detected_genes.write_text("".join(f"{gene}\n" for gene in genes))


def validate_references(expression, tf, rankings, annotations, *options):
    import pyarrow.feather as feather
    from ctxcore.rnkdb import FeatherRankingDatabase

    # A final rank cutoff alone is accepted by the older worker.
    detected_genes, threshold = (None, options[0] if options else 7500) if len(options) < 2 else options
    with h5py.File(expression) as loom:
        genes = set(strings(loom["row_attrs/Gene"]))
        cells = loom["matrix"].shape[1]
    tf_list = set(tf.read_text().splitlines())
    expressed_factors = tf_list & (set(detected_genes.read_text().splitlines()) if detected_genes else genes)
    db = FeatherRankingDatabase(str(rankings), "SCENIC")
    threshold = int(str(threshold))
    ranked = set(db.genes)
    mapped = genes & ranked
    mapped_factors = ranked & expressed_factors
    csv.writer(sys.stdout, delimiter="\t", lineterminator="\n").writerow(
        [rankings.name, cells, len(genes), len(mapped), len(mapped) / len(genes),
         len(tf_list), len(expressed_factors), len(mapped_factors),
         len(mapped_factors) / len(expressed_factors) if expressed_factors else "", threshold])
    if not expressed_factors:
        raise ValueError("No expressed transcription factors match the input gene symbols and TF list.")
    if db.total_genes <= threshold or not mapped:
        raise ValueError(f"The ranking database must cover the input genes and rank threshold {threshold}.")
    motifs = set(feather.read_table(rankings, columns=["motifs"]).column("motifs").to_pylist())
    with annotations.open() as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not {"#motif_id", "gene_name"}.issubset(rows.fieldnames or []):
            raise ValueError("The motif annotation table must include #motif_id and gene_name.")
        if not any(row["gene_name"] in expressed_factors and row["#motif_id"] in motifs for row in rows):
            raise ValueError("No annotated motif matches both the ranking database and an expressed-matrix TF identifier.")


def prepare_annotations(source, dest):
    """Provide cisTarget with a unique, supported annotation per motif and TF."""
    import pandas as pd

    if source.resolve() == dest.resolve():
        raise ValueError("The run-specific annotation table must have a separate path.")
    keys = ["#motif_id", "gene_name"]
    confidence = ["motif_similarity_qvalue", "orthologous_identity"]
    columns = keys + confidence + ["description"]
    rows = pd.read_csv(source, sep="\t", usecols=columns)
    # Apply pySCENIC ctx's annotation thresholds before choosing evidence.
    eligible = rows.dropna(subset=columns)
    eligible = eligible[(eligible[confidence[0]] <= 0.001) & (eligible[confidence[1]] >= 0.0)]
    if eligible.empty:
        raise ValueError("No motif-to-TF annotations pass the cisTarget evidence filters.")
    # The v10 clustered collection can supply several evidence rows for one
    # pair. pySCENIC 0.11 applies the expanded join as a positional array mask.
    best = eligible.sort_values(confidence, ascending=[False, True]).drop_duplicates(keys, keep="last")
    best.sort_index().to_csv(dest, sep="\t", columns=columns, index=False)
    print(f"cisTarget annotations: {len(best)} unique motif/TF pairs from {len(eligible)} eligible records.",
          flush=True)


def module_coverage(expression, adjacencies, destination, focus_tf, min_genes, standard, *rankings):
    from ctxcore.rnkdb import FeatherRankingDatabase
    from pyscenic.cli.utils import load_adjacencies, load_exp_matrix
    from pyscenic.utils import modules_from_adjacencies

    counts = load_exp_matrix(str(expression))
    edges = load_adjacencies(str(adjacencies))
    use_standard = str(standard) == "true"
    modules = modules_from_adjacencies(edges, counts, min_genes=int(str(min_genes)),
                                      rho_mask_dropouts=not use_standard, keep_only_activating=use_standard)
    # Module construction must use the complete fitted network. Subset to the requested TF afterward.
    selected = [module for module in modules if module.transcription_factor == str(focus_tf)]
    databases = [(path.name, set(FeatherRankingDatabase(str(path), path.stem).genes)) for path in rankings]
    with destination.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["tf", "context", "database", "module_genes", "mapped_genes",
                         "gene_fraction", "passes", "missing_genes"])
        for module in selected:
            genes = set(module.genes)
            for name, ranked in databases:
                missing = genes - ranked
                mapped = len(genes) - len(missing)
                # pySCENIC skips at >= 20% missing, including exactly 20%.
                passes = 5 * len(missing) < len(genes)
                writer.writerow([str(focus_tf), "; ".join(sorted(module.context)), name, len(genes),
                                 mapped, mapped / len(genes), str(passes).upper(), ",".join(sorted(missing))])


def package_versions():
    packages = {}
    for package in ("pyscenic", "arboreto", "ctxcore", "loompy", "pandas", "numpy", "scipy", "pyarrow"):
        try:
            packages[package] = version(package)
        except PackageNotFoundError:
            packages[package] = None
    return packages


def reference_manifest(destination, source, source_tf, source_annotations, *references):
    files = {}
    for path in references:
        resolved = path.resolve()
        stat = resolved.stat()
        files[str(path)] = {"resolved_path": str(resolved), "bytes": stat.st_size,
                            "mtime_ns": stat.st_mtime_ns}
    destination.write_text(json.dumps({
        "input": str(source.resolve()), "source_tf_list": str(source_tf.resolve()),
        "source_motif_annotations": str(source_annotations.resolve()), "python": sys.version,
        "packages": package_versions(), "shared_inputs": files,
    }, indent=2) + "\n")


def verify_references(manifest, *references):
    recorded = json.loads(manifest.read_text())
    shared_inputs = recorded["shared_inputs"]
    if list(map(str, references)) != list(shared_inputs):
        raise ValueError("One or more shared input paths differ from the baseline job.")
    if sys.version != recorded["python"] or package_versions() != recorded["packages"]:
        raise ValueError("The SCENIC Python environment differs from the baseline job.")
    for name, entry in shared_inputs.items():
        path = Path(name).resolve()
        stat = path.stat()
        if str(path) != entry["resolved_path"] or stat.st_size != entry["bytes"] or stat.st_mtime_ns != entry["mtime_ns"]:
            raise ValueError(f"Shared input changed after preflight: {name}. Start a new SCENIC run.")


def verify_parameters(baseline, current):
    def settings(path):
        with path.open(newline="") as stream:
            return {row["parameter"]: row["value"] for row in csv.DictReader(stream, delimiter="\t")
                    if row["parameter"] not in ("mode", "seed")}
    if settings(baseline) != settings(current):
        raise ValueError("SCENIC settings differ from the baseline job.")


def count_regulon_rows(source):
    csv.field_size_limit(16 * 1024 * 1024)
    with source.open(newline="") as stream:
        rows = csv.reader(stream)
        first, second, index = (next(rows, []) for _ in range(3))
        if "Enrichment" not in first or "TargetGenes" not in second or index[:2] != ["TF", "MotifID"]:
            raise ValueError(f"Unexpected cisTarget output format: {source}")
        targets_column = second.index("TargetGenes")
        count = 0
        for row in rows:
            if not row:
                continue
            if len(row) != len(first) or not row[0] or not row[1] or not row[targets_column]:
                raise ValueError(f"Malformed cisTarget record on row {rows.line_num}: {source}")
            count += 1
        print(count)


def activities(source, dest):
    with source.open(newline="") as inp, gzip.open(dest, "wt") as out:
        reader = csv.reader(inp)
        header = next(reader)
        if len(header) < 2:
            raise ValueError("AUCell returned no regulons.")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell", *header[1:]])
        writer.writerows(reader)


if __name__ == "__main__":
    {"prepare": prepare, "check_counts": check_counts, "validate": validate_references,
     "prepare_annotations": prepare_annotations, "module_coverage": module_coverage,
     "reference_manifest": reference_manifest, "verify_references": verify_references,
     "verify_parameters": verify_parameters,
     "count_regulon_rows": count_regulon_rows, "activities": activities}[sys.argv[1]](*map(Path, sys.argv[2:]))
