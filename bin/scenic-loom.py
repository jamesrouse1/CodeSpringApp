"""Exchange raw counts and per-cell regulon activities with pySCENIC."""
import sys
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
            if str(profile) == "human" and "genome" in data["var"]:
                genome = data["var/genome"]
                labels = strings(genome["categories"] if isinstance(genome, h5py.Group) else genome)
                if any(token in str(label).lower() for label in set(labels) for token in ("mm10", "mm39", "grcm", "mouse")):
                    raise ValueError("Mouse genome detected. Select the Mouse (mm10) profile or matching custom references.")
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


def check_counts(expression):
    with h5py.File(expression) as loom:
        matrix = loom["matrix"]
        for key, size in zip(("row_attrs/Gene", "col_attrs/CellID"), matrix.shape):
            labels = strings(loom[key])
            if not size or len(labels) != size or len(set(labels)) != size or "" in labels:
                raise ValueError(f"{key} must contain one unique, nonempty identifier per entry.")
        for i in range(0, matrix.shape[1], 256):
            block = matrix[:, i:i + 256]
            if not (np.isfinite(block).all() and (block >= 0).all() and (block == np.floor(block)).all()):
                raise ValueError("Use the raw RNA count matrix with finite nonnegative integer counts.")


def validate_references(expression, tf, rankings, annotations, threshold=7500):
    import csv
    import pyarrow.feather as feather
    from ctxcore.rnkdb import FeatherRankingDatabase

    with h5py.File(expression) as loom:
        genes = set(strings(loom["row_attrs/Gene"]))
    factors = genes.intersection(tf.read_text().splitlines())
    db = FeatherRankingDatabase(str(rankings), "SCENIC")
    threshold = int(str(threshold))
    if db.total_genes <= threshold or not genes.intersection(db.genes):
        raise ValueError(f"The ranking database must cover the input genes and rank threshold {threshold}.")
    motifs = set(feather.read_table(rankings, columns=["motifs"]).column("motifs").to_pylist())
    with annotations.open() as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not {"#motif_id", "gene_name"}.issubset(rows.fieldnames or []):
            raise ValueError("The motif annotation table must include #motif_id and gene_name.")
        if not any(row["gene_name"] in factors and row["#motif_id"] in motifs for row in rows):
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


def activities(source, dest):
    import csv
    import gzip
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
     "activities": activities, "prepare_annotations": prepare_annotations}[sys.argv[1]](*map(Path, sys.argv[2:]))
