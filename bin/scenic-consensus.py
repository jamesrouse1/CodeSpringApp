#!/usr/bin/env python3
"""Aggregate motif-pruned pySCENIC signatures across independent GRN seeds."""

import argparse
from collections import Counter
import csv
from decimal import Decimal, ROUND_CEILING
from pathlib import Path
from tempfile import NamedTemporaryFile


FIRST_SEED = 777


def read_seed(run, seed):
    directory = run / "seeds" / str(seed)
    if (directory / "stage").read_text().strip() != "Complete":
        raise ValueError(f"Seed {seed} did not finish. Inspect {directory / 'worker.log'}.")
    path = directory / "regulons.csv"
    with path.open(newline="") as stream:
        rows = csv.reader(stream)
        headers = [next(rows, []) for _ in range(3)]
        if headers[2][:2] != ["TF", "MotifID"]:
            raise ValueError(f"Seed {seed} has an invalid cisTarget enrichment table: {path}")
        if not any(line.strip() for line in stream):
            return {}

    # Use the same motif-to-regulon conversion as the pySCENIC AUCell CLI.
    from pyscenic.cli.utils import load_signatures

    regulons = {}
    for signature in load_signatures(str(path)):
        targets = regulons.setdefault(signature.name, set())
        targets.update(signature.genes)
    return regulons


def write_rows(path, rows):
    with NamedTemporaryFile(mode="w", newline="", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)
            stream.flush()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def aggregate(run, seeds, recurrence):
    minimum = int((recurrence * len(seeds)).to_integral_value(rounding=ROUND_CEILING))
    regulon_counts = Counter()
    target_counts = {}
    per_seed = [("seed", "regulons", "tf_target_pairs")]
    for seed in seeds:
        regulons = read_seed(run, seed)
        per_seed.append((seed, len(regulons), sum(map(len, regulons.values()))))
        regulon_counts.update(regulons.keys())
        for name, genes in regulons.items():
            target_counts.setdefault(name, Counter()).update(genes)

    regulon_rows = [("regulon", "detected_runs", "total_runs", "recurrence", "stable_targets", "included")]
    target_rows = [("regulon", "target", "detected_runs", "total_runs", "recurrence", "included")]
    signatures = []
    for name, count in sorted(regulon_counts.items(), key=lambda value: (-value[1], value[0])):
        targets = target_counts[name]
        stable_targets = sorted(gene for gene, frequency in targets.items() if frequency >= minimum)
        included = count >= minimum and bool(stable_targets)
        regulon_rows.append((name, count, len(seeds), count / len(seeds), len(stable_targets), int(included)))
        target_rows.extend(
            (name, gene, frequency, len(seeds), frequency / len(seeds), int(frequency >= minimum))
            for gene, frequency in sorted(targets.items(), key=lambda value: (-value[1], value[0]))
        )
        if included:
            signatures.append((name, "Motif-pruned target recurrence across SCENIC seeds", *stable_targets))

    write_rows(run / "seed_summary.tsv", per_seed)
    write_rows(run / "regulon_recurrence.tsv", regulon_rows)
    write_rows(run / "target_recurrence.tsv", target_rows)
    # GMT gives retained targets equal weight in the final AUCell run.
    write_rows(run / "consensus.gmt", signatures)
    print(f"{len(signatures)} consensus regulons. Minimum recurrence: {minimum}/{len(seeds)} seeds.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("seed_count", type=int)
    parser.add_argument("recurrence", type=Decimal)
    args = parser.parse_args()
    if not 2 <= args.seed_count <= 14:
        parser.error("Choose 2–14 seeds.")
    if not args.recurrence.is_finite() or not 0 < args.recurrence <= 1:
        parser.error("Choose a recurrence fraction greater than zero and at most one.")
    try:
        aggregate(args.run, list(range(FIRST_SEED, FIRST_SEED + args.seed_count)), args.recurrence)
    except (OSError, ValueError) as error:
        parser.exit(1, f"SCENIC consensus: {error}\n")


if __name__ == "__main__":
    main()
