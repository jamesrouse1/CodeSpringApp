"""Exercise consensus recurrence and Slurm submission without requiring a cluster."""

from contextlib import redirect_stdout
import csv
from decimal import Decimal
from io import StringIO
from pathlib import Path
import runpy
import sys
import tempfile
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch


BIN = Path(__file__).resolve().parents[1] / "bin"
CONSENSUS = runpy.run_path(str(BIN / "scenic-consensus.py"))
STANDARD = runpy.run_path(str(BIN / "scenic-standard"))


def write_seed(run, seed, empty=False, stage="Complete"):
    directory = run / "seeds" / str(seed)
    directory.mkdir(parents=True)
    (directory / "stage").write_text(stage + "\n")
    (directory / "regulons.csv").write_text(
        ",,Enrichment\n,,NES\nTF,MotifID,\n" + ("" if empty else "TestTF,motif,3.5\n")
    )


class Consensus(unittest.TestCase):
    def test_pruned_targets_use_all_requested_seeds_and_keep_sign(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            run = Path(directory)
            for seed in range(777, 781):
                write_seed(run, seed, empty=seed == 780)

            def signatures(path):
                seed = Path(path).parent.name
                return [
                    SimpleNamespace(name="TestTF(+)", genes=["shared", seed]),
                    SimpleNamespace(name="TestTF(+)", genes=["shared"]),
                    SimpleNamespace(name="TestTF(-)", genes=[seed]),
                ]

            utils = ModuleType("pyscenic.cli.utils")
            utils.load_signatures = signatures
            with patch.dict(sys.modules, {"pyscenic.cli.utils": utils}):
                CONSENSUS["aggregate"](run, [777, 778, 779, 780], Decimal("0.75"))
            lines = (run / "consensus.gmt").read_text().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertEqual(lines[0].split("\t")[::2], ["TestTF(+)", "shared"])
            with (run / "regulon_recurrence.tsv").open() as stream:
                rows = {row["regulon"]: row for row in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual(rows["TestTF(+)"]["detected_runs"], "3")
            self.assertEqual(rows["TestTF(+)"]["total_runs"], "4")
            self.assertEqual(rows["TestTF(-)"]["included"], "0")

    def test_incomplete_seed_blocks_publication(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            write_seed(run, 777, empty=True)
            write_seed(run, 778, empty=True, stage="cisTarget")
            with self.assertRaisesRegex(ValueError, "Seed 778 did not finish"):
                CONSENSUS["aggregate"](run, [777, 778], Decimal("0.8"))
            self.assertFalse((run / "consensus.gmt").exists())

    def test_no_stable_regulons_still_writes_reports(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            run = Path(directory)
            for seed in (777, 778):
                write_seed(run, seed, empty=True)
            CONSENSUS["aggregate"](run, [777, 778], Decimal("0.8"))
            self.assertEqual((run / "consensus.gmt").read_text(), "")
            self.assertEqual(len((run / "seed_summary.tsv").read_text().splitlines()), 3)
            self.assertTrue((run / "regulon_recurrence.tsv").is_file())


class Standalone(unittest.TestCase):
    def test_consensus_queues_bounded_array_then_aggregate(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            root = Path(directory)
            refs = root / "mouse" / STANDARD["RELEASE"]
            refs.mkdir(parents=True)
            for name, _, _ in STANDARD["resources"]("mouse"):
                (refs / name).touch()
            (refs / STANDARD["MANIFEST"]).touch()
            counts = root / "counts.h5ad"
            counts.touch()
            output = root / "run"

            with patch("shutil.which", return_value="/bin/tool"), patch(
                "subprocess.check_output", side_effect=["123;cluster\n", "124\n", "125\n"]
            ) as sbatch:
                STANDARD["submit"](root, "mouse", counts, output, mode="consensus", focus_tf="Grhl2")
            baseline, array, aggregate = [call.args[0] for call in sbatch.call_args_list]
            self.assertEqual(baseline[-4:], ["consensus-baseline", "10", "0.8", "Grhl2"])
            self.assertIn("--array=1-9%2", array)
            self.assertIn("--dependency=afterok:123", array)
            self.assertIn("--dependency=afterok:124", aggregate)
            self.assertEqual((output / "aggregate-job-id").read_text().strip(), "125")
            self.assertTrue((output / "worker" / "scenic-consensus.py").is_file())


if __name__ == "__main__":
    unittest.main()
