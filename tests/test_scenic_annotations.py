"""Run in the SCENIC environment; exercise the actual cisTarget pruning function."""
from importlib.metadata import version
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd
from pyscenic.transform import module2features_auc1st_impl
from pyscenic.utils import load_motif_annotations

prepare = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bin/scenic-loom.py"))["prepare_annotations"]


class ClusteredAnnotations(unittest.TestCase):
    def test_enriched_mask_aligns_after_annotation_join(self):
        motifs = [f"motif{i:03d}" for i in range(200)]
        genes = [f"gene{i}" for i in range(20)]
        ranks = np.tile(np.arange(len(genes)), (len(motifs), 1))
        ranks[:58] += np.arange(58)[:, None] % 12
        ranks[58:] += 100
        frame = pd.DataFrame(ranks, index=motifs, columns=genes)
        db = SimpleNamespace(load=lambda module: frame, total_genes=1000, name="fixture")
        module = SimpleNamespace(transcription_factor="TF", context=frozenset())
        columns = ["#motif_id", "gene_name", "motif_similarity_qvalue", "orthologous_identity", "description"]
        unique = [[m, "TF", 0.0, 1.0, "direct"] for m in motifs]
        repeats = [[m, "TF", 0.001, 0.9, "indirect"] for m in motifs[:23]]

        with TemporaryDirectory() as directory:
            source, dest, control = [Path(directory) / n for n in ("clustered.tbl", "ctx.tsv", "control.tbl")]
            pd.DataFrame(unique, columns=columns).to_csv(control, sep="\t", index=False)
            data = unique + repeats + [[motifs[0], "otherTF", 0, 1, "direct"], ["excluded", "TF", 1, 1, "weak"]]
            pd.DataFrame(data, columns=columns).to_csv(source, sep="\t", index=False)
            prepare(source, dest)
            cleaned = load_motif_annotations(str(dest))
            self.assertTrue(cleaned.index.is_unique)
            self.assertIn(("otherTF", motifs[0]), cleaned.index)
            self.assertNotIn(("TF", "excluded"), cleaned.index)

            def prune(annotations):
                return module2features_auc1st_impl(db, module, annotations, rank_threshold=100, nes_threshold=0.5)

            if version("pyscenic") == "0.11.2":
                with self.assertRaisesRegex(IndexError, "58.*81"):
                    prune(load_motif_annotations(str(source)))
            actual = prune(cleaned)
            expected = prune(load_motif_annotations(str(control)))
            self.assertEqual(len(actual[0]), 58)
            pd.testing.assert_frame_equal(actual[0], expected[0])
            for result, target in zip(actual[1:], expected[1:]):
                np.testing.assert_array_equal(result, target)


if __name__ == "__main__":
    unittest.main()
