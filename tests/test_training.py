import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from conformeval.datasets import TASK_KNOT, split_assignments
from conformeval.evaluate_residue_predictions import TASK, read_scores
from conformeval.readers import AA20, global_features, residue_features
from conformeval.runtime import RunRecord, file_sha256
from conformeval.train import check_task, load_archives, reader_config, selected_layers

CONFIGS = Path(__file__).resolve().parents[1] / "configs"


class TrainingTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_global_features(self):
        plain = global_features("AAX")
        extended = global_features("AAX", nonstandard=True)
        self.assertEqual((plain.size, extended.size), (21, 22))
        np.testing.assert_array_equal(plain, extended[:-1])
        np.testing.assert_allclose(extended[[0, 1, -1]], [np.log1p(3), 2 / 3, 1 / 3])
        self.assertEqual(global_features("AAX", raw_length=True)[0], 3)

    def test_local_matches_tutorial(self):
        seq = "X" + AA20 + "AA"
        onehot = np.array([[aa == x for x in AA20] for aa in seq], dtype=np.float32)
        context = [onehot[max(0, i - 7) : i + 8].mean(axis=0) for i in range(len(seq))]
        expected = np.column_stack((onehot, np.linspace(0, 1, len(seq)), context))
        np.testing.assert_array_equal(
            residue_features(seq), expected.astype(np.float32)
        )

    def test_extended_window_and_termini(self):
        x = residue_features("X" + "A" * 16, extended=True)
        self.assertEqual(x.shape, (17, 44))
        np.testing.assert_allclose(x[0, [20, 21, 22, 42, 43]], [1, 0, 7 / 8, 1 / 8, 0])
        np.testing.assert_allclose(x[[7, 8, 16], 42], [1 / 15, 0, 0])
        np.testing.assert_allclose(x[[0, 8, 16], -1], [0, 0.5, 0])
        self.assertEqual(residue_features("X", extended=True)[0, -1], 0)

    def test_fixed_layer_profiles(self):
        manifest = {"candidate_layers": [17, 33]}
        for name, task, n in [("knot", TASK_KNOT, 5), ("disorder", TASK, 7)]:
            config = reader_config(CONFIGS / f"training_{name}.json")
            check_task(config, task)
            self.assertEqual(config["C_grid"], [10.0**i for i in range(-4, n - 4)])
            self.assertEqual(selected_layers(config, manifest, 33), [33])
            with self.assertRaisesRegex(ValueError, "different task"):
                check_task(config, TASK if task == TASK_KNOT else TASK_KNOT)
            for layer in (None, 0, False, 4):
                with self.assertRaises(ValueError):
                    selected_layers(config, manifest, layer)
        self.assertEqual(
            selected_layers(reader_config(CONFIGS / "training.json"), manifest),
            [17, 33],
        )

    def test_invalid_archive_layers(self):
        for layers in (None, [], [1, 1], [0], [True], "33"):
            with self.assertRaises(ValueError):
                selected_layers({}, {"candidate_layers": layers})

    def test_residue_mask_coordinate_and_fold(self):
        path = self.root / "scores.tsv"
        for pos, fold, mask, error in [
            (1, 0, 0, "masked prediction"),
            (2, 0, 1, "coordinate"),
            (1, 1, 1, "outer test fold"),
        ]:
            path.write_text(
                "task_id\tsample_id\tposition_1based\touter_fold\tscore\tmask\n"
                f"{TASK}\tP\t{pos}\t{fold}\t0.5\t{mask}\n"
            )
            with self.assertRaisesRegex(ValueError, error):
                read_scores(
                    path,
                    {"P": {"binding_group_id": "G"}},
                    {"P": {1: 1}},
                    {"P": 0},
                    {"m"},
                    "m",
                )

    def test_reject_split_contamination(self):
        samples = {f"K{i}": {"binding_group_id": f"G{i}"} for i in range(5)}
        (self.root / "test_splits.tsv").write_text(
            "sample_id\ttest_fold\n" + "".join(f"K{i}\t{i}\n" for i in range(5))
        )
        (self.root / "validation_splits.tsv").write_text(
            "test_fold\tsample_id\tvalidation_fold\n0\tK0\t1\n"
        )
        with self.assertRaisesRegex(ValueError, "outer test sample"):
            split_assignments(self.root, samples, 5)
        samples["K1"]["binding_group_id"] = "G0"
        with self.assertRaisesRegex(ValueError, "crosses outer folds"):
            split_assignments(self.root, samples, 5)

    def test_archive_and_sequence_identity_before_loading(self):
        archive = self.root / "id.npz"
        archive.write_bytes(b"fixture")
        row = dict(
            sequence_id="id",
            length=2,
            file=archive.name,
            sha256=file_sha256(archive),
            sequence_sha256=hashlib.sha256(b"AX").hexdigest(),
        )
        index = self.root / "manifest.json"
        index.write_text(
            json.dumps(
                dict(
                    model_id="test",
                    model_revision="1",
                    pooling="mean",
                    candidate_layers=[1],
                    archives=[row],
                )
            )
        )
        for error, seq in [("sequence", "XA"), ("representation", "AX")]:
            if error == "representation":
                archive.write_bytes(b"tampered")
            with self.assertRaisesRegex(ValueError, error + " checksum mismatch"):
                with RunRecord(self.root / error, {}) as record:
                    load_archives(
                        index, {"id": 2}, sequences={"id": seq}, record=record
                    )
            self.assertEqual(
                json.loads((self.root / error / "run.json").read_text())["status"],
                "FAILED",
            )
