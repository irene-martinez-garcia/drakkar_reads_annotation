from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from drakkar.input_errors import InputFileError
from drakkar.reads_inputs import find_read_pairs, write_read_samples_manifest


def make_run(root, names):
    final = Path(root) / "preprocessing" / "final"
    final.mkdir(parents=True)
    for name in names:
        (final / name).write_bytes(b"")
    return Path(root)


class ReadInputTests(unittest.TestCase):
    def test_pairs_are_found_and_bams_ignored(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(tmp, ["S1_1.fq.gz", "S1_2.fq.gz", "S1.bam", "S2_1.fq.gz", "S2_2.fq.gz"])
            pairs = find_read_pairs(run)
        self.assertEqual(sorted(pairs), ["S1", "S2"])
        self.assertTrue(pairs["S1"]["r1"].endswith("preprocessing/final/S1_1.fq.gz"))
        self.assertTrue(pairs["S1"]["r2"].endswith("preprocessing/final/S1_2.fq.gz"))

    def test_samples_option_restricts_the_run(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(tmp, ["S1_1.fq.gz", "S1_2.fq.gz", "S2_1.fq.gz", "S2_2.fq.gz"])
            self.assertEqual(list(find_read_pairs(run, ["S2"])), ["S2"])

    def test_unknown_sample_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(tmp, ["S1_1.fq.gz", "S1_2.fq.gz"])
            with self.assertRaises(InputFileError):
                find_read_pairs(run, ["S9"])

    def test_missing_mate_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(tmp, ["S1_1.fq.gz"])
            with self.assertRaises(InputFileError):
                find_read_pairs(run)

    def test_missing_folder_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(InputFileError):
                find_read_pairs(tmp)

    def test_manifest_is_written(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = make_run(Path(tmp) / "run", ["S1_1.fq.gz", "S1_2.fq.gz"])
            out = Path(tmp) / "out"
            write_read_samples_manifest(output=out, input_dir=run)
            data = json.loads((out / "data" / "read_samples.json").read_text())
        self.assertEqual(list(data), ["S1"])


if __name__ == "__main__":
    unittest.main()
