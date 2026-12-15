"""Resolve read inputs for the :command:`drakkar reads_annotating` workflow.

The workflow annotates the preprocessed (host-removed) reads of an existing
DRAKKAR run, so the input is that run's output folder and the reads are the
``{sample}_1.fq.gz`` / ``{sample}_2.fq.gz`` pairs in ``preprocessing/final``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from drakkar.input_errors import InputFileError, report_input_resolution_errors

FINAL_READS_DIR = Path("preprocessing") / "final"
MATE1_RE = re.compile(r"^(?P<sample>.+)_1\.fq\.gz$")
SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def find_read_pairs(input_dir, samples=None):
    """Return {sample: {"r1": path, "r2": path}} from <input_dir>/preprocessing/final."""
    reads_dir = Path(input_dir).resolve() / FINAL_READS_DIR
    if not reads_dir.is_dir():
        raise InputFileError(
            f"No preprocessing/final folder found in {Path(input_dir).resolve()}. "
            "--input must be a DRAKKAR output folder that contains preprocessed reads."
        )

    pairs = {}
    for r1 in sorted(reads_dir.glob("*_1.fq.gz")):
        match = MATE1_RE.match(r1.name)
        sample = match.group("sample")
        r2 = reads_dir / f"{sample}_2.fq.gz"
        if not r2.is_file():
            raise InputFileError(f"Sample {sample} has {r1.name} but no {r2.name} in {reads_dir}")
        if not SAMPLE_ID_RE.match(sample):
            raise InputFileError(f"Sample name {sample!r} contains characters that are not allowed")
        pairs[sample] = {"r1": str(r1), "r2": str(r2)}

    if not pairs:
        raise InputFileError(f"No *_1.fq.gz read files found in {reads_dir}")

    if samples:
        missing = [sample for sample in samples if sample not in pairs]
        if missing:
            raise InputFileError(
                f"Requested samples not found in {reads_dir}: {', '.join(missing)}"
            )
        pairs = {sample: pairs[sample] for sample in samples}
    return pairs


def write_read_samples_manifest(*, output, input_dir, samples=None):
    """Resolve the read pairs and write ``data/read_samples.json`` in the output folder."""
    try:
        pairs = find_read_pairs(input_dir, samples)
    except InputFileError as exc:
        report_input_resolution_errors(str(exc).splitlines())
    manifest = Path(output) / "data" / "read_samples.json"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(pairs, indent=2, sort_keys=True) + "\n")
    return pairs
