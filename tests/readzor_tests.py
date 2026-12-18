import subprocess
import hashlib
import os
import shlex
import json
from pathlib import Path
import gzip

import pytest

DATA_DIR = Path(__file__).parent / "data"

# Command to run Readzor. Default "readzor"; override with e.g. READZOR_CMD=readzor-dev
READZOR_CMD = shlex.split(os.environ.get("READZOR_CMD", "readzor"))

# Used in every run: compressed output, written in input order (so hashes are stable).
COMMON_FLAGS = ["--gzip", "--ordered-output", "--min-length-output", "140"]

ALL_FLAGS = [
    "--n-filter",
    "--cut-flag", "--cut-both", "2",
    "--endqual-filter-flag",
    "--slider-filter-flag",
    "--poly-filter-flag",
    "--adapter-filter-flag",
    "--kmer-filter-flag",
    "--overlap-filter-flag",
]

# Flags per test.
FLAGS = {
    "n_filter":           ["--n-filter"],
    "cut":                ["--cut-flag", "--cut-both", "2"],
    "endqual":            ["--endqual-filter-flag"],
    "slider":             ["--slider-filter-flag"],
    "poly":               ["--poly-filter-flag"],
    "adapter_mismatch_0": ["--adapter-filter-flag", "--adapter-mismatch", "0"],
    "adapter_mismatch_1": ["--adapter-filter-flag", "--adapter-mismatch", "1"],
    "kmer":               ["--kmer-filter-flag"],
    "overlap":            ["--overlap-filter-flag"],
    "all":                ALL_FLAGS,
}

# Expected sha256 per output file (gzip files hashed after decompression),
# stored per test in expected_hashes.json next to this file.
# To fill in or refresh a test's hashes, run once with READZOR_UPDATE_HASHES=1;
# the run writes the hashes it gets into the JSON file instead of checking them.
HASHES_FILE = Path(__file__).parent / "expected_file_hashes.json"
UPDATE_HASHES = os.environ.get("READZOR_UPDATE_HASHES") == "1"


def load_expected_hashes():
    if not HASHES_FILE.exists():
        return {}
    with open(HASHES_FILE, encoding="utf-8") as f:
        return json.load(f)


def save_hashes(name, hashes):
    data = load_expected_hashes()
    data[name] = dict(sorted(hashes.items()))
    with open(HASHES_FILE, "w", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, indent=4)
        f.write("\n")


def test_help(tmp_path):
    result = subprocess.run(
        [*READZOR_CMD, "-h"],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )
    assert result.returncode == 0, f"Help message failed: {result.stderr}"


@pytest.mark.parametrize("name", list(FLAGS))
def test_readzor(name, tmp_path):
    input_files = [str(f) for f in DATA_DIR.glob("*.fastq*")]
    assert len(input_files) > 0, f"No FASTQ files found in {DATA_DIR}"

    result = subprocess.run(
        [*READZOR_CMD, "--input-files", *input_files, *COMMON_FLAGS, *FLAGS[name]],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )
    assert result.returncode == 0, f"Readzor failed to execute: {result.stderr}"

    subdirs = [d for d in tmp_path.iterdir() if d.is_dir()]
    assert len(subdirs) == 1, f"Expected exactly one output folder, found: {len(subdirs)}"
    output_dir = subdirs[0]

    hashes = {}
    for filepath in output_dir.iterdir():
        if filepath.name == "Readzor_log.txt":
            continue
        open_fn = gzip.open if filepath.name.endswith(".gz") else open
        with open_fn(filepath, "rb") as file:
            hashes[filepath.name] = hashlib.sha256(file.read()).hexdigest()

    if UPDATE_HASHES:
        save_hashes(name, hashes)
        pytest.skip(f'Wrote hashes for "{name}" to {HASHES_FILE.name}')

    expected = load_expected_hashes().get(name)
    assert expected, (
        f'No expected hashes for "{name}" in {HASHES_FILE.name} yet. '
        f"Run once with READZOR_UPDATE_HASHES=1 to add them."
    )

    for filename, file_hash in hashes.items():
        assert filename in expected, f"Unexpected file found: {filename}"
        assert file_hash == expected[filename], f"File {filename} incorrectly processed. Got: {file_hash}"
    for filename in expected:
        assert filename in hashes, f"Expected file missing: {filename}"