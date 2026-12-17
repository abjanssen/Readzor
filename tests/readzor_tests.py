import subprocess
import hashlib
import os
import shlex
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

# Expected sha256 per output file (gzip files hashed after decompression).
# Leave a test's dict empty and run it once: it fails and prints the hashes to paste in.
EXPECTED_HASHES = {
    "n_filter": {
        "paired_test_R1_paired_filtered.fastq.gz": "49ca60e92390b281924ba9162df3b6da5233a966dd584f3805d32719a3b5c0b5",
        "paired_test_R2_paired_filtered.fastq.gz": "f94e99f0ec8d61ba557d0c37901eb85f3f16eeaf6047d479075471ce72748e38",
        "paired_test_R1_unpaired_filtered.fastq.gz": "5af7b67b4e3b65fa171b2ca201a7e9b3bf918253401a6f351f83f75d7b953a07",
        "paired_test_R2_unpaired_filtered.fastq.gz": "92ea81808d34e15c8d93dcfaf81e0bd7ef5ee8f1f0e3b5c182c0060204d45c18",
        "unpaired_test_testhash3_filtered.fastq.gz": "d9ec8d374483b43a41a9114994e961e8dc06b556b7c10776f65c34176520985f",
        "results_summary.txt": "e31375746d4139a7dac2895b34d9cbacff48f0fe7057a34ddf20f6a81912b9a5",
    },
    "cut": {
        "paired_test_R1_paired_filtered.fastq.gz": "4f2efb26c40bdb5cb8cd9e61bad93ed0c126945d74dbe9234e44ec2fbca611aa",
        "paired_test_R2_paired_filtered.fastq.gz": "a95670b2c49279f8a56585a02b50195cc320995781e94bf37fbf376c17ae7e42",
        "paired_test_R1_unpaired_filtered.fastq.gz": "b2f5d5c775068a4ca87feeb164162d97abdc6365e74c8c10ccf9c996f3ebc7d7",
        "paired_test_R2_unpaired_filtered.fastq.gz": "2152e752ccb9658ce10552753cdb5fece070407c38d42f7a3a0b64c2b849aafa",
        "unpaired_test_testhash3_filtered.fastq.gz": "f713af0f5e44b605fd04f00ea0acde025e3d35b84daa4a6458f1b86d67302c01",
        "results_summary.txt": "efd1c83b7ddd8e36a2d7a3e5667c99f90ccb9097621131d3815e489044030ea8",
    },
    "endqual": {
        "paired_test_R1_paired_filtered.fastq.gz": "695c227a369d6917cff986522c041d013db71f0258483a0feeb7ec719d150a26",
        "paired_test_R2_paired_filtered.fastq.gz": "6aee99f86da302006b601edab83466b2f88d812600a89d3395b785f8330b6799",
        "paired_test_R1_unpaired_filtered.fastq.gz": "253a74cf121962a4640900594b8e0256b63d129aa9cf366c237ed16523802469",
        "paired_test_R2_unpaired_filtered.fastq.gz": "c25faada504270500712f64a775f0736b623836607d634a8eb2870485a56d3c7",
        "unpaired_test_testhash3_filtered.fastq.gz": "b2926eb1875bd2157825f7878092b2ab81a6037c797a8db52b24086fe596cd2b",
        "results_summary.txt": "b388615ba79ba3948eb4900f794f5d11d969bb68b1a7d383d4359ede2c2b6726",
    },
    "slider": {
        "paired_test_R1_paired_filtered.fastq.gz": "9b77b8221fb783b4d04b6fc376781d17008a36ab98188b7b7d31992e31af9095",
        "paired_test_R2_paired_filtered.fastq.gz": "8dd62c75508129798bb91f6cbbca262ff7cfa00c71ebcde07f79913828f80610",
        "paired_test_R1_unpaired_filtered.fastq.gz": "029179570cec806763b92e119fd2858eb22b1f8e8b658f82ad5c6a60c4a0bc92",
        "paired_test_R2_unpaired_filtered.fastq.gz": "94f1c72608c82a4478d8c21d047036f3a506aca34ea3ba6d7f231502fdb1464a",
        "unpaired_test_testhash3_filtered.fastq.gz": "64ca7d735dd97ad9e690f37fd04e3ed5a515d294e569d9d9c856d15f4aca6a67",
        "results_summary.txt": "9d80a988598679873ef69cdee91b4c0b43840196fb9a95a2c91027a14647645c",
    },
    "poly": {
        "paired_test_R1_paired_filtered.fastq.gz": "ade333378f9a18450e1f711daa89bb4d86c8af41128b99df7cf387d745d86a02",
        "paired_test_R2_paired_filtered.fastq.gz": "dab3ce8b76bcd817df7a09960d377bef85694f0aca0e5769df3a6c2cbc99aa28",
        "paired_test_R1_unpaired_filtered.fastq.gz": "0c285df19d95fe80289f6ef6db9c535389f9ed0d218027b9efd284bd66e91556",
        "paired_test_R2_unpaired_filtered.fastq.gz": "c25faada504270500712f64a775f0736b623836607d634a8eb2870485a56d3c7",
        "unpaired_test_testhash3_filtered.fastq.gz": "35c73869fcee54f12bd6e419a2f5750473c5787016eb07e3c31c777e8cf9f2f6",
        "results_summary.txt": "67b04e6f8a33444acf3ea4d3deacd9db7406015a4f021786b7ee298c35d0df01",
    },
    "adapter_mismatch_0": {
        "paired_test_R1_paired_filtered.fastq.gz": "289e38fca18e88b05f828263d5de3864c81227fb0b5c8100790dc2aaa58d6a2e",
        "paired_test_R2_paired_filtered.fastq.gz": "5deb27556742639d52fca6153f4a5f3dda905996682f5b572a28c0346fd76956",
        "paired_test_R1_unpaired_filtered.fastq.gz": "e0120fccf53722f284e5fd24d7786b14d9a5aa908ca4faeee7e72cf6c6ae0e1e",
        "paired_test_R2_unpaired_filtered.fastq.gz": "c25faada504270500712f64a775f0736b623836607d634a8eb2870485a56d3c7",
        "unpaired_test_testhash3_filtered.fastq.gz": "2489d1d2c58c2efc937b4f227ff1ada006953a79fef10ee9a5551f2417b38789",
        "results_summary.txt": "0c09b70954217c1ee7166edcba574eb835fd227a613ac1bcc224e4e21acc1345",
    },
    "adapter_mismatch_1": {
        "paired_test_R1_paired_filtered.fastq.gz": "21c664ed4151ce2ea49a4c776276a886f85fa34110d0da401f88b78074880f01",
        "paired_test_R2_paired_filtered.fastq.gz": "3b1de9d76a2728565158d2d860a9de430b47f5d681cb329539dbc6db6b8a6cd5",
        "paired_test_R1_unpaired_filtered.fastq.gz": "e0120fccf53722f284e5fd24d7786b14d9a5aa908ca4faeee7e72cf6c6ae0e1e",
        "paired_test_R2_unpaired_filtered.fastq.gz": "a4a598b9ac018a355fcc23eea9305418556200ee5d297f6cedbffaebf6d6c22e",
        "unpaired_test_testhash3_filtered.fastq.gz": "aecbcc158a8a8f758e86040f273b28324476b1e333cfec4e7b423523a2994122",
        "results_summary.txt": "ab4073208b97c0824cc22797bd9f59ccd2777410aefb789072b3793086c32ba2",
    },
    "kmer": {
        "paired_test_R1_paired_filtered.fastq.gz": "b57782a2ebed46953edea99cebf023030add6c56c7649534a171870f3601a0f3",
        "paired_test_R2_paired_filtered.fastq.gz": "2ad8655195a935bf5deec2eb2a07fe83278e9de399be4e5956e70f21df025940",
        "paired_test_R1_unpaired_filtered.fastq.gz": "751b6a5fa667eaf4f28d8024c03dd974e563a2c57ff7508441a04c8f3f7b674d",
        "paired_test_R2_unpaired_filtered.fastq.gz": "dfb1e9f78537ed6b25a8fe8f74170a64d352bd8160bc2f99c4633f2c1353abbb",
        "unpaired_test_testhash3_filtered.fastq.gz": "012aea560cca5559dff4a680726df8c7add6727df5a5f16f23945417b5985531",
        "results_summary.txt": "5d331f92d7539ca7159816c874fed3cf5b4b5ad491a4b9ab9cc13e98169d54d0",
    },
    "overlap": {
        "paired_test_R1_paired_filtered.fastq.gz": "3eda5ded33cc28cd7ad4d4f320847e7f73062bdb4f05b4bc8c9caba829ede11b",
        "paired_test_R2_paired_filtered.fastq.gz": "40489e88c0eb265ef489c6d0603b4d474931a965a207d13c239974c0267ef508",
        "paired_test_R1_unpaired_filtered.fastq.gz": "5af7b67b4e3b65fa171b2ca201a7e9b3bf918253401a6f351f83f75d7b953a07",
        "paired_test_R2_unpaired_filtered.fastq.gz": "c25faada504270500712f64a775f0736b623836607d634a8eb2870485a56d3c7",
        "unpaired_test_testhash3_filtered.fastq.gz": "8c6f386469818bb670e5b8c1ce2e7525d2240c43e734c1a1b67fed6c80a0d744",
        "results_summary.txt": "8f1d4c589a90e83dace4cb97234f6cdfcddcce14bc9186bb36a34279b656fc7c",
    },
    "all": {
        "paired_test_R1_paired_filtered.fastq.gz": "b7a2de5840d5127259a5f4cc13a43010722c2303b60b000eb1f096812a329bb8",
        "paired_test_R2_paired_filtered.fastq.gz": "f6cce4b28d756046aaaf436cb219413b416211b94514335a2c56a93e898ba85d",
        "paired_test_R1_unpaired_filtered.fastq.gz": "e47fda8db0f0f936367f31dda7edbce1b94938f316d57176c20b4ba0fd12e8cc",
        "paired_test_R2_unpaired_filtered.fastq.gz": "6e1b1ff475202cab592ecda5ba8940967015084bc0e32296b1f8954a33182841",
        "unpaired_test_testhash3_filtered.fastq.gz": "216f0066a40312690c1218d57990cbe2b7136ac403dc50c30b1a1a2c90cf9440",
        "results_summary.txt": "ccfec96b06c1a8c16caa4a8d5b74d2d4d676c8a86f61db9a8c380a3ed1dd95f0",
    },
}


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

    expected = EXPECTED_HASHES[name]
    assert expected, f'No expected hashes for "{name}" yet. Paste this in EXPECTED_HASHES:\n"{name}": {hashes},'

    for filename, file_hash in hashes.items():
        assert filename in expected, f"Unexpected file found: {filename}"
        assert file_hash == expected[filename], f"File {filename} incorrectly processed. Got: {file_hash}"
    for filename in expected:
        assert filename in hashes, f"Expected file missing: {filename}"