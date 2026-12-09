#!/usr/bin/env python3
"""Verify configurable MPI-IO buffering does not change alignment records."""
import collections
import gzip
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent


def main():
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    fixture = ROOT / "functional-tests/cluster/normalCase.sam"
    reference = None
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-mpi-io-") as directory:
        for ranks in (4, 8):
            for value in (None, "1048576"):
                output = Path(directory) / f"{ranks}-{value}"
                output.mkdir()
                env = os.environ.copy()
                env.pop("MPIMARKDUP_MPI_CB_BUFFER_SIZE", None)
                if value is not None:
                    env["MPIMARKDUP_MPI_CB_BUFFER_SIZE"] = value
                subprocess.run([mpirun, "-n", str(ranks), exe, str(fixture), str(output), "-q", "0"],
                               check=True, capture_output=True, text=True, timeout=60, env=env)
                with gzip.open(output / "chr1.gz", "rt") as stream:
                    records = collections.Counter(line for line in stream if not line.startswith("@"))
                if reference is None:
                    reference = records
                assert records == reference, f"{ranks} ranks, buffer {value}: output changed"
        output = Path(directory) / "invalid"
        output.mkdir()
        env = os.environ.copy()
        env["MPIMARKDUP_MPI_CB_BUFFER_SIZE"] = "0"
        result = subprocess.run([mpirun, "-n", "1", exe, str(fixture), str(output), "-q", "0"],
                                capture_output=True, text=True, timeout=60, env=env)
        assert result.returncode != 0
        assert "MPIMARKDUP_MPI_CB_BUFFER_SIZE must be" in result.stderr + result.stdout
    print("Default and custom MPI-IO buffer settings preserve output; invalid size rejected")


if __name__ == "__main__":
    main()
