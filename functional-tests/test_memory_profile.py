#!/usr/bin/env python3
"""Verify that optional per-stage memory profiling leaves output unchanged."""
import collections
import gzip
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent


def main():
    if not Path("/proc/self/status").exists():
        print("SKIP: Linux /proc/self/status is unavailable")
        return
    mpi = os.environ.get("MPIRUN", "mpirun")
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    fixture = ROOT / "functional-tests/cluster/normalCase.sam"
    outputs = []
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-memory-profile-") as directory:
        for enabled in (False, True):
            output = Path(directory) / str(enabled)
            output.mkdir()
            env = os.environ.copy()
            env.pop("MPIMARKDUP_MEMORY_PROFILE", None)
            if enabled:
                env["MPIMARKDUP_MEMORY_PROFILE"] = "1"
            result = subprocess.run(
                [mpi, "-n", "4", exe, str(fixture), str(output), "-q", "0"],
                check=True, capture_output=True, text=True, timeout=60, env=env,
            )
            log = result.stdout + result.stderr
            if enabled:
                for stage in ("input.parsed", "mark.output_complete",
                              "writer.compressed_and_marked_live", "writer.after_mpi_write"):
                    assert re.search(r"MEMPROFILE rank=\d+ stage=" + re.escape(stage) +
                                     r" rss_kib=\d+ peak_kib=\d+ data_kib=\d+", log), stage
            else:
                assert "MEMPROFILE" not in log
            with gzip.open(output / "chr1.gz", "rt") as stream:
                outputs.append(collections.Counter(line for line in stream if not line.startswith("@")))
        assert outputs[0] == outputs[1], "profiling changed output"
    print("Memory profiling is opt-in and output records are unchanged")


if __name__ == "__main__":
    main()
