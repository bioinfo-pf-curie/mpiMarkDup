#!/usr/bin/env python3
"""Check optical-duplicate counts independently of SAM duplicate flags."""
from collections import Counter
import gzip
import os
from pathlib import Path
import re
import tempfile

from test_picard import ROOT, run


def main():
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    failures = []
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-optical-") as directory:
        work = Path(directory)
        for label, dx, dy, tile, expected in (
            ("below", 9, 0, 1104, 1),
            ("at", 10, 0, 1104, 1),
            ("above-x", 11, 0, 1104, 0),
            ("diagonal", 10, 10, 1104, 1),
            ("above-y", 0, 11, 1104, 0),
            ("different-tile", 0, 0, 1105, 0),
        ):
            keeper = "HSQ1003:85:C0G5BACXX:1:1104:10000:20000"
            duplicate = f"HSQ1003:85:C0G5BACXX:1:{tile}:{10000+dx}:{20000+dy}"
            records = []
            expected_flags = Counter()
            for template in (templates[0], templates[3]):
                for name, quality in ((keeper, "I"), (duplicate, "C")):
                    read = template.copy()
                    read[0], read[10] = name, quality * len(read[9])
                    records.append("\t".join(read))
                    expected_flags[name, int(read[1]) | (1024 if name == duplicate else 0)] += 1
            source = work / f"{label}.sam"
            source.write_text("\n".join(header + records) + "\n")
            for ranks in (1, 4):
                output = work / f"{label}-{ranks}"
                output.mkdir()
                result = run([mpirun, "-n", str(ranks), exe, str(source), str(output), "-q", "0", "-d", "10"])
                with gzip.open(output / "chr1.gz", "rt") as stream:
                    reads = (line.split("\t") for line in stream if not line.startswith("@"))
                    actual_flags = Counter((read[0], int(read[1])) for read in reads)
                counts = re.findall(r"Found 2 duplicates ::: 0 discordants duplicates ::: (\d+) optical duplicates",
                                    result.stdout + result.stderr)
                print(f"{label}, {ranks} rank(s): optical={counts}, expected={expected}; "
                      f"SAM flags {'match' if actual_flags == expected_flags else 'differ'}")
                if counts != [str(expected)] or actual_flags != expected_flags:
                    failures.append(f"{label}/{ranks}")
    if failures:
        raise AssertionError("Optical boundary checks failed: " + ", ".join(failures))


if __name__ == "__main__":
    main()
