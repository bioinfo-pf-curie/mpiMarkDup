#!/usr/bin/env python3
"""Regression test for coordinate ties spanning MPI ranks.

Run after building: python3 functional-tests/test_sort_stability.py
Set MPIRUN or MPIMARKDUP to override executable paths.
"""
import collections
import gzip
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent


def records(lines):
    return [line.rstrip("\n").split("\t") for line in lines if not line.startswith("@")]


def identity(record):
    return record[0], int(record[1]) & (64 | 128)


def check_order(expected, actual, label):
    assert collections.Counter(map(identity, expected)) == collections.Counter(map(identity, actual)), (
        f"{label}: missing or extra reads"
    )
    positions = [int(r[3]) for r in actual]
    assert positions == sorted(positions), f"{label}: not sorted"
    for position in set(positions):
        before = [identity(r) for r in expected if int(r[3]) == position]
        after = [identity(r) for r in actual if int(r[3]) == position]
        assert after == before, f"{label}: unstable at {position}"


def main():
    fixture = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in fixture if line.startswith("@")]
    original = records(line for line in fixture if not line.startswith("@"))
    reads = []
    for i in range(40):
        for template in (original[0], original[3]):
            read = template.copy()
            read[0] = f"HSQ1003:85:C0G5BACXX:1:1104:{10000+i}:{20000+i}"
            reads.append(read)
    random.Random(42).shuffle(reads)
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-stability-") as directory:
        work = Path(directory)
        input_path = work / "input.sam"
        input_path.write_text("\n".join(header + ["\t".join(r) for r in reads]) + "\n")
        for ranks in (1, 2, 4, 8, 16):
            output = work / str(ranks)
            output.mkdir()
            result = subprocess.run(
                [mpirun, "-n", str(ranks), exe, str(input_path), str(output), "-q", "0"],
                text=True, capture_output=True, check=True, timeout=60,
            )
            with gzip.open(output / "chr1.gz", "rt") as stream:
                actual = records(stream)
            check_order(reads, actual, f"{ranks} ranks")
            duplicate_count = sum(bool(int(r[1]) & 1024) for r in actual)
            match = re.search(r"Found (\d+) duplicates", result.stdout + result.stderr)
            assert match and int(match.group(1)) == duplicate_count == 78, (
                f"{ranks} ranks: duplicate count mismatch"
            )
            print(f"{ranks} ranks: stable, {len(actual)} records, {duplicate_count} duplicates")

        # Cluster chr1 reads in the first three of four input partitions;
        # the remaining chromosome ensures the fourth rank has other work.
        chr1 = [r.copy() for r in reads if int(r[0].split(":")[-2]) < 10030]
        chr2 = [r.copy() for r in reads if int(r[0].split(":")[-2]) >= 10030]
        for read in chr2:
            read[2] = "chr2"
        split_header = header.copy()
        split_header.insert(2, "@SQ\tSN:chr2\tLN:249250622")
        input_path.write_text("\n".join(
            split_header + ["\t".join(r) for r in chr1 + chr2]
        ) + "\n")
        output = work / "split-communicator"
        output.mkdir()
        result = subprocess.run(
            [mpirun, "-n", "4", exe, str(input_path), str(output), "-q", "0", "-v", "4"],
            text=True, capture_output=True, check=True, timeout=60,
        )
        log = result.stdout + result.stderr
        assert re.search(r"Split size\s*=\s*3\b", log), "three-rank sorting path not exercised"
        assert re.search(r"\[SORT_ANY_DIM\]", log), "any-dimension sorting path not exercised"
        for chromosome, expected in (("chr1", chr1), ("chr2", chr2)):
            with gzip.open(output / f"{chromosome}.gz", "rt") as stream:
                actual = records(stream)
            check_order(expected, actual, f"split communicator {chromosome}")
        print("3-rank split communicator: stable, 80 records")


if __name__ == "__main__":
    main()
