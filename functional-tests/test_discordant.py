#!/usr/bin/env python3
"""Regression tests for discordant reads and split MPI communicators.

Run after building: python3 functional-tests/test_discordant.py
Set MPIRUN or MPIMARKDUP to override executable paths.
"""
import argparse
import collections
import gzip
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent


def identity(read):
    return read[0], int(read[1]) & (64 | 128)


def load_records(path):
    with gzip.open(path, "rt") as stream:
        return [line.rstrip("\n").split("\t") for line in stream if not line.startswith("@")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--valgrind", action="store_true",
                        help="check the four-rank coordinate-boundary run for invalid memory accesses")
    args = parser.parse_args()
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    header.insert(2, "@SQ\tSN:chr2\tLN:249250622")
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    reads = []
    for i in range(40):
        for template in (templates[0], templates[3]):
            read = template.copy()
            read[0] = f"HSQ1003:85:C0G5BACXX:1:1104:{10000+i}:{20000+i}"
            flag = int(read[1])
            read[1] = str(flag & ~2)
            read[2] = "chr1" if flag & 64 else "chr2"
            read[6] = "chr2" if flag & 64 else "chr1"
            read[8] = "0"
            reads.append(read)
    random.Random(42).shuffle(reads)
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-discordant-") as directory:
        work = Path(directory)
        for ranks, split in ((4, True), (16, False)):
            discordant = [r.copy() for r in reads
                          if not split or int(r[0].split(":")[-2]) < 10030]
            ordinary = [r.copy() for r in reads
                         if split and int(r[0].split(":")[-2]) >= 10030]
            for read in ordinary:
                read[2], read[6] = "chr2", "="
                read[1] = str(int(read[1]) | 2)
            input_path = work / f"input-{ranks}.sam"
            input_path.write_text("\n".join(
                header + ["\t".join(r) for r in discordant + ordinary]
            ) + "\n")
            output = work / f"output-{ranks}"
            output.mkdir()
            result = subprocess.run(
                [mpirun, "-n", str(ranks), exe, str(input_path), str(output), "-q", "0", "-v", "4"],
                text=True, capture_output=True, check=True, timeout=60,
            )
            if split:
                discordant_log = (result.stdout + result.stderr).split("start to handle chromosome discordant", 1)[1]
                discordant_log = discordant_log.split("start to handle chromosome chr", 1)[0]
                assert re.search(r"Split size\s*=\s*3\b", discordant_log), "split path not exercised"
                assert "[SORT_ANY_DIM]" in discordant_log, "any-dimension path not exercised"
            marked = load_records(output / "discordant.gz")
            chromosome = load_records(output / "chr1.gz") + load_records(output / "chr2.gz")
            assert collections.Counter(map(identity, marked)) == collections.Counter(map(identity, discordant))
            marked_flags = {identity(r): bool(int(r[1]) & 1024) for r in marked}
            chromosome_flags = {identity(r): bool(int(r[1]) & 1024) for r in chromosome}
            assert len(marked_flags) == len(marked)
            assert all(chromosome_flags.get(key) == flag for key, flag in marked_flags.items())
            expected_duplicates = 58 if split else 78
            assert sum(marked_flags.values()) == expected_duplicates
            print(f"{ranks} ranks: {len(marked)} discordant reads, "
                  f"{expected_duplicates} duplicates, chromosome flags agree")

        # Compare exactly the same mixed input through the one-rank and
        # split-communicator paths, including which pair wins quality ties.
        # The final discordant coordinate has 30 tied reads. chr1 has a
        # single run of 30 tied reads. Both runs cross writer boundaries.
        source = [r.split("\t") for r in (work / "input-4.sam").read_text().splitlines()
                  if not r.startswith("@")]
        expected = {
            "discordant": [r for r in source if r[6] != "="],
            "chr1": [r for r in source if r[2] == "chr1"],
            "chr2": [r for r in source if r[2] == "chr2"],
        }
        reference = None
        for ranks in (1, 2, 4, 8):
            output = work / f"compare-{ranks}"
            output.mkdir()
            checker = []
            if args.valgrind and ranks == 4:
                checker = ["valgrind", "--quiet", "--leak-check=no",
                           "--undef-value-errors=no", "--error-exitcode=99"]
            result = subprocess.run(
                [mpirun, "-n", str(ranks), *checker, exe, str(work / "input-4.sam"),
                 str(output), "-q", "0", "-v", "4"],
                text=True, capture_output=True, timeout=120 if checker else 60,
            )
            assert result.returncode == 0, result.stderr
            log = result.stdout + result.stderr
            if ranks in (4, 8):
                expected_size = 3 if ranks == 4 else 6
                for name in ("discordant", "chr1"):
                    section = log.split(f"start to handle chromosome {name} ...", 1)[1]
                    section = section.split("start to handle chromosome ", 1)[0]
                    assert re.search(rf"Split size\s*=\s*{expected_size}\b", section), name
                    assert "[WRITE_ANY_DIM] we split the rank" in section, (
                        f"{name}: no empty writer rank at the coordinate boundary"
                    )
            outputs = {}
            for name, input_reads in expected.items():
                actual = load_records(output / f"{name}.gz")
                assert collections.Counter(map(identity, actual)) == collections.Counter(map(identity, input_reads)), (
                    f"{ranks} ranks: missing or extra records in {name}"
                )
                outputs[name] = collections.Counter(tuple(read[:11]) for read in actual)
            if reference is None:
                reference = outputs
            else:
                assert outputs == reference, f"{ranks} ranks: output differs from one rank"
            marked = load_records(output / "discordant.gz")
            pair_flags = collections.defaultdict(list)
            for read in marked:
                pair_flags[read[0]].append(bool(int(read[1]) & 1024))
            assert all(len(flags) == 2 and flags[0] == flags[1]
                       for flags in pair_flags.values()), f"{ranks} ranks: inconsistent pair"
            print(f"{ranks} ranks: mandatory fields match one-rank reference; pairs agree")


if __name__ == "__main__":
    main()
