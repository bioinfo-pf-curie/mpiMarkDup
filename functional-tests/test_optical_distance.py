#!/usr/bin/env python3
"""Check optical-duplicate counts independently of SAM duplicate flags."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import takewhile
import os
from pathlib import Path
import re
import tempfile

from test_picard import ROOT, fields, run


def cases():
    keeper = (1104, 100, 200, "I")
    for label, tile, dx, dy, expected in (
        ("below", 1104, 9, 0, 1),
        ("at", 1104, 10, 0, 1),
        ("above-x", 1104, 11, 0, 0),
        ("diagonal", 1104, 10, 10, 1),
        ("above-y", 1104, 0, 11, 0),
        ("different-tile", 1105, 0, 0, 0),
    ):
        yield label, [keeper, (tile, 100 + dx, 200 + dy, "C")], 10, expected
    chain = [keeper, (1104, 109, 200, "C"), (1104, 118, 200, "C")]
    for order, pairs in (("forward", chain), ("reverse", chain[::-1])):
        yield f"chain-{order}", pairs, 10, 2
        yield f"chain-{order}-disabled", pairs, 0, 0


def picard_reference(source, distance, barcode_tag=None):
    samtools = os.environ.get("SAMTOOLS", "samtools")
    picard = os.environ.get("PICARD", "picard")
    sorted_bam = source.with_suffix(".sorted.bam")
    marked = source.with_suffix(".marked.bam")
    metrics = source.with_suffix(".metrics")
    run([samtools, "sort", "-o", str(sorted_bam), str(source)])
    option = f"OPTICAL_DUPLICATE_PIXEL_DISTANCE={distance}" if distance else "READ_NAME_REGEX=null"
    run([picard, "-Xmx512m", "MarkDuplicates", f"I={sorted_bam}", f"O={marked}",
         f"M={metrics}", "VALIDATION_STRINGENCY=LENIENT", option]
        + ([f"BARCODE_TAG={barcode_tag}"] if barcode_tag else []))
    with metrics.open() as stream:
        for line in stream:
            if line.startswith("LIBRARY\t"):
                table = takewhile(lambda entry: entry.strip(), stream)
                rows = list(csv.DictReader(table, fieldnames=line.rstrip().split("\t"), delimiter="\t"))
                assert rows, f"{metrics}: empty duplication metrics"
                break
        else:
            raise AssertionError(f"{metrics}: missing duplication metrics")
    records = fields(run([samtools, "view", str(marked)]).stdout.splitlines())
    duplicates = sum(int(row["READ_PAIR_DUPLICATES"]) for row in rows)
    optical = sum(int(row["READ_PAIR_OPTICAL_DUPLICATES"]) for row in rows)
    return duplicates, optical, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--picard", action="store_true", help="compare counts and SAM fields with Picard")
    args = parser.parse_args()
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    failures = []
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-optical-") as directory:
        work = Path(directory)
        for label, pairs, distance, expected in cases():
            records = []
            expected_records = Counter()
            for template in (templates[0], templates[3]):
                for tile, x, y, quality in pairs:
                    read = template.copy()
                    read[0] = f"HSQ1003:85:C0G5BACXX:1:{tile}:{x}:{y}"
                    read[10] = quality * len(read[9])
                    records.append("\t".join(read))
                    if quality != "I":
                        read[1] = str(int(read[1]) | 1024)
                    expected_records[tuple(read[:11])] += 1
            source = work / f"{label}.sam"
            source.write_text("\n".join(header + records) + "\n")
            if args.picard:
                pair_duplicates, optical, reference = picard_reference(source, distance)
                assert pair_duplicates == len(pairs) - 1, f"{label}: Picard reported {pair_duplicates} duplicate pairs"
                assert optical == expected, f"{label}: Picard reported {optical}, expected {expected}"
                assert reference == expected_records, f"{label}: Picard marked different records"
            duplicates = 2 * (len(pairs) - 1)
            for ranks in (1, 2, 4, 8):
                output = work / f"{label}-{ranks}"
                output.mkdir()
                result = run([mpirun, "-n", str(ranks), exe, str(source), str(output), "-q", "0", "-d", str(distance)])
                with gzip.open(output / "chr1.gz", "rt") as stream:
                    actual = fields(stream)
                counts = re.findall(rf"Found {duplicates} duplicates ::: 0 discordants duplicates ::: (\d+) optical duplicates",
                                    result.stdout + result.stderr)
                print(f"{label}, {ranks} rank(s): optical={counts}, expected={expected}; "
                      f"SAM fields {'match' if actual == expected_records else 'differ'}")
                if counts != [str(expected)] or actual != expected_records:
                    failures.append(f"{label}/{ranks}")
    if failures:
        raise AssertionError("Optical boundary checks failed: " + ", ".join(failures))


if __name__ == "__main__":
    main()
