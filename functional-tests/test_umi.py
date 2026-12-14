#!/usr/bin/env python3
"""Verify exact UMI grouping, per-mate flags and input validation across MPI ranks."""
import argparse
from collections import Counter
import gzip
import os
from pathlib import Path
import subprocess
import tempfile

from test_picard import ROOT, fields, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--picard", action="store_true", help="also check against MarkDuplicates BARCODE_TAG")
    args = parser.parse_args()
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpi = os.environ.get("MPIRUN", "mpirun")
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    header.insert(2, "@SQ\tSN:chr2\tLN:249250622")
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    # Interleave two one-base-apart families and a unique dual UMI.
    barcodes = ["AAAA", "AAAT", "AAAA", "AAAT", "AC-GT"]
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-umi-") as directory:
        work = Path(directory)
        for discordant in (False, True):
            reads = []
            for template in (templates[0], templates[3]):
                for i, barcode in enumerate(barcodes):
                    read = template.copy()
                    read[0] = f"HSQ:1:FLOW:1:1104:{100+i}:200"
                    read[10] = chr(ord("I") - i) * len(read[9])
                    read.extend([f"RX:Z:{barcode}", "UB:Z:CCCC"])
                    if discordant:
                        read[1] = str(int(read[1]) & ~2)
                        read[2], read[6] = ("chr1", "chr2") if int(read[1]) & 64 else ("chr2", "chr1")
                        read[8] = "0"
                    reads.append(read)
            source = work / "reads.sam"
            source.write_text("\n".join(header + ["\t".join(r) for r in reads]) + "\n")
            for tag in (None, "RX", "UB"):
                expected = Counter()
                for i, read in enumerate(reads):
                    index = i % len(barcodes)
                    duplicate = index in (2, 3) if tag == "RX" else index != 0
                    marked = read.copy()
                    if duplicate:
                        marked[1] = str(int(marked[1]) | 1024)
                    expected[tuple(marked)] += 1
                if args.picard:
                    samtools = os.environ.get("SAMTOOLS", "samtools")
                    picard = os.environ.get("PICARD", "picard")
                    sorted_bam = work / "sorted.bam"
                    reference = work / f"{discordant}-{tag}.bam"
                    run([samtools, "sort", "-o", str(sorted_bam), str(source)])
                    run([picard, "-Xmx512m", "MarkDuplicates", f"I={sorted_bam}", f"O={reference}",
                         f"M={reference}.metrics", "READ_NAME_REGEX=null", "VALIDATION_STRINGENCY=LENIENT"]
                        + ([f"BARCODE_TAG={tag}"] if tag else []))
                    picard_fields = fields(run([samtools, "view", str(reference)]).stdout.splitlines())
                    assert picard_fields == Counter({r[:11]: n for r, n in expected.items()}), (discordant, tag)
                for ranks in (1, 2, 4, 8):
                    out = work / f"{discordant}-{tag}-{ranks}"
                    out.mkdir()
                    command = [mpi, "-n", str(ranks), exe, str(source), str(out), "-q", "0"]
                    run(command + (["-u", tag] if tag else []))
                    chromosome_records = Counter()
                    for path in out.glob("chr*.gz"):
                        with gzip.open(path, "rt") as stream:
                            chromosome_records.update(tuple(line.rstrip("\n").split("\t"))
                                                      for line in stream if not line.startswith("@"))
                    assert chromosome_records == expected, (discordant, tag, ranks, chromosome_records - expected)
                    if discordant:
                        with gzip.open(out / "discordant.gz", "rt") as stream:
                            actual = Counter(tuple(line.rstrip("\n").split("\t"))
                                             for line in stream if not line.startswith("@"))
                        assert actual == expected, (tag, ranks, "discordant output")
        # Exercise both local and exchanged mate validation.
        for label, replacement, message in (
            ("missing", "ZZ:Z:AAAA", "requires a nonempty RX:Z:"),
            ("wrong-type", "RX:i:42", "requires a nonempty RX:Z:"),
            ("empty", "RX:Z:", "requires a nonempty RX:Z:"),
            ("inconsistent", "RX:Z:TTTT", "different RX UMIs"),
        ):
            sam = source.read_text().replace("RX:Z:AAAA", replacement, 1)
            bad = work / f"{label}.sam"
            bad.write_text(sam)
            for ranks in (1, 4):
                out = work / f"{label}-{ranks}"
                out.mkdir()
                result = subprocess.run([mpi, "-n", str(ranks), exe, str(bad), str(out), "-u", "RX"],
                                        capture_output=True, text=True, timeout=60)
                assert result.returncode and message in result.stderr, (label, ranks, result.stderr)
    print("UMI grouping and SAM tags match at 1, 2, 4 and 8 ranks; invalid inputs rejected")


if __name__ == "__main__":
    main()
