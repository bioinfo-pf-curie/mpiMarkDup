#!/usr/bin/env python3
"""Compare mandatory SAM fields with Picard MarkDuplicates.

Requires a built mpiMarkDup, MPI, samtools and the Picard command-line wrapper.
Run: python3 functional-tests/test_picard.py
Override MPIMARKDUP, MPIRUN, SAMTOOLS or PICARD with executable paths.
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


def run(command):
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(f"Command failed ({result.returncode}): {command!r}\n"
                           f"{result.stdout}\n{result.stderr}")
    return result


def fields(lines):
    return collections.Counter(
        tuple(line.rstrip("\n").split("\t")[:11])
        for line in lines if line and not line.startswith("@")
    )


def fixtures():
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    yield "normal", header, templates
    # Exercise boundaries inside records longer than the old 1000-byte scan,
    # as well as a header larger than the per-rank share of the whole file.
    long_header = header + ["@CO\t" + "H" * 10000]
    long_reads = [read + ["ZZ:Z:" + "A" * 5000] for read in templates]
    yield "long_records", long_header, long_reads

    header = [line.replace("ID:ID2\tPL:PL2\tPU:PU1\tLB:LB1",
                           "ID:ID2\tPL:PL2\tPU:PU1\tLB:LB2") for line in header]
    header.insert(2, "@SQ\tSN:chr2\tLN:249250622")
    pairs = []
    for i in range(40):
        for template in (templates[0], templates[3]):
            read = template.copy()
            read[0] = f"HSQ1003:85:C0G5BACXX:1:1104:{10000+i}:{20000+i}"
            # Distinct libraries and quality scores, with repeated scores
            # to exercise both strict comparisons and tie-breaking.
            read[10] = ("I" if i % 3 == 0 else "C") * len(read[9])
            if i % 2:
                read = ["RG:Z:ID2" if item == "RG:Z:ID1" else
                        "LB:Z:LB2" if item == "LB:Z:LB1" else item for item in read]
            pairs.append(read)
    random.Random(42).shuffle(pairs)
    yield "libraries_and_quality", header, pairs

    discordant, ordinary = [], []
    for original in pairs:
        read = original.copy()
        number = int(read[0].split(":")[-2]) - 10000
        flag = int(read[1])
        if number < 30:
            read[1] = str(flag & ~2)
            read[2] = "chr1" if flag & 64 else "chr2"
            read[6] = "chr2" if flag & 64 else "chr1"
            read[8] = "0"
            discordant.append(read)
        else:
            read[2], read[6] = "chr2", "="
            ordinary.append(read)
    yield "discordant_split", header, discordant + ordinary


def main():
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    samtools = os.environ.get("SAMTOOLS", "samtools")
    picard = os.environ.get("PICARD", "picard")
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-picard-") as directory:
        work = Path(directory)
        for name, header, reads in fixtures():
            source = work / f"{name}.sam"
            source.write_text("\n".join(header + ["\t".join(r) for r in reads]) + "\n")
            sorted_bam = work / f"{name}.sorted.bam"
            reference_bam = work / f"{name}.picard.bam"
            run([samtools, "sort", "-o", str(sorted_bam), str(source)])
            run([picard, "-Xmx512m", "MarkDuplicates", f"I={sorted_bam}",
                 f"O={reference_bam}", f"M={work / (name + '.metrics')}",
                 "VALIDATION_STRINGENCY=LENIENT", "READ_NAME_REGEX=null"])
            reference = fields(run([samtools, "view", str(reference_bam)]).stdout.splitlines())
            for ranks in ((1, 4, 8, 16) if name in ("normal", "long_records") else (1, 4, 8)):
                output = work / f"{name}-{ranks}"
                output.mkdir()
                result = run([mpirun, "-n", str(ranks), exe, str(source),
                              str(output), "-q", "0", "-v", "4"])
                if name == "discordant_split" and ranks in (4, 8):
                    section = (result.stdout + result.stderr).split(
                        "start to handle chromosome discordant", 1
                    )[1].split("start to handle chromosome chr", 1)[0]
                    expected = 3 if ranks == 4 else 6
                    assert re.search(rf"Split size\s*=\s*{expected}\b", section)
                    assert "[SORT_ANY_DIM]" in section
                actual = collections.Counter()
                # Chromosome outputs contain discordant records too. Do not
                # count discordant.gz again.
                for chromosome in ("chr1", "chr2"):
                    path = output / f"{chromosome}.gz"
                    if path.exists():
                        with gzip.open(path, "rt") as stream:
                            actual.update(fields(stream))
                missing, extra = reference - actual, actual - reference
                assert not missing and not extra, (
                    f"{name}, {ranks} ranks: {sum(missing.values())} missing and "
                    f"{sum(extra.values())} extra/different records vs Picard; "
                    f"first expected={next(iter(missing), None)}, "
                    f"first actual={next(iter(extra), None)}"
                )
                print(f"{name}, {ranks} ranks: {sum(actual.values())} records match Picard")


if __name__ == "__main__":
    main()
