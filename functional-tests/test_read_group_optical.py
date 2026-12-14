#!/usr/bin/env python3
"""Compare read-group and library isolation against Picard with optical detection enabled."""
import gzip
import os
from pathlib import Path
import re
import tempfile

from test_optical_distance import picard_reference
from test_picard import ROOT, fields, run


def main():
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpirun = os.environ.get("MPIRUN", "mpirun")
    lines = (ROOT / "functional-tests/cluster/normalCase.sam").read_text().splitlines()
    templates = [line.split("\t") for line in lines if not line.startswith("@")]
    failures = []
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-rg-") as directory:
        work = Path(directory)
        for label, rg, library, umi, dx, expected_pairs, expected_optical in (
            ("same-group", "ID1", "LB1", None, 9, 1, 1),
            ("different-group-same-library", "ID2", "LB1", None, 9, 1, 0),
            ("different-libraries", "ID2", "LB2", None, 9, 0, 0),
            ("umi-at-boundary", "ID1", "LB1", "AAAA", 10, 1, 1),
            ("umi-outside-boundary", "ID1", "LB1", "AAAA", 11, 1, 0),
            ("different-umi", "ID1", "LB1", "AAAT", 10, 0, 0),
            ("umi-across-groups", "ID2", "LB1", "AAAA", 10, 1, 0),
            ("different-umi-across-groups", "ID2", "LB1", "AAAT", 10, 0, 0),
            ("umi-across-libraries", "ID2", "LB2", "AAAA", 10, 0, 0),
        ):
            sam = [line.replace("LB:LB1", f"LB:{library}") if line.startswith("@RG\tID:ID2\t") else line
                   for line in lines if line.startswith("@")]
            for template in (templates[0], templates[3]):
                for x, quality, group, lb, barcode in (
                    (100, "I", "ID1", "LB1", "AAAA"), (100 + dx, "C", rg, library, umi)
                ):
                    read = template.copy()
                    read[0] = f"HSQ1003:85:C0G5BACXX:1:1104:{x}:200"
                    read[10] = quality * len(read[9])
                    read[11:] = [f"RG:Z:{group}" if tag.startswith("RG:Z:") else
                                 f"LB:Z:{lb}" if tag.startswith("LB:Z:") else tag for tag in read[11:]]
                    if umi:
                        read.append(f"RX:Z:{barcode}")
                    sam.append("\t".join(read))
            source = work / f"{label}.sam"
            source.write_text("\n".join(sam) + "\n")
            pairs, optical, reference = picard_reference(source, 10, barcode_tag="RX" if umi else None)
            assert (pairs, optical) == (expected_pairs, expected_optical), (label, pairs, optical)
            for ranks in (1, 2, 4, 8):
                output = work / f"{label}-{ranks}"
                output.mkdir()
                command = [mpirun, "-n", str(ranks), exe, str(source), str(output), "-q", "0", "-d", "10"]
                result = run(command + (["-u", "RX"] if umi else []))
                with gzip.open(output / "chr1.gz", "rt") as stream:
                    same_records = fields(stream) == reference
                counts = re.findall(r"Found (\d+) duplicates ::: 0 discordants duplicates ::: (\d+) optical duplicates",
                                    result.stdout + result.stderr)
                # mpiMarkDup reports marked ends, whereas Picard reports duplicate pairs.
                expected = [(str(2 * pairs), str(optical))]
                print(f"{label}, {ranks} ranks: (duplicate ends, optical pairs) {counts} vs Picard {expected}; "
                      f"SAM fields {'match' if same_records else 'differ'}")
                if counts != expected or not same_records:
                    failures.append(f"{label}/{ranks}")
    if failures:
        raise AssertionError("Read-group comparisons failed: " + ", ".join(failures))


if __name__ == "__main__":
    main()
