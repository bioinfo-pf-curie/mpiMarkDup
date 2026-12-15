#!/usr/bin/env python3
"""Use samtools as an independent reader of mpiMarkDup's native BAM and CSI."""
import os
from pathlib import Path
import subprocess
import tempfile

from test_picard import ROOT, fixtures


def main():
    exe = os.environ.get("MPIMARKDUP", str(ROOT / "src/mpiMarkDup"))
    mpi = os.environ.get("MPIRUN", "mpirun")
    samtools = os.environ.get("SAMTOOLS", "samtools")

    def run(*args):
        return subprocess.run(args, capture_output=True, check=True, timeout=120).stdout

    with tempfile.TemporaryDirectory(prefix="native-bam-") as tmp:
        work = Path(tmp)
        # If production code accidentally invokes samtools, fail the run.
        trap = work / "samtools"
        trap.write_text("#!/bin/sh\nexit 97\n")
        trap.chmod(0o755)
        writer_env = dict(os.environ, PATH=str(work) + os.pathsep + os.environ["PATH"])
        _, header, reads = list(fixtures())[-1]
        header = [s.replace("LN:249250622", "LN:800000000") for s in header]
        header[0] += "\tGO:none"
        for r in reads:
            # Cross the BAI limit and several BGZF blocks. Use a skipped
            # reference interval to catch indexes based on sequence length.
            r[3] = str(600000000 + int(r[3]))
            r[7] = str(600000000 + int(r[7]))
            r[5] = "5M20000N5M"
            r.extend(["ZB:B:s,-32768,0,32767", "ZA:A:x", "ZF:f:0.25",
                      "ZH:H:00FF", "ZI:i:4294967295", "ZZ:Z:" + "A" * 2800])
        # Only the last input partition has unmapped reads. Its SAM header
        # compresses to more bytes than this pair's entire payload.
        unmapped = [["u", flag, "*", "0", "0", "*", "*", "0", "0", "A", "I"]
                    for flag in ("77", "141")]
        reads.extend(unmapped)
        source = work / "input.sam"
        source.write_text("\n".join(header + ["\t".join(r) for r in reads]) + "\n")
        for ranks in (1, 2, 4, 8):
            outputs = []
            for mode in ("sam", "bam"):
                out = work / f"{mode}-{ranks}"
                out.mkdir()
                args = [mpi, "-n", str(ranks), exe, source, out]
                if mode == "bam":
                    args.append("-b")
                subprocess.run(args, env=writer_env, check=True, capture_output=True, timeout=120)
                outputs.append(out)
            sam, bam = outputs
            assert run(samtools, "view", sam / "unmapped.gz").splitlines() == [
                "\t".join(r).encode() for r in unmapped]
            assert {p.stem for p in sam.glob("*.gz")} == {p.stem for p in bam.glob("*.bam")}
            for src in sam.glob("*.gz"):
                dest = bam / (src.stem + ".bam")
                run(samtools, "quickcheck", dest)
                hd = [line for line in run(samtools, "view", "-H", dest).splitlines()
                      if line.startswith(b"@HD\t")]
                assert len(hd) == 1 and b"GO:none" in hd[0] and b"SO:coordinate" in hd[0]
                expected = run(samtools, "view", src)
                assert run(samtools, "view", dest) == expected
                idx = Path(str(dest) + ".csi")
                if dest.stem in ("discordant", "unmapped"):
                    assert not idx.exists()
                    continue
                # Generate an independent index and compare regional queries.
                other = work / "oracle.csi"
                run(samtools, "index", "-c", "-o", other, dest)
                for pos in (100, 600010000, 600026000, 600030014, 600100000):
                    region = f"{src.stem}:{pos}-{pos}"
                    assert run(samtools, "view", "-X", dest, idx, region) == run(
                        samtools, "view", "-X", dest, other, region)
            print(f"{ranks} ranks: native BAM records and indexed queries match")


if __name__ == "__main__":
    main()
