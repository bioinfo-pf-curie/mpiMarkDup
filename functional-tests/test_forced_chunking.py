#!/usr/bin/env python3
"""Compare a forced-chunk mpiMarkDup build with the default build."""
import argparse
import gzip
import os
from pathlib import Path
import tempfile

from test_picard import ROOT, fixtures, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chunked", type=Path, help="binary built with MPIMARKDUP_MPI_MAX_CHUNK=3")
    parser.add_argument("--default", type=Path, default=ROOT / "src/mpiMarkDup")
    args = parser.parse_args()
    default, chunked = args.default.resolve(), args.chunked.resolve()
    if default.samefile(chunked):
        parser.error("provide separate default and forced-chunk builds")
    mpirun = os.environ.get("MPIRUN", "mpirun")
    with tempfile.TemporaryDirectory(prefix="mpimarkdup-chunk-") as directory:
        work = Path(directory)
        for name, header, reads in fixtures():
            source = work / f"{name}.sam"
            source.write_text("\n".join(header + ["\t".join(r) for r in reads]) + "\n")
            for ranks in (4, 8):
                outputs = []
                for label, exe in (("default", default), ("chunked", chunked)):
                    output = work / f"{name}-{ranks}-{label}"
                    output.mkdir()
                    run([mpirun, "-n", str(ranks), str(exe), str(source), str(output), "-q", "0"])
                    outputs.append({p.name: gzip.decompress(p.read_bytes()) for p in output.glob("*.gz")})
                expected, actual = outputs
                assert "chr1.gz" in expected and expected.keys() == actual.keys(), (
                    f"{name}, {ranks} ranks: output files differ or chr1.gz is missing"
                )
                for filename in expected:
                    assert expected[filename] == actual[filename], f"{name}, {ranks} ranks: {filename} differs"
                print(f"{name}, {ranks} ranks: all SAM outputs identical")


if __name__ == "__main__":
    main()
