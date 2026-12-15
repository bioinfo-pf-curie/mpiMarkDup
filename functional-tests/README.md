# Functional tests

Build `src/mpiMarkDup` first, with MPI available in `PATH`. The following
Python tests create their inputs and outputs in a temporary directory:

```sh
python3 functional-tests/test_sort_stability.py
python3 functional-tests/test_discordant.py
python3 functional-tests/test_umi.py
python3 functional-tests/test_optical_distance.py
python3 functional-tests/test_picard.py
python3 functional-tests/test_memory_profile.py
python3 functional-tests/test_mpi_io_config.py
mpicc -Isrc functional-tests/test_mpi_large_transfer.c -o /tmp/test_mpi_large_transfer
mpirun -n 2 /tmp/test_mpi_large_transfer
mpicc -std=gnu99 -DMPIMARKDUP_MPI_MAX_CHUNK=3 -ffunction-sections -fdata-sections \
  -Isrc functional-tests/test_bruck.c src/write.c src/writeUtils.c \
  -Wl,--gc-sections -lz -lm -o /tmp/test_bruck
mpirun -n 5 /tmp/test_bruck
```

Run `python3 functional-tests/test_discordant.py --valgrind` to check the
four-rank coordinate-boundary case for invalid memory accesses. The final
coordinate ties span ranks in both the regular and discordant writers. The
test checks that empty writer ranks are exercised, every input alignment
appears once in each expected output, and duplicate flags match one rank.

`test_picard.py` also requires `samtools` and the Picard command-line wrapper.
`python3 functional-tests/test_umi.py --picard` uses those tools to check
coordinate-only and exact-UMI marking against Picard's `BARCODE_TAG` option.
With the same tools installed, run `python3 functional-tests/test_optical_distance.py --picard`
to check Picard's `READ_PAIR_OPTICAL_DUPLICATES` and the 11 mandatory SAM fields
at 1, 2, 4, and 8 MPI ranks. Cases include distance and tile boundaries, a
three-pair chain in both input orders, and optical detection disabled.
Without `--picard`, the optical test checks the same fixtures against their
expected counts and records using only mpiMarkDup and MPI.
Set `MPIMARKDUP`, `MPIRUN`, `SAMTOOLS`, or `PICARD` to executable paths if
they are not in `PATH`. Set `TMPDIR` to choose where temporary files go.

`python3 functional-tests/test_native_bam.py` verifies native BAM and CSI
output at 1, 2, 4 and 8 ranks. It uses samtools as an independent reader and
indexer, and blocks mpiMarkDup from invoking it.

On Linux, set `MPIMARKDUP_MEMORY_PROFILE=1` to emit per-rank `MEMPROFILE`
lines on stderr. They include the stage, current RSS, peak RSS and data
segment size from `/proc/self/status`, in KiB. Measurements are snapshots,
not synchronized across ranks; the peak includes earlier stages. Profiling is
disabled by default.

The MPI-IO `cb_buffer_size` hint defaults to 16 MiB per aggregator. Set
`MPIMARKDUP_MPI_CB_BUFFER_SIZE` to a positive byte count (at most `INT_MAX`)
to tune it. MPI implementations and filesystems may ignore this hint; larger
values can increase memory use. The default collective block-size hint is 4 MiB.

The Picard test compares multisets of the 11 mandatory SAM fields, including
duplicate flags, but not optional tags, headers, or record order. It disables
Picard optical-duplicate discovery; it does not validate optical-duplicate
classification. The suite includes a six-record fixture run with eight ranks,
so some ranks receive no reads.

The MPI transfer test forces a three-element chunk size to exercise multiple
messages, equal-size exchanges, all-gather, and zero-length transfers without
allocating large arrays. To check chunking end to end, keep the default
binary and build a second copy from the same source in a fresh build tree
with `./configure CC=mpicc CPPFLAGS=-DMPIMARKDUP_MPI_MAX_CHUNK=3 && make`.
Then run:

```sh
python3 functional-tests/test_forced_chunking.py /path/to/chunked/src/mpiMarkDup --default /path/to/default/src/mpiMarkDup
```

This compares all decompressed SAM outputs, including headers, optional tags,
duplicate flags, and record order, for four fixtures at four and eight ranks.
The Bruck test checks read strings, integer values, and offsets for uneven
per-destination counts; run it with several rank counts, including non-powers
of two.

These small tests do not establish large-file safety. Marked-read compression
uses `size_t` byte counts per rank and compresses one BGZF block at a time.
The compressed data is buffered in memory. Other MPI datatype operations and allocations may still have size
limits; not every collective or allocation has been audited.
A successful end-to-end run on a representative large dataset is still needed.
