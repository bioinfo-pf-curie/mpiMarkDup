# Functional tests

Build `src/mpiMarkDup` first, with MPI available in `PATH`. The following
Python tests create their inputs and outputs in a temporary directory:

```sh
python3 functional-tests/test_sort_stability.py
python3 functional-tests/test_discordant.py
python3 functional-tests/test_picard.py
mpicc -Isrc functional-tests/test_mpi_large_transfer.c -o /tmp/test_mpi_large_transfer
mpirun -n 2 /tmp/test_mpi_large_transfer
```

`test_picard.py` also requires `samtools` and the Picard command-line wrapper.
Set `MPIMARKDUP`, `MPIRUN`, `SAMTOOLS`, or `PICARD` to executable paths if
they are not in `PATH`. Set `TMPDIR` to choose where temporary files go.

The Picard test compares multisets of the 11 mandatory SAM fields, including
duplicate flags, but not optional tags, headers, or record order. It disables
Picard optical-duplicate discovery; it does not validate optical-duplicate
classification. The suite includes a six-record fixture run with eight ranks,
so some ranks receive no reads.

The MPI transfer test forces a three-element chunk size to exercise multiple
messages, equal-size exchanges, all-gather, and zero-length transfers without
allocating large arrays. The pipeline can also be built with
`-DMPIMARKDUP_MPI_MAX_CHUNK=3` to exercise chunking in functional tests.

These small tests do not establish large-file safety. The marked-read
compression paths reject per-rank input or compressed output above `INT_MAX`
bytes. Some Bruck packed and derived MPI datatype operations also explicitly
reject counts above `INT_MAX`; not every collective or allocation has been audited.
A successful end-to-end run on a representative large dataset is still needed.
