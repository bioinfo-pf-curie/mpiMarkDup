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
messages and zero-length transfers without allocating large arrays.

These small tests do not establish large-file safety. The marked-read
compression paths reject per-rank input or compressed output above `INT_MAX`
bytes, and some other MPI transfers still use `int` counts. A successful
end-to-end run on a representative large dataset is still needed.
