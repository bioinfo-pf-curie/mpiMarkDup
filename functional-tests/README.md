# Functional tests

Build `src/mpiMarkDup` first, with MPI available in `PATH`. The following
Python tests create their inputs and outputs in a temporary directory:

```sh
python3 functional-tests/test_sort_stability.py
python3 functional-tests/test_discordant.py
python3 functional-tests/test_picard.py
```

`test_picard.py` also requires `samtools` and the Picard command-line wrapper.
Set `MPIMARKDUP`, `MPIRUN`, `SAMTOOLS`, or `PICARD` to executable paths if
they are not in `PATH`. Set `TMPDIR` to choose where temporary files go.

The Picard test compares multisets of the 11 mandatory SAM fields, including
duplicate flags, but not optional tags, headers, or record order. It disables
Picard optical-duplicate discovery; it does not validate optical-duplicate
classification. The suite includes a six-record fixture run with eight ranks,
so some ranks receive no reads.
