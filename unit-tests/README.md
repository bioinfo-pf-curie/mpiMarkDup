# Unit tests

The runnable tests require an MPI C compiler, CMocka, OpenSSL, and make.
For example:

```sh
conda activate mpimarkdup-mpi
make -C unit-tests check
```

`make` builds the tests; `make check` builds and runs them, returning a
nonzero status on failure. `make clean` removes generated test binaries and
coverage files. Override `CC`, `CPPFLAGS`, `CFLAGS`, `LDFLAGS`, or `LDLIBS`
as needed for a local installation.

The current suite covers utilities, perfect hashing, linked lists, library
parsing, external-mate counting, and selected duplicate-cluster behavior.
The cluster test uses compiler and linker section garbage collection
(`-ffunction-sections`, `-fdata-sections`, and `--gc-sections`) to link
only the functions under test from the larger MPI implementation.
`TestList.c`, `TestLBList.c`, and `TestClusterFunctions.c` are retained as
legacy tests but are not built: they depend on the removed `readList` API
and test APIs that no longer exist. Their applicable list coverage is in
`TestLlist.c`, and current library and cluster behavior is covered in
`TestCurrentClusters.c`; these are not one-for-one replacements. This suite
does not test MPI communication or end-to-end duplicate marking.
