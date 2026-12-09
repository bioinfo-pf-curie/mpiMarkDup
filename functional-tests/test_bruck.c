/* Run with 1 or more ranks; compile write.c with a small MPI chunk limit. */
#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "write.h"

static int items(int source, int destination) {
    return (source * 3 + destination * 5) % 8;
}

static void check(int condition, int rank, const char *what) {
    if (!condition) {
        fprintf(stderr, "rank %d: %s\n", rank, what);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    size_t max_reads = (size_t)ranks * 8;
    int *dest = malloc(max_reads * sizeof(*dest));
    int *values = malloc(max_reads * sizeof(*values));
    unsigned int *uvalues = malloc(max_reads * sizeof(*uvalues));
    size_t *offsets = malloc(max_reads * sizeof(*offsets));
    size_t *counts = calloc((size_t)ranks, sizeof(*counts));
    int **int_result = malloc((size_t)ranks * sizeof(*int_result));
    unsigned int **uint_result = malloc((size_t)ranks * sizeof(*uint_result));
    size_t **offset_result = malloc((size_t)ranks * sizeof(*offset_result));
    size_t n = 0;
    for (int d = 0; d < ranks; d++)
        for (int i = 0; i < items(rank, d); i++) {
            dest[n] = d;
            values[n] = rank * 10000 + d * 100 + i;
            uvalues[n] = (unsigned int)values[n];
            offsets[n] = (size_t)UINT32_MAX + 1 + (size_t)values[n];
            n++;
        }
    bruck_size(MPI_COMM_WORLD, rank, ranks, n, counts, int_result, dest, values);
    for (int source = 0; source < ranks; source++) {
        check(counts[source] == (size_t)items(source, rank), rank, "int count");
        for (int i = 0; i < items(source, rank); i++)
            check(int_result[source][i] == source * 10000 + rank * 100 + i, rank, "int data");
        free(int_result[source]);
    }
    bruck_offsets(MPI_COMM_WORLD, rank, ranks, n, counts, offset_result, dest, offsets);
    for (int source = 0; source < ranks; source++) {
        check(counts[source] == (size_t)items(source, rank), rank, "offset count");
        for (int i = 0; i < items(source, rank); i++)
            check(offset_result[source][i] == (size_t)UINT32_MAX + 1 +
                  (size_t)(source * 10000 + rank * 100 + i), rank, "offset data");
        free(offset_result[source]);
    }
    bruck_unsigned_int(MPI_COMM_WORLD, rank, ranks, n, counts, uint_result, dest, uvalues);
    for (int source = 0; source < ranks; source++) {
        check(counts[source] == (size_t)items(source, rank), rank, "unsigned count");
        for (int i = 0; i < items(source, rank); i++)
            check(uint_result[source][i] == (unsigned)(source * 10000 + rank * 100 + i),
                  rank, "unsigned data");
        free(uint_result[source]);
    }
    char **buffers = malloc((size_t)ranks * sizeof(*buffers));
    size_t *lengths = malloc((size_t)ranks * sizeof(*lengths));
    for (int j = 0; j < ranks; j++) {
        int slot = (rank + j) % ranks, d = (rank - j + ranks) % ranks;
        buffers[slot] = malloc(100);
        snprintf(buffers[slot], 100, "source=%d destination=%d data=%0*d",
                 rank, d, items(rank, d) * 5, 1);
        lengths[slot] = strlen(buffers[slot]) + 1;
    }
    bruck_reads(MPI_COMM_WORLD, rank, ranks, lengths, buffers);
    for (int source = 0; source < ranks; source++) {
        char expected[100];
        snprintf(expected, sizeof(expected), "source=%d destination=%d data=%0*d",
                 source, rank, items(source, rank) * 5, 1);
        check(strcmp(buffers[source], expected) == 0, rank, "read data");
        check(lengths[source] == strlen(expected) + 1, rank, "read count");
        free(buffers[source]);
    }
    free(buffers); free(lengths); free(int_result); free(uint_result); free(offset_result);
    free(counts); free(dest); free(values); free(uvalues); free(offsets);
    MPI_Finalize();
    return 0;
}
