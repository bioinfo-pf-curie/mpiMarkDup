#ifndef MPIMARKDUP_MPI_LARGE_TRANSFER_H
#define MPIMARKDUP_MPI_LARGE_TRANSFER_H

#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <mpi.h>
#include "common.h"

/* These helpers are for contiguous arrays, exact source/tag matching and
 * callers that do not use MPI_Get_count on the returned receive status.
 * Both peers must use the same chunk limit and total count. */
#ifndef MPIMARKDUP_MPI_MAX_CHUNK
#define MPIMARKDUP_MPI_MAX_CHUNK INT_MAX
#endif

static inline int mpi_checked_int_count(size_t count, const char *description, MPI_Comm comm) {
    if (count > INT_MAX) {
        fprintf(stderr, "%s exceeds the supported MPI int count\n", description);
        MPI_Abort(comm, MPI_ERR_COUNT);
        abort();
    }
    return (int)count;
}

#if MPIMARKDUP_MPI_MAX_CHUNK < 1 || MPIMARKDUP_MPI_MAX_CHUNK > INT_MAX
#error "Invalid MPI chunk limit"
#endif

static inline int mpi_send_large(const void *buffer, size_t count,
                                 MPI_Datatype datatype, int dest, int tag,
                                 MPI_Comm comm) {
    MPI_Aint lb, extent;
    int error = MPI_Type_get_extent(datatype, &lb, &extent);
    if (error != MPI_SUCCESS) return error;
    if (extent <= 0 || count > SIZE_MAX / (size_t)extent) return MPI_ERR_COUNT;
    size_t offset = 0;
    do {
        size_t remaining = count - offset;
        int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                        ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
        const void *part = offset ? (const char *)buffer + offset * (size_t)extent : buffer;
        error = MPI_Send(part, chunk, datatype, dest, tag, comm);
        if (error != MPI_SUCCESS) return error;
        offset += (size_t)chunk;
    } while (offset < count);
    return MPI_SUCCESS;
}

static inline int mpi_recv_large(void *buffer, size_t count,
                                 MPI_Datatype datatype, int source, int tag,
                                 MPI_Comm comm, MPI_Status *status) {
    MPI_Aint lb, extent;
    int error = MPI_Type_get_extent(datatype, &lb, &extent);
    if (error != MPI_SUCCESS) return error;
    if (extent <= 0 || count > SIZE_MAX / (size_t)extent) return MPI_ERR_COUNT;
    if (count > MPIMARKDUP_MPI_MAX_CHUNK &&
        (source == MPI_ANY_SOURCE || tag == MPI_ANY_TAG)) return MPI_ERR_ARG;
    size_t offset = 0;
    do {
        size_t remaining = count - offset;
        int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                        ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
        void *part = offset ? (char *)buffer + offset * (size_t)extent : buffer;
        error = MPI_Recv(part, chunk, datatype, source, tag, comm, status);
        if (error != MPI_SUCCESS) return error;
        offset += (size_t)chunk;
    } while (offset < count);
    return MPI_SUCCESS;
}

/* Equal-size contiguous exchanges, used by the bitonic sorting network. */
static inline int mpi_sendrecv_size_t_large(const size_t *sendbuf, size_t *recvbuf,
                                            size_t count, int partner, int tag,
                                            MPI_Comm comm) {
    size_t offset = 0;
    do {
        size_t remaining = count - offset;
        int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                        ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
        int error = MPI_Sendrecv(offset ? sendbuf + offset : sendbuf, chunk, MPI_SIZE_T,
                                 partner, tag, offset ? recvbuf + offset : recvbuf,
                                 chunk, MPI_SIZE_T, partner, tag, comm, MPI_STATUS_IGNORE);
        if (error != MPI_SUCCESS) return error;
        offset += (size_t)chunk;
    } while (offset < count);
    return MPI_SUCCESS;
}

/* Preserve MPI_Allgather's rank-major layout without int-sized displacements. */
static inline int mpi_allgather_size_t_large(const size_t *sendbuf, size_t count,
                                              size_t *recvbuf, MPI_Comm comm) {
    int rank, ranks, error;
    error = MPI_Comm_rank(comm, &rank);
    if (error != MPI_SUCCESS) return error;
    error = MPI_Comm_size(comm, &ranks);
    if (error != MPI_SUCCESS) return error;
    if (count && (size_t)ranks > SIZE_MAX / count / sizeof(size_t)) return MPI_ERR_COUNT;
    for (int root = 0; root < ranks; root++) {
        for (size_t offset = 0; offset < count; ) {
            size_t remaining = count - offset;
            int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                            ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
            size_t *part = recvbuf + (size_t)root * count + offset;
            if (rank == root) memcpy(part, sendbuf + offset, (size_t)chunk * sizeof(size_t));
            error = MPI_Bcast(part, chunk, MPI_SIZE_T, root, comm);
            if (error != MPI_SUCCESS) return error;
            offset += (size_t)chunk;
        }
    }
    return MPI_SUCCESS;
}

static inline int mpi_file_write_bytes_large(MPI_File file, const void *buffer, size_t count) {
    size_t offset = 0;
    do {
        size_t remaining = count - offset;
        int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                        ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
        const void *part = offset ? (const char *)buffer + offset : buffer;
        int error = MPI_File_write(file, part, chunk, MPI_BYTE, MPI_STATUS_IGNORE);
        if (error != MPI_SUCCESS) return error;
        offset += (size_t)chunk;
    } while (offset < count);
    return MPI_SUCCESS;
}

/* The communicator root writes the header; rank data follows in rank order. */
static inline MPI_Offset mpi_rank_write_offset(size_t size, int header_size,
                                              MPI_Comm comm) {
    int rank, ranks;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    MPI_Offset local_size = (MPI_Offset)size;
    if (local_size < 0 || (uintmax_t)local_size != size)
        MPI_Abort(comm, MPI_ERR_COUNT);

    MPI_Offset *offsets = NULL;
    if (rank == 0) {
        offsets = calloc((size_t)ranks, sizeof(*offsets));
        if (!offsets) MPI_Abort(comm, MPI_ERR_NO_MEM);
    }
    MPI_Gather(&local_size, 1, MPI_OFFSET, offsets, 1, MPI_OFFSET, 0, comm);
    if (rank == 0) {
        MPI_Offset next = header_size;
        for (int i = 0; i < ranks; ++i) {
            MPI_Offset length = offsets[i];
            offsets[i] = next;
            if (__builtin_add_overflow(next, length, &next))
                MPI_Abort(comm, MPI_ERR_COUNT);
        }
    }
    MPI_Offset offset;
    MPI_Scatter(offsets, 1, MPI_OFFSET, &offset, 1, MPI_OFFSET, 0, comm);
    free(offsets);
    return offset;
}

/* Every rank must participate in each collective round, including ranks
 * whose local buffer has already been completely written. */
static inline int mpi_file_write_all_bytes_large(MPI_File file, const void *buffer,
                                                  size_t count, MPI_Comm comm) {
    size_t maximum = 0;
    int error = MPI_Allreduce(&count, &maximum, 1, MPI_SIZE_T, MPI_MAX, comm);
    if (error != MPI_SUCCESS) return error;
    size_t offset = 0;
    do {
        size_t remaining = offset < count ? count - offset : 0;
        int chunk = remaining > MPIMARKDUP_MPI_MAX_CHUNK
                        ? MPIMARKDUP_MPI_MAX_CHUNK : (int)remaining;
        const void *part = chunk && offset ? (const char *)buffer + offset : buffer;
        error = MPI_File_write_all(file, part, chunk, MPI_BYTE, MPI_STATUS_IGNORE);
        if (error != MPI_SUCCESS) return error;
        size_t max_remaining = maximum - offset;
        offset += max_remaining > MPIMARKDUP_MPI_MAX_CHUNK
                      ? MPIMARKDUP_MPI_MAX_CHUNK : max_remaining;
    } while (offset < maximum);
    return MPI_SUCCESS;
}

#endif
