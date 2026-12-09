#ifndef MPIMARKDUP_MPI_LARGE_TRANSFER_H
#define MPIMARKDUP_MPI_LARGE_TRANSFER_H

#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <mpi.h>

/* These helpers are for contiguous arrays, exact source/tag matching and
 * callers that do not use MPI_Get_count on the returned receive status.
 * Both peers must use the same chunk limit and total count. */
#ifndef MPIMARKDUP_MPI_MAX_CHUNK
#define MPIMARKDUP_MPI_MAX_CHUNK INT_MAX
#endif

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

#endif
