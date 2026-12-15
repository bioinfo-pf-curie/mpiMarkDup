#include <stdio.h>
#include <stdlib.h>
#include <mpi.h>
#include "common.h"
#define MPIMARKDUP_MPI_MAX_CHUNK 3
#include "mpiLargeTransfer.h"

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size != 2) MPI_Abort(MPI_COMM_WORLD, 1);
    size_t input[11], output[11] = {0};
    for (size_t i = 0; i < 11; i++) input[i] = i * 17 + 5;
    int error;
    if (rank == 0) {
        error = mpi_send_large(input, 0, MPI_SIZE_T, 1, 0, MPI_COMM_WORLD);
        if (error == MPI_SUCCESS)
            error = mpi_send_large(input, 11, MPI_SIZE_T, 1, 1, MPI_COMM_WORLD);
    } else {
        error = mpi_recv_large(output, 0, MPI_SIZE_T, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        if (error == MPI_SUCCESS)
            error = mpi_recv_large(output, 11, MPI_SIZE_T, 0, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        for (size_t i = 0; i < 11; i++)
            if (output[i] != input[i]) error = MPI_ERR_OTHER;
    }
    if (error != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, error);
    for (size_t i = 0; i < 11; i++) input[i] += (size_t)rank * 1000;
    error = mpi_sendrecv_size_t_large(input, output, 11, 1 - rank, 2, MPI_COMM_WORLD);
    if (error != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, error);
    for (size_t i = 0; i < 11; i++)
        if (output[i] != i * 17 + 5 + (size_t)(1 - rank) * 1000)
            MPI_Abort(MPI_COMM_WORLD, MPI_ERR_OTHER);
    size_t gathered[22] = {0};
    error = mpi_allgather_size_t_large(input, 11, gathered, MPI_COMM_WORLD);
    if (error != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, error);
    for (size_t i = 0; i < 22; i++)
        if (gathered[i] != (i % 11) * 17 + 5 + (i / 11) * 1000)
            MPI_Abort(MPI_COMM_WORLD, MPI_ERR_OTHER);
    error = mpi_allgather_size_t_large(NULL, 0, NULL, MPI_COMM_WORLD);
    if (error != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, error);
    MPI_Finalize();
    return 0;
}
