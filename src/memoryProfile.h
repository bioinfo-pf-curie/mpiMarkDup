#ifndef MPIMARKDUP_MEMORY_PROFILE_H
#define MPIMARKDUP_MEMORY_PROFILE_H

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Linux /proc values are reported in KiB. No output or collective MPI calls
 * occur unless MPIMARKDUP_MEMORY_PROFILE=1 is set. */
static inline void memory_profile(const char *stage) {
    const char *enabled = getenv("MPIMARKDUP_MEMORY_PROFILE");
    if (!enabled || strcmp(enabled, "1") != 0) return;
    FILE *status = fopen("/proc/self/status", "r");
    if (!status) return;
    unsigned long rss = 0, peak = 0, data = 0;
    char line[256];
    while (fgets(line, sizeof(line), status)) {
        if (strncmp(line, "VmRSS:", 6) == 0) sscanf(line + 6, "%lu", &rss);
        else if (strncmp(line, "VmHWM:", 6) == 0) sscanf(line + 6, "%lu", &peak);
        else if (strncmp(line, "VmData:", 7) == 0) sscanf(line + 7, "%lu", &data);
    }
    fclose(status);
    int rank = -1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    fprintf(stderr, "MEMPROFILE rank=%d stage=%s rss_kib=%lu peak_kib=%lu data_kib=%lu\n",
            rank, stage, rss, peak, data);
}

#endif
