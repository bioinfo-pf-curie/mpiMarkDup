#ifndef MPIMARKDUP_BAM_H
#define MPIMARKDUP_BAM_H

#include <mpi.h>

/* Reference names are borrowed until the writers finish. */
void bam_init(const char *header, char **references, int count);
void bam_destroy(void);
int bam_enabled(void);
void bam_write_partition(char *records, const char *directory, const char *name,
                         int level, MPI_Comm comm, MPI_Info info);
void bam_index_partition(const char *bam_path, const char *index_path, int reference);

#endif
