#ifndef __RISM_ERROR_H
#define __RISM_ERROR_H

void set_std_error();
void print_error(const char *m);

#ifdef MPI
#include <mpi.h>

void set_mpi_error(int e);

/* Collective over comm: return -1 and store the local error, MPI_ERR_IO for a
 * remote error, or the Allreduce error. If operation is non-NULL, report local
 * operation and Allreduce errors; otherwise leave reporting to the caller. */
int rism_mpi_sync_error(int err, MPI_Comm comm, const char *operation);
#endif

#endif /* __RISM_ERROR_H */
