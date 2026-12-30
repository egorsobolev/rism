#ifndef __RISM_UTILS_H
#define __RISM_UTILS_H

#include <stdint.h>

typedef int64_t walltime_t;
walltime_t walltime();

#ifdef MPI
#include <mpi.h>

/* Collective: returns the MPI status and sets exitcode to failure on error. */
int rism_mpi_sync_exitcode(int *exitcode, MPI_Comm comm);
#endif

#endif //__RISM_UTILS_H
