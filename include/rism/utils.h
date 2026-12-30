#ifndef __RISM_UTILS_H
#define __RISM_UTILS_H

#include <stdint.h>

typedef int64_t walltime_t;
walltime_t walltime();

/* Split total >= 0 items into parts > 0 contiguous blocks; 0 <= part < parts. */
void rism_partition_block(int total, int parts, int part, int *start, int *length);

#ifdef MPI
#include <mpi.h>

/* Initialize MPI and report the number of processes on rank zero. */
void rism_mpi_init(int *argc, char ***argv, int *rank, int *nproc);

/* Collective: returns the MPI status and sets exitcode to failure on error. */
int rism_mpi_sync_exitcode(int *exitcode, MPI_Comm comm);

/* Return the original MPI error, or MPI_ERR_IO for an incomplete transfer. */
int rism_mpi_check_count(int err, MPI_Status *status, MPI_Datatype type, int expected);
#endif

#endif //__RISM_UTILS_H
