#ifndef __RISM_IO_H
#define __RISM_IO_H

#ifdef MPI
#include <mpi.h>

/* Collective over comm; reports errors and returns -1 on failure. */
int rism_open_input(const char *filename, MPI_Comm comm, MPI_File *file);
#else
#include <stdio.h>

/* Reports errors and returns -1 on failure. */
int rism_open_input(const char *filename, FILE **file);
#endif

#endif /* __RISM_IO_H */
