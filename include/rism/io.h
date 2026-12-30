#ifndef __RISM_IO_H
#define __RISM_IO_H

#ifdef MPI
#include <mpi.h>

/* Collective over comm; reports errors and returns -1 on failure. */
int rism_open_input(const char *filename, MPI_Comm comm, MPI_File *file);

/* Collective: open for writing and truncate. Returns the MPI status; opened
 * indicates whether MPI_File_open succeeded, including when truncation fails.
 * The caller retains responsibility for reporting errors and closing the file. */
int rism_mpi_open_output(const char *filename, MPI_Comm comm, MPI_File *file, int *opened);

/* Collective: close the file, report errors, and synchronize exitcode on comm.
 * All ranks in comm must call this in the same order as other collectives. */
void rism_mpi_close_file(MPI_File *file, int *exitcode, MPI_Comm comm);
#else
#include <stdio.h>

/* Reports errors and returns -1 on failure. */
int rism_open_input(const char *filename, FILE **file);
#endif

#endif /* __RISM_IO_H */
