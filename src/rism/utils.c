#include <rism/utils.h>

#include <time.h>
#ifdef MPI
#include <stdlib.h>
#include <stdio.h>
#endif

walltime_t walltime()
{
	struct timespec tms;
	int64_t micros;
	if (clock_gettime(CLOCK_MONOTONIC, &tms)) {
		return -1;
	}
	micros = tms.tv_sec * 1000000L;
	micros += tms.tv_nsec / 1000 + (int64_t) (tms.tv_nsec % 1000 >= 500);
	return micros;
}

void rism_partition_block(int total, int parts, int part, int *start, int *length)
{
	int base, remainder;

	base = total / parts;
	remainder = total - base * parts;
	*start = base * part + (part < remainder ? part : remainder);
	*length = base + (part < remainder);
}

#ifdef MPI
void rism_mpi_init(int *argc, char ***argv, int *rank, int *nproc)
{
	MPI_Init(argc, argv);
	MPI_Comm_rank(MPI_COMM_WORLD, rank);
	MPI_Comm_size(MPI_COMM_WORLD, nproc);
	if (!*rank)
		printf("Run on %d processors\n", *nproc);
}

int rism_mpi_sync_exitcode(int *exitcode, MPI_Comm comm)
{
	int failed, any_failed, err;

	failed = *exitcode != EXIT_SUCCESS;
	err = MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, comm);
	if (err != MPI_SUCCESS || any_failed)
		*exitcode = EXIT_FAILURE;
	return err;
}

int rism_mpi_check_count(int err, MPI_Status *status, MPI_Datatype type, int expected)
{
	int count;

	if (err == MPI_SUCCESS)
		err = MPI_Get_count(status, type, &count);
	if (err == MPI_SUCCESS && count != expected)
		err = MPI_ERR_IO;
	return err;
}
#endif
