#include <rism/error.h>

#include <errno.h>
#include <string.h>
#include <stdio.h>

static int errcode;
static char *errstr;

#ifdef MPI
static char mpierr[MPI_MAX_ERROR_STRING];

void set_mpi_error(int e)
{
	int l;
	errcode = e;
	MPI_Error_string(e, mpierr, &l);
	errstr = mpierr;
}

int rism_mpi_sync_error(int err, MPI_Comm comm, const char *operation)
{
	int failed, any_failed, rc;

	failed = err != MPI_SUCCESS;
	if (failed && operation) {
		set_mpi_error(err);
		print_error(operation);
	}
	rc = MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, comm);
	if (rc != MPI_SUCCESS || any_failed) {
		set_mpi_error(rc != MPI_SUCCESS ? rc : (failed ? err : MPI_ERR_IO));
		if (rc != MPI_SUCCESS && operation)
			print_error("MPI_Allreduce");
		return -1;
	}
	return 0;
}
#endif

void set_std_error()
{
	errcode = errno;
	errstr = strerror(errno);
}

void print_error(const char *m)
{
	fprintf(stderr, "%s: %s\n", m, errstr);
}
