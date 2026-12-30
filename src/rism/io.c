#include <rism/io.h>

#ifdef MPI
#include <rism/error.h>
#include <rism/utils.h>
#include <stdlib.h>

int rism_open_input(const char *filename, MPI_Comm comm, MPI_File *file)
{
	int err;

	err = MPI_File_open(comm, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, file);
	if (err) {
		set_mpi_error(err);
		print_error("MPI_File_open:");
		return -1;
	}
	return 0;
}

int rism_mpi_open_output(const char *filename, MPI_Comm comm, MPI_File *file, int *opened)
{
	int err;

	*opened = 0;
	err = MPI_File_open(comm, filename, MPI_MODE_WRONLY | MPI_MODE_CREATE, MPI_INFO_NULL, file);
	if (err != MPI_SUCCESS)
		return err;
	*opened = 1;
	return MPI_File_set_size(*file, 0);
}

void rism_mpi_close_file(MPI_File *file, int *exitcode, MPI_Comm comm)
{
	int err;

	err = MPI_File_close(file);
	if (err) {
		set_mpi_error(err);
		print_error("MPI_File_close");
		*exitcode = EXIT_FAILURE;
	}
	err = rism_mpi_sync_exitcode(exitcode, comm);
	if (err) {
		set_mpi_error(err);
		print_error("MPI_Allreduce");
	}
}
#else
int rism_open_input(const char *filename, FILE **file)
{
	*file = fopen(filename, "rb");
	if (!*file) {
		perror("fopen");
		return -1;
	}
	return 0;
}
#endif
