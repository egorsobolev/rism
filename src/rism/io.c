#include <rism/io.h>

#ifdef MPI
#include <rism/error.h>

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
