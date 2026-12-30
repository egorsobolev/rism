#include <stdio.h>

static void write_mtx(const char *fn, int n, int *nn, const void *d, size_t elem_size)
{
	FILE *f;
	int m, i;
	m = 1;
	for (i = 0; i < n; i++)
		m *= nn[i];
	f = fopen(fn, "wb");
	fwrite(&n, sizeof(int), 1, f);
	fwrite(nn, sizeof(int), n, f);
	fwrite(d, elem_size, m, f);
	fclose(f);
}

void write_dmtx(const char *fn, int n, int *nn, double *d)
{
	write_mtx(fn, n, nn, d, sizeof(*d));
}

void write_imtx(const char *fn, int n, int *nn, int *d)
{
	write_mtx(fn, n, nn, d, sizeof(*d));
}
