#include "shapes.h"

#include <rism/grid.h>
#include <rism/strtools.h>
#include <rism/error.h>

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <errno.h>

int avgw_shape_parse(const grid_t *g, const char *shape, gridparam_t *p)
{
	const char *b;
	char *e;
	long np;
	b = shape;
	p->np = g->ngrid;
	p->dr = g->dr;
	p->trun = strtod(b, &e);
	if (e == b || p->trun < 0.0 || p->trun > 1.0)
		return -1;
	if (*e == ':') {
		b = e + 1;
		errno = 0;
		np = strtol(b, &e, 10);
		if (e != b) {
			if (errno == ERANGE || np <= 0 || np > INT_MAX)
				return -1;
			p->np = np;
		}
	}
	if (*e == ':') {
		b = e + 1;
		p->dr = strtod(b, &e);
		if (e == b)
			p->dr = g->dr;
	}
	if (*e)
		return -1;
	if (p->dr <= 0.0)
		return -1;

	p->l = p->dr * p->np;
	p->dk = M_PI / p->l;
	p->interp = (fmodf(p->dk, g->dk) > FLT_EPSILON);

	return 0;
}

void avgw_shapes_print(avgw_shapes_t *s)
{
	int i;
	float trun;

	trun = NAN;
	printf("    trun     Np      dR(A)         L(A) int\n");
	for (i = 0; i < s->n; i++) {
		if (trun != s->p[s->o[i]].trun) {
			trun = s->p[s->o[i]].trun;
			printf("%8lg ", trun);
		} else
			printf("%9c", ' ');
		printf("%6d %10lg %12lg %s\n", s->p[s->o[i]].np, s->p[s->o[i]].dr, s->p[s->o[i]].l, s->p[s->o[i]].interp ? "yes" : "no");
	}
}
/*
int avgw_shapes_alloc(int n, const gridparam_t *p, void **b)
{
	 int i, l;

	 memset(b, 0, GRID_SHAPES_MAX * sizeof(float *));
	 l = p[0].np;
	 for (i = 1; i < n; i++)
		 l += p[i].np;

	 b[0] = malloc((l * sizeof(float) + sizeof(int)) * GRID_SHAPES_BUFSIZE);
	 if (b[0])
		 return -1;
	 for (i = 1; i < n; i++)
			b[i] = (float *) ((int *) b[0] + GRID_SHAPE_BUFSIZE) + GRID_SHAPE_BUFSIZE * p[i-1].np;
	 return 0;
}

void avgw_shapes_free(int n, void **b)
{
	 free(b[0]);
}
*/
static void avgw_shape_filename(const char *prefix, const gridparam_t *p, char *fn)
{
	int l, j;

	l = strlen(prefix);
	if (l > 4060)
		l = 4060;
	strncpy(fn, prefix, l);
	j = l;
	fn[j++] = '-';
	j += fractostr(fn + j, p->trun, FLT_EPSILON);
	fn[j++] = '-';
	j += sprintf(fn + j, "%d", p->np);
	fn[j++] = '-';
	j += fractostr(fn + j, p->dr, FLT_EPSILON);
	strcpy(fn + j, ".bin");
}

int avgw_shapes_unique(const char *prefix, int n, const gridparam_t *p)
{
	int i, j;
	char fn[4096], prev[4096];

	for (i = 0; i < n; i++) {
		avgw_shape_filename(prefix, &p[i], fn);
		for (j = 0; j < i; j++) {
			avgw_shape_filename(prefix, &p[j], prev);
			if (strcmp(fn, prev) == 0)
				return -1;
		}
	}
	return 0;
}

#ifdef MPI
int avgw_shapes_open(const char *prefix, int n, const gridparam_t *p, MPI_File *f)
{
	int i, err;
	char fn[4096];

	for (i = 0; i < n; i++) {
		avgw_shape_filename(prefix, &p[i], fn);

		err = MPI_File_open(MPI_COMM_WORLD, fn, MPI_MODE_WRONLY | MPI_MODE_CREATE , MPI_INFO_NULL, &f[i]);
		if (err)
			break;
		err = MPI_File_set_size(f[i], 0);
		if (err) {
			MPI_File_close(&f[i]);
			break;
		}
	}
	if (i == n)
		return 0;
	set_mpi_error(err);
	for (i--; i >= 0; i--)
		MPI_File_close(&f[i]);
	return -1;
}

int avgw_shapes_close(int n, MPI_File *f)
{
	int i, err, first = MPI_SUCCESS;
	for (i = 0; i < n; i++) {
		err = MPI_File_close(&f[i]);
		if (err && first == MPI_SUCCESS)
			first = err;
	}
	if (first != MPI_SUCCESS) {
		set_mpi_error(first);
		return -1;
	}
	return 0;
}
#else
int avgw_shapes_open(const char *prefix, int n, const gridparam_t *p, FILE **f)
{
	int i;
	char fn[4096];

	for (i = 0; i < n; i++) {
		avgw_shape_filename(prefix, &p[i], fn);

		f[i] = fopen(fn, "wb");
		if (!f[i])
			break;
	}
	if (i == n)
		return 0;
	for (i--; i >= 0; i--)
		fclose(f[i]);
	return -1;
}

int avgw_shapes_close(int n, FILE **f)
{
	int i, failed = 0, first = 0;
	for (i = 0; i < n; i++) {
		if (fclose(f[i]) && !failed) {
			failed = 1;
			first = errno;
		}
	}
	if (failed) {
		errno = first;
		set_std_error();
		return -1;
	}
	return 0;
}
#endif
