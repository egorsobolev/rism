#include <rism/dhist.h>
#include <rism/lavg.h>
#include <rism/error.h>

#include <stdlib.h>
#include <memory.h>
#include <stdio.h>
#include <errno.h>
#include <limits.h>

#ifdef MPI
#include <mpi/mpi.h>
#endif

int dhist_init(int np, double dr, const lavg_t *s, int n, int p, dhist_t *d)
{
	int m, i, total = 0;
	double a, b;
	long long width;
	d->np = np;
	d->dr = dr;
	d->nfun = s->nfun;
	d->nfrm = s->nfrm;

	if (s->nfun > INT_MAX / 2) {
		errno = ERANGE;
		return -1;
	}
	for (i = 0; i < s->nfun; i++) {
		a = (float) s->mn[i] / dr + .5;
		b = (float) s->mx[i] / dr + .5;
		if (!(a >= INT_MIN && a <= INT_MAX && b >= INT_MIN && b <= INT_MAX)) {
			errno = ERANGE;
			return -1;
		}
		width = (long long) (int) b - (int) a + 1;
		if (width <= 0 || width > INT_MAX - total) {
			errno = ERANGE;
			return -1;
		}
		total += (int) width;
	}

	dhist_setlocal(s->nfun, n, p, d);

	m = 2 * d->fn;
	d->lm = (int *) calloc(m, sizeof(int));
	if (!d->lm)
		return -1;
	d->ld = d->lm + d->fn;

	d->hst0 = 0;
	for (i = 0; i < d->f0; i++)
		d->hst0 += (int) ((float) s->mx[i] / dr + .5) - (int) ((float) s->mn[i] / dr + .5) + 1;

	d->hstn = 0;
	for (i = 0; i < d->fn; i++) {
		d->lm[i] = (int) ((float) s->mn[d->f0 + i] / dr + .5);
		d->ld[i] = (int) ((float) s->mx[d->f0 + i] / dr + .5) - d->lm[i] + 1;
		d->hstn += d->ld[i];
	}
	d->hst = (unsigned *) calloc(d->hstn, sizeof(unsigned));
	if (!d->hst) {
		free(d->lm);
		return -1;
	}

	d->n = d->hst0 + d->hstn;
	for (i = d->f0 + d->fn; i < d->nfun; i++)
		d->n += (int) ((float) s->mx[i] / dr + .5) - (int) ((float) s->mn[i] / dr + .5) + 1;

	return 0;
}

void dhist_setlocal(int nfun, int n, int p, dhist_t *d)
{
	int r;
	d->fn = nfun / n;
	r = nfun - d->fn * n;
	if (p < r) {
		d->fn += 1;
		d->f0 = d->fn * p;
	} else {
		d->f0 = d->fn * p + r;
	}
}

void dhist_free(dhist_t *d)
{
	free(d->lm);
	free(d->hst);
}

void dhist_update(const float *l, dhist_t *d)
{
	int k, i;
	k = 0;
	for (i = 0; i < d->fn; i++) {
/*    printf("l[%d] = %f, i = %d, lm = %d\n", i, l[i],(int) (l[i] / d->dr + 0.5) - d->lm[i],d->lm[i]);*/
		d->hst[k + (int) (l[i] / d->dr + 0.5) - d->lm[i]]++;
		k += d->ld[i];
	}
}
#ifdef MPI
int dhist_process_l(dhist_t *d, int nfrm, MPI_File in)
{
	float *l;
	MPI_Offset st;
	MPI_Status status;
	int i, err, read;

	l = (float *) calloc(d->fn, sizeof(float));
	if (!l)
		return -1;

	st = 3 * sizeof(int) + (MPI_Offset) 4 * d->nfun * sizeof(double) + (MPI_Offset) d->f0 * sizeof(float);
	for (i = 0; i < nfrm; i++) {
		err = MPI_File_read_at(in, st, l, d->fn, MPI_FLOAT, &status);
		if (!err)
			err = MPI_Get_count(&status, MPI_FLOAT, &read);
		if (!err && read != d->fn)
			err = MPI_ERR_IO;
		if (err)
			goto err2;
		dhist_update(l, d);
		st += (MPI_Offset) d->nfun * sizeof(float);
	}
	free(l);
	return 0;
err2:
	set_mpi_error(err);
err1:
	free(l);
	return -1;
}
#else
int dhist_process_l(dhist_t *d, int nfrm, FILE *in)
{
	float *l;
	int st, i;

	l = (float *) calloc(d->fn, sizeof(float));
	if (!l)
		return -1;

	st = d->nfun - d->fn;
	if (nfrm) {
		if (fseek(in, d->f0 * sizeof(float), SEEK_CUR))
			goto err1;
		if (fread(l, sizeof(float), d->fn, in) != d->fn)
			goto err1;
		dhist_update(l, d);
	}
	for (i = 1; i < nfrm; i++) {
		if (fseek(in, st * sizeof(float), SEEK_CUR))
			goto err1;
		if (fread(l, sizeof(float), d->fn, in) != d->fn)
			goto err1;
		dhist_update(l, d);
	}
	free(l);
	return 0;
err1:
	free(l);
	return -1;
}
#endif

#ifdef MPI
int dhist_write_hdr(dhist_t *d, MPI_File f)
{
	int err;
	err = MPI_File_write_at(f, 0, &d->dr, 1, MPI_DOUBLE, MPI_STATUS_IGNORE);
	if (err)
		goto mpi_err1;
	err = MPI_File_write_at(f, sizeof(double), &d->np, 4, MPI_INT, MPI_STATUS_IGNORE);
	if (err)
		goto mpi_err1;

	return 0;
mpi_err1:
	set_mpi_error(err);
	return -1;
}
#else
int dhist_write_hdr(dhist_t *d, FILE *f)
{
	if (fwrite(&d->dr, sizeof(double), 1, f) != 1)
		return -1;
	if (fwrite(&d->np, sizeof(int), 4, f) != 4)
		return -1;
	return 0;
}
#endif

#ifdef MPI
static int dhist_mpi_sync_error(int err)
{
	int failed, any_failed, rc;
	failed = err != MPI_SUCCESS;
	rc = MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
	if (rc != MPI_SUCCESS || any_failed) {
		set_mpi_error(rc != MPI_SUCCESS ? rc : (failed ? err : MPI_ERR_IO));
		return -1;
	}
	return 0;
}

static int dhist_mpi_read_hdr_part(MPI_File f, void *buf, int count, MPI_Datatype type)
{
	MPI_Status status;
	int err, nread;
	err = MPI_File_read_all(f, buf, count, type, &status);
	if (err == MPI_SUCCESS)
		err = MPI_Get_count(&status, type, &nread);
	if (err == MPI_SUCCESS && nread != count)
		err = MPI_ERR_IO;
	return dhist_mpi_sync_error(err);
}

int dhist_read_hdr(dhist_t *d, int n, MPI_File f)
{
	int m, l, i, err;
	MPI_Offset size, hdr_size;

	err = MPI_File_get_size(f, &size);
	if (err == MPI_SUCCESS && size < (MPI_Offset) sizeof(double) + 4 * (MPI_Offset) sizeof(int))
		err = MPI_ERR_IO;
	if (dhist_mpi_sync_error(err))
		return -1;
	if (dhist_mpi_read_hdr_part(f, &d->dr, 1, MPI_DOUBLE) ||
	    dhist_mpi_read_hdr_part(f, &d->np, 4, MPI_INT))
		return -1;

	err = MPI_SUCCESS;
	if (d->nfun <= 0 || d->nfun > INT_MAX / 2)
		err = MPI_ERR_IO;
	else {
		hdr_size = (MPI_Offset) sizeof(double) + ((MPI_Offset) 4 + 2 * (MPI_Offset) d->nfun) * (MPI_Offset) sizeof(int);
		if (size < hdr_size)
			err = MPI_ERR_IO;
	}
	if (dhist_mpi_sync_error(err))
		return -1;

	m = 2 * d->nfun;
	d->lm = (int *) calloc(m, sizeof(int));
	if (dhist_mpi_sync_error(d->lm ? MPI_SUCCESS : MPI_ERR_NO_MEM)) {
		free(d->lm);
		return -1;
	}
	d->ld = d->lm + d->nfun;

	if (dhist_mpi_read_hdr_part(f, d->lm, m, MPI_INT)) {
		free(d->lm);
		return -1;
	}

	if (n > d->nfun)
		n = d->nfun;
	m = 0;
	for (i = 0; i < n; i++)
		m += d->ld[i];
	l = m;
	for (; i < d->nfun; i++) {
		m += d->ld[i] - d->ld[i - n];
		if (m > l) l = m;
	}

	d->hst = (unsigned *) calloc(l, sizeof(unsigned));
	if (dhist_mpi_sync_error(d->hst ? MPI_SUCCESS : MPI_ERR_NO_MEM)) {
		free(d->lm);
		free(d->hst);
		return -1;
	}
	return 0;
}
#else
int dhist_read_hdr(dhist_t *d, int n, FILE *f)
{
	int m, l, i;
	if (fread(&d->dr, sizeof(double), 1, f) != 1)
		goto err1;
	if (fread(&d->np, sizeof(int), 4, f) != 4)
		goto err1;

	m = 2 * d->nfun;
	d->lm = (int *) calloc(m, sizeof(int));
	if (!d->lm)
		goto err1;
	d->ld = d->lm + d->nfun;
	if (fread(d->lm, sizeof(int), m, f) != m) {
		free(d->lm);
		goto err1;
	}

	if (n > d->nfun)
		n = d->nfun;
	m = 0;
	for (i = 0; i < n; i++)
		m += d->ld[i];
	l = m;
	for (; i < d->nfun; i++) {
		m += d->ld[i] - d->ld[i - n];
		if (m > l) l = m;
	}

	d->hst = (unsigned *) calloc(l, sizeof(unsigned));
	if (!d->hst) {
		free(d->lm);
		goto err1;
	}
	return 0;
err1:
	set_std_error();
	return -1;
}
#endif

#ifdef MPI
int dhist_write_hist(dhist_t *d, MPI_File f)
{
	int err;
	MPI_Offset st;

	st = sizeof(double) + ((MPI_Offset) 4 + d->f0) * sizeof(int);
	err = MPI_File_write_at_all(f, st, d->lm, d->fn, MPI_INT, MPI_STATUS_IGNORE);
	if (err)
		goto mpi_err2;

	st += (MPI_Offset) d->nfun * sizeof(int);
	err = MPI_File_write_at_all(f, st, d->ld, d->fn, MPI_INT, MPI_STATUS_IGNORE);
	if (err)
		goto mpi_err2;

	st += ((MPI_Offset) d->nfun - d->f0) * sizeof(int) + (MPI_Offset) d->hst0 * sizeof(unsigned);
	err = MPI_File_write_at_all(f, st, d->hst, d->hstn, MPI_UNSIGNED, MPI_STATUS_IGNORE);
	if (err)
		goto mpi_err2;

	return 0;
mpi_err2:
	set_mpi_error(err);
	return -1;
}
#else
int dhist_write_hist(dhist_t *d, FILE *f)
{
	int m;
	m = 2 * d->fn;
	if (fwrite(d->lm, sizeof(int), m, f) != m)
		return -1;

	if (fwrite(d->hst, sizeof(unsigned), d->hstn, f) != d->hstn)
		return-1;

	return 0;
}
#endif
