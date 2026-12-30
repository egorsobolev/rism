#include <rism/ambtraj.h>

#include <errno.h>
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int amb_open(const char *fname, int natm, int ewald, ambtraj_t *traj)
{
	int c, i, n;
	traj->f = fopen(fname, "r");
	if (!traj->f)
		return -1;
	i = 0;
	c = fgetc(traj->f);
	while (c != EOF && c != '\n' && i < AMBTRAJ_TITLE_LEN) {
		traj->title[i] = c;
		i++;
		c = fgetc(traj->f);
	}
	traj->title[i] = 0;
	while (c != EOF && c != '\n')
		c = fgetc(traj->f);
	if (ferror(traj->f)) {
		i = errno ? errno : EIO;
		fclose(traj->f);
		errno = i;
		return -1;
	}

	i = 3 * natm;
	n = i / 10;
	if (i - n * 10)
		n++;
	if (ewald)
		n++;

	traj->err = 0;
	traj->frm = 0;
	traj->natm = natm;
	traj->ewald = ewald;
	traj->nline = n;

	return 0;
}
static int read_values(FILE *f, float *x, int n)
{
	char line[83], field[9], *end;
	size_t len;
	int i;

	if (!fgets(line, sizeof(line), f))
		return ferror(f) ? -1 : 0;
	len = strlen(line);
	if (len && line[len - 1] == '\n')
		len--;
	if (len && line[len - 1] == '\r')
		len--;
	if (len != (size_t) n * 8)
		return -1;
	for (i = 0; i < n; i++) {
		memcpy(field, line + 8 * i, 8);
		field[8] = '\0';
		x[i] = strtof(field, &end);
		if (end == field)
			return -1;
		while (isspace((unsigned char) *end))
			end++;
		if (*end)
			return -1;
	}
	return 1;
}

int amb_read(ambtraj_t *traj, float *x)
{
	int n, i, count, result;
	float box[3];
	if (traj->err)
		return -1;

	n = 3 * traj->natm;
	for (i = 0; i < n; i += count) {
		count = n - i < 10 ? n - i : 10;
		result = read_values(traj->f, x + i, count);
		if (result == 0 && i == 0 && !ferror(traj->f))
			return 0;
		if (result != 1)
			goto read_error;
	}
	if (traj->ewald && read_values(traj->f, box, 3) != 1)
		goto read_error;
	if (ferror(traj->f))
		goto read_error;
	traj->frm++;
	return 1;
read_error:
	if (!ferror(traj->f))
		errno = EINVAL;
	else if (!errno)
		errno = EIO;
	traj->err = errno;
	return -1;
}
int amb_ignore(ambtraj_t *traj, int nskip)
{
	int i, c, n;
	if (traj->err)
		return -1;

	n = 0;
	while (!feof(traj->f) && n < nskip) {
		i = 0;
		c = fgetc(traj->f);
		if (c == EOF && ferror(traj->f)) {
			traj->err = errno ? errno : EIO;
			errno = traj->err;
			return -1;
		}
		if (c != EOF) {
			do {
				if (c == '\n')
					i++;
			} while (i < traj->nline && (c = fgetc(traj->f)) != EOF);
			if (i < traj->nline) {
				if (!ferror(traj->f))
					errno = EINVAL;
				else if (!errno)
					errno = EIO;
				traj->err = errno;
				return -1;
			}
			traj->frm++;
			n++;
		}
	}
	return n;
}
void amb_close(ambtraj_t *traj)
{
	fclose(traj->f);
}
