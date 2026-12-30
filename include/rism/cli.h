#ifndef __RISM_CLI_H
#define __RISM_CLI_H

#include <stdio.h>

struct arg_lit;
struct arg_end;

enum rism_cli_result {
	RISM_CLI_OK,
	RISM_CLI_HELP,
	RISM_CLI_ERROR
};

/* Call after checking the argument table and setting option defaults. */
enum rism_cli_result rism_cli_parse(int argc, char **argv, void **argtable,
		struct arg_lit *help, struct arg_end *end, FILE *errors,
		const char *glossary_format);

#endif /* __RISM_CLI_H */
