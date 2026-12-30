#include <rism/cli.h>

#include <argtable2.h>

enum rism_cli_result rism_cli_parse(int argc, char **argv, void **argtable,
		struct arg_lit *help, struct arg_end *end, FILE *errors,
		const char *glossary_format)
{
	int nerrors;

	nerrors = arg_parse(argc, argv, argtable);
	if (help->count > 0) {
		printf("Usage: %s", argv[0]);
		arg_print_syntax(stdout, argtable, "\n");
		arg_print_glossary(stdout, argtable, glossary_format);
		return RISM_CLI_HELP;
	}
	if (nerrors > 0) {
		arg_print_errors(errors, end, argv[0]);
		fprintf(errors, "Try '%s --help' for more information.\n", argv[0]);
		return RISM_CLI_ERROR;
	}
	return RISM_CLI_OK;
}
