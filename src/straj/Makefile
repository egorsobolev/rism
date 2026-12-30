include ../config.mk

all:	serial mpi

serial:	straj

mpi:	straj.MPI

include ../objects.mk

PROGRAM = straj
PROGRAM_LIBS = -lm
include ../program.mk
