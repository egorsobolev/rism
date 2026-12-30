include ../config.mk

all:    serial mpi

serial: mkhist

mpi:    mkhist.MPI

include ../objects.mk

PROGRAM = mkhist
PROGRAM_LIBS = -lm
include ../program.mk
