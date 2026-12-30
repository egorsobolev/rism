include ../config.mk

all:    serial mpi

serial: mkavgw

mpi:    mkavgw.MPI

include ../objects.mk

PROGRAM = mkavgw
PROGRAM_FFT = 1
PROGRAM_LIBS = -lm
include ../program.mk
