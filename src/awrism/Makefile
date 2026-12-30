include ../config.mk

all:    serial mpi

serial: awrism

mpi:    awrism.MPI

OBJECT_CFLAGS = -fopenmp
include ../objects.mk

PROGRAM = awrism
PROGRAM_FFT = 1
PROGRAM_LIBS = -lopenblas -lm
PROGRAM_LFLAGS = -fopenmp
include ../program.mk
