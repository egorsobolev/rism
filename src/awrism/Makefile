include ../config.mk

all:    serial mpi

serial: awrism

mpi:    awrism.MPI

OBJECT_CFLAGS = -fopenmp
include ../objects.mk

PROGRAM = awrism
PROGRAM_LIBS = -lopenblas
PROGRAM_LFLAGS = -fopenmp
include ../fft_program.mk

include ../librism.mk

include ../cpocketfft.mk
