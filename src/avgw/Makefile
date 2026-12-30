include ../config.mk

all:    serial mpi

serial: mkavgw

mpi:    mkavgw.MPI

include ../objects.mk

PROGRAM = mkavgw
include ../fft_program.mk

include ../librism.mk

include ../cpocketfft.mk
