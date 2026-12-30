include ../config.mk

all:    serial mpi

serial: awrism

mpi:    awrism.MPI

OBJECT_CFLAGS = -fopenmp
include ../objects.mk

awrism:  librism.a ../../lib/libcpocketfft.a $(OBJSRL)
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		-lopenblas -lm -lcpocketfft -lstdc++ \
		-fopenmp -o ../../bin/$@

awrism.MPI:      librism-mpi.a ../../lib/libcpocketfft.a $(OBJMPI)
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 -lopenblas -lm -lcpocketfft -lstdc++ \
		-fopenmp -o ../../bin/$@

librism.a:
	cd ../rism && make serial

librism-mpi.a:
	cd ../rism && make mpi

../../lib/libcpocketfft.a:
	{ \
	cd ../../cpocketfft/src ; \
	make ; \
	cp libcpocketfft.a ../../lib ; \
	cp fft.h ../../include ; \
	}

.PHONY: clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/awrism ../../bin/awrism.MPI
	-rm -rf ../../lib/libcpocketfft.a ../../include/fft.h
