include ../config.mk

all:    serial mpi

serial: mkavgw

mpi:    mkavgw.MPI

include ../objects.mk

mkavgw:	librism.a ../../lib/libcpocketfft.a $(OBJSRL)
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		-lm -lcpocketfft -lstdc++ \
		-o ../../bin/$@

mkavgw.MPI:	librism-mpi.a ../../lib/libcpocketfft.a $(OBJMPI)
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 -lm -lcpocketfft -lstdc++ \
		-o ../../bin/$@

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
	-rm -rf .o.mpi .o.serial ../../bin/mkavgw ../../bin/mkavgw.MPI
	-rm -rf ../../lib/libcpocketfft.a ../../include/fft.h
