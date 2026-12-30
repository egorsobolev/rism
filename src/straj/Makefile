include ../config.mk

all:	serial mpi

serial:	straj

mpi:	straj.MPI

include ../objects.mk

straj:	$(OBJSRL) librism.a
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		-lm -o ../../bin/$@

straj.MPI:	$(OBJMPI) librism-mpi.a
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 -lm \
		-o ../../bin/$@

librism.a:
	cd ../rism && make serial

librism-mpi.a:
	cd ../rism && make mpi

.PHONY:	clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/straj ../../bin/straj.MPI
