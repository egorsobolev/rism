include ../config.mk

all:    serial mpi

serial: mkhist

mpi:    mkhist.MPI

include ../objects.mk

mkhist:  $(OBJSRL) librism.a
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		-lm -o ../../bin/$@

mkhist.MPI:      $(OBJMPI) librism-mpi.a
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 -lm \
		-o ../../bin/$@

librism.a:
	cd ../rism && make serial

librism-mpi.a:
	cd ../rism && make mpi

.PHONY: clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/mkhist ../../bin/mkhist.MPI
