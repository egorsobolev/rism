include ../config.mk

all:    serial mpi

serial: librism.a

mpi:    librism-mpi.a

include ../objects.mk

librism.a:	$(OBJSRL)
	ar -r ../../lib/$@ $(OBJSRL)

librism-mpi.a:	$(OBJMPI)
	ar -r ../../lib/$@ $(OBJMPI)

.PHONY:	clean
clean:
	-rm -rf .o.mpi .o.serial ../../lib/librism.a ../../lib/librism-mpi.a
