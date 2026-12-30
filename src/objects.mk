SRC=$(wildcard *.c)
OBJMPI = $(addprefix .o.mpi/,$(SRC:.c=.o))
OBJSRL = $(addprefix .o.serial/,$(SRC:.c=.o))

.o.serial/%.o: %.c
	$(CC) $(CFLAGS) -I ../../include -c -o $@ $<

.o.mpi/%.o: %.c
	$(MPICC) -DMPI $(CFLAGS) $(MPICFLAGS) -I ../../include -c -o $@ $<

$(OBJMPI): | .o.mpi

$(OBJSRL): | .o.serial

.o.mpi:
	mkdir .o.mpi

.o.serial:
	mkdir .o.serial
