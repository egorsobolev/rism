$(PROGRAM): $(OBJSRL) librism.a
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		-lm -o ../../bin/$@

$(PROGRAM).MPI: $(OBJMPI) librism-mpi.a
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 -lm -o ../../bin/$@

.PHONY: clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/$(PROGRAM) ../../bin/$(PROGRAM).MPI
