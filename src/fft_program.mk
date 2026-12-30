$(PROGRAM): librism.a ../../lib/libcpocketfft.a $(OBJSRL)
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		$(PROGRAM_LIBS) -lm -lcpocketfft -lstdc++ $(PROGRAM_LFLAGS) \
		-o ../../bin/$@

$(PROGRAM).MPI: librism-mpi.a ../../lib/libcpocketfft.a $(OBJMPI)
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 $(PROGRAM_LIBS) -lm -lcpocketfft -lstdc++ $(PROGRAM_LFLAGS) \
		-o ../../bin/$@

.PHONY: clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/$(PROGRAM) ../../bin/$(PROGRAM).MPI
