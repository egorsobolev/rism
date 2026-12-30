ifeq ($(PROGRAM_FFT),1)
FFT_DEPS = ../../lib/libcpocketfft.a
FFT_LIBS = -lcpocketfft -lstdc++
endif

$(PROGRAM): librism.a $(FFT_DEPS) $(OBJSRL)
	$(CC) $(LFLAGS) -L../../lib $(OBJSRL) -lrism -largtable2 \
		$(PROGRAM_LIBS) $(FFT_LIBS) $(PROGRAM_LFLAGS) -o ../../bin/$@

$(PROGRAM).MPI: librism-mpi.a $(FFT_DEPS) $(OBJMPI)
	$(MPICC) $(LFLAGS) $(MPILFLAGS) -L../../lib $(OBJMPI) \
		-lrism-mpi -largtable2 $(PROGRAM_LIBS) $(FFT_LIBS) $(PROGRAM_LFLAGS) -o ../../bin/$@

include ../librism.mk

ifeq ($(PROGRAM_FFT),1)
../../lib/libcpocketfft.a:
	{ \
	cd ../../cpocketfft/src ; \
	make ; \
	cp libcpocketfft.a ../../lib ; \
	cp fft.h ../../include ; \
	}
endif

.PHONY: clean
clean:
	-rm -rf .o.mpi .o.serial ../../bin/$(PROGRAM) ../../bin/$(PROGRAM).MPI
