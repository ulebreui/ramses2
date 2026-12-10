# 0D test of the hybrid solver (mf_hybrid.f90) against chimera_new.py.
# Build ramses2 first (mf_hybrid.o, amr_parameters.o and .mod files are in ../../bin).
BIN = ../../bin
OBJ = amr_parameters.o mf_hybrid.o
F90 = gfortran
FFLAGS = -O2 -ffree-line-length-none

hybrid_0d: hybrid_0d.f90
	$(F90) $(FFLAGS) -I$(BIN) hybrid_0d.f90 $(addprefix $(BIN)/,$(OBJ)) -o hybrid_0d

clean:
	rm -f hybrid_0d hybrid_0d_output.txt
