# 0D COALA reference for check_coala_mf.py.
# Build ramses2 first with COALA=1 (the library objects and .mod files are in ../../bin).
BIN = ../../bin
OBJ = coala_precision.o coala_progress_bar.o coala_tension_module.o coala_polynomials_legendre.o \
      coala_GQ_legendre_nodes_weights.o coala_init_grid.o coala_collision_kernels.o coala_reconstruction_g.o \
      coagflux_functions_GQ.o coagintflux_functions_GQ.o fragflux_functions_GQ.o fragintflux_functions_GQ.o \
      coala_generate_flux_intflux.o coala_generate_tabflux_tabintflux.o coala_limiter.o \
      coala_L2proj_legbasis_GQ.o coala_solver_DG.o coala_compute_coag_frag.o coala_interface.o
F90 = gfortran
FFLAGS = -O2 -ffree-line-length-none

coala_0d: coala_0d.f90
	$(F90) $(FFLAGS) -I$(BIN) coala_0d.f90 $(addprefix $(BIN)/,$(OBJ)) -o coala_0d

clean:
	rm -f coala_0d coala_0d_input.txt coala_0d_output.txt
