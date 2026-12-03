######################################################################
# Makefile for LQCC (Hartree-Fock)
# Targets: lqcc (default)
#
# Compiler: gfortran (adjust FC path as needed)
# LAPACK/BLAS: provided via -framework accelerate (macOS)
#              or replace with -llapack -lblas (Linux)
######################################################################

FC     = gfortran
FFLAGS = -O3 -fopenmp -mcpu=apple-m1 -framework accelerate
# Intel Mac:  make FFLAGS="-O3 -fopenmp -march=native -framework accelerate"
# Linux:      make FFLAGS="-O3 -fopenmp -march=native" LDFLAGS="-lopenblas"
# FFLAGS = -O4 -fopenmp -ffast-math -framework accelerate
# LDFLAGS = -L/usr/local/opt/openblas/lib -lopenblas
# FFLAGS = -finit-real=snan -finit-integer=-1 -fsanitize=address \
         -g -fbacktrace -fno-omit-frame-pointer -O0 -fopenmp -fcheck=all
# FFLAGS = -O0 -g -fbacktrace -fopenmp -fcheck=all -framework accelerate
# FFLAGS = -O0 -fopenmp -fcheck=bounds -fcheck=array-temps -framework accelerate

######################################################################

objects = \
  constants.o \
  molprops.o \
  boys.o \
  timing_mod.o \
  simple_ints_helpers.o \
  shell_properties.o \
  aux_basis.o \
  index_functions.o \
  index_sort.o \
  one_electron_terms.o \
  s_sp_l_terms.o \
  s_d_l_terms.o \
  s_p_d_terms.o \
  mixed_s_p_d_l_terms.o \
  lqcc.o \
  read_infile.o \
  read_basfile.o \
  spread_basis.o \
  nuclear_repulsion.o \
  wrapper_lapack.o \
  blas_omp.o \
  diis_mod.o \
  precalcs_kabs.o \
  cmpt2e_diag.o \
  cmpt1e.o \
  cmpt1e_simple.o \
  cmpt2e_simple.o \
  df_integrals.o \
  cmpt_df_simple.o \
  df_deriv_check.o \
  oe_integrals.o \
  oe_deriv_check.o \
  df_rhf_grad.o \
  scf_dipole.o \
  df_setup.o \
  fock_build_df.o \
  cmpt2e.o \
  save_abcd_integral.o \
  evaluate_maxdm.o \
  fock_build_direct_diag.o \
  fock_build_non_diag.o \
  stub_integrals.o \
  rpq_hist.o \
  fock_build_non_diag_bench.o \
  fock_build_incore.o \
  u_fock_build_incore.o \
  bench_fock.o \
  dump_pairs.o \
  direct_hartreefock.o \
  incore_hartreefock.o \
  incore_uhartreefock.o \
  incore_uhartreefock_atom.o \
  symmetrise_atomic_density.o \
  genconfig.o \
  dealloc_integs.o \
  molden_out.o

lqcc: $(objects)
	$(FC) $(FFLAGS) -o lqcc $(objects) $(LDFLAGS)

$(objects): %.o : %.f90
	$(FC) $(FFLAGS) -c $< -o $@

clean:
	rm -f *.o *.mod lqcc

######################################################################
# Module dependencies (for correct compilation order)
######################################################################

molprops.o:              constants.o
boys.o:                  constants.o molprops.o
timing_mod.o:            constants.o
simple_ints_helpers.o:   constants.o molprops.o boys.o
shell_properties.o:      constants.o molprops.o
aux_basis.o:             constants.o molprops.o
index_functions.o:       constants.o molprops.o
index_sort.o:            constants.o
one_electron_terms.o:    constants.o boys.o shell_properties.o molprops.o
s_sp_l_terms.o:          constants.o boys.o shell_properties.o molprops.o
s_d_l_terms.o:           constants.o boys.o shell_properties.o molprops.o
s_p_d_terms.o:           constants.o boys.o shell_properties.o molprops.o
mixed_s_p_d_l_terms.o:   constants.o boys.o shell_properties.o molprops.o
lqcc.o:                  constants.o molprops.o timing_mod.o aux_basis.o
read_infile.o:           constants.o molprops.o
read_basfile.o:          constants.o molprops.o shell_properties.o
spread_basis.o:          constants.o molprops.o shell_properties.o
nuclear_repulsion.o:     constants.o molprops.o
wrapper_lapack.o:        constants.o
blas_omp.o:              constants.o
molden_out.o:            constants.o molprops.o shell_properties.o
diis_mod.o:              constants.o
precalcs_kabs.o:         constants.o molprops.o shell_properties.o boys.o
cmpt2e_diag.o:           constants.o molprops.o shell_properties.o \
                         s_sp_l_terms.o s_d_l_terms.o s_p_d_terms.o \
                         mixed_s_p_d_l_terms.o timing_mod.o
cmpt1e.o:                constants.o molprops.o shell_properties.o \
                         one_electron_terms.o
cmpt1e_simple.o:         constants.o molprops.o shell_properties.o \
                         simple_ints_helpers.o boys.o
cmpt2e_simple.o:         constants.o molprops.o shell_properties.o \
                         simple_ints_helpers.o index_functions.o boys.o
df_integrals.o:          constants.o molprops.o shell_properties.o aux_basis.o boys.o
cmpt_df_simple.o:        constants.o molprops.o shell_properties.o aux_basis.o \
                         simple_ints_helpers.o boys.o df_integrals.o
df_deriv_check.o:        constants.o molprops.o shell_properties.o aux_basis.o df_integrals.o
oe_integrals.o:          constants.o molprops.o shell_properties.o boys.o
oe_deriv_check.o:        constants.o molprops.o shell_properties.o oe_integrals.o df_integrals.o
df_rhf_grad.o:           constants.o molprops.o shell_properties.o aux_basis.o df_integrals.o \
                         oe_integrals.o timing_mod.o
scf_dipole.o:            constants.o molprops.o shell_properties.o oe_integrals.o df_integrals.o
df_setup.o:              constants.o molprops.o shell_properties.o aux_basis.o df_integrals.o timing_mod.o
fock_build_df.o:         constants.o molprops.o aux_basis.o
cmpt2e.o:                constants.o molprops.o shell_properties.o \
                         s_sp_l_terms.o s_d_l_terms.o s_p_d_terms.o \
                         mixed_s_p_d_l_terms.o
save_abcd_integral.o:    constants.o molprops.o
evaluate_maxdm.o:        constants.o molprops.o shell_properties.o
fock_build_direct_diag.o: constants.o molprops.o
fock_build_non_diag.o:   constants.o molprops.o shell_properties.o \
                         s_sp_l_terms.o s_d_l_terms.o s_p_d_terms.o \
                         mixed_s_p_d_l_terms.o
fock_build_incore.o:     constants.o molprops.o
u_fock_build_incore.o:   constants.o molprops.o
stub_integrals.o:        constants.o shell_properties.o
fock_build_non_diag_bench.o: constants.o molprops.o shell_properties.o \
                         s_sp_l_terms.o s_d_l_terms.o s_p_d_terms.o \
                         mixed_s_p_d_l_terms.o stub_integrals.o rpq_hist.o
rpq_hist.o:              constants.o molprops.o shell_properties.o stub_integrals.o
bench_fock.o:            constants.o molprops.o shell_properties.o stub_integrals.o \
                         fock_build_direct_diag.o fock_build_non_diag.o \
                         fock_build_non_diag_bench.o
dump_pairs.o:            constants.o molprops.o shell_properties.o
direct_hartreefock.o:    constants.o molprops.o shell_properties.o \
                         fock_build_direct_diag.o fock_build_non_diag.o timing_mod.o \
                         diis_mod.o rpq_hist.o
incore_hartreefock.o:    constants.o molprops.o shell_properties.o \
                         fock_build_incore.o wrapper_lapack.o diis_mod.o
incore_uhartreefock.o:   constants.o molprops.o shell_properties.o \
                         u_fock_build_incore.o wrapper_lapack.o diis_mod.o
incore_uhartreefock_atom.o: constants.o molprops.o shell_properties.o \
                         u_fock_build_incore.o wrapper_lapack.o diis_mod.o
symmetrise_atomic_density.o: constants.o molprops.o shell_properties.o
genconfig.o:             constants.o molprops.o shell_properties.o \
                         incore_uhartreefock_atom.o \
                         symmetrise_atomic_density.o
dealloc_integs.o:        constants.o molprops.o shell_properties.o boys.o
