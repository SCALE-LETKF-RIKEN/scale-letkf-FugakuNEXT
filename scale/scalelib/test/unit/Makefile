################################################################################
#
# Makefile for library unit test
#
################################################################################

PWD         = $(shell pwd)
TOPDIR      = $(abspath ../../..)
SYSDEP_DIR  = $(TOPDIR)/sysdep
BUILD_DIR   = $(PWD)/.libs$(POSTFIX)
BINDIR      = $(PWD)

SCALE_DEBUG=T
export SCALE_DEBUG
SCALE_USE_AGRESSIVEOPT=F
export SCALE_USE_AGRESSIVEOPT

include $(SYSDEP_DIR)/Makedef.$(SCALE_SYS)
include $(TOPDIR)/Mkinclude

VPATH = $(BUILD_DIR)

BINNAME = unit
BINNAME_ONESIDED = unit_comm_onesided
BINNAME_ORDER = unit_comm_order
BINNAME_TRACER = unit_atmos_dyn_split
RUBY ?= ruby
VALIDATION_TIMEOUT ?= 120
VALIDATION_RUN = OMP_NUM_THREADS=$(OMP_NUM_THREADS) $(RUBY) $(TOPDIR)/scalelib/test/unit/run_with_timeout.rb $(VALIDATION_TIMEOUT) $(MPIRUN)
# Shell commands (for a recipe line) of an MPI job that must be rejected: it must stop with a
# non-zero status before the timeout (124 and 137 are the timeout), print the diagnostic in the
# shell variable expected, and have no failed assertion. The log is removed if it is rejected.
# $(1): log file, $(2): arguments of $(VALIDATION_RUN) (ranks, program, arguments), $(3): label of the job
EXPECT_REJECTION = status=0; $(VALIDATION_RUN) $(2) > "$(1)" 2>&1 || status=$$?; \
  if [ "$$status" -eq 0 ] || [ "$$status" -eq 124 ] || [ "$$status" -eq 137 ] || ! grep -Fq "$$expected" "$(1)" || grep -Fq '*** Error [Assert' "$(1)"; then \
    cat "$(1)"; echo "Expected $(3) to be rejected with its diagnostic"; exit 1; \
  fi; \
  rm -f "$(1)"
BINNAME_AVERAGE = unit_atmos_dyn_average
BINNAME_CHECK = unit_comm_check
BINNAME_MASSFLUX = unit_atmos_dyn_massflux
BINNAME_HEVI_MF = unit_atmos_dyn_hevi_massflux

TRACER_TEST_TYPES = EULER RK3WS2002 LINRK3s
TRACER_TEST_CONFS = run.conf run_nonperiodic.conf
ifneq ($(SCALE_ENABLE_OPENACC),T)
TRACER_TEST_CONFS += run_onesided.conf
endif

LIBS = $(LIBDIR)/libscale$(POSTFIX).a $(LIBDIR)/libdcutils.a

OBJS = \
	test_comm.o             \
	test_atmos_phy_mp_common.o \
	test_atmos_phy_tb_smg.o \
	test_atmos_dyn.o

all:
	$(MAKE) makedir
	$(MAKE) makelib
	$(MAKE) makebin
	$(MAKE) run

makedir:
	mkdir -p $(LIBDIR)
	mkdir -p $(BUILD_DIR)

makelib:
	$(MAKE) -C $(DCUTILSDIR)
	$(MAKE) -C $(SCALELIBDIR)/src

makebin: $(BINDIR)/$(BINNAME_AVERAGE) $(BINDIR)/$(BINNAME_CHECK) $(BINDIR)/$(BINNAME) $(BINDIR)/$(BINNAME_ONESIDED) $(BINDIR)/$(BINNAME_ORDER) $(BINDIR)/$(BINNAME_TRACER) $(BINDIR)/$(BINNAME_MASSFLUX) $(BINDIR)/$(BINNAME_HEVI_MF)

OMP_NUM_THREADS ?= 2

MPIRUN ?= mpirun
RUN = OMP_NUM_THREADS=$(OMP_NUM_THREADS) $(MPIRUN)
# Names of the test modules called by unit.f90. Direct invocations can use
# SCALE_UNIT_TESTS; make targets use UNIT_TESTS (space-separated, or all).
UNIT_TESTS ?= all
# The jobs that compare communication settings run only the tests that depend on them.
COMM_DYN_UNIT_TESTS ?= test_comm test_atmos_phy_tb_smg test_atmos_dyn
DC_TEST_QUIET ?= T
export DC_TEST_QUIET

AVERAGE_TEST_CONFS = run.conf run_nonperiodic.conf
# EVAL_TYPE_NUMFILTER = "FILTER" (#3582, #3597), also in 2-D; also on the device
AVERAGE_TEST_CONFS += run_numfilter.conf run_numfilter_nonperiodic.conf run_numfilter_2d.conf run_numfilter_2d_nonperiodic.conf
# the map factors in 2-D (MAPF_TEST, #3796, #3805); also on the device
AVERAGE_TEST_CONFS += run_dyn_2d_mapf.conf
ifneq ($(SCALE_ENABLE_OPENACC),T)
AVERAGE_TEST_CONFS += run_onesided.conf
endif
# the numerical filter with few levels (NDK_TEST, issue #3871): KMAX = 2 to 5, the orders 2, 3, 4 (KMAX = 2, 3) and
# 2, 4, 6 (KMAX = 4, 5) applied directly; only these checks, independent of the scheme (run with two schemes)
AVERAGE_NDK_CONFS = run_numfilter_k2.conf run_numfilter_k3.conf run_numfilter_k4.conf run_numfilter_k5.conf
# the same on uniform grids (NDK_UNIFORM, issue #3971), KMAX = 2 to 5 and 12, the orders 1, 2, 3, 4 and 6: also the
# symmetry of the filter under a vertical flip of the column and the filter of MOMZ against its definition
AVERAGE_NDK_CONFS += run_numfilter_k2u.conf run_numfilter_k3u.conf run_numfilter_k4u.conf run_numfilter_k5u.conf \
                     run_numfilter_k12u.conf
# stretched grids (NDK_STRETCH, issue #3971), 12 layers growing by 1.2, 40 layers growing by 1.2 near the surface and
# 40 layers with a step from 200 m to 400 m, the orders 1, 2, 3, 4 and 6, only the check below; in all the NDK jobs
# with KMAX >= 3 also the filter of MOMZ against its definition on the grid of the job, no growing mode of its step,
# and the stability of the step
AVERAGE_NDK_CONFS += run_numfilter_k12g.conf run_numfilter_k40s.conf run_numfilter_k40j.conf
# issue #4019: in all the NDK jobs with KMAX >= 3 also the vertical filter of DENS, RHOT, MOMX and MOMY against its
# definition, no growing mode and the stability of its step (22 layers growing by 1.2 near the surface, and 20 layers
# symmetric under a flip, also with the flip check); the horizontal filter on the buffers of the generator (24 x 24
# cells, 5 growing by 1.2 on each side; non-periodic on 2 x 2, 4 x 1 and 1 x 4 processes, and on one process
# below) against its definition
AVERAGE_NDK_CONFS += run_numfilter_k22s.conf run_numfilter_k20sym.conf
AVERAGE_NDK_CONFS += run_numfilter_buf.conf run_numfilter_buf_4x1.conf run_numfilter_buf_1x4.conf
# issue #4018: the largest eigenvalue of the vertical filter per unit coefficient (ATMOS_DYN_fvm_numfilter_eigmax_z)
# against the kernel and the step stable if and only if ND_COEF times it is below 2, in all the NDK jobs; also on the
# jumps of the thickness from 200 m to 300 m and to 440 m (40 layers), from 200 m to 1000 m (24 layers), and 16 layers
# of 20 m below layers growing by 1.35 up to 400 m (26 layers); and the grid of run_numfilter_k40j.conf with the cell
# centres at 25 % of each layer from its bottom (NDK_CZ_SHIFT; FDZ not the means of CDZ, as on a grid read from a file)
AVERAGE_NDK_CONFS += run_numfilter_k40j3.conf run_numfilter_k40j44.conf run_numfilter_k24j5.conf run_numfilter_k26g.conf \
                     run_numfilter_k40jc.conf
# issue #4049: the spacings across the levels about which the vertical filter mirrors its data from the positions of
# the cell centres off the midpoints of their layers (NDK_CZ_SHIFT): 40 layers growing by 1.2 near the surface with
# the centres above the midpoints, and 3, 5 and 2 layers growing by 1.2 with the centres below, above and above them
AVERAGE_NDK_CONFS += run_numfilter_k40sc.conf run_numfilter_k3c.conf run_numfilter_k5c.conf run_numfilter_k2c.conf
# on one process (non-periodic): also the mirror symmetry and the eigenvalues of the horizontal filter
AVERAGE_NDK_CONFS_1 = run_numfilter_buf_1x1.conf

run-average:
	@set -eu; for conf in $(AVERAGE_TEST_CONFS); do \
	  for scheme in FVM-HEVE FVM-HEVI FVM-HEVI-SplitExplicit FVM-HIVI; do \
	    $(RUN) -n 4 ./$(BINNAME_AVERAGE) $$conf $$scheme; \
	  done; \
	done
	@set -eu; for conf in $(AVERAGE_NDK_CONFS); do \
	  for scheme in FVM-HEVE FVM-HEVI-SplitExplicit; do \
	    $(RUN) -n 4 ./$(BINNAME_AVERAGE) $$conf $$scheme; \
	  done; \
	done
	@set -eu; for conf in $(AVERAGE_NDK_CONFS_1); do \
	  $(RUN) -n 1 ./$(BINNAME_AVERAGE) $$conf FVM-HEVE; \
	done

# the momentum fluxes in the mass-flux form and their metric (#3869), on one process:
# 3-D, 2-D, KMAX = 3 to 8 (the columns shorter than the stencils of some schemes, #3871), and KMAX = 2
# (KMAX = 1 is not supported in this tree); T6, the frozen reference of the fluxes of all the schemes in the committed files
# test_atmos_dyn_massflux_t6_{3d,2d,k5}_dp.txt (double precision only); T8, the vertical flux of MOMZ on linear
# and quadratic profiles (both precisions); T9, the vertical interpolations and fluxes of all the schemes in
# short columns against the definition of the reduced orders (#3871; both precisions)
run-dyn-massflux:
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_2d.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k8.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k7.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k6.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k5.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k4.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k3.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_k2.conf
	$(RUN) -n 1 ./$(BINNAME_MASSFLUX) run_dyn_massflux_2d_k2.conf

# the dynamical core FVM-HEVI (#3869; the momenta advected by the mass fluxes): its tests (in the new variables
# of the large step), and (also in single precision) the conversions of the new variables of the large step, on one process (3-D and 2-D, non-periodic) and on four (3-D periodic, non-periodic, periodic only in x and
# only in y; 2-D non-periodic and periodic). The decomposition test: the references are written on one process
# with IMAX = 20, JMAX = 4 (non-periodic, and periodic only in y) and compared on 2x2 processes with the same
# periodicity, also with the batch of the groups (comm_dyn_batch.conf), without persistent communication
# (comm_dyn_nopc_layout2.conf) and with one-sided communication (not with OpenACC). T12 ("ref", in double
# precision only): the frozen references of the old FVM-HEVI (develop 0fd179166) and of FVM-HEVI on one process,
# 3-D (run_dyn_hevi_ref_1x1.conf) and 2-D, in the committed files test_atmos_dyn_hevi_ref{,4}_{3d,2d}_dp.txt.
# T13, the oracle of the advection of the momenta (CD2 and UD1), runs in the periodic configurations
# (run.conf, run_onesided.conf and run_dyn_hevi_massflux_2d.conf). Also KMAX = 2 (the tridiagonal solver with one
# row, issue #3871), written on one process and compared on four
HEVI_MF_ONESIDED_JOBS =
ifneq ($(SCALE_ENABLE_OPENACC),T)
HEVI_MF_ONESIDED_JOBS = run_onesided.conf,- run_nonperiodic.conf,comm_onesided.conf
endif
# The tests of FVM-HEVI are written for IMPLICIT_SCHEME = BACKWARD, which is not the default (issue #4111): every
# configuration file with which a job sets up FVM-HEVI (also within the jobs of the other schemes, e.g., T7, T16, T29)
# gives it in the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI, without which the test stops.
# IMPLICIT_SCHEME = CENTERED of FVM-HEVI (issue #4088; the namelist in the configuration files): the tests of FVM-HEVI (but T4, T13 and T36-a, which assume the lateral pressure gradient of the stage), T8
# written on one process and compared on 2x2 (1x4 in 2-D) processes, bitwise: non-periodic, periodic with
# IMPLICIT_OFFCENTER = 0.05, and 2-D. The non-periodic one also with the other ways of communication of the pressure of the
# implicit level (as for BACKWARD; each compares with the last file written by "write" with the same periodicity), and,
# after them since it writes the same file, KMAX = 2 with the default IMPLICIT_OFFCENTER
HEVI_MF_CENTERED_JOBS = run_dyn_hevi_centered_1x1.conf,run_dyn_hevi_centered.conf \
  run_dyn_hevi_centered_1x1_periodic.conf,run_dyn_hevi_centered_periodic.conf \
  run_dyn_hevi_centered_2d_1.conf,run_dyn_hevi_centered_2d.conf
HEVI_MF_CENTERED_COMMS = comm_dyn_batch.conf comm_dyn_nopc_layout2.conf
ifneq ($(SCALE_ENABLE_OPENACC),T)
HEVI_MF_CENTERED_COMMS += comm_onesided.conf
endif
run-dyn-hevi-massflux:
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf nfq
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d_1.conf ref nfq
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_ref_1x1.conf ref
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1.conf write
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1_py.conf write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run.conf
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_x.conf
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_y.conf compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_2d.conf
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d.conf
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_batch.conf compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_nopc_layout2.conf compare
	@set -eu; for job in $(HEVI_MF_ONESIDED_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  if [ "$$2" = "-" ]; then \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1; \
	  else \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 $$2 compare; \
	  fi; \
	done
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_1x1.conf write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2.conf compare
	@set -eu; for job in $(HEVI_MF_CENTERED_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  $(RUN) -n 1 ./$(BINNAME_HEVI_MF) $$1 write; \
	  $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$2 compare; \
	done
	@set -eu; for comm in $(HEVI_MF_CENTERED_COMMS); do \
	  $(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_centered.conf $$comm compare; \
	done
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_centered_k2_1x1.conf write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_centered_k2.conf compare

# FVM-HIVI (issue #3869; the new variables, the momenta advected by the mass fluxes): the frozen references of
# FVM-HIVI (written by "freeze_hv=<label>", issue #3904; H1, H1b at dt = 1, 3, 6 s and with a uniform reference
# state, H2; the default EPSILON of the linear solver and 1E-13, the statistics of the solves and the factors K of the solver tolerance; double
# precision only), against which FVM-HIVI is compared, with the controls, on one
# process, 3-D (run_dyn_hevi_ref_1x1.conf) and 2-D, in the committed files test_atmos_dyn_hivi_ref_{3d,2d}_dp.txt,
# and H3, the self-reference of FVM-HIVI with flow and the Coriolis force (test_atmos_dyn_hivi_ref3_{3d,2d}_dp.txt);
# and its tests (the check of the preconditioner, T5, T7, T9, T14, T11, the cell-wise budgets, T32 the replay of the
# integrator) on one process and on four (3-D periodic, non-periodic, periodic only in x
# and only in y; 2-D), and the decomposition test with the solver tolerance (T8: written on one process with
# IMAX = 20, JMAX = 4, non-periodic and periodic only in y, compared on 2x2 processes, also with the batch of the
# groups, without persistent communication and, without OpenACC, with one-sided communication, with the control
# EPSILON x 1000 in double precision only: in single precision the solves are at the floor and T8 has no control
# that it discriminates), also with IHALO = JHALO = 3 (UD5 written and compared; CD6 periodic).
# Also KMAX = 2 and 3 (issue #3972): the tests written on one process and compared on four, periodic and 2-D,
# and the checks of FVM-HIVI in test_atmos_dyn.f90 (./unit with the test module test_atmos_dyn), whose oracles
# mirror the pressure at the ghost levels
run-dyn-hivi-massflux:
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d_1.conf ref scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_ref_1x1.conf ref scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1.conf write scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1_py.conf write scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run.conf scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_x.conf scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_y.conf compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_2d.conf scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d.conf scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_batch.conf compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_nopc_layout2.conf compare scheme=FVM-HIVI
	@set -eu; for job in $(HEVI_MF_ONESIDED_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  if [ "$$2" = "-" ]; then \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 scheme=FVM-HIVI; \
	  else \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 $$2 compare scheme=FVM-HIVI; \
	  fi; \
	done
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_1x1.conf ftype=UD5 write scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3.conf ftype=UD5 compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_periodic.conf ftype=CD6 scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_1x1.conf write scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2.conf compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_periodic.conf scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_2d.conf scheme=FVM-HIVI
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_k3_1x1.conf write scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k3.conf compare scheme=FVM-HIVI
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k3_periodic.conf scheme=FVM-HIVI
	@set -eu; for conf in run_dyn_heve_k2.conf run_dyn_heve_k2_periodic.conf run_dyn_heve_k3.conf run_dyn_heve_k3_periodic.conf; do \
	  SCALE_UNIT_TESTS=test_atmos_dyn $(RUN) -n 4 ./$(BINNAME) $$conf; \
	done

# FVM-HEVI-SplitExplicit (issue #3869): the jobs of run-dyn-hevi-massflux (and IHALO = JHALO = 3 and 4, so that
# T29(a) covers UD5, CD6, UD7 and CD8), with the frozen references of develop a47928ab5 (F1-F3, with the controls of each
# case) on one process, 3-D (run_dyn_hevi_ref_1x1.conf) and 2-D, in the committed files
# test_atmos_dyn_se_ref_{3d,2d}_dp.txt, and the self-references F4 and F5 (the averages with the numerical filter) in
# test_atmos_dyn_se_ref4_{3d,2d}_dp.txt (double precision only)
# (F4 regenerated for the potential temperature of the stage in the flux of Theta, issue #3894, and for the numerical
# diffusion with the large time step, issue #3986; F4 and F5 regenerated for the divergence damping along the
# coordinate surface, issue #3986).
# Issue #3986: T46 (the numerical diffusion independent of the large integrator) in the jobs with KMAX >= 3.
# Issue #3986 (the divergence damping of the fast step): F1 and F2b add the damping of develop from its definition,
# F3 is not compared, and F3z (F3 without the damping) is in test_atmos_dyn_se_ref3z_{3d,2d}_dp.txt; T30 replays the
# short steps, each damped by its own change of dTheta after its update, T30h with a physics tendency of RHOT; T47
# (the damping, with its gradient along the coordinate surface, against its definition), in the periodic jobs T48
# (the growth of the checkerboard modes against their recurrence) and in the one-process jobs T49 (both precisions:
# the kick of a cold start and repeated steps over a steep ridge with thin layers).
# Issue #3894: T26-b, T44 and T42 in every job; T45 (the history flux of rho*theta closes the change of RHOT,
# read through the truncate procedure of test_file_history_truncate.f90) in the one-process jobs only.
# Also KMAX = 2 (the tridiagonal solvers with one row, issue #3871), written on one process and compared on four
run-dyn-se-massflux:
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d_1.conf ref scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_ref_1x1.conf ref scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1.conf write scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1_py.conf write scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run.conf scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf compare scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_x.conf scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_y.conf compare scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_2d.conf scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d.conf scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_batch.conf compare scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_nopc_layout2.conf compare scheme=FVM-HEVI-SplitExplicit
	@set -eu; for job in $(HEVI_MF_ONESIDED_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  if [ "$$2" = "-" ]; then \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 scheme=FVM-HEVI-SplitExplicit; \
	  else \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 $$2 compare scheme=FVM-HEVI-SplitExplicit; \
	  fi; \
	done
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_1x1.conf ftype=UD5 write scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3.conf ftype=UD5 compare scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_periodic.conf ftype=CD6 scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo4_periodic.conf ftype=CD8 scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_1x1.conf write scheme=FVM-HEVI-SplitExplicit
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2.conf compare scheme=FVM-HEVI-SplitExplicit

# FVM-HEVE (issue #3869): T12 ("ref", in double precision only) compares FVM-HEVE with the frozen references
# of the present FVM-HEVE of develop 636128005 (R1-R3, R5 and R6, with the controls of the FCT of RHOT in R6)
# on one process, 3-D (run_dyn_hevi_ref_1x1.conf) and 2-D, in the committed files
# test_atmos_dyn_heve_ref_{3d,2d}_dp.txt
# FVM-HEVE (issue #3869): the jobs of run-dyn-hevi-massflux with scheme=FVM-HEVE (T8 with its own files), and
# KMAX = 2 (3-D non-periodic on one and four processes, 3-D periodic, 2-D), IHALO = JHALO = 3 with UD5 and CD6
# (non-periodic on one and four processes, periodic) and IHALO = JHALO = 4 with CD8 (periodic); each T8 "write" is
# followed by its "compare" jobs. Every job also runs T16 (FVM-HEVE against FVM-HEVI for each type of the fluxes
# that its halos allow; double precision only), T17 (the FCT of RHOT in the new variables) and T18 (the held
# mass fluxes of the neighbour with RK4, RK7s6o and RK11s8o, in 3-D where a non-periodic direction has more than
# one process). T19 (argument "hevi2heve") is a one-off check against FVM-HEVI built with -DDEBUG_HEVI2HEVE and is
# not run here
run-dyn-heve-massflux:
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf scheme=FVM-HEVE
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d_1.conf scheme=FVM-HEVE ref
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_ref_1x1.conf scheme=FVM-HEVE ref
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1.conf scheme=FVM-HEVE write
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_1x1_py.conf scheme=FVM-HEVE write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run.conf scheme=FVM-HEVE
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf scheme=FVM-HEVE compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_x.conf scheme=FVM-HEVE
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_periodic_y.conf scheme=FVM-HEVE compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_2d.conf scheme=FVM-HEVE
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_hevi_massflux_2d.conf scheme=FVM-HEVE
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_batch.conf scheme=FVM-HEVE compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_nonperiodic.conf comm_dyn_nopc_layout2.conf scheme=FVM-HEVE compare
	@set -eu; for job in $(HEVI_MF_ONESIDED_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  if [ "$$2" = "-" ]; then \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 scheme=FVM-HEVE; \
	  else \
	    $(RUN) -n 4 ./$(BINNAME_HEVI_MF) $$1 $$2 scheme=FVM-HEVE compare; \
	  fi; \
	done
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_1x1.conf scheme=FVM-HEVE write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2.conf scheme=FVM-HEVE compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_periodic.conf scheme=FVM-HEVE
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_k2_2d.conf scheme=FVM-HEVE
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_1x1.conf scheme=FVM-HEVE ftype=UD5 write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3.conf scheme=FVM-HEVE ftype=UD5 compare
	$(RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_1x1.conf scheme=FVM-HEVE ftype=CD6 write
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3.conf scheme=FVM-HEVE ftype=CD6 compare
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_periodic.conf scheme=FVM-HEVE ftype=UD5
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo3_periodic.conf scheme=FVM-HEVE ftype=CD6
	$(RUN) -n 4 ./$(BINNAME_HEVI_MF) run_dyn_heve_halo4_periodic.conf scheme=FVM-HEVE ftype=CD8

# The checks of the variable ID in COMM_cartesC abort the run: each mode is a separate MPI job,
# which must fail with the diagnostic of the check (a short part of the message is searched).
# The valid uses of the IDs are tested in ./unit (test_comm). wait_other, other_grid,
# foreign_array, pc_same_vid, pc_dir, pc_released and pc_rel_nowait need persistent IDs: they are
# run with comm_check_pc.conf, which sets two-sided persistent communication explicitly (also where
# one-sided is the default).
# The checks are done in the public routines before the dispatch to the communication mode (and
# the check at COMM_finalize before the windows are freed), so they are not run with one-sided
# communication again.
# The checks of the groups of persistent variables (grp_*, issue #3594) need persistent IDs too:
# all are run with comm_check_pc.conf (the group is checked, its members exchanged alone), and the
# runtime checks also with comm_check_batch.conf (the group in batch). batch_nol2 is rejected in
# COMM_setup by the configuration (COMM_USE_BATCH without COMM_USE_PC_LAYOUT2), also without
# persistent communication.
# npb_nobatch is rejected in COMM_setup by the configuration (COMM_USE_NONPC_BATCH without
# COMM_USE_BATCH, comm_check_nonpc_batch_nobatch.conf), and nsend_neg by a negative
# COMM_NSEND_POSTED_MAX (issue #3625, comm_check_nsend_negative.conf).
# The size of the array against the grid (size_*, issue #3629) is checked in the public routines too,
# with run.conf; ub_size with an unbound ID.
# The groups of unbound IDs (COMM_vars8_unbound_init, ub_*, issue #3632) exist also without
# persistent communication: their runtime checks are run with comm_check_pc.conf (the group is
# checked, its members exchanged alone), comm_check_batch.conf (in batch) and comm_check_nopc.conf
# (without persistent communication: checked), and the checks of the declaration with
# comm_check_pc.conf and comm_check_nopc.conf (ub_grp: COMM_vars_group_init rejects the unbound IDs
# also without persistent communication). ub_nmem, ub_nobuf and ub_vidbuf need COMM_vsize_max = 3:
# comm_check_vsize3.conf (persistent communication without the batch) and comm_check_nopc.conf.
# COMM_USE_PC_LAYOUT2 and COMM_USE_BATCH are .true. by default with OpenACC (issue #3615): there
# the runs with run.conf and the other files that do not set them (here, in run-average and in
# run) use the layout 2 and the batch, and the files named comm_*.conf set both explicitly.
COMM_CHECK_MODES = packbuf wait_nopost post_nowait wait_rank wait_array
COMM_CHECK_PC_MODES = wait_other other_grid foreign_array pc_same_vid pc_dir pc_released pc_rel_nowait
COMM_CHECK_GRP_RUN_MODES = grp_wait_mem grp_repost grp_rel_round grp_in_flight
COMM_CHECK_GRP_DEF_MODES = grp_same_pid grp_dup grp_4dir grp_range grp_rank_n grp_rank_id
COMM_CHECK_SIZE_MODES = size_vars_3d size_vars8_3d size_wait_3d size_vars_2d size_vars8_2d size_wait_2d size_init size_gid
COMM_CHECK_UB_DEF_MODES = ub_name ub_rank_n ub_size ub_grp
COMM_CHECK_UB_RUN_MODES = ub_dir ub_2d ub_wait_arr ub_wait_mem ub_wait_nopost ub_repost ub_nowait ub_stale ub_grid
COMM_CHECK_UB_BUF_MODES = ub_nmem ub_nobuf ub_vidbuf
COMM_CHECK_RUNS = $(foreach m,$(COMM_CHECK_MODES),run.conf:$(m)) $(foreach m,$(COMM_CHECK_PC_MODES),comm_check_pc.conf:$(m)) \
  $(foreach m,$(COMM_CHECK_GRP_RUN_MODES) $(COMM_CHECK_GRP_DEF_MODES),comm_check_pc.conf:$(m)) \
  $(foreach m,$(COMM_CHECK_GRP_RUN_MODES),comm_check_batch.conf:$(m)) \
  comm_check_batch_nolayout2.conf:batch_nol2 comm_check_batch_nopc.conf:batch_nol2 \
  comm_check_nonpc_batch_nobatch.conf:npb_nobatch comm_check_nsend_negative.conf:nsend_neg \
  $(foreach m,$(COMM_CHECK_SIZE_MODES),run.conf:$(m)) \
  $(foreach c,comm_check_pc.conf comm_check_nopc.conf,$(foreach m,$(COMM_CHECK_UB_DEF_MODES),$(c):$(m))) \
  $(foreach c,comm_check_pc.conf comm_check_batch.conf comm_check_nopc.conf,$(foreach m,$(COMM_CHECK_UB_RUN_MODES),$(c):$(m))) \
  $(foreach c,comm_check_vsize3.conf comm_check_nopc.conf,$(foreach m,$(COMM_CHECK_UB_BUF_MODES),$(c):$(m)))

# The FCT of the dynamics (ATMOS_DYN_FLAG_FCT_T, ATMOS_DYN_FLAG_FCT_MOMENTUM) with RK7s6o and RK11s8o must stop in the
# integrator
DYN_CHECK_RUNS = RK7s6o:FCT_T RK7s6o:FCT_MOMENTUM RK11s8o:FCT_T RK11s8o:FCT_MOMENTUM
# IMPLICIT_SCHEME = CENTERED of FVM-HEVI (issue #4088; <conf>,<integrator>: run_dyn_hevi_reject_<conf>.conf): the
# setup must stop with EULER, with IMPLICIT_STAGE_WEIGHT out of the range of the integrator (0.35 with RK3 and
# RK3WS2002, 0.45 with RK4) and with IMPLICIT_OFFCENTER above 0.1; with BACKWARD, IMPLICIT_OFFCENTER = 0.2 is not used
# and must be accepted with a warning (run_dyn_hevi_accept_backward.conf).
# The defaults (issue #4111): without the namelist (run_dyn_hevi_accept_default.conf), the setup must stop with EULER,
# with the advice to set BACKWARD, and use CENTERED with IMPLICIT_OFFCENTER = 0.1 and the stage weight 1/3 with RK4 and
# 1/4 with RK3; with BACKWARD and no other item (run_grid_1_nonperiodic.conf), there must be no warning
DYN_CHECK_HEVI_RUNS = euler,EULER theta,RK3 theta,RK3WS2002 theta_rk4,RK4 beta,RK4
run-dyn-check:
	@set -eu; for run in $(DYN_CHECK_RUNS); do \
	  tinteg=$${run%%:*}; flag=$${run#*:}; \
	  expected="are not supported with ATMOS_DYN_TINTEG_SHORT_TYPE = $$tinteg"; \
	  $(call EXPECT_REJECTION,test_dyn_check_$${tinteg}_$$flag.log,-n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf scheme=FVM-HEVE reject=$$run,$$run); \
	  echo "DYN check $$tinteg with $$flag rejected"; \
	done
	@set -eu; expected="The fast step is called without the slow terms of the first stage"; \
	  $(call EXPECT_REJECTION,test_dyn_check_se_pott0.log,-n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf scheme=FVM-HEVI-SplitExplicit reject=se_pott0,se_pott0); \
	  echo "DYN check FVM-HEVI-SplitExplicit fast step without the slow terms rejected"
	@set -eu; for run in $(DYN_CHECK_HEVI_RUNS); do \
	  set -- $$(echo $$run | tr ',' ' '); \
	  case $$1 in \
	    euler) expected="supported only with ATMOS_DYN_TINTEG_SHORT_TYPE = RK4, RK3 or RK3WS2002";; \
	    theta*) expected="IMPLICIT_STAGE_WEIGHT must be >=";; \
	    beta) expected="IMPLICIT_OFFCENTER must be >= 0 and <=";; \
	  esac; \
	  $(call EXPECT_REJECTION,test_dyn_check_hevi_$$1_$$2.log,-n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_reject_$$1.conf reject=setup:$$2,FVM-HEVI $$1 $$2); \
	  echo "DYN check FVM-HEVI CENTERED $$1 with $$2 rejected"; \
	done
	@set -eu; log=test_dyn_check_hevi_accept_backward.log; \
	  $(VALIDATION_RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_accept_backward.conf accept=RK4 > $$log 2>&1 || { cat $$log; echo "Expected FVM-HEVI BACKWARD with IMPLICIT_OFFCENTER = 0.2 to be accepted"; exit 1; }; \
	  grep -Fq "not used with IMPLICIT_SCHEME = BACKWARD" $$log || { cat $$log; echo "Expected the warning of IMPLICIT_OFFCENTER with BACKWARD"; exit 1; }; \
	  rm -f $$log; echo "DYN check FVM-HEVI BACKWARD with IMPLICIT_OFFCENTER = 0.2 accepted with a warning"
	@set -eu; log=test_dyn_check_hevi_backward.log; \
	  $(VALIDATION_RUN) -n 1 ./$(BINNAME_HEVI_MF) run_grid_1_nonperiodic.conf accept=RK4 > $$log 2>&1 || { cat $$log; echo "Expected FVM-HEVI BACKWARD to be accepted"; exit 1; }; \
	  grep -Fq "Time level of the vertically implicit terms: BACKWARD" $$log || { cat $$log; echo "Expected FVM-HEVI with BACKWARD"; exit 1; }; \
	  if grep -Fq "not used with" $$log; then cat $$log; echo "Unexpected warning of BACKWARD with no other item"; exit 1; fi; \
	  echo "DYN check FVM-HEVI BACKWARD with no other item accepted without a warning"
	@set -eu; expected='PARAM_ATMOS_DYN_TSTEP_FVM_HEVI to use EULER'; \
	  $(call EXPECT_REJECTION,test_dyn_check_hevi_default_EULER.log,-n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_accept_default.conf reject=setup:EULER,FVM-HEVI default EULER); \
	  echo "DYN check FVM-HEVI default with EULER rejected"
	@set -eu; for run in RK4,0.3333 RK3,0.2500; do \
	  set -- $$(echo $$run | tr ',' ' '); \
	  log=test_dyn_check_hevi_default_$$1.log; \
	  $(VALIDATION_RUN) -n 1 ./$(BINNAME_HEVI_MF) run_dyn_hevi_accept_default.conf accept=$$1 > $$log 2>&1 || { cat $$log; echo "Expected the default of FVM-HEVI to be accepted with $$1"; exit 1; }; \
	  grep -Fq "Time level of the vertically implicit terms: CENTERED" $$log || { cat $$log; echo "Expected CENTERED by default"; exit 1; }; \
	  values=$$(tr '\n' ' ' < $$log | sed -n 's/.*IMPLICIT_OFFCENTER  *:  *\([0-9.]*\).*IMPLICIT_STAGE_WEIGHT (theta) with *'$$1': *\([0-9.]*\).*/\1 \2/p' | awk '{ printf "%.4f,%.4f", $$1, $$2 }'); \
	  [ "$$values" = "0.1000,$$2" ] || { cat $$log; echo "Expected IMPLICIT_OFFCENTER = 0.1 and IMPLICIT_STAGE_WEIGHT = $$2 by default with $$1 (found: $$values)"; exit 1; }; \
	  echo "DYN check FVM-HEVI default with $$1: CENTERED, IMPLICIT_OFFCENTER and IMPLICIT_STAGE_WEIGHT = $$values"; \
	done

run-comm-check:
	@set -eu; for run in $(COMM_CHECK_RUNS); do \
	  conf=$${run%%:*}; mode=$${run#*:}; \
	  case "$$mode" in \
	    packbuf|pc_same_vid) expected='already in use' ;; \
	    wait_nopost) expected='without a matching post' ;; \
	    wait_other)  expected='in use by another ID' ;; \
	    post_nowait) expected='posted but never waited' ;; \
	    wait_rank)   expected='rank of the array waited differs' ;; \
	    wait_array)  expected='not the array posted' ;; \
	    pc_dir)      expected='registered for the other direction' ;; \
	    pc_released) expected='vid is invalid: not initialized' ;; \
	    pc_rel_nowait) expected='still active at the release' ;; \
	    grp_wait_mem) expected='waited before all its members are posted' ;; \
	    grp_repost)  expected='posted again before all the members are waited' ;; \
	    grp_rel_round) expected='a round of the group is in progress at the release' ;; \
	    grp_in_flight) expected='a member is in an exchange in progress' ;; \
	    grp_same_pid) expected='two members share the packing buffer' ;; \
	    grp_dup)     expected='already in another group' ;; \
	    grp_4dir)    expected='not registered for the 8-direction exchange' ;; \
	    grp_range)   expected='vid of a member is invalid' ;; \
	    grp_rank_n)  expected='the group differs among the processes' ;; \
	    grp_rank_id) expected='IDs of the members differ among the processes' ;; \
	    npb_nobatch) expected='COMM_USE_NONPC_BATCH = .true. requires COMM_USE_BATCH' ;; \
	    nsend_neg)   expected='COMM_nsend_posted_max must be 0 (no limit) or positive' ;; \
	    batch_nol2)  expected='COMM_USE_BATCH = .true. requires COMM_USE_PC_LAYOUT2' ;; \
	    size_*|ub_size) expected='size of the array differs from that of the grid' ;; \
	    ub_name)     expected='is declared again with another number of' ;; \
	    ub_rank_n)   expected='the group of unbound IDs differs among the processes' ;; \
	    ub_nmem)     expected='has more members than COMM_vsize_max' ;; \
	    ub_nobuf)    expected='no packing buffer is free' ;; \
	    ub_vidbuf)   expected='COMM_vsize_max is too small' ;; \
	    ub_grp)      expected='an unbound ID (COMM_vars8_unbound_init) is given' ;; \
	    ub_dir)      expected='is for the 8-direction exchange' ;; \
	    ub_2d)       expected='is for the exchange of 3-D arrays' ;; \
	    ub_wait_arr) expected='not the array posted' ;; \
	    ub_wait_mem) expected='waited before all its members are posted' ;; \
	    ub_wait_nopost) expected='wait without a matching post' ;; \
	    ub_repost)   expected='posted again before all the members are waited' ;; \
	    ub_nowait)   expected='group of unbound IDs is in progress at COMM_finalize' ;; \
	    ub_stale)    expected='an unbound ID of an earlier COMM_setup' ;; \
	    ub_grid)     expected='an unbound ID of another grid' ;; \
	    *)           expected='not the one registered' ;; \
	  esac; \
	  $(call EXPECT_REJECTION,test_comm_check_$$mode.log,-n 4 ./$(BINNAME_CHECK) $$conf $$mode,$$mode ($$conf)); \
	  echo "COMM check $$mode rejected ($$conf)"; \
	done

# The order of the posts and waits of the exchanges in progress at the same time differs among the
# processes (issue #3594), which is allowed without the limit of the sends in progress: the
# comm_order_*.conf files set COMM_NSEND_POSTED_MAX = 0 (see run-comm-drain). Each run is
# layout:number of processes; all the cases are run for each of the communication configurations
# in COMM_ORDER_CONFS in turn in one job (they must use persistent communication), and the results
# with the first one are compared with those with the others on every cell; then all of them are
# set up again twice in turn with a single exchange.
# comm_order_pc_extend.conf starts with a capacity of two persistent variables, which is extended.
# comm_order_pc_layout2.conf uses the layout 2 of the persistent 8-direction exchange
# (COMM_USE_PC_LAYOUT2), with the same small capacity; the number of the persistent requests of
# each variable is checked against the layout that each configuration selects.
# comm_order_nonpc_layout2.conf uses the layout 2 of the non-persistent 8-direction exchange of 3-D
# variables (COMM_USE_NONPC_LAYOUT2, issue #3624) only, and comm_order_pc_batch.conf uses it too.
# comm_order_pc_batch.conf adds the batch of the groups of persistent variables (COMM_USE_BATCH),
# which is not used in 2-D (run_comm_2d.conf, run_comm_2d_edge.conf: the groups are checked only).
# In each configuration, the cases are run again with groups declared (COMM_vars_group_init),
# whose state (checked, or in batch) is checked, and their results are compared with those kept;
# then with groups of IDs not bound to the arrays, of COMM_vars8_unbound_init (issue #3632). comm_order_nopc.conf and comm_order_nopc_layout2.conf
# (without and with COMM_USE_NONPC_LAYOUT2) do not use persistent communication: only the cases
# of the groups of COMM_vars8_unbound_init (checked) are run with them, and compared with the
# results kept.
# run_comm_halo_x.conf has IHALO = 3 and JHALO = 2 (the other 3-D layouts have IHALO = JHALO), so
# that the halo widths in x and y taken one for the other are detected; it is periodic in x, so that
# every process has both the W and the E halos (and non-periodic in y).
# run_comm_barrier.conf adds the barriers of PROF_MPI_BARRIER, and skips the case whose posts and
# waits differ among the processes (it hangs with the barriers of the current code).
# A wrong order of the messages may hang, so each job has a timeout.
# In run_comm_large.conf (KA = 64) the messages exceed the eager limit of Open MPI (4 kB by default
# for shared memory), so they are sent with the rendezvous protocol: in single precision, a message
# of the 8-direction exchange is 12,288 B per row in y (N/S) and 19,456 B in x (W/E), one of the
# 4-direction exchange in y is 26,624 B, and a corner is 512 B (twice as large in double precision).
# Its global grid (96 x 76) keeps the values of the test exact in single precision (see
# test_comm_order.f90).
# A group of arrays that are never on the device is exchanged too (in phase C): in OpenACC builds
# COMM writes a warning once for the group in batch in each process, and the test writes
# COMM_ORDER_HOST_MARK for it (in each process, once in each configuration where the group is in
# batch); the log of each run (test_comm_order_<layout>.log) must have as many warnings as these
# lines, and the runs together at least one of them in OpenACC builds (none without OpenACC).
COMM_ORDER_TIMEOUT ?= 120
COMM_ORDER_RUN = OMP_NUM_THREADS=$(OMP_NUM_THREADS) $(RUBY) $(TOPDIR)/scalelib/test/unit/run_with_timeout.rb $(COMM_ORDER_TIMEOUT) $(MPIRUN)
COMM_ORDER_CONFS = comm_order_pc.conf comm_order_pc_extend.conf comm_order_pc_layout2.conf comm_order_nonpc_layout2.conf comm_order_pc_batch.conf \
  comm_order_nopc.conf comm_order_nopc_layout2.conf
# run_comm_large.conf takes long (the time is in filling and checking its cells in the debug build),
# so it is run without comm_order_pc_extend.conf (the capacity is extended in
# comm_order_pc_layout2.conf too), and its cases are run only without FILL_BND (SKIP_FILL_BND of
# PARAM_TEST_COMM_ORDER): FILL_BND copies the halos at the boundaries after the wait, with the same
# messages, and is checked in the other layouts
COMM_ORDER_CONFS_LARGE = comm_order_pc.conf comm_order_pc_layout2.conf comm_order_nonpc_layout2.conf comm_order_pc_batch.conf
COMM_ORDER_LAYOUTS = periodic:4 corner:4 corner_xy:4 empty_we:2 empty_all:1 2d:2 2d_edge:3 3columns:3 self_we:2 self_all:1 halo_x:4 barrier:4 large:4
COMM_ORDER_HOST_WARN = an array not on the device is exchanged in the group in batch: *test-ub-host
COMM_ORDER_HOST_MARK = test_comm_order: host arrays in a group in batch: test-ub-host

run-comm-order:
	@set -eu; nhost=0; for run in $(COMM_ORDER_LAYOUTS); do \
	  layout=$${run%%:*}; ranks=$${run#*:}; \
	  if [ "$$layout" = large ]; then confs="$(COMM_ORDER_CONFS_LARGE)"; else confs="$(COMM_ORDER_CONFS)"; fi; \
	  logfile=test_comm_order_$$layout.log; status=0; \
	  $(COMM_ORDER_RUN) -n $$ranks ./$(BINNAME_ORDER) run_comm_$$layout.conf $$confs > "$$logfile" 2>&1 || status=$$?; \
	  cat "$$logfile"; \
	  if [ "$$status" -ne 0 ]; then echo "COMM order failed (run_comm_$$layout.conf, $$ranks processes, status $$status)"; exit 1; fi; \
	  nwarn=$$(grep -Ec '$(COMM_ORDER_HOST_WARN)' "$$logfile" || true); \
	  nmark=$$(grep -Fc '$(COMM_ORDER_HOST_MARK)' "$$logfile" || true); \
	  if [ "$$nwarn" -ne "$$nmark" ]; then \
	    echo "COMM order: $$nwarn warnings of the host arrays for $$nmark groups in batch (run_comm_$$layout.conf)"; exit 1; \
	  fi; \
	  nhost=$$(( nhost + nmark )); \
	  echo "COMM order passed (run_comm_$$layout.conf, $$ranks processes, warnings of the host arrays: $$nwarn)"; \
	done; \
	if [ "$(SCALE_ENABLE_OPENACC)" = T ] && [ "$$nhost" -eq 0 ]; then \
	  echo "COMM order: no group of the host arrays in batch"; exit 1; \
	fi

# The limit of the sends in progress (COMM_NSEND_POSTED_MAX of PARAM_COMM_CARTESC, issue #3625):
# above it, a post completes the messages of the oldest exchanges in progress, so the exchanges must
# be posted in the same order in all the processes; the order freedom of run-comm-order holds only
# with COMM_NSEND_POSTED_MAX = 0, which the comm_order_*.conf files set explicitly (the default is
# not 0). The configurations of COMM_ORDER_CONFS_DRAIN set SAME_ORDER (PARAM_TEST_COMM_ORDER), with
# which the whole job posts and waits in the same order in all the processes (and the case whose
# posts and waits differ among the processes is skipped): comm_order_pc.conf (no limit) is the
# reference; the *_d1.conf files have the limit 1 (every post completes all the older exchanges),
# the *_d40.conf files the limit 40 (a few exchanges in progress), with the layout 2, the batch and
# without persistent communication (with comm_order_pc_batch_d1.conf, the case "exchange posted after
# a group" checks that the post completes the group in batch by the limit, a group of persistent
# variables in phase B and of unbound IDs in phase C), and comm_order_pc_dbig.conf a limit never
# reached (the queue of the exchanges in progress grows). In each configuration, phase D of
# test_comm_order.f90 exchanges the vids 1 to 21 (the queue is compacted and extended), and the
# counts of the limit are checked (some exchanges completed by the limit, none without it or with
# dbig, and the peak of the sends in progress). The results are compared with those of the first configuration on every cell, as in
# run-comm-order, on all its layouts except barrier and large; each job has the same timeout and
# the same check of the warnings of the host arrays, with its own log (test_comm_drain_<layout>.log).
COMM_ORDER_CONFS_DRAIN = comm_order_pc.conf comm_order_pc_d1.conf comm_order_pc_d40.conf comm_order_pc_layout2_d40.conf \
  comm_order_pc_batch_d1.conf comm_order_pc_batch_d40.conf comm_order_nopc_d40.conf comm_order_nopc_layout2_d1.conf comm_order_pc_dbig.conf
COMM_DRAIN_LAYOUTS = periodic:4 corner:4 corner_xy:4 empty_we:2 empty_all:1 2d:2 2d_edge:3 3columns:3 self_we:2 self_all:1 halo_x:4

run-comm-drain:
	@set -eu; nhost=0; for run in $(COMM_DRAIN_LAYOUTS); do \
	  layout=$${run%%:*}; ranks=$${run#*:}; \
	  logfile=test_comm_drain_$$layout.log; status=0; \
	  $(COMM_ORDER_RUN) -n $$ranks ./$(BINNAME_ORDER) run_comm_$$layout.conf $(COMM_ORDER_CONFS_DRAIN) > "$$logfile" 2>&1 || status=$$?; \
	  cat "$$logfile"; \
	  if [ "$$status" -ne 0 ]; then echo "COMM drain failed (run_comm_$$layout.conf, $$ranks processes, status $$status)"; exit 1; fi; \
	  nwarn=$$(grep -Ec '$(COMM_ORDER_HOST_WARN)' "$$logfile" || true); \
	  nmark=$$(grep -Fc '$(COMM_ORDER_HOST_MARK)' "$$logfile" || true); \
	  if [ "$$nwarn" -ne "$$nmark" ]; then \
	    echo "COMM drain: $$nwarn warnings of the host arrays for $$nmark groups in batch (run_comm_$$layout.conf)"; exit 1; \
	  fi; \
	  nhost=$$(( nhost + nmark )); \
	  echo "COMM drain passed (run_comm_$$layout.conf, $$ranks processes, warnings of the host arrays: $$nwarn)"; \
	done; \
	if [ "$(SCALE_ENABLE_OPENACC)" = T ] && [ "$$nhost" -eq 0 ]; then \
	  echo "COMM drain: no group of the host arrays in batch"; exit 1; \
	fi

# The dynamics tests with a configuration file of the communication given as an additional argument
# (the second one of ./unit, the third one of the others), which replaces PARAM_COMM_CARTESC of the
# first file in COMM_setup only; they fail if the first file is not connected again after COMM_setup
# (the other namelists, e.g., EVAL_TYPE_NUMFILTER of run_numfilter_nonperiodic.conf, are read from
# it). comm_dyn.conf has the PARAM_COMM_CARTESC of run.conf with COMM_USE_PC_LAYOUT2 and
# COMM_USE_BATCH switched off, so its runs are the same as those in run (and run-average) where
# these are off by default (they are on by default with OpenACC, issue #3615, so that run.conf
# runs with them there); comm_dyn_layout2.conf uses the layout 2 of the persistent 8-direction
# exchange (COMM_USE_PC_LAYOUT2), and comm_dyn_batch.conf the batch of the groups of persistent
# variables too (COMM_USE_BATCH). The dynamics declares the groups of its persistent exchanges in its
# setup (COMM_vars_group_init), which are checked (the rule of the consecutive posts) with all the
# configurations, and exchanged in batch with comm_dyn_batch.conf (not in 2-D); ./unit_atmos_dyn_average checks
# their states. It runs also with RK3 for the short time step (run_dyn_rk3.conf) and in 2-D
# (run_dyn_2d.conf, RK3), through ATMOS_DYN, and with EVAL_TYPE_NUMFILTER = "FILTER" of the
# numerical filter (run_numfilter_nonperiodic.conf), also on the device. Each job has a timeout.
# comm_dyn_nopc_layout2.conf uses the layout 2 of the non-persistent 8-direction exchange
# (COMM_USE_NONPC_LAYOUT2, issue #3624) without persistent communication, where only it allocates
# the packing buffers of the layout 2: ./unit is run with it (run.conf and run_nonperiodic.conf).
# comm_dyn_d1.conf and comm_dyn_d40.conf are comm_dyn.conf with the limit of the sends in progress
# (COMM_NSEND_POSTED_MAX, issue #3625) of 1 and 40, so that the exchanges of the dynamics are
# completed by the limit at their posts (the other files have the default limit).
# The filter with "FILTER" exchanges its fluxes with a group of unbound IDs (issue #3597): it runs
# also one-sided (comm_onesided.conf) and without persistent communication
# (comm_dyn_nopc_layout2.conf), in 3-D (run_numfilter_nonperiodic.conf; FVM-HEVE and
# FVM-HEVI-SplitExplicit) and in 2-D (run_numfilter_2d.conf; FVM-HEVE, also with comm_dyn.conf);
# one-sided not with OpenACC (COMM_DYN_FILTER_JOBS: configuration,scheme,communication). Its members
# exchanged alone take the packing buffers from COMM_vsize_max down while calc_numdiff of the
# fourth-order filter uses the vids 1 to 3: comm_dyn_vsize15.conf and comm_onesided_vsize15.conf run
# it with the smallest COMM_vsize_max the filter accepts (15), two-sided and one-sided.
# In 3-D the filter runs with the limit of the sends in progress through COMM_DYN_AVERAGE_CONF and
# COMM_DYN_CONFS; in 2-D (fewer nominal sends per exchange) with comm_dyn_d1.conf, where the
# members of its group in progress are completed by the limit at the later posts (with
# comm_dyn_d40.conf nothing is completed in 2-D).
COMM_DYN_TIMEOUT ?= 300
COMM_DYN_RUN = OMP_NUM_THREADS=$(OMP_NUM_THREADS) $(RUBY) $(TOPDIR)/scalelib/test/unit/run_with_timeout.rb $(COMM_DYN_TIMEOUT) $(MPIRUN)
COMM_DYN_CONFS = comm_dyn.conf comm_dyn_layout2.conf comm_dyn_batch.conf comm_dyn_d1.conf comm_dyn_d40.conf
COMM_DYN_AVERAGE_CONF = run_numfilter_nonperiodic.conf
COMM_DYN_FILTER_JOBS = \
  run_dyn_2d.conf,FVM-HEVI,comm_dyn.conf \
  run_numfilter_nonperiodic.conf,FVM-HEVE,comm_dyn_nopc_layout2.conf \
  run_numfilter_nonperiodic.conf,FVM-HEVI-SplitExplicit,comm_dyn_nopc_layout2.conf \
  run_numfilter_2d.conf,FVM-HEVE,comm_dyn.conf \
  run_numfilter_2d.conf,FVM-HEVE,comm_dyn_d1.conf \
  run_numfilter_2d.conf,FVM-HEVE,comm_dyn_nopc_layout2.conf
ifneq ($(SCALE_ENABLE_OPENACC),T)
COMM_DYN_FILTER_JOBS += \
  run_numfilter_nonperiodic.conf,FVM-HEVE,comm_onesided.conf \
  run_numfilter_nonperiodic.conf,FVM-HEVI-SplitExplicit,comm_onesided.conf \
  run_numfilter_2d.conf,FVM-HEVE,comm_onesided.conf \
  run_numfilter_nonperiodic.conf,FVM-HEVE,comm_dyn_vsize15.conf \
  run_numfilter_nonperiodic.conf,FVM-HEVE,comm_onesided_vsize15.conf
endif

run-comm-unit:
	@set -eu; for conf in run.conf run_nonperiodic.conf; do \
	  SCALE_UNIT_TESTS="$(COMM_DYN_UNIT_TESTS)" $(COMM_DYN_RUN) -n 4 ./$(BINNAME) $$conf comm_dyn_nopc_layout2.conf; \
	  echo "COMM dyn passed ($$conf, comm_dyn_nopc_layout2.conf)"; \
	done
	@set -eu; for conf in $(COMM_DYN_CONFS); do \
	  SCALE_UNIT_TESTS="$(COMM_DYN_UNIT_TESTS)" $(COMM_DYN_RUN) -n 4 ./$(BINNAME) run_nonperiodic.conf $$conf; \
	  echo "COMM unit passed ($$conf)"; \
	done

# Retain the original entry point for local invocations. The full suite and CI
# use the separate targets so they can select the general unit modules.
run-comm-dyn: COMM_DYN_UNIT_TESTS = all
run-comm-dyn: run-comm-unit run-comm-dyn-standalone

run-comm-dyn-standalone:
	@set -eu; for conf in $(COMM_DYN_CONFS); do \
	  for scheme in FVM-HEVE FVM-HEVI FVM-HEVI-SplitExplicit; do \
	    $(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) $(COMM_DYN_AVERAGE_CONF) $$scheme $$conf; \
	  done; \
	  $(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) run_dyn_rk3.conf FVM-HEVE $$conf; \
	  $(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) run_dyn_2d.conf FVM-HEVE $$conf; \
	  $(COMM_DYN_RUN) -n 4 ./$(BINNAME_TRACER) run.conf EULER $$conf; \
	  echo "COMM dynamics passed ($$conf)"; \
	done
	@set -eu; for job in $(COMM_DYN_FILTER_JOBS); do \
	  set -- $$(echo $$job | tr ',' ' '); \
	  $(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) $$1 $$2 $$3; \
	  echo "COMM dynamics passed ($$1, $$2, $$3)"; \
	done
	# FVM-HIVI (issue #3869): the velocities, the held mass fluxes and the non-persistent exchanges of its solver, also
	# with the limit of the sends in progress 1
	$(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) run_nonperiodic.conf FVM-HIVI comm_dyn.conf
	$(COMM_DYN_RUN) -n 4 ./$(BINNAME_AVERAGE) run_nonperiodic.conf FVM-HIVI comm_dyn_d1.conf

# Explicit opt-in: requires a GPU-aware MPI supporting one-sided device buffers.
run-onesided-device:
	$(RUN) -n 4 ./$(BINNAME_ONESIDED) run_comm_periodic.conf
	$(RUN) -n 4 ./$(BINNAME_ONESIDED) run_comm_corner.conf

run: run-average run-dyn-massflux run-dyn-hevi-massflux run-dyn-hivi-massflux run-dyn-heve-massflux run-dyn-se-massflux run-dyn-check run-comm-check run-comm-order run-comm-drain run-comm-unit run-comm-dyn-standalone run-unit run-dyn-split run-onesided

run-unit:
	SCALE_UNIT_TESTS="$(UNIT_TESTS)" $(RUN) -n 4 ./$(BINNAME) run.conf
	SCALE_UNIT_TESTS="$(UNIT_TESTS)" $(RUN) -n 4 ./$(BINNAME) run_nonperiodic.conf
	SCALE_UNIT_TESTS="$(UNIT_TESTS)" $(RUN) -n 4 ./$(BINNAME) run_periodic_x.conf
	SCALE_UNIT_TESTS="$(UNIT_TESTS)" $(RUN) -n 4 ./$(BINNAME) run_periodic_y.conf
ifneq ($(SCALE_ENABLE_OPENACC),T)
	SCALE_UNIT_TESTS="$(UNIT_TESTS)" $(RUN) -n 4 ./$(BINNAME) run_onesided.conf
endif

run-dyn-split:
	@for conf in $(TRACER_TEST_CONFS); do \
	  for scheme in $(TRACER_TEST_TYPES); do \
	    $(RUN) -n 4 ./$(BINNAME_TRACER) $$conf $$scheme || exit $$?; \
	  done; \
	done
# not in OpenACC builds: Open MPI does not support one-sided APIs with CUDA-aware UCX (see COMM_setup)
run-onesided:
ifneq ($(SCALE_ENABLE_OPENACC),T)
	$(RUN) -n 4 ./$(BINNAME_ONESIDED) run_comm_periodic.conf
	$(RUN) -n 4 ./$(BINNAME_ONESIDED) run_comm_corner.conf
	$(RUN) -n 2 ./$(BINNAME_ONESIDED) run_comm_empty_we.conf
	$(RUN) -n 1 ./$(BINNAME_ONESIDED) run_comm_empty_all.conf
	$(RUN) -n 2 ./$(BINNAME_ONESIDED) run_comm_2d.conf
	$(RUN) -n 4 ./$(BINNAME_ONESIDED) run_comm_corner_xy.conf
	$(RUN) -n 3 ./$(BINNAME_ONESIDED) run_comm_2d_edge.conf
	$(RUN) -n 3 ./$(BINNAME_ONESIDED) run_comm_3columns.conf
	$(RUN) -n 2 ./$(BINNAME_ONESIDED) run_comm_self_we.conf
endif

$(BINDIR)/$(BINNAME)  : $(BUILD_DIR)/$(BINNAME).o  $(patsubst %,$(BUILD_DIR)/%,$(OBJS)) $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/$(BINNAME).o  : $(BINNAME).f90  $(LIBS) $(patsubst %,$(BUILD_DIR)/%,$(OBJS))

$(BINDIR)/$(BINNAME_AVERAGE): $(BUILD_DIR)/test_atmos_dyn_average.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_atmos_dyn_average.o: test_atmos_dyn_average.f90 $(LIBS)

$(BINDIR)/$(BINNAME_MASSFLUX): $(BUILD_DIR)/test_atmos_dyn_massflux.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_atmos_dyn_massflux.o: test_atmos_dyn_massflux.f90 $(LIBS)

$(BINDIR)/$(BINNAME_HEVI_MF): $(BUILD_DIR)/test_atmos_dyn_hevi_massflux.o $(BUILD_DIR)/test_file_history_truncate.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_atmos_dyn_hevi_massflux.o: test_atmos_dyn_hevi_massflux.f90 $(BUILD_DIR)/test_file_history_truncate.o $(LIBS)

$(BINDIR)/$(BINNAME_CHECK): $(BUILD_DIR)/test_comm_check.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_comm_check.o: test_comm_check.f90 $(LIBS)

$(BUILD_DIR)/test_file_history_truncate.o: test_file_history_truncate.f90 $(LIBS)

$(BINDIR)/$(BINNAME_ONESIDED) : $(BUILD_DIR)/test_comm_onesided.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_comm_onesided.o: test_comm_onesided.f90 $(LIBS)

$(BINDIR)/$(BINNAME_ORDER) : $(BUILD_DIR)/test_comm_order.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_comm_order.o: test_comm_order.f90 $(LIBS)

$(BINDIR)/$(BINNAME_TRACER): $(BUILD_DIR)/test_atmos_dyn_split.o $(LIBS)
	$(LD) $(LDFLAGS) $(ADDITIONAL_FFLAGS) -o $@ $^ $(SCALE_NETCDF_LIBS) $(SCALE_MATHLIB_LIBS) $(SCALE_PAPI_LIBS) $(CONTRIB_LIBS)

$(BUILD_DIR)/test_atmos_dyn_split.o: test_atmos_dyn_split.f90 $(LIBS)

$(BUILD_DIR)/test_comm.o:             test_comm.f90
$(BUILD_DIR)/test_atmos_phy_mp_common.o: test_atmos_phy_mp_common.f90
$(BUILD_DIR)/test_atmos_phy_tb_smg.o: test_atmos_phy_tb_smg.f90
$(BUILD_DIR)/test_atmos_dyn.o:        test_atmos_dyn.f90

# the test objects use the modules of the library
$(patsubst %,$(BUILD_DIR)/%,$(OBJS)): $(LIBS)



allclean: distclean
	rm -f $(BINDIR)/$(BINNAME_AVERAGE) $(BINDIR)/$(BINNAME_CHECK) $(BINDIR)/$(BINNAME_MASSFLUX) $(BINDIR)/$(BINNAME_HEVI_MF)
	$(MAKE) -C $(DCUTILSDIR)      allclean
	$(MAKE) -C $(SCALELIBDIR)/src allclean
	rm -f $(BINDIR)/$(BINNAME) $(BINDIR)/$(BINNAME_ONESIDED) $(BINDIR)/$(BINNAME_ORDER) $(BINDIR)/$(BINNAME_TRACER)

distclean: clean
	rm -f $(BINDIR)/$(BINNAME_AVERAGE) $(BINDIR)/$(BINNAME_CHECK) $(BINDIR)/$(BINNAME_MASSFLUX) $(BINDIR)/$(BINNAME_HEVI_MF) $(BINDIR)/test_atmos_dyn_hevi_massflux_t8_*.dat $(BINDIR)/test_atmos_dyn_heve_massflux_t8_*.dat $(BINDIR)/test_atmos_dyn_hevi_centered_t8_*.dat $(BINDIR)/test_comm_check_*.log
	rm -f $(BUILD_DIR)/$(BINNAME)
	rm -f $(BINDIR)/$(BINNAME_TRACER) $(BINDIR)/$(BINNAME_ORDER) $(BINDIR)/test_comm_order_*.log $(BINDIR)/test_comm_drain_*.log
	rm -f LOG.pe000000

clean:
	rm -rf $(BUILD_DIR)/*.dSYM
	rm -f  $(BUILD_DIR)/*.*



.SUFFIXES:
.SUFFIXES: .o .f90

$(BUILD_DIR)/%.o : %.f90
	$(FC) $(FFLAGS) $(ADDITIONAL_FFLAGS) -DVERSION_MACRO=\"$(VERSION)\" -I$(BUILD_DIR) -I$(DCUTILSDIR) -I$(MODDIR) -I$(SCALELIBDIR)/include -I$(SCALERMDIR)/include $(CONTRIB_INCLUDE) $(SCALE_NETCDF_INCLUDE) $(MODDIROPT) $(BUILD_DIR) -o $@ -c $<

.PHONY : clean distclean allclean dcutils scalelib run run-unit run-dyn-split run-onesided run-average run-dyn-massflux run-dyn-hevi-massflux run-dyn-hivi-massflux run-dyn-heve-massflux run-dyn-se-massflux run-dyn-check run-comm-check run-comm-order run-comm-drain run-comm-unit run-comm-dyn run-comm-dyn-standalone run-onesided-device

include $(TOPDIR)/utils/make/Make_environments
