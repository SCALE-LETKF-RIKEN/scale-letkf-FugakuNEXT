!-------------------------------------------------------------------------------
!> The dynamical cores FVM-HEVI and FVM-HEVE (issue #3869): the momenta advected by the mass fluxes of the continuity
!! equation, the new variables of the large step.
!!
!! Arguments: the configuration file, and optionally a configuration file of the communication
!! (PARAM_COMM_CARTESC; it replaces the namelist in the first file), the mode of T8 ("write" or
!! "compare") or of T12 ("ref", "freeze=<commit>" or "freeze_r4=<commit>"; FVM-HIVI: "ref" or
!! "freeze_hv=<label>"), the scheme under test ("scheme=FVM-HEVI", the default, "scheme=FVM-HEVE",
!! "scheme=FVM-HEVI-SplitExplicit" or "scheme=FVM-HIVI") and ATMOS_DYN_FVM_FLUX_TYPE of the tests that do not
!! choose it ("ftype=<type>", CD4 if not given), in any order after the first.
!! The scheme under test runs T4, T5, T8, T9, T11, T13-T15 and T50; FVM-HEVE also T8, T9 and T11 with the FCT of RHOT
!! (FLAG_FCT_T), T8 also with RK7s6o and RK11s8o, T13 also for MOMZ, T16-T18 and in 2-D T38 (the
!! metric terms against their definition, issue #3805). All the schemes run T36 (the momentum fluxes of the history,
!! [ZXY]FLX_MOM[ZXY]: T36-0 the store and the conversion for the history, with T10; T36-a the wiring in the scheme, FVM-HIVI against FVM-HEVI;
!! T36-b the physical values rho u_i u_j of a uniform flow; T36-c3 the limited correction of the FCT of the
!! momenta (FVM-HEVE); T36-c4, c5 the state unchanged by the request, the values finite; T36-d the weights of the
!! short integrators RK4, RK3, RK3WS2002, not FVM-HEVI-SplitExplicit, FVM-HIVI in double precision only) and T37 (the
!! tendency history HIST_TEND: T37-a the routines on synthetic inputs, in every build; T37-b, only in a build with
!! -DHIST_TEND (make ADDITIONAL_FFLAGS=-DHIST_TEND), the closure of one direct short step (FVM-HEVI-SplitExplicit:
!! the slow terms and one fast step) and the terms against their definitions, and that last = .false. puts nothing). T7 (FVM-HEVE
!! and FVM-HEVI in turn) and T10 (independent of the scheme) run with scheme=FVM-HEVI; T12 with either. The argument
!! "hevi2heve" runs only T19 (one-off). The argument "reject=<integrator>:<flag>" (RK7s6o or RK11s8o; FCT_T or
!! FCT_MOMENTUM) runs only ATMOS_DYN with that integrator and that FCT of the dynamics, which must stop with the
!! diagnostic of the integrator (run-dyn-check: the stages of these integrators are not time steps that the FCT can
!! limit).
!! FVM-HEVE integrates the new variables, also with the FCT of the momenta.
!! The grid is KMAX = 10, IMAX = 10, JMAX = 2, IBLOCK = 5, JBLOCK = 1 unless the configuration file
!! gives PARAM_ATMOS_GRID_CARTESC_INDEX (also KMAX = 2 and 3 and IHALO = JHALO = 3, run_dyn_heve_*.conf). All the fields
!! are functions of the global index, also in the halos and the corners of the domain, and periodic in the global
!! domain (bitwise in the halos across the periodic boundaries).
!! The dynamics is set up through ATMOS_DYN_setup and released by ATMOS_DYN_finalize for each run.
!! With FVM-HEVI the tests other than T10 run only in double precision: the unit tests are built with SCALE_DEBUG=T,
!! where the check of the equation of HEVI (check_equation_nv, relative tolerance 1e-6) is below the rounding error of
!! single precision (as in test_atmos_dyn.f90); FVM-HEVE has no such check, and its tests run in both precisions
!! (T7 and T16, which run FVM-HEVI, and T12 in double precision only). In single precision the tolerances of T4 (30), T11 (30),
!! T13 (16) and T15 (300) are smaller, the changes required of a step are 10 times the tolerance (chg_min), the heating
!! of T11 is 100 times larger, and T4 MOMX is skipped in 2-D (its change is about 10 units of epsilon).
!! With KMAX = 2 ATMOS_DYN runs with the numerical filter too (issue #3871).
!! The tests are run on all the configurations (one or four processes, periodic or not). The tolerances are in
!! units of epsilon times a fixed scale of each variable (printed).
!! FVM-HEVI-SplitExplicit (scheme=FVM-HEVI-SplitExplicit): it integrates the new variables (the direct calls of the
!! slow terms and of the fast step, se_slow and se_fast, convert to and from them; se_fast calls the slow terms of a
!! first stage on its DENS0 and RHOT0 before the fast step, for the potential temperature of the stage of the scheme;
!! the replay of T30 gives it the state of each stage). The slow terms of every stage compute the flux of Theta, the
!! mass flux of the time n times the potential temperature of the stage (issue #3894).
!! It runs T26 (the potential temperature of the time n of the slow terms, and the averages of USE_AVERAGE: they
!! differ from the state, with one short step they are the state within 4 epsilon of the scale), T9 (F1, F2a, F2b independent of IBLOCK and JBLOCK), T11 (the large EULER, RK2
!! and RK3: in the periodic layouts the total Theta changes by dtl times the total heating, as the final state is
!! the time n plus the deviations), T7 (setup again, also after a direct call), T8 (large EULER, RK2, RK3WS2002, files
!! test_atmos_dyn_se_massflux_t8_*.dat), T30 (the large step replayed with se_slow and se_fast against ATMOS_DYN with
!! the large EULER, RK2 and RK3WS2002, the states and the averages; tolerance 100; controls: the slow terms of stage 2
!! from the time n, the last short step of each stage without the divergence damping, the averages over all the
!! stages, the mean flux of the previous stage in place of that of the time n (the flux of Theta reads it on all the
!! faces) and the potential temperature of the time n in place of that of the stage (asserted in double precision
!! only); T30h, the same with a physics tendency of RHOT varying in the horizontal, also with the control of the
!! physics tendency of RHOT omitted from the fast step), T47 (issue #3986: the divergence damping of one fast step,
!! by the change of dTheta over the step applied after its update, with the gradient along the coordinate surface,
!! against its definition, the damping alone (by a physics tendency of RHOT) and with the pressure gradient, which
!! the gradient of the test reproduces: tolerance 100; controls: q of the opposite sign, the gradient at constant z
!! with the metric terms, the factor (dx/m)**2 inside the gradient, GSQRT of the cells inside the difference, q from
!! the frozen tendency, the halo of dTheta not exchanged, the difference of the opposite sign; bitwise: the damping
!! changes only dX and dY, no vertical term on a flat grid), T49 (issues #3986 and #4021, one process, KMAX >= 4:
!! over a ridge of slope 0.3 with dz = 20 m and dx = 1 km, X = 22.5, the damping-induced change of the velocity of one fast
!! step of a cold start with a uniform flow of 10 m/s at c dt / dx = 0.5, 0.25 and 0.17 below 1E-2 X V (measured
!! at most 0.61 m/s), with the controls of q from the frozen tendency (4.6 to 110 m/s); 80 repeated steps at
!! c dt / dx = 0.075 do not grow (5E-3 to 8E-3), control: the gradient at constant z grows beyond 1E3), T48
!! (issue #3986, periodic jobs: the checkerboard modes of the fast step with the damping follow the recurrence of their amplitude
!! within 7.1, tolerance 1000, and decay or grow as the theory: (s, Cd) = (0.76, 0.05) 1.9e-3, (0.76, 0.1) 1.5e7,
!! (0.1, 0.25) 42, in 2-D (0.85, 0.05) 0.145, (0.85, 0.1) 2.1e4; the mode (-1)**(i+j+k) on dz = 10 c dts decays to
!! 1.8e-4 with Cd = 0.05 and grows to 5.8e6 with 0.1), T26-b (the fast step after the slow terms of a
!! later stage uses the potential temperature of that stage: measured 5e-3, tolerance 30, controls >= 2e9), T44 (the
!! slow term of Theta of a later stage against its definition with CD2, UD1 and the flux type of the job: measured
!! 4.6, tolerance 16; controls with the potential temperature of the time n and with the mass flux of the stage
!! >= 5e9), T42 (a uniform potential temperature stays uniform with RK2 and RK3WS2002: 1.7, tolerance 16; control: the
!! mean flux of the previous stage, >= 3e13), T45 (one process: the history flux of rho*theta closes the change of
!! RHOT: 1.1, tolerance 16; control: the slow flux of the first stage, >= 7.8e7), T46 (issue #3986, KMAX >= 3: the
!! numerical diffusion computed at the first stage with the whole large time step as the time increment of its
!! coefficient and fixed in all the stages; (a) the replay of T30 with the fluxes of the filter of the time n with dtl
!! against ATMOS_DYN with the large EULER, RK2 and RK3WS2002: measured at most 2.2 (single precision 2.6), tolerance 100;
!! control: the increment of the first stage (the scheme before the fix), >= 1.0e8 times 1e3 TOL30 (>= 2.0e2 times
!! TOL30 in single precision); (b) the increment of the state by the filter with RK2 and RK3WS2002 over that with EULER:
!! measured 0.989 to 1.011 in both precisions, tolerance 1 +- 0.25 (in single precision DENS and RHOT, 5.0e2 to
!! 7.8e2 epsilon times the scale, are below the guard 1e3 and only printed); the library before the fix gave 2.0 and
!! 3.0 and failed (a) and its control) and, in run-dyn-check,
!! "reject=se_pott0": the fast step without the slow terms of a first stage stops. T26 also compares the averages
!! with EVAL_TYPE_NUMFILTER = 'FILTER' (a copy of the configuration file with the namelist of the large step, read
!! by the setup). T27 (issue #3514: the ghost pressure of the fast step against its term computed by the test;
!! measured 1.8e-3, the term 8e10 or more) and, in 2-D, T28 (issue #3805: the metric terms of the 2-D slow terms
!! against their definition; measured 5.5), which replace the checks of test_atmos_dyn.f90. T4 and T13 run with the
!! slow terms (T4 at the first stage: measured 0.34; T13 at a later stage with a mass flux given from another state,
!! read by the momenta only at the held faces: measured 0.32, with the control that the oracle with that mass flux
!! differs by 2e13),
!! and T29 compares one large EULER step of one substep with one short step of FVM-HEVI (double precision) and
!! FVM-HEVE: MOMX and MOMY within 1.2 for every type of the fluxes, DENS and RHOT O(dt^2), MOMZ O(dt^3) from
!! FVM-HEVI.
!! The frozen references of develop (argument "ref", test_se_ref; one process, run_dyn_hevi_ref_1x1.conf and
!! run_dyn_hevi_massflux_2d_1.conf, double precision only), read fail-closed from test_atmos_dyn_se_ref_{3d,2d}_dp.txt,
!! written by the library of develop a47928ab5 with "freeze=a47928ab5" (which refuses another commit and an existing
!! file), are compared with the scheme (measured 3-D, 2-D: F1 0.021, 0.013; F2a 3.0, 1.1; F2b 12.4, 12.4; F3 2.7,
!! 1.7); F4, ATMOS_DYN with the large RK2 and flow, is the self-reference of the scheme
!! in test_atmos_dyn_se_ref4_{3d,2d}_dp.txt, written by "freeze_r4=<commit>" (F4 written again for issues #3894 and
!! #3986, the numerical diffusion with the large time step: then byte-identical to F4 of develop with half the
!! coefficient ND_COEF; F4 and F5 written again for the divergence damping of issue #3986: run with
!! DIVDMP_COEF = 0, both are byte-identical to the records before; written again for the post form of the damping
!! with its gradient along the coordinate surface, and for issue #3971, the mirror of w at the model top in the
!! vertical numerical filter of MOMZ; F5 written again for issue #4111, the pressure change by the tracer tendencies
!! in the large step: F4 byte-identical; before, F5 of the new library with ND_COEF = 0 and the term compensated was
!! compared with that of develop: the states equal, RHOT and its average 1.3E2 and 3.4E2 epsilon times the scale),
!! with F5, the self-reference of F3 with
!! USE_AVERAGE and EVAL_TYPE_NUMFILTER = "FILTER" (the increments of the states and of the averages; when it was
!! written, it was compared with the present form in the same binary: 1.7 epsilon times the scale; controls: ND_COEF
!! times 1 + 2^-20, at least 5.2 times the tolerance, in 2-D not MOMX and its average, 2.7 and 0.7; the averages
!! differ from the states and the run without the filter from the record, both beyond 1E3 times it). The inputs are
!! those of T12 (set_fields_t12), the deviations from the time n and the slow tendencies (se_fields); every field is
!! compared on the points stored with it in the file (se_range: the points that develop writes and that are
!! meaningful), within SETOL times epsilon times the scale (se_scales):
!!      - F1: one direct call of the fast step (se_fast): the five deviations, the mass fluxes and the fluxes of RHOT
!!        of the deviations;
!!      - F2a: the slow terms at the first stage (se_slow), the stage at the time n with flow: the slow tendencies of
!!        DENS and RHOT, the mass fluxes and the fluxes of RHOT;
!!      - F2b: the slow terms at a later stage with the momenta of the stage zero (the advection and the Coriolis force
!!        vanish): the slow tendencies of the three momenta;
!!      - F3: ATMOS_DYN, the large EULER with four short steps, at rest at the time n, the numerical filter, the
!!        offsets of the lateral mass flux, QV and the physics tendencies of all the variables: the increments.
!!      - F3z (issue #3986): F3 without the divergence damping (DIVDMP_COEF = 0), in
!!        test_atmos_dyn_se_ref3z_{3d,2d}_dp.txt, written by the library of develop fd9aa035f with
!!        "freeze_f3z=<commit>" (status new), QV compared; controls dt, wdamp_coef and the heating as F3.
!!      F1 and F2b (with the divergence damping of develop) run the scheme without the damping (cd_ = 0) and add the
!!      damping of develop from its definition as a tendency (se_old_ddiv: to the physics tendencies of the fast step,
!!      to the slow tendencies returned); without it they differ by 7E8 (F1) and 7E11 (F2b) times epsilon times the
!!      scale; their controls of DDIV act through se_old_ddiv. F3 (with the divergence damping of develop) is read but
!!      no longer compared since the damping of issue #3986 (F3z and T30h cover it). The fast step of T26, T9 and T7
!!      (se_fields "live") runs with the damping of the library.
!!      QV of F3 and F4 (ATMOS_DYN, with FLAG_FCT_TRACER along the stream) is not compared with the records, nor in the
!!      controls (ref_fct_skip, as QV of R2 and R4 of T12: the limiter was changed by issue #3889).
!!      Controls (se_ctl): each input times 1 + 2^-20 moves the fields named there beyond the tolerance; the smallest
!!      margins (difference / tolerance) measured with develop a47928ab5 (3-D, 2-D): F1 dt 9.0E3, 1.5E3, RT2P 4.3E3,
!!      2.5E3, PHI(KS-1,KE+1) 3.2E2, 4.1E2, wdamp_coef 7.0E2, 6.4E2, DDIV 1.1E4, 1.3E4, the slow tendencies 27, 20, the
!!      physics tendencies 37, 35; F2a num_diff(DENS) 2.2E2, 2.1E2, the held mass fluxes 3.8E7, 1.4E7, num_diff(RHOT)
!!      1.8E2, 1.8E2; F2b DPRES0 1.7E8, 1.4E8, PHI(KS-1,KE+1) 7.5E7, 6.8E7, REF_dens 1.0E9, wdamp_coef, MOMZ0 1.4E6,
!!      DDIV and dt 6.6E5, num_diff of the momenta 7.1E2, 5.1E2; F3 dt 1.2E4, 2.3E3, wdamp_coef 2.0E4, 2.5E4, the
!!      heating 38, 47. With KMAX = 2 (run_dyn_heve_k2_1x1.conf "write", run_dyn_heve_k2.conf "compare"): the
!!      tridiagonal solvers with one row, issue #3871.
!! FVM-HIVI (scheme=FVM-HIVI): it integrates the new variables and advects the momenta by the mass fluxes. Without
!! "ref" it runs (both precisions): the check of the preconditioner (test_hivi_precond; the public test entry
!! ATMOS_DYN_Tstep_short_fvm_hivi_test_precond: measured at most 1.6 of 6), T5, T7 (test_hivi_t7: the setup again;
!! double precision only, as it runs FVM-HEVI), T9, T14, T11,
!! the cell-wise budgets of D and Theta of one short step (test_hivi_budget), T32 (test_hivi_t32: ATMOS_DYN_Tinteg_short
!! with RK4 and RK3 against its replay with direct short steps, with the controls of the wiring of the stages; it checks
!! the wiring of the integrator only, both sides call the same short step; K and tau from the frozen references of
!! develop, hv_read_k; double precision only: in single precision the solves are at the floor) and, with
!! "write"/"compare", T8 with the solver tolerance (test_hivi_t8, files test_atmos_dyn_hivi_massflux_t8_*.dat, K
!! from the pair of FVM-HIVI of the written run, with the control EPSILON x 1000). Also with KMAX = 2 and 3
!! (run_dyn_heve_k{2,3}_1x1.conf "write", run_dyn_heve_k{2,3}.conf "compare", run_dyn_heve_k{2,3}_periodic.conf and
!! run_dyn_heve_k2_2d.conf; issue #3972).
!! The checks of FVM-HIVI against FVM-HEVE with flow in test_atmos_dyn.f90 (T33 check_hivi_heve, check_hivi_column,
!! check_hivi_bnd_heve) run in double precision only: in single precision their tolerance leaves their controls below
!! 1E3 times it (see check_hivi_heve). The Coriolis force with flow is seen by H3 (double precision only) and, in
!! single precision, by none of these.
!! The frozen references of FVM-HIVI (argument "ref", test_hivi_ref; one process,
!! run_dyn_hevi_ref_1x1.conf and run_dyn_hevi_massflux_2d_1.conf, double precision only), read fail-closed from
!! test_atmos_dyn_hivi_ref_{3d,2d}_dp.txt (H1-H2) and test_atmos_dyn_hivi_ref3_{3d,2d}_dp.txt (H3), were written by
!! "freeze_hv=HV_SOURCE" with the library whose scalelib/src has the git tree HV_SOURCE (issue #3904; they supersede
!! those of develop ac2ab6258 and f62fd5cb8, written by the scheme before issue #3904), to be written again only for a
!! reviewed change of the results. The scheme they record is validated by the oracles of test_atmos_dyn.f90. The
!! inputs are those of T12 (set_fields_t12) and the vertical grid (hv_fields, hv_grid); the cases are form-independent:
!!      - H1: one direct call of the short step at rest at the stage (the momenta of the time n are not zero, and the
!!        time n differs from the stage in all the variables), with the full metric, map factors, num_diff (enlarged),
!!        the dampings, the Coriolis force, the held mass fluxes and the tendencies;
!!      - H1b: H1 without the metric on a stretched grid with a lowest layer of 20 m, at dt = 1, 3 and 6 s, and at
!!        dt = 1 s with a uniform reference state;
!!      H1 and H1b were written with the Rayleigh damping of MOMZ of the time n (before issue #4112): the test gives
!!        that damping as the tendency of MOMZ with wdamp_coef = 0 (old_wdamp_push, after the control of wdamp_coef,
!!        which scales it); without it they differ by 1E5 to 2E10 times the tolerance. H2 (EULER) and H3 (no MOMZ)
!!        do not see the change;
!!      - H2: ATMOS_DYN with the Euler integrators and one short step, at rest at the time n, the numerical filter, the
!!        offsets of the lateral mass flux, QV and the tendencies of all the variables. Its QV (ATMOS_DYN, with
!!        FLAG_FCT_TRACER along the stream) is not compared with the records, nor in the controls (ref_fct_skip, as QV
!!        of R2 and R4 of T12: the limiter was changed by issue #3889); the default and the tight run are compared in it.
!!      The fields (the increments of the five variables and QV, the mass fluxes and the fluxes of RHOT) are stored on
!!      the points of hv_range with the default EPSILON of the linear solver and with 1E-13 (the tight record), with
!!      the statistics of both solves (iterations, true relative residual tres, floor rho, and whether the solve is in
!!      the scope of the per-solve criteria, 50 rho < EPSILON) and per field the factor K = 10 max|default - tight| /
!!      ( tres inc ) of the pair (inc: the largest value of the default record). The comparisons use the solver
!!      tolerance K tau inc + 100 epsilon scale, tau = 2 tres of the record compared with (K and tau are never measured
!!      on the run under test). FVM-HIVI is compared with both records (the same iterations within 1 for the solves
!!      in the scope), also the default against the tight run. The controls (hv_ctl, each input times 1 + 2^-20 with
!!      EPSILON = 1E-13, FVM-HIVI) move their fields beyond the tolerance of the tight record (smallest margins at the
!!      writing, 3-D and 2-D: num_diff(RHOT) 22, 11, num_diff(DENS) 57, 41, the heating 12, 9.2, the heating of H2
!!      8.6, 8.7, the others 1.9E3 or more; on develop num_diff 28, 26, the heating 20, 22 and of H2 27, 22), and that
!!      of DENS of the time n (which enters the update and the entropy correction of the mass flux, zero at rest at the
!!      stage) leaves the other fields bitwise. Since issue #3904 the momenta and RHOT of the time n are the base state
!!      of the implicit terms and move all the fields.
!!      - H3 (test_atmos_dyn_hivi_ref3_{3d,2d}_dp.txt, the same format and jobs): the
!!        self-reference of FVM-HIVI with flow, one direct call of the short step on the shear flow of
!!        hv_fields_live(7) (u(z), v(z), D(z), Theta(x,y,z), flat, map factors 1, the Coriolis force, the time n
!!        not the stage; the advection of the momenta is zero), K from its own pair. It is compared as H1-H2 (the
!!        iterations within 1). Its inputs are computed with libm: where their checksums differ from those of the
!!        file (another compiler or its options), their sums (inputsum) must agree within HV_INTOL = 1E-10 of the
!!        sum of |x|, and the comparison continues. Its controls (EPSILON = 1E-13): the Coriolis parameter, MOMX, MOMY
!!        and RHOT of the stage and MOMX, MOMY of the time n (in 2-D MOMX of the time n leaves the other fields
!!        bitwise), each times 1 + 2^-20, measured at least 13 times the tolerance in the fields named (in 2-D the
!!        control MOMX 2.4 times it in MOMZ and the vertical fluxes); EPSILON times 1000 differs from the default
!!        record beyond the tolerance in DENS, MOMZ and RHOT (measured 7.5 times it or more; in 2-D in MOMZ only).
!!        Double precision only: in single precision the control of the Coriolis parameter does not change the result.
!! (T4) A uniform velocity (U in x, or V in y) is kept: with no pressure gradient, Coriolis force, divergence
!!      damping or numerical diffusion of the momenta, and the numerical diffusion of the density and the
!!      offset of the held mass fluxes on, VOL_UYZ (MOMX_RK - MOMX0) = - dt U (div_i + div_i+1) / 2 on all
!!      the updated cells, where div is the divergence of the mass fluxes of the continuity equation (X and Y
!!      returned in mflx_hi, the held ones included, and the explicit vertical one); likewise for MOMY.
!!      Tolerance 1e3, the scale is the largest VOL_UYZ |MOMX| (VOL_XVZ |MOMY|). The mass fluxes at IE+1 (JE+1)
!!      are those of the neighbour process: the returned ones are exchanged (FILL_BND = .false.); the held
!!      mass fluxes of the neighbour in the halo toward it (X(IS-1|IE, JE+1), Y(IE+1, JS-1|JE)) are those given,
!!      which are functions of the global index.
!! (T5) The exchange of the velocities: after two calls of the short step, the second with other velocities,
!!      VELX (3-D) and VELY are the velocities of the second state on the inner rows (columns) up to i = IA
!!      (j = JA), given by the neighbour process or at the lateral boundaries (tolerance 16; the scale is the
!!      largest velocity). Without the FCT of the momenta: with it, VELX and VELY hold the velocities of the
!!      state at the beginning of the step after the call.
!! (T7) The setup again: FVM-HEVE, FVM-HEVI twice and FVM-HEVE again, through ATMOS_DYN_finalize and ATMOS_DYN_setup,
!!      one call of ATMOS_DYN (RK4) each: the selection of the new variables at each setup; the results of the same
!!      scheme are the same bitwise, and the number of the persistent variables of the grid is the same at each setup
!!      of the scheme; FVM-HEVI and FVM-HEVE register the same.
!! (T8) Decomposition: ATMOS_DYN with RK4 and with RK3 (three short steps), the numerical filter, the offsets of
!!      the lateral mass flux, the scheme under test (FVM-HEVE also RK4 with the FCT of RHOT, RK4 with the FCT of the
!!      momenta and of RHOT on the velocities with jumps (set_jumps), with the control that the limiter is active in
!!      each region (limiter_regions, as T9), and RK7s6o and RK11s8o, which combine the held mass fluxes of the
!!      neighbour in the halo as the neighbour combines its own). "write"
!!      (one process): the inner values are gathered and written to
!!      test_atmos_dyn_{hevi,heve}_massflux_t8_<PRC_PERIODIC_X><PRC_PERIODIC_Y>.dat; "compare" (e.g. 2x2
!!      processes, the same global domain and periodicity): the values equal those written bitwise (tolerance 0;
!!      the scale is the largest value written of the variable): the same operations in the same order give the
!!      values at the process seams, including the held faces of the lateral boundaries.
!! (T9) The results of a short step do not depend on IBLOCK and JBLOCK (tolerance 4; FVM-HEVE also with the FCT of
!!      RHOT, and with the FCT of the momenta and of RHOT on the velocities with jumps of set_jumps, including
!!      IBLOCK = JBLOCK = 1 on the non-periodic layouts). With the FCT of the momenta, the limiter must be active
!!      (limiter_regions): in at least T9FRAC of the updated cells of the momenta of each region (the cells next to the
!!      process seams, next to the lateral boundaries and the held faces, MOMZ at KS and KE-1, the rest; the regions
!!      that must have cells follow from the configuration) the result differs from that without the FCT and from
!!      that of UD1 without the FCT beyond T20TOL (measured at least 0.875).
!! (T10) The conversions of the new variables of the large step (issue #3869 stage 5; scale_atmos_dyn_fvm_metric_massflux
!!      called directly), also in single precision: the coefficients are those computed
!!      locally on all the points within 4 epsilon relative (an optimizing compiler may evaluate them differently;
!!      their halos, exchanged at the setup, are consistent); the forward conversion is
!!      one multiplication on all the points, the views one division by the same coefficient; the round trip
!!      (forward conversion, exchange, views) is within 1 ulp
!!      on the ranges of the views; after a change of the new variables on the inner cells and their exchange, a
!!      view in a halo toward a neighbour process equals the view of the neighbour bitwise; the points outside the
!!      ranges of the views (the halos at the lateral boundaries of the domain, the held faces MOMX(IE) and MOMY(JE)
!!      there, the levels outside) are not changed bitwise; the conversions of the tendencies and of the fluxes
!!      (present form <-> [kg/s], round trip within 1 ulp) on their ranges only; the view of DENS alone and the
!!      four other views (as written by the large step) equal the views bitwise; the numerical filter with GSQRT
!!      (ATMOS_DYN_fvm_numfilter_flux, second- and fourth-order, with and without ND_USE_RS) writes num_diff
!!      integrated over the faces: the values of the present form (the same filter without GSQRT) times the
!!      coefficients of the short step (numdiff_to_area) bitwise (in OpenACC builds within 2 epsilon), on the
!!      inner points and the halos (at the lateral boundaries: the nearest inner point times the coefficient of
!!      the halo, as the present form filled and converted there), except the corners of the halo between a
!!      lateral boundary and a neighbour process, which it does not write (they hold the exchanged values of the
!!      neighbour), the last column (row) of the halo
!!      toward a neighbour of the fluxes of MOMX (MOMY) at the faces of FDX (FDY), and i other than IS in 2-D;
!!      1000 round trips on a uniform grid (500 m cells), each after a change of the views by a relative 1e-6, change
!!      the total of each variable times its coefficient (summed in double precision) by at most 50 epsilon of the
!!      total of its absolute values (the back conversion by a multiplication by the stored reciprocals biases each
!!      trip by about c fl(1/c) - 1: the total of DENS changed by -190 epsilon in single and +264 in double
!!      precision; with the division at most 10 in single and 1.1 in double precision, gfortran 11.4 DEBUG); the
!!      numerical diffusion of the tracers with GSQRT (ATMOS_DYN_fvm_numfilter_flux_q, check_numfilter_flux_q) is that
!!      of the routine on a metric with unit factors times GSQRT(I_XYW) CDX CDY / (m1 m2) (z), GSQRT(I_UYZ) CDZ CDY / m2
!!      (x) and GSQRT(I_XVZ) CDZ CDX / m1 (y), on cells of widths varying by 20 % (the halos at the lateral boundaries
!!      1.5 times as wide), on all the points including the halos, within 6 epsilon of the largest value of each
!!      direction (measured 1.6 in double and single precision); controls (beyond 100 times it): z without GSQRT, each direction without the area, and the halos at
!!      the lateral boundaries filled with the inner values.
!! With the new variables (FVM-HEVI and FVM-HEVE integrate them), the direct calls of the short step (T4, T5, T9, T12-T15) give the short step the new variables (converted on all the points from the present ones, also the
!! tendencies, the references, the factor of the pressure, the mass flux and num_diff, numdiff_to_area) and convert
!! its outputs back.
!! (T11) Invariants of ATMOS_DYN (RK4 and RK3; FVM-HEVE also RK4 with the FCT of RHOT, and RK4 with the FCT of the
!!      momenta and of RHOT and RK3 with the FCT of the momenta on the velocities with jumps, with the control that the
!!      limiter is active in each region (limiter_regions, as T9)): all the results are finite; the values in the halos at the lateral boundaries and
!!      MOMX (MOMY) at the boundary faces IE (JE) are those of the initial state bitwise (they are never written by the
!!      views of the new variables); in the directions that are periodic in both x (or 2-D) and y, the total mass
!!      (sum of VOL_XYZ DENS over the inner cells) is kept and the total Theta (sum of VOL_XYZ RHOT) changes by dtl
!!      times the total of the tendency of RHOT given (a heating with a non-zero total), within 1e3 epsilon of the
!!      total (measured: mass 0.96, Theta 1.7; the change of Theta by the heating 2.5e10).
!! (T12) Frozen references (argument "ref"; one process, run_dyn_hevi_ref_1x1.conf: KMAX = 10, IMAX = 8, JMAX = 4,
!!      non-periodic, and the 2-D run_dyn_hevi_massflux_2d_1.conf; double precision only), read fail-closed from the
!!      committed files test_atmos_dyn_hevi_ref_{3d,2d}_dp.txt (R1-R3) and test_atmos_dyn_hevi_ref4_{3d,2d}_dp.txt (R4):
!!      a missing file, or a header that does not match the precision, the grid, the cases, the fields or the
!!      checksums of the inputs, aborts the test. The inputs (set_fields_t12) are exactly representable and computed
!!      without libm (except PHI and REF_pres, which the checksums check); the libm of the pressure of the large step
!!      remains in R2 and R4.
!!      - R1: the rest state (no momenta at the stage), one direct call of the short step with the full metric, map
!!        factors, num_diff of all the variables, the divergence damping, the Coriolis force, the held mass fluxes and
!!        the physics tendencies, DPRES0 at the levels KS-1 and KE+1 offset (issue #3514), RT2P varying in k and
!!        REF_rhot /= RHOT: the five variables and the three mass fluxes;
!!      - R2: ATMOS_DYN at rest with EULER and one short step (dtl = dts), the numerical filter, the offsets of the
!!        lateral mass flux and QV: the five variables and QV;
!!      - R3: the configuration of T2 (the momentum form equals the velocity form algebraically), one direct call of
!!        the short step with momenta and the Coriolis force: the five variables;
!!      - R4: ATMOS_DYN (RK4) with the full metric, momenta and the numerical filter: the five variables and QV.
!!      R1-R3 are the results of the old FVM-HEVI (the momentum form) of develop 0fd179166, written at the commit that
!!      added T12 (the mode that wrote them was removed with the old FVM-HEVI: the files cannot be regenerated);
!!      R4 is the self-reference of the mass-flux scheme (FVM-HEVI-MASSFLUX of 0fd179166, now FVM-HEVI), written again
!!      only by "freeze_r4=<commit>" for a reviewed change of the results (the R4 files of FVM-HEVI and FVM-HEVE were
!!      written again when the views became a division by the coefficients, which changed R4 by at most 1.78 epsilon
!!      times the scale, QV of FVM-HEVI in 3-D, and for issue #3971, the mirror of w at the model top in the vertical
!!      numerical filter of MOMZ, and for issue #3999, the divergence damping of RK4 by 2/3: it is the same per short
!!      step with every short time integrator, and for issue #4112, the Rayleigh damping of MOMZ of the stage, which
!!      moved R4 by 7.5E10 to 4.5E12 epsilon times the scale, 1E-3 to 7E-3 of the largest increment of each field,
!!      MOMZ the most; written with gfortran 15.2, bitwise with ifx). FVM-HEVI is compared with all of them.
!!      R1 and R3 (and R5 and R6 of FVM-HEVE, which do not see it), direct short steps of develop, were written with the
!!      Rayleigh damping of MOMZ of the time n: the test gives that damping as the tendency of MOMZ with
!!      wdamp_coef = 0 (old_wdamp_push; without it R1 and R3 differ by 1.2E10 to 1.8E10 times the tolerance in MOMZ).
!!      FVM-HEVE (scheme=FVM-HEVE): R1-R3 and the cases R5 and R6 below, in test_atmos_dyn_heve_ref_{3d,2d}_dp.txt,
!!      are the results of FVM-HEVE (the momentum form) of develop 636128005, written at the commit that added them
!!      (never written again); R4 in test_atmos_dyn_heve_ref4_{3d,2d}_dp.txt is the self-reference of FVM-HEVE in the
!!      new variables, written by "freeze_r4=<commit>" (written again for issues #3999 and #4112, as R4 of FVM-HEVI;
!!      #4112 moved it by 8.4E10 to 6.8E12 epsilon times the scale). FVM-HEVE is
!!      compared with all of them (measured: the largest
!!      distance 15.2, MOMX of R1 in 3-D, as FVM-HEVI; the former FVM-HEVE, removed, was bitwise with the compiler
!!      and the options that wrote them); a direct short step gives the density, RHOT, the mass fluxes
!!      and the fluxes of RHOT independently of the form of the advection of the momenta, so these fields are
!!      compared with flow and the full metric:
!!      - R5: the full fields with momenta (those of R4), one direct call of the short step: DENS, RHOT, the three
!!        mass fluxes (the vertical one is the total) and the three fluxes of RHOT (in 2-D without those in x);
!!      - R6: R5 with the FCT of RHOT (FLAG_FCT_T) and a potential temperature with jumps of 4 or 8 K every two
!!        cells in each direction: RHOT and the fluxes of RHOT. Controls (the limiter must be active): RHOT of R6
!!        differs beyond the tolerance from that of the same step without FCT, and from that of the same step with
!!        ATMOS_DYN_FVM_FLUX_TYPE = UD1 and without FCT (the low-order update), on at least T12FRAC (10 %) of the
!!        inner cells each (measured at 636128005: 97 % and 100 % in 3-D, 61 % and 100 % in 2-D). The fluxes of
!!        RHOT returned are those of the high-order scheme, also with FCT.
!!      The increments from the state at the beginning of the step are compared (the mass fluxes of R1 and the mass
!!      fluxes and the fluxes of RHOT of R5 and R6 as values), within T12TOL times epsilon times a fixed scale of
!!      each field (max|DENS|, max|RHOT|, max|QV|, max|DENS| times 10 m/s for the momenta and the mass fluxes, and
!!      max|RHOT| times 10 m/s for the fluxes of RHOT). The perturbation control: the scheme under test with the time
!!      steps times 1 + 2^-20 (in R1, R5 and R6 also num_diff of the density and the mass fluxes given, on which the
!!      lateral mass fluxes depend instead of the time step) must differ from the reference beyond the tolerance in
!!      every field.
!!      QV of R2 and R4 (ATMOS_DYN, with FLAG_FCT_TRACER along the stream) and RHOT of R6 are not compared with the
!!      records, nor in the perturbation control (ref_fct_skip): the limiter of the FCT along the stream was changed by
!!      issue #3889 after the references were frozen; it is checked by T24(c), T40 and T25. R6 then compares only the
!!      fluxes of RHOT (those of the high-order scheme) with the record, and its FCT by the two controls above.
!! (T13) The oracle of the advection of the momenta (in the directions periodic in both x (or 2-D) and y): two
!!      direct calls of the short step with the momenta of the stage and without them, otherwise the same (flat
!!      terrain, no Coriolis force, uniform map factors 1.25 and 0.8, so that there is no metric term, GSQRT
!!      varying, no numerical diffusion, divergence damping or Rayleigh damping (issue #4112); the density of the stage varies by 20 % and the
!!      velocities change their signs, and so do the mass fluxes through the faces), for the fluxes CD2 and UD1
!!      (ATMOS_DYN_FVM_FLUX_TYPE): the difference of MOMX and MOMY equals dts times the advection computed with
!!      plain loops in the present variables from the definition (the mean of the mass fluxes [kg/s] through the
!!      two faces of the cells of DENS spanned by the face of the cell of the momentum, times the velocity at the
!!      face: the mean of the two (CD2) or the upwind one by the sign of that mass flux (UD1); the velocity is
!!      the momentum times the volume of its cell divided by the mass of the cell, the mean of the masses of the
!!      two cells of DENS; in 2-D the cell of MOMX is that of DENS). Tolerance 50 (measured at most 4.0, MOMY of
!!      CD2 in 3-D; the velocity with the mean density instead of the mean mass gives 2.7e11), the scale is the
!!      largest momentum at the beginning of the step; the change by the advection is more than 1e6, and the
!!      results of CD2 and UD1 differ by more than 1e3 times the tolerance (measured 1.1e12 or more). The vertical
!!      momentum is left to R3, R4 and test_atmos_dyn_massflux, the terrain to T4 and R4.
!!      FVM-HEVE (the explicit core): also MOMZ, whose difference is dts times its advection on the levels whose two
!!      faces in z are inner faces (KS+1 to KE-2; KMAX >= 4): the mass fluxes through the faces of the cell of MOMZ
!!      are the means of those at k and k+1 (in z, of those through the faces k-1 and k, k and k+1) and the velocity
!!      is the momentum times the volume of its cell divided by the mean of the masses of the cells at k and k+1; the
!!      scale is the largest of the three momenta.
!! (T14) The Euler short time integrator (ATMOS_DYN_Tinteg_short_euler, whose variables are both its input and
!!      its output) equals one direct call of the short step with the inputs separate from the outputs, from the
!!      same state (the stage is the state at the beginning of the step), bitwise (tolerance 0) in the five
!!      variables, the mass fluxes and the fluxes of RHOT on the inner points (issue #3382).
!! (T15) One short step does not depend on the point of the linearization of the pressure (issue #3514): run A
!!      with the fields of set_fields (REF_rhot differs from RHOT of the stage, RT2P varies in k, i and j, J13G and
!!      J23G nonzero also at the top) and run B with REF_rhot equal to RHOT of the stage and DPRES0 + RT2P (RHOT -
!!      REF_rhot) of A as DPRES0, below (above) the domain that at KS+1 (KE-1) plus the offset of A, as set by
!!      ATMOS_DYN_prep_pres_linearization, give the same five variables and mass fluxes within the tolerance 1e3
!!      (the scale is the largest value of A; the rounding of RT2P (RHOT - REF_rhot) is relative to the full
!!      pressure: measured at most 86, MOMZ). Control: with DPRES0 below (above) the domain of A in B, so that the
!!      pressure there, read by the metric terms at KS (KE), does not follow the stage, MOMX or MOMY differ by
!!      more than 1e3 times the tolerance (measured 2.1e12 or more).
!! (T16) FVM-HEVE against FVM-HEVI (scheme=FVM-HEVE, double precision only: FVM-HEVI), one direct call of the short
!!      step of each from the same stage, for each type of the fluxes (UD1, CD2, UD3, UD3KOREN1993, CD4, UD5, CD6,
!!      UD7, CD8) that the halos allow (also with KMAX = 2: the tridiagonal solver with one row, issue #3871): (a) MOMX, MOMY and the horizontal mass fluxes, the same equations of the stage in the two
!!      schemes, are the same within TOL16A (4; measured 0); (b) DENS and MOMZ (and RHOT with the central fluxes; with
!!      the upwind ones FVM-HEVI upwinds by the sign of MOMZ, FVM-HEVE by that of the total vertical mass flux) differ
!!      by the implicit vertical terms of FVM-HEVI, which is O(dt^2): without the divergence damping (its term of
!!      MOMZ is divided by the time step), at T16DT0 = dts/16, T16DT0/2 and T16DT0/4 the ratios of the RMS of the
!!      differences are 4 within W16 (0.1) and W16/2 (measured 4 +- 0.021 and 4 +- 0.010), and the differences are far
!!      beyond the rounding (more than 1e5 epsilon times the scale; measured 1.3e9 or more); (c) the linear terms of
!!      FVM-HEVE, each switched off in turn (the Rayleigh damping, the divergence damping, the tendencies given): the
!!      difference from the step with all of them equals the term of the present form within TOL16C (16; measured
!!      1.6), the variables without the term are not changed (bitwise), and the term is not zero (control: more than
!!      1e6 epsilon times the scale). The Rayleigh damping is that of MOMZ of the stage (issue #4112; control: that of
!!      MOMZ of the time n differs by more than 1e3 times TOL16C).
!! (T17) The FCT of RHOT in the new variables (scheme=FVM-HEVE, both precisions; a direct call of the unchanged
!!      ATMOS_DYN_fvm_fct as FVM-HEVE calls it: GSQRT := the volume of the cell, RD* := s, MAPF := (1/s, 1), s a power
!!      of two not smaller than 1 / min( CDZ CDX CDY ), the fluxes integrated over the faces, the densities of the
!!      present form through D) against the call of the present form, on the same inputs: grids of 1 cm and of 5 km
!!      (200 m in z) cells (VOL << 1 m3 and >> 1 m3), each with a weak and a strong flow (0.01 and 1 m/s in the cells
!!      of 1 cm, 0.5 and 30 m/s in those of 5 km; the weak flows are outside the windows of the thresholds of the
!!      limiter, epsilon for the changes and for the stream weights, except where the velocities change their signs),
!!      potential temperature with jumps of 4 K, flag_vect off and on, 3-D and 2-D: the rejected fluxes converted to
!!      the present form agree within TOL17 (16; measured 1.5 in double and 1.4 in single precision) times epsilon
!!      times the flux that changes RHOT by its largest value in one step through the cell (the rounding of RHOT,
!!      relative to RHOT, is amplified by the weak flows), and the same faces are limited (the rejected flux beyond
!!      LTOL17 epsilon |hi - lo|; some are limited and some are not). Control: the call with unit coefficients
!!      (GSQRT = MAPF = RD* = 1, the densities D), whose thresholds move with the volume of the cell, limits other
!!      faces in single precision on the grid of 1 cm with the weak flow (asserted on 10 % of the faces; measured 34 %
!!      to 81 %). The bounds of RHOT with FVM-HEVE (test_fctminmax) and their control without the FCT of RHOT are in
!!      test_atmos_dyn.f90 (test_heve_newvars).
!! (T18) The held mass fluxes of the neighbour process in the halo toward it (X(IS-1|IE, JE+1), Y(IE+1, JS-1|JE))
!!      after two calls of the short time integrator (ATMOS_DYN_Tinteg_short) with RK4, RK7s6o and RK11s8o
!!      equal those of the neighbour (exchanged) bitwise; checked where there are such faces
!!      (asserted on non-periodic 2x2 layouts), 3-D only; the faces changed by the steps are counted (the combination
!!      of the stages changes most of them: without the combination of X(IE, JE+1) in RK7s6o, 10 of the 40 faces of
!!      run_nonperiodic.conf differ).
!! (T19) One-off (argument "hevi2heve"; not in make run): FVM-HEVE against FVM-HEVI of a library built with
!!      -DDEBUG_HEVI2HEVE (the vertical terms of FVM-HEVI explicit, with its own kernels), with CD2 and CD4, the full
!!      metric, the map factors, the Coriolis force, num_diff, the divergence and Rayleigh dampings: one direct short
!!      step (the five variables, the three mass fluxes and the fluxes of RHOT) and ATMOS_DYN (RK4; the five
!!      variables and QV), within TOL19 (1e3) times epsilon times the scale. Measured (QUICKDEBUG, -O3, gfortran 11.4)
!!      at most 1.3 for the short step and 78 for ATMOS_DYN (MOMZ, CD4, IHALO = 3) on run.conf,
!!      run_nonperiodic.conf, run_dyn_2d.conf, run_dyn_hevi_massflux_2d.conf, run_dyn_heve_halo3.conf and
!!      run_dyn_hevi_ref_1x1.conf; it fails without the macro (4.6e15: the O(dt^2) differences of T16).
!! (T20) The FCT of the momenta of FVM-HEVE (scheme=FVM-HEVE, both precisions, flag_vect off and on, all the jobs;
!!      direct short steps with IBLOCK = IMAX and JBLOCK = JMAX; state0 differs from the stage):
!!      (d) the differential oracle: the fields of set_fields with the velocities with jumps (set_jumps), the full
!!      metric, map factors and num_diff; the difference of MOMZ, MOMX, MOMY with and without FLAG_FCT_MOMENTUM equals
!!      dts times the coefficient of the advection times the divergence of the limited correction of an oracle within
!!      T20TOL (16; measured 1.4) times epsilon times the largest momentum: the oracle computes the velocities of the
!!      beginning of the step, the masses of the cells of the momenta (the means of the two D), the mass fluxes of their
!!      faces (the means of the mass fluxes of the continuity equation returned by the step) and the upwind low-order
!!      fluxes with plain loops, takes the high-order fluxes from the public routines with the mass fluxes and the
!!      velocities of the stage and calls ATMOS_DYN_fvm_fct as the code does (stagger; the weights along the stream
!!      with flag_vect, issue #3889; the boundary faces of MOMZ at KS and KE limited with
!!      the factors of their one cell). The boundary faces are asserted to be limited rather than of the low order
!!      (KMAX >= 3: at least half of those with hi /= lo keep a part of the anti-diffusive flux, and some are
!!      limited). Controls: the velocity of the stage as phi, the densities of the cells at XYZ instead of the
!!      means (not MOMX in 2-D, where they are the same) and the mass flux of the next face give differences beyond
!!      the tolerance in at least T20CF (0.3, 0.05 in single precision; measured 0.63 and 0.125) of the cells.
!!      (a)-(c) the bounds, with the advection only (the stage at the reference: no pressure gradient, also at the
!!      levels below and above the domain, no buoyancy; no Coriolis force, uniform map factors 1.25 and 0.8, no
!!      dampings or tendencies; the full metric J13G and J23G, num_diff, velocities with jumps, a density of the
!!      beginning of the step varying by 5 %): (a) the low-order values of the oracle are within the range of the
!!      velocities of the cell and its face neighbours, (b) the velocities of the result (the momentum times the
!!      length of its cell divided by the mean of the updated masses) are within the range of the velocities and the
!!      low-order values over the cell and its neighbours (3x3x3), both within T20TOL epsilon times the largest
!!      velocity, NaN-proof. Controls: (c1) without the FCT at least T20C1 (0.03; measured 0.068) of the cells leave
!!      the range of (b); (c2) the oracle with the vertical mass flux without the parts of J13G and J23G leaves the
!!      range of (a) in at least T20C2 (one cell; MOMX and MOMY with KMAX >= 3 in double precision: measured 0 for MOMZ
!!      and in single precision, a weak control);
!!      (c3) the result differs from that without the FCT and from that of UD1 without the FCT in at least T20C3
!!      (0.3; measured 0.625) of the cells; (c4) the oracle with the velocity of the stage leaves the range of (a) in
!!      at least T20C4 (0.01; measured 0.02).
!!      (e) (b) with a tendency of the density of a few 1e-3 of D per step (the low-order values are then not within
!!      the range of the velocities alone: the number of the cells outside it is printed).
!!      (f) the FCT of the momenta follows FLAG_FCT_ALONG_STREAM: the momenta with flag_vect on and off differ on some
!!      updated cell (issue #3889; before it the momenta were limited without the weights along the stream).
!!      Not done (deviation of the plan): T20s on the grids of 1 cm and 5 km cells (the unit trick of the call is that
!!      of T17).
!! (T21) A uniform velocity in x (the set-up of T4, uniform map factors): the result with the FCT of the momenta equals
!!      that without it within T20TOL (measured 0); with the smooth fields of set_fields the fraction of the cells
!!      with the same results is printed (measured 0 to 0.51: the fields vary fast in k).
!! (T22) Periodic layouts: the totals of the momenta divided by the coefficients of their corrections change by the
!!      FCT by zero (MOMX, MOMY) and by dts times the sum over the columns of the limited rejected fluxes of the
!!      boundary faces of MOMZ (the oracle), within 1e3 epsilon times the largest value (measured 10.6).
!! (T23) DENS, RHOT, the mass fluxes and the fluxes of RHOT do not depend on FLAG_FCT_MOMENTUM (bitwise): on the inner
!!      cells and faces and the held faces without the FCT of RHOT (the exchanges of the limiters change the halos),
!!      on the whole arrays with the FCT of RHOT in both runs.
!! (T25) Mirror symmetry (scheme=FVM-HEVE, 3-D layouts periodic in x): fields that are mirror images about the centre
!!      of the global cell N/2 in x (MOMX antisymmetric, velocities with jumps), flat, uniform map factors, no Coriolis
!!      force, num_diff or divergence damping: one direct short step and ATMOS_DYN (RK4, the numerical filter) with the
!!      FCT of the momenta, and ATMOS_DYN with the FCT of RHOT along the stream (issue #3889; measured at most 11 in
!!      double and 8.7 in single precision), keep the five variables mirror images within T25TOL epsilon times their
!!      largest value. Control: the FCT of RHOT changes RHOT beyond 10 T25TOL (measured 1.2e11; asserted in double
!!      precision only: 2.4e2 in single). Before issue #3889 the case with the FCT of RHOT broke the symmetry
!!      (measured 8e10 in double and 8e3 in single precision), also with the limiter fixed until POTT of the
!!      beginning of the step was set on the columns IS-2 and the rows JS-2 that the low-order fluxes of the ring
!!      read (4e8).
!! (T24) The argument stagger of ATMOS_DYN_fvm_fct (scheme=FVM-HEVE; direct calls on one process, non-periodic, both
!!      precisions, flag_vect off and on): (a) stagger = 0 equals the call without it bitwise; (b) a held column IE
!!      (row JE) with phi_in = 1.5 and half the density, so that its low-order value is 3, and a flux of 0.8 into the
!!      cell IE-1 (JE-1): with stagger = XDIR (YDIR) every cell that is not held stays within 16 epsilon of the range
!!      of phi_in over its 3x3x3 neighbours, with the same results (bitwise) for IBLOCK (JBLOCK) of the
!!      configuration, 1 and IMAX (JMAX); control: without the argument cells leave the range (with the reset only in
!!      the block of IE, IIE == IE, the cell IE-1 leaves it with IBLOCK = 1); (c) mirror-symmetric inputs in x (y)
!!      with both held faces at half the density: with stagger the limited fluxes of the cells IS to IE-1 and of the
!!      faces from IS-1 to IE-1 are mirror images within 16 without flag_vect and T24VTOL (1e3) with it (measured 0
!!      for both: bitwise with gfortran and ifx -fp-model source, to the rounding with -Kfast or -fast); control: not
!!      without stagger (beyond 1e3 and T24VCTL (1e5; measured 1.0e6 in single precision)). Also with the vertical
!!      mass flux +0 and -0 (in 3-D asserted to have cells with |v| > |u| and u v < 0; whether sign(1, -0) is
!!      negative is printed). Before issue #3889 the limiter along the stream failed (1e14 to 1.3e15 in double
!!      precision: its weights put the neighbour at +1 into qa whatever the sign of the flow); (d) stagger = ZDIR with no anti-diffusive flux
!!      through the face KE-1 (an input of this case only): halving the density of the ghost level KE does not change
!!      the limited fluxes of the levels KS to KE-1 (bitwise), also with KMAX = 2; control: it does without the
!!      argument; (e) stagger = ZDIR, the boundary faces: phi_in at KS a maximum (1.5) with a flux of 0.8 into it
!!      through the face KS-1, and (KMAX >= 3) phi_in at KE-1 a minimum (0.5) with a flux of 0.8 out of it through the
!!      face KE-1: the cells KS to KE-1 stay within 16 epsilon of the range of phi_in over their 3x3x3 neighbours
!!      (the fluxes of the boundary faces included); control: with the boundary faces unlimited (the fluxes given) the
!!      cells leave the range (the factor of the wrong sign, rjmns at KS-1 into the cell or rjpls at KE-1 out of it,
!!      fails the same way: checked by a change of the code).
!! (T40) The bounds of ATMOS_DYN_fvm_fct along the stream (flag_vect; issue #3889) against an oracle (scheme=FVM-HEVE,
!!      both precisions, direct calls on one process, non-periodic; skipped if IMAX (3-D) or JMAX < 4): phi linear
!!      (gradient 0.013, 0.029, 0.021 per cell in x, y, z; none in x in 2-D), uniform mass fluxes, DENS0 = 1, DENS =
!!      1 / (1 + c) with c = 0, 0.08 and -0.08 (phi_lo = (1 + c) phi without low-order fluxes), dt and the metrics 1,
!!      generic anti-diffusive fluxes. The values along the stream of a linear field are phi +- g . D+, D+ = s (ru, rv,
!!      rw) / max(|ru|, |rv|, |rw|), s the sign of rw (clamped at KS and KE); the oracle computes from them the bounds,
!!      Q, P, R and the limited fluxes on the faces between the cells whose 3x3x3 neighbours are inner cells. Flows:
!!      3-D u, v or w dominant (magnitudes 1, 0.6, 0.3) with all eight signs, w = +0 and -0 with u or v dominant (four
!!      signs each), the flow in x-z with v = +0 and -0; 2-D v or w dominant with all signs, w = +0 and -0 (exact ties
!!      of |ru|, |rv|, |rw| at KS and KE, where the oracle is continuous). Each call agrees within T40TOL (300;
!!      measured 19.8 in double and 25.6 in single precision) epsilon times the largest anti-diffusive flux, and at
!!      least T40NV (0.05; measured 0.136) of the faces have 0 < C < 1. Controls in each case: the oracle with a
!!      nonzero component of D+ in x or y flipped (halved when it is the only one) differs beyond the tolerance on at
!!      least T40CF (0.3; measured 0.73) of the faces, and with c /= 0 also with that component flipped in phi_lo only
!!      (the values qa_lo, qb_lo). Before issue #3889, 6 of the 36 calls in 2-D and 78 of the 168 in 3-D failed.
!!      With KMAX >= 4 each call is repeated with stagger = ZDIR and the mass flux of the flow on the face KS-1 (no
!!      anti-diffusive flux there): the cell KS takes its flow from both its faces; compared on the faces whose two
!!      cells are in KS to KE-2 (measured at most 18.5 in double and 17.2 in single precision). Control: for each
!!      flow with w /= 0, the oracle with the flow of the cell KS from its upper face only differs beyond the
!!      tolerance on at least T40CS (0.1; measured 0.364) of the faces of the level KS for some c. With the limiter
!!      of before (rw of the cell KS from its upper face only) the first such call failed with 3.2e14 in 2-D and
!!      9.2e13 in 3-D.
!! (T41) The lateral boundaries after one call of the short time integrator (issue #3884): for RK4, RK3 (Heun),
!!      RK3WS2002 and, for FVM-HEVE, RK7s6o and RK11s8o, one call of ATMOS_DYN_Tinteg_short from
!!      the fields of set_fields (short_step with ninteg = 1): the five variables in the lateral halos at the
!!      boundaries (k = KS to KE, the points set by ATMOS_DYN_Copy_boundary) and the faces MOMX(IE) and MOMY(JE)
!!      held at the eastern and northern boundaries equal those of the input bitwise. Skipped without a lateral
!!      boundary. Control: Heun's combination ( 3 a + 3 a - 2 a ) / 4 of the input on the held faces (its three
!!      terms from copies, so that the compiler cannot simplify it) differs from the input on some face (before
!!      issue #3884 RK3 combined them so, and the check failed). The halos have no control: the variables of the
!!      integrator are both its input and its output, so the values of the input stay in the points it leaves
!!      unwritten (the check of the undefined values of a compiler is needed for those).
!! (T50) The divergence damping per short step with every short time integrator (issue #3999; FVM-HEVE in both
!!      precisions, FVM-HEVI and FVM-HIVI in double precision only; FVM-HIVI in the jobs without "ref", the others in
!!      all the jobs): for EULER, RK3,
!!      RK3WS2002, RK4 and, for FVM-HEVE, RK7s6o and RK11s8o, (a) one call of the integrator with the
!!      damping equals one without it and with the tendencies of the momenta plus e / dts, e the change by the damping
!!      in one direct short step (divdmp_change, as T16 (c)): the damping is the tendency divdmp_coef dx**2 / dts
!!      grad(DDIV) in every stage; (b) with a short time step of 1E-5 times the acoustic CFL, the change of the momenta
!!      by the damping in one call equals e: divdmp_coef dx**2 grad(DDIV) per short step. Controls: 1.5 e (the damping
!!      of RK4 and RK3 of develop) and, in (b), dt e (RK7s6o and RK11s8o of develop) fail. See test_t50a and test_t50b.
!! (T51) The Rayleigh damping of W of the stage (issue #4112; FVM-HEVE in both precisions, FVM-HEVI and FVM-HIVI in
!!      double precision only; FVM-HIVI in the jobs without "ref"): one direct short step from the fields of R5 of T12
!!      with wdamp_coef = T51COEF on the four highest levels equals the step without the damping and with - wdamp_coef
!!      MOMZ of the stage added to the tendency of MOMZ (T51TOL epsilon times the largest value of each field; FVM-HIVI
!!      the solver tolerance of T32; measured at most 0.065 of it with
!!      FVM-HEVE and FVM-HEVI, 3.3E-10 with FVM-HIVI, gfortran DEBUG); controls: the damping changes MOMZ beyond 1E6 epsilon times the
!!      scale, and the damping with MOMZ of the time n (develop) differs by more than 1E3 times the tolerance (measured
!!      9.6E11 or more; FVM-HIVI 3.4E3). See test_t51.
!<
#include "scalelib.h"
program test_atmos_dyn_hevi_massflux
  use scale
  use mpi, only: MPI_DOUBLE_PRECISION, MPI_MAX, MPI_SUM
  use scale_index
  use scale_tracer
  use scale_atmos_grid_cartesC_index
  use scale_prc, only: PRC_myrank, PRC_LOCAL_COMM_WORLD
  use scale_prc_cartesC, only: PRC_CARTESC_setup, PRC_CARTESC_finalize, PRC_2Drank, PRC_NUM_X, PRC_NUM_Y, &
     PRC_TwoD, PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N, PRC_PERIODIC_X, PRC_PERIODIC_Y
  use scale_const, only: PI => CONST_PI, GRAV => CONST_GRAV, Rdry => CONST_Rdry, CVdry => CONST_CVdry, &
     CPdry => CONST_CPdry, P00 => CONST_PRE00
  use scale_file, only: FILE_setup
  use scale_comm_cartesC, only: COMM_setup, COMM_regist, COMM_finalize, COMM_gather, COMM_vars8, COMM_wait, &
     COMM_vars8_init, COMM_get_vsize_max, COMM_vars_finalize
  use scale_atmos_grid_cartesC, only: &
     ATMOS_GRID_CARTESC_allocate, ATMOS_GRID_CARTESC_generate, ATMOS_GRID_CARTESC_finalize, &
     CDZ => ATMOS_GRID_CARTESC_CDZ, CDX => ATMOS_GRID_CARTESC_CDX, CDY => ATMOS_GRID_CARTESC_CDY, &
     FDZ => ATMOS_GRID_CARTESC_FDZ, FDX => ATMOS_GRID_CARTESC_FDX, FDY => ATMOS_GRID_CARTESC_FDY, &
     RCDZ => ATMOS_GRID_CARTESC_RCDZ, RCDX => ATMOS_GRID_CARTESC_RCDX, RCDY => ATMOS_GRID_CARTESC_RCDY, &
     RFDZ => ATMOS_GRID_CARTESC_RFDZ, RFDX => ATMOS_GRID_CARTESC_RFDX, RFDY => ATMOS_GRID_CARTESC_RFDY, &
     CZ => ATMOS_GRID_CARTESC_CZ, FZ => ATMOS_GRID_CARTESC_FZ
  use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_setup, ATMOS_HYDROMETEOR_regist, I_QV
  use scale_atmos_dyn, only: ATMOS_DYN_setup, ATMOS_DYN, ATMOS_DYN_finalize
  use scale_atmos_dyn_tstep_short_fvm_hevi, only: ATMOS_DYN_Tstep_short_fvm_hevi_centered
  use scale_atmos_dyn_tstep_short, only: ATMOS_DYN_Tstep_short_regist, ATMOS_DYN_Tstep_short, &
     ATMOS_DYN_Tstep_short_split_explicit, &
     ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms, ATMOS_DYN_Tstep_short_split_explicit_set_vid
  use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYZ, VOL_UYZ, VOL_XVZ, RVOL_XYZ, AREAX_UYZ, AREAY_XVZ, AREAZ_XY, &
     RVOL_XYW, RVOL_UYZ, RVOL_XVZ, VOL_XYW, &
     RAREAX_UYZ, RAREAY_XVZ, AREAZJ_XY, RAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
     ATMOS_DYN_FVM_metric_massflux_setup, ATMOS_DYN_FVM_metric_massflux_finalize, &
     ATMOS_DYN_FVM_massflux_to_nv, ATMOS_DYN_FVM_massflux_to_views, &
     ATMOS_DYN_FVM_massflux_to_view_dens, ATMOS_DYN_FVM_massflux_to_views_nodens, &
     ATMOS_DYN_FVM_massflux_flux_to_kgs, ATMOS_DYN_FVM_massflux_flux_to_present, ATMOS_DYN_FVM_massflux_scale_halo, &
     HALO_FACX, HALO_FACY
  use scale_atmos_dyn_fvm_velocity, only: VELX, VELY, VELZ
  use scale_atmos_dyn_tstep_short_fvm_hivi, only: ATMOS_DYN_Tstep_short_fvm_hivi_get_stats, &
     ATMOS_DYN_Tstep_short_fvm_hivi_test_precond
  use scale_atmos_dyn_fvm_metric, only: ATMOS_DYN_FVM_metric_setup, ATMOS_DYN_FVM_metric_finalize, MAPF_R12
  use scale_atmos_dyn_fvm_numfilter, only: ATMOS_DYN_fvm_numfilter_set_vid, ATMOS_DYN_fvm_numfilter_setup, &
     ATMOS_DYN_fvm_numfilter_finalize, ATMOS_DYN_fvm_numfilter_flux, ATMOS_DYN_fvm_numfilter_flux_q
  use scale_atmos_dyn_common, only: ATMOS_DYN_hist_tend_flux, ATMOS_DYN_hist_tend_scale, ATMOS_DYN_hist_tend_put, &
     ATMOS_DYN_hist_tend_test_request, ATMOS_DYN_hist_tend_test_get, NHT => ATMOS_DYN_HIST_TEND_NITEM, &
     ATMOS_DYN_fill_mass_flux_halo
  use dc_test, only: AssertEqual
#ifdef _OPENACC
  use openacc, only: acc_is_present
#endif
  implicit none

  real(RP), parameter :: dts  = 0.5_RP   ! short time step [s]
  real(RP), parameter :: dtl  = 1.5_RP   ! large time step [s]: three short steps

  character(len=H_SHORT) :: names(1), units(1)
  character(len=H_MID)   :: descs(1)

  ! registered for the persistent communication (ATMOS_DYN_setup): TARGET (see ATMOS_DYN_setup)
  real(RP), allocatable, target :: state(:,:,:,:), q(:,:,:,:), prog(:,:,:,:)
  real(RP), allocatable :: state_init(:,:,:,:), q_init(:,:,:,:)
  real(RP), allocatable :: state_av(:,:,:,:), q_av(:,:,:,:), tend(:,:,:,:), source(:,:,:,:)
  real(RP), allocatable :: damp(:,:,:,:), alpha(:,:,:,:)
  real(RP), allocatable :: phi(:,:,:), gsqrt(:,:,:,:), j13g(:,:,:,:), j23g(:,:,:,:), mapf(:,:,:,:)
  real(RP), allocatable :: coriolis(:,:), ref_dens(:,:,:), ref_pott(:,:,:), ref_qv(:,:,:), ref_pres(:,:,:)
  real(RP), allocatable :: offset_x(:,:,:), offset_y(:,:,:), aq_r(:), aq_cv(:), aq_cp(:), aq_mass(:)
  integer,  allocatable :: bnd_iq(:)

  ! for the direct call of the short step
  real(RP), allocatable :: state0(:,:,:,:), tend_s(:,:,:,:), prog0(:,:,:,:)
  real(RP), allocatable :: dpres0(:,:,:), rt2p(:,:,:), ref_rhot(:,:,:), num_diff(:,:,:,:,:), ddiv(:,:,:)
  real(RP), allocatable :: wdamp_coef(:), mflx_init(:,:,:,:)
  ! num_diff is already in the form of the short step, integrated over the faces (se_slow does not convert it; T46)
  logical :: num_diff_area = .false.

  real(RP), parameter :: J33G = 1.0_RP
  real(RP), parameter :: NFQ_SENTINEL = 12345.0_RP ! T10 (N2): the component in x before the call (not written in 2-D)
  real(RP), parameter :: divdmp_coef = 0.1_RP

  integer :: gid, q0
  character(len=H_LONG) :: comm_conf, arg
  character(len=H_SHORT) :: t8_mode
  character(len=H_SHORT) :: t12_mode
  character(len=H_MID)   :: t12_commit
  character(len=H_SHORT) :: scheme      ! the scheme under test (FVM-HEVI or FVM-HEVE)
  character(len=H_SHORT) :: setup_type  ! the type of the dynamics of the last setup_dyn
  character(len=H_SHORT) :: default_ftype ! ATMOS_DYN_FVM_FLUX_TYPE of setup_dyn unless given (argument "ftype=<type>", CD4)
  logical :: t19_mode = .false.          ! the one-off comparison with FVM-HEVI built with -DDEBUG_HEVI2HEVE (T19)
  ! IMPLICIT_SCHEME = CENTERED of FVM-HEVI given in the configuration file (namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI,
  ! issue #4088; hevi_read_nml): the tests of FVM-HEVI run with it, T8 with its own files; hevi_nml_found: the
  ! configuration file has the namelist (required by setup_dyn, issue #4111)
  logical :: hevi_centered = .false.
  logical :: hevi_nml_found = .false.
  character(len=H_MID) :: reject_mode = '' ! the rejection test of the FCT of the dynamics ("reject=<integrator>:<flag>")
  ! N1, the frozen reference of the numerical diffusion of the tracers integrated over the faces (T10): "nfq" compares,
  ! "freeze_nfq=<commit>" writes it
  character(len=H_SHORT) :: nfq_mode = ''
  character(len=H_MID)   :: nfq_commit = ''
  ! T39: the ratios of the areas of the halos at the lateral boundaries (HALO_FACX, HALO_FACY) that setup_dyn sets
  ! after the setup (0: those of the grid, 1: exactly 1, 2: arbitrary; t39_set_fac)
  integer :: t39_fac = 0
  integer :: fid_comm, saved_conf, n_arg
  logical :: BND_W, BND_E, BND_S, BND_N

  ! T12: the frozen references
  character(len=*), parameter :: T12_MAGIC = 'T12 references of test_atmos_dyn_hevi_massflux (issue #3869), format 1'
  integer, parameter :: T12NC = 6, T12NF = 8, T12NIN = 25
  character(len=10), parameter :: T12IN(T12NIN) = [ character(len=10) :: &
       'state_init', 'state0', 'state', 'tend_s', 'q_init', 'tend', 'dpres0', 'rt2p', 'ref_dens', 'ref_rhot', &
       'ref_pott', 'ref_pres', 'ref_qv', 'num_diff', 'ddiv', 'phi', 'gsqrt', 'j13g', 'j23g', 'mapf', 'coriolis', &
       'mflx_init', 'offset_x', 'offset_y', 'wdamp_coef' ]
  ! the tolerances in units of epsilon times the scale of each field, the same for all the fields of a case (T12NC):
  ! about 10 times the largest difference measured (3-D and 2-D, gfortran 11.4 on x86_64) in the DEBUG build (-O0),
  ! in -O3 and in -O3 -march=native (FMA), rounded up:
  ! - R1: the mass-flux scheme (FVM-HEVI-MASSFLUX of 0fd179166, now FVM-HEVI) against the old FVM-HEVI 15.2 (MOMX,
  !   3-D; the same in the three builds) -> 200;
  ! - R2: 2.2 (QV, 3-D) -> 30;
  ! - R3: 0.83 (DENS; the old FVM-HEVI with FMA 0.66) -> 10;
  ! - R4 (the self-reference): 0 in -O0 and in -O3 (bitwise), 23.6 with FMA (MOMY, 2-D) -> 300;
  ! - R5, R6 (FVM-HEVE only; direct short steps, as R1): 200, fixed before FVM-HEVE integrates the new variables.
  ! The control (the time steps times 1 + 2^-20) differs by at least 1.7E5 (MOMX in 2-D, R1 and R2) and 6.0E6
  ! otherwise. To be measured with other compilers (ifx, nvfortran, fj; issue #3869).
  real(DP), parameter :: T12TOL(T12NC) = [ 200.0_DP, 30.0_DP, 10.0_DP, 300.0_DP, 200.0_DP, 200.0_DP ]
  ! R6: the smallest fraction of the inner cells on which RHOT with FCT differs beyond the tolerance from RHOT
  ! without FCT and from RHOT of the low-order update. Measured with FVM-HEVE of develop 636128005: without FCT
  ! 0.969 (3-D) and 0.613 (2-D), the low-order update 1.0 (3-D and 2-D). The fluxes of RHOT returned by the short
  ! step are those of the high-order scheme also with FCT (the limited part is added to RHOT only): they equal those
  ! without FCT (the fractions are printed, not asserted)
  real(DP), parameter :: T12FRAC = 0.1_DP
  ! T16 (double precision; gfortran 11.4 -O0, all the jobs of run-dyn-heve-massflux):
  ! (a) MOMX, MOMY and the horizontal mass fluxes of FVM-HEVE against FVM-HEVI (the same kernels): measured 0
  real(RP), parameter :: TOL16A = 4.0_RP
  ! (b) the ratios of the RMS of the differences of DENS, MOMZ (and RHOT with the central fluxes) at T16DT0 and
  !     T16DT0/2, and at T16DT0/2 and T16DT0/4, are 4 within W16 and W16/2: measured 4 +- 0.021 and 4 +- 0.010
  !     (the next-order term halves with the time step); with the time step dts the next-order term is up to 0.83
  !     (MOMZ in 2-D), which would hide an error of O(dt) as large as 20 % of the buoyancy (ratios 2.5 and 2.2 at
  !     T16DT0: the control, by a change of the code, issue #3869)
  real(DP), parameter :: W16 = 0.1_DP
  real(RP), parameter :: T16DT0 = dts / 16.0_RP
  ! (c) the linear terms against their definitions: measured 1.56
  real(RP), parameter :: TOL16C = 16.0_RP
  ! T50 (issue #3999; gfortran 11.4 DEBUG, all the jobs of run-dyn-{heve,hevi,hivi}-massflux): DDIV times T50AMP for
  ! FVM-HEVE and FVM-HEVI;
  ! (a) the tolerance of A against B in units of epsilon times the largest value of the field, times sum |b_i| (FVM-HEVE
  !     and FVM-HEVI): about 4 times the largest measured, 55.5 in double and 53.9 in single precision (MOMZ of
  !     RK3WS2002; MOMZ, whose largest value is small, has the rounding of the larger terms of its equation); RK7s6o 318
  !     (30 times sum |b_i|), the others at most 38;
  ! (b) the short time step T50CFL min(dx, dy, dz) / 350 m/s and the tolerance in units of the largest change by the
  !     damping (times sum |b_i|): about 4 times the largest measured, 5.8e-7 in double precision (the coupling with
  !     the advection over the stages, u dt / dx; 4e-15 with EULER) and 5.8e-6 in single precision
  real(RP), parameter :: T50AMP = 100.0_RP
  real(DP), parameter :: T50TOL = 256.0_DP
  real(RP), parameter :: T50CFL = 1.0E-5_RP
  real(DP), parameter :: T50TOLB = merge( 2.5E-6_DP, 2.5E-5_DP, RP == DP )
  ! T51 (issue #4112): the Rayleigh damping of W in one direct short step against its definition, the tendency
  ! - wdamp_coef MOMZ of the stage: the tolerance in units of epsilon times the largest value of the field (FVM-HEVE
  ! and FVM-HEVI; FVM-HIVI: the solver tolerance of T32 on the increments), and the coefficient T51COEF [1/s] on the
  ! four highest levels (dts T51COEF = 0.5)
  real(DP), parameter :: T51TOL = 16.0_DP
  real(RP), parameter :: T51COEF = 1.0_RP
  ! T17: the limited fluxes of the two forms in units of epsilon times the flux that changes RHOT by its largest value
  ! in one step through the cell: measured 1.53 (double precision) and 1.42 (single precision). LTOL17: a face is
  ! limited where the rejected flux is larger than LTOL17 epsilon |hi - lo| (beyond the rounding of 1 - r)
  real(RP), parameter :: TOL17 = 16.0_RP
  real(RP), parameter :: LTOL17 = 1.0E3_RP
  ! T20-T23 (the FCT of the momenta): the tolerance of the oracle, of the bounds and of T21 (epsilon times the scale;
  ! measured: the oracle 1.4 in double and 1.8 in single precision, T21 0), and the smallest fractions of the cells for
  ! the controls, about half of the smallest measured over the jobs of run-dyn-heve-massflux (gfortran 11.4, DEBUG):
  ! the controls of the oracle (T20CF; measured 0.63 in double, 0.125 in single precision, where the velocity of the
  ! stage, 0.1 % from that of the beginning of the step, is fewer units of epsilon), (c1) 0.067, (c2) 0.0036 in double
  ! precision (one cell; MOMX and MOMY with KMAX >= 3; printed only otherwise, measured 0), (c3) 0.618, (c4) 0.020
  real(RP), parameter :: T20TOL = 16.0_RP
  real(DP), parameter :: T20CF = merge( 0.3_DP, 0.05_DP, RP == DP ), T20C1 = 0.03_DP, T20C3 = 0.3_DP, T20C4 = 0.01_DP
  real(DP), parameter :: T20C2 = 0.001_DP
  ! T8, T9, T11 with the FCT of the momenta: the smallest fraction of the cells of each region in which the limiter is
  ! active (limiter_regions): measured at least 0.875 (MOMZ at KS and KE-1, KMAX = 2 in 2-D) and 0.97 otherwise in
  ! double precision, 0.80 in single precision
  real(DP), parameter :: T9FRAC = 0.3_DP
  ! T25: the mirror symmetry, about 10 times the largest measured (0.77 for the short step, 7.6 for ATMOS_DYN, MOMZ,
  ! gfortran 11.4 DEBUG, double precision)
  real(RP), parameter :: T25TOL = 100.0_RP
  ! T24(c) with flag_vect: the tolerance of the mirror symmetry (measured 0, bitwise with gfortran and ifx -fp-model
  ! source; to the rounding with compilers that reassociate the sums, -Kfast, -fast) and the smallest difference of
  ! the control without the argument stagger (measured 1.0e6 in single and 5.4e14 in double precision)
  real(DP), parameter :: T24VTOL = 1.0E3_DP, T24VCTL = 1.0E5_DP
  ! T40: the oracle of the bounds along the stream (epsilon times the largest anti-diffusive flux; measured 19.8 in
  ! double and 25.6 in single precision, ifx DEBUG), the smallest fraction of the compared faces with a limitation
  ! factor strictly between 0 and 1 (T40NV; measured 0.136) and of those on which a control (a component of D+
  ! flipped or halved) differs beyond T40TOL (T40CF; measured 0.73)
  real(DP), parameter :: T40TOL = 300.0_DP, T40NV = 0.05_DP, T40CF = 0.3_DP
  ! T40 with stagger = ZDIR: for each flow with w /= 0, the largest over c of the fraction of the faces of the level KS
  ! on which the control (the flow of the cell KS from its upper face only) differs beyond T40TOL (measured at least
  ! 0.364)
  real(DP), parameter :: T40CS = 0.1_DP
  ! T19 (one-off): measured 66 (ATMOS_DYN, MOMZ, CD4) in QUICKDEBUG (-O3) with -DDEBUG_HEVI2HEVE, 4.6E15 without
  real(RP), parameter :: TOL19 = 1.0E3_RP

  ! FVM-HEVI-SplitExplicit (scheme=FVM-HEVI-SplitExplicit): the frozen references of develop (se_ref; F1-F3), written
  ! by the library of develop SE_DEVELOP with "freeze=SE_DEVELOP" (which refuses another commit and an existing file)
  character(len=*), parameter :: SE_DEVELOP = 'a47928ab5'
  character(len=*), parameter :: SE_MAGIC = 'SE references of test_atmos_dyn_hevi_massflux (issue #3869), format 1'
  ! the cases (F1: one fast substep, F2a: the slow terms at the first stage, F2b: the slow terms of the momenta, F3:
  ! ATMOS_DYN at rest; F4, the self-reference, is added when the scheme integrates the new variables), the largest
  ! number of the fields of a case, and the inputs (those of T12 and the deviations and the slow tendencies)
  ! F5, the self-reference of the averages with the numerical filter, is in the file of F4; F3z, F3 without the
  ! divergence damping (issue #3986), is in its own file
  integer, parameter :: SENC = 7, SENF = 11, SENIN = T12NIN + 2
  ! the tolerances of the cases in units of epsilon times the scale of the field, as T12 (F1-F2b as R1, F3-F5 and
  ! F3z as R4)
  real(DP), parameter :: SETOL(SENC) = [ 200.0_DP, 200.0_DP, 200.0_DP, 300.0_DP, 300.0_DP, 300.0_DP, 300.0_DP ]
  ! the deviations from the time n given to the fast step, and the slow tendencies (in the present form)
  real(RP), allocatable :: se_dev(:,:,:,:), se_tse(:,:,:,:)
  ! the time scale of the Rayleigh damping of setup_dyn (changed only by the control of F3)
  real(RP) :: wdamp_tau = 10.0_RP
  ! se_fields: the fields of set_fields (T26) in place of those of set_fields_t12
  logical :: se_live = .false.

  ! FVM-HIVI (scheme=FVM-HIVI): the frozen references (test_hivi_ref; H1, H1b, H2 and H3), written by "freeze_hv=" with
  ! the library whose scalelib/src has the git tree HV_SOURCE (git rev-parse <commit>:scalelib/src; issue #3904), and
  ! read only with that label. The label is the tree at the freeze and is changed only by a freeze: a later change of
  ! scalelib/src that does not change the results (e.g. of comments) needs none, and the label then names the tree
  ! that wrote the files, not the current one
  character(len=*), parameter :: HV_SOURCE = '7b9094c7f'
  character(len=*), parameter :: HV_MAGIC = 'HIVI references of test_atmos_dyn_hevi_massflux (issue #3869), format 1'
  ! the cases (1: H1, 2-4: H1b at dt = 1, 3 and 6 s, 5: H1b with a uniform reference state, 6: H2), the largest number
  ! of the fields of a case, and the inputs (those of T12 and the vertical grid)
  integer, parameter :: HVNC = 6, HVNF = 11, HVNIN = T12NIN + 2
  ! H3, the frozen self-reference of FVM-HIVI with flow (the shear flow of hv_fields_live, always on the fields of
  ! set_fields), in test_atmos_dyn_hivi_ref3_{3d,2d}_dp.txt, written by "freeze_hv=HV_SOURCE"
  integer, parameter :: HV_H3 = HVNC + 1
  ! the inputs of H3 are computed with libm (sin) on the fields of set_fields and differ at the rounding with another
  ! compiler or its options (Fujitsu -Kfast, nvfortran): where their checksums differ from those of the file, the sums
  ! of each input (hv_insums) must agree within HV_INTOL times the sum of |x| (the comparison then continues)
  real(DP), parameter :: HV_INTOL = 1.0E-10_DP
  ! EPSILON of the linear solver of the tight records (PARAM_ATMOS_DYN_TSTEP_FVM_HIVI)
  real(RP), parameter :: HV_EPS_TIGHT = 1.0E-13_RP
  ! the constants of the verdict of the linear solver of FVM-HIVI (SOLVER_ACCEPT, SOLVER_C and SOLVER_RHO_CAP of the
  ! module; the silent bound of a solution is max( HV_ACCEPT EPSILON, min( HV_C rho, HV_RHO_CAP ) ))
  real(DP), parameter :: HV_ACCEPT = 10.0_DP, HV_C = 50.0_DP, HV_RHO_CAP = 1.0E-2_DP
  ! the rounding term of the solver tolerance, in units of epsilon times the scale of the field
  real(DP), parameter :: HV_ROUND = 100.0_DP
  ! the ratio of the precision floors rho of the scheme and of the reference for the same state: 1 +- HV_RHO_TOL
  real(DP), parameter :: HV_RHO_TOL = 1.0E-3_DP
  ! T32: K of each variable and tau from the frozen references (hv_read_k), times these factors (powers of ten, at least
  ! 3 times the largest ratio of the pair of FVM-HIVI through the same integrator to the file: 0.39 for K, 1.08 for
  ! tres with the references of HV_SOURCE, all the jobs of run-dyn-hivi-massflux, gfortran DEBUG, double precision)
  real(DP), parameter :: KFAC32 = 10.0_DP, TFAC32 = 10.0_DP
  ! the state at the beginning of the step of the case (the increments are taken from it, also in the controls that
  ! change state0)
  real(RP), allocatable :: hv_s0(:,:,:,:)

  ! the probe of the number of the persistent variables (T7): TARGET (registered)
  real(RP), allocatable, target :: pc_probe(:,:,:)

  call SCALE_init('FVM-HEVI (#3869)')
  call PRC_CARTESC_setup
  call FILE_setup(PRC_myrank)
  call ATMOS_GRID_CARTESC_INDEX_setup(KMAX=10, IMAX=10, JMAX=2, IBLOCK=5, JBLOCK=1)
  call ATMOS_HYDROMETEOR_setup
  call ATMOS_HYDROMETEOR_regist(1, 0, ['QV','QC'], ['QV','QC'], ['kg/kg','kg/kg'], q0)
  ! PARAM_COMM_CARTESC is read from the configuration file given as the argument 2 if any (it
  ! replaces the namelist in the first file); the other namelists are read from the first file
  ! the mode of T8 ("write" or "compare") may be given as any of the arguments after the first
  ! the mode of T12 ("ref" or "freeze_r4=<commit>"), the scheme ("scheme=<type>") and the flux ("ftype=<type>") likewise
  comm_conf = ''
  t8_mode = ''
  t12_mode = ''
  t12_commit = ''
  scheme = 'FVM-HEVI'
  setup_type = ''
  default_ftype = 'CD4'
  do n_arg = 2, command_argument_count()
     call get_command_argument( n_arg, arg )
     if ( arg == 'write' .or. arg == 'compare' ) then
        t8_mode = arg
     else if ( arg == 'ref' ) then
        t12_mode = arg
     else if ( index( arg, 'freeze_r4=' ) == 1 ) then
        t12_mode = 'freeze_r4'
        t12_commit = arg(11:)
     else if ( index( arg, 'freeze_f3z=' ) == 1 ) then
        t12_mode = 'freeze_f3z'
        t12_commit = arg(12:)
     else if ( index( arg, 'freeze_hv=' ) == 1 ) then
        t12_mode = 'freeze_hv'
        t12_commit = arg(11:)
     else if ( index( arg, 'freeze=' ) == 1 ) then
        t12_mode = 'freeze'
        t12_commit = arg(8:)
     else if ( arg == 'nfq' ) then
        nfq_mode = 'nfq'
     else if ( index( arg, 'freeze_nfq=' ) == 1 ) then
        nfq_mode = 'freeze_nfq'
        nfq_commit = arg(12:)
     else if ( index( arg, 'scheme=' ) == 1 ) then
        scheme = arg(8:)
     else if ( index( arg, 'ftype=' ) == 1 ) then
        default_ftype = arg(7:)
     else if ( arg == 'hevi2heve' ) then
        t19_mode = .true.
     else if ( index( arg, 'reject=' ) == 1 ) then
        reject_mode = arg(8:)
     else if ( index( arg, 'accept=' ) == 1 ) then
        reject_mode = 'accept:'//arg(8:)
     else
        comm_conf = arg
     end if
  end do
  call AssertEqual( 'the scheme under test is FVM-HEVI, FVM-HEVE, FVM-HEVI-SplitExplicit or FVM-HIVI ('//trim(scheme)//')', &
       .true., scheme == 'FVM-HEVI' .or. scheme == 'FVM-HEVE' .or. scheme == 'FVM-HEVI-SplitExplicit' .or. &
       scheme == 'FVM-HIVI' )
  call AssertEqual( 'the frozen reference of the numerical diffusion of the tracers (nfq) runs with FVM-HEVI (T10)', &
       .true., nfq_mode == '' .or. scheme == 'FVM-HEVI' )
  saved_conf = IO_FID_CONF
  if ( comm_conf /= '' ) then
     LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'communication configuration: ', trim(comm_conf)
     open( newunit=fid_comm, file=trim(comm_conf), status="old", form="formatted", action="read" )
     IO_FID_CONF = fid_comm
  end if
  call COMM_setup
  if ( comm_conf /= '' ) then
     IO_FID_CONF = saved_conf
     close( fid_comm )
  end if
  call COMM_regist(KA, IA, JA, IHALO, JHALO, gid)
  call hevi_read_nml
  call ATMOS_GRID_CARTESC_allocate
  call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP)

  BND_W = ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD )
  BND_E = ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD )
  BND_S = .not. PRC_HAS_S
  BND_N = .not. PRC_HAS_N

  ! VA of scale_index is set by the registration, as in the model (mod_atmos_dyn_vars)
  call ATMOS_DYN_Tstep_short_regist('FVM-HEVI', VA, names, descs, units)
  call AssertEqual('VA of FVM-HEVI', 0, VA)

  call allocate_fields
  call set_fields

  write(*,'(1x,A,I0,A,I0,A,I0,A,I0,A,I0,A,L1,A,A,A,I0,A,A)') 'test_atmos_dyn_hevi_massflux: rank ', PRC_myrank, &
       ', KMAX = ', KMAX, ', IMAX = ', IMAX, ', JMAX = ', JMAX, ', processes = ', PRC_NUM_X*PRC_NUM_Y, &
       ', 2-D: ', PRC_TwoD, ', scheme: ', trim(scheme), ', IHALO = ', IHALO, ', flux: ', trim(default_ftype)

  ! the conversions of the new variables (independent of the scheme): in both precisions, once
  if ( scheme == 'FVM-HEVI' ) call test_t10
  ! the store of the momentum fluxes of the history (independent of the scheme)
  if ( scheme == 'FVM-HEVI' ) call test_t36_0
  ! the routines of the tendency history (HIST_TEND; independent of the scheme, compiled in every build)
  if ( reject_mode == '' .and. .not. t19_mode ) call test_t37_a

  ! FVM-HEVI: double precision only (check_equation_nv); FVM-HEVE: both precisions
  if ( scheme == 'FVM-HIVI' ) then
     ! FVM-HIVI (the new variables): both precisions; the frozen references in double precision only
     if ( t12_mode /= '' ) then
        if ( RP == DP ) then
           call test_hivi_ref( t12_mode, t12_commit )
        else
           ! H3 too: in single precision the inputs of set_fields are rounded, the run is within 0.29 of the
           ! tolerance of the double-precision record, but the control of the Coriolis parameter (times 1 + 2^-20)
           ! does not change the result (twice the parameter moves MOMX and MOMY by 3 to 5 times the tolerance)
           if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: HIVI references are skipped (single precision)'
        end if
     else
        ! the tests run with the default time level of the implicit terms (issue #3904)
        call test_hivi_precond
        call test_t5
        ! T7 also runs FVM-HEVI: double precision only (check_equation_nv of FVM-HEVI)
        if ( RP == DP ) call test_hivi_t7
        call test_t9( .false. )
        call test_t14
        call test_t41
        call test_t11('RK4')
        call test_t11('RK3')
        call test_hivi_budget
        call test_t36
        call test_t37_b
        ! T36-a of FVM-HIVI and T36-d also run FVM-HEVI: double precision only (check_equation_nv of FVM-HEVI)
        if ( RP == DP ) call test_t36_a
        if ( RP == DP ) call test_t36_d
        ! T32: double precision only (in single precision the solves are at the floor, where the replay differs from
        ! the integrator by the rounding of the conversions amplified by the solver: measured 2.5 times the rounding
        ! term, and the control 1 only 260 times the tolerance)
        if ( RP == DP ) call test_hivi_t32
        ! T50 (issue #3999): double precision only, as T32 (the tolerance of the solver)
        if ( RP == DP ) call test_t50a
        if ( RP == DP ) call test_t50b
        ! T51 (issue #4112): double precision only, as T50 (the tolerance of the solver)
        if ( RP == DP ) call test_t51
        ! T52 (issue #4111): double precision only, as T50
        if ( RP == DP ) call test_t52
        if ( t8_mode /= '' ) call test_hivi_t8( t8_mode )
     end if
  else if ( scheme == 'FVM-HEVI-SplitExplicit' ) then
     if ( reject_mode /= '' ) then
        call test_reject( reject_mode )
     else
        call test_t26
        call test_t26b
        call test_t44
        call test_t4( YDIR )
        if ( .not. PRC_TwoD ) call test_t4( XDIR )
        if ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) call test_t13
        call test_t29
        call test_se_t9
        call test_t11( 'EULER', tlarge_='EULER' )
        call test_t11( 'EULER', tlarge_='RK2' )
        call test_t11( 'EULER', tlarge_='RK3WS2002' )
        ! T7 also runs FVM-HEVI: double precision only (check_equation_nv of FVM-HEVI)
        if ( RP == DP ) call test_se_t7
        if ( t8_mode /= '' ) call test_t8( t8_mode )
        call test_t30
        ! the divergence damping (issue #3986): its definition and the growth of the checkerboard modes
        call test_t47
        call test_t48
        call test_t49
        call test_t46
        call test_t42
        call test_t27
        if ( PRC_TwoD ) call test_t28
        call test_t36
        call test_t36_a
        call test_t37_b
        ! the pressure change by the tendencies of the tracers in the large step (issue #4111)
        call test_t52
        ! last: it sets up the history (FILE_HISTORY_Setup) and releases it after
        call test_t45
     end if
     ! the frozen references of develop (double precision only)
     if ( t12_mode /= '' .and. reject_mode == '' ) then
        if ( RP == DP ) then
           call test_se_ref( t12_mode, t12_commit )
        else
           if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: SE references are skipped (single precision)'
        end if
     end if
  else if ( reject_mode /= '' ) then
     call test_reject( reject_mode )
  else if ( t19_mode ) then
     call test_t19
  else if ( RP == DP .or. scheme == 'FVM-HEVE' ) then
     if ( hevi_centered ) then
        ! T4 assumes no pressure gradient in the step (DPRES = 0 at the stage): with IMPLICIT_SCHEME = CENTERED the
        ! lateral pressure gradient is that of the implicit level, which the vertical mass flux of the numerical
        ! diffusion of the density changes (issue #4088)
        if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T4 is skipped (IMPLICIT_SCHEME = CENTERED)'
     else if ( RP == DP .or. ( .not. PRC_TwoD ) ) then
        call test_t4( XDIR )
     else
        ! in 2-D the divergence of the mass fluxes that changes MOMX is that of y and z only: about 10 units of
        ! epsilon in single precision (5e9 in double precision)
        if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T4 MOMX is skipped (2-D, single precision)'
     end if
     if ( .not. hevi_centered ) call test_t4( YDIR )
     call test_t5
     ! FVM-HEVE and FVM-HEVI set up in turn (double precision only, as FVM-HEVI)
     if ( scheme == 'FVM-HEVI' ) call test_t7
     call test_t9( .false. )
     if ( scheme == 'FVM-HEVE' ) call test_t9( .true. )
     ! the FCT of the momenta (and of RHOT) with the velocities with jumps
     if ( scheme == 'FVM-HEVE' ) call test_t9( .true., fct_m_=.true. )
     call test_t14
     call test_t41
     call test_t15
     call test_t11('RK4')
     call test_t11('RK3')
     if ( scheme == 'FVM-HEVE' ) call test_t11('RK4', fct_t_=.true.)
     ! the FCT of the momenta (and of RHOT) with the velocities with jumps
     if ( scheme == 'FVM-HEVE' ) call test_t11('RK4', fct_t_=.true., fct_m_=.true.)
     if ( scheme == 'FVM-HEVE' ) call test_t11('RK3', fct_m_=.true.)
     if ( hevi_centered ) then
        ! T13 and T36-a: the lateral pressure gradient of IMPLICIT_SCHEME = CENTERED is that of the implicit level,
        ! which depends on MOMZ of the stage, so that the difference of MOMX and MOMY of the runs with and without the
        ! momenta of the stage is not only the advection (issue #4088)
        if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T13 is skipped (IMPLICIT_SCHEME = CENTERED)'
     else if ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) then
        call test_t13
     else
        if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T13 is skipped (not periodic)'
     end if
     if ( t8_mode /= '' ) call test_t8( t8_mode )
     if ( scheme == 'FVM-HEVE' ) then
        call test_t17
        ! the FCT of the momenta
        call test_t20
        if ( PRC_PERIODIC_X .and. ( .not. PRC_TwoD ) ) call test_t25
        ! the argument stagger of the FCT: one process, non-periodic
        if ( PRC_NUM_X*PRC_NUM_Y == 1 .and. ( PRC_TwoD .or. .not. PRC_PERIODIC_X ) .and. .not. PRC_PERIODIC_Y ) &
             call test_t24
        ! the bounds along the stream against an oracle: one process, non-periodic
        if ( PRC_NUM_X*PRC_NUM_Y == 1 .and. ( PRC_TwoD .or. .not. PRC_PERIODIC_X ) .and. .not. PRC_PERIODIC_Y ) &
             call test_t40
        ! FVM-HEVI: double precision only
        if ( RP == DP ) call test_t16
        call test_t18
        ! the scaling of the halos of the mass flux in the FCT
        call test_t39
        ! the metric terms in 2-D (issue #3805)
        if ( PRC_TwoD ) call test_t38
     end if
     ! the momentum fluxes of the history
     call test_t36
     call test_t36_a
     call test_t36_d
     ! the divergence damping per short step with every short time integrator (issue #3999)
     call test_t50a
     call test_t50b
     ! the Rayleigh damping of W of the stage (issue #4112)
     call test_t51
     ! the pressure change by the tendencies of the tracers in the large step (issue #4111)
     call test_t52
     ! the tendency history (HIST_TEND build)
     call test_t37_b
  else
     ! also T50 (issue #3999): its short steps of FVM-HEVI stop at check_equation_nv in single precision (measured: the
     ! relative error of the equation of Z 1.4e-6, above its tolerance 1e-6, with RK3)
     LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'the tests of FVM-HEVI are skipped in single precision'
     if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: the tests of FVM-HEVI are skipped (single precision)'
  end if
  if ( t12_mode /= '' .and. ( .not. t19_mode ) .and. reject_mode == '' .and. scheme /= 'FVM-HEVI-SplitExplicit' &
       .and. scheme /= 'FVM-HIVI' ) then
     if ( RP == DP ) then
        call test_t12( t12_mode, t12_commit )
     else
        LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'T12 is skipped: the references are in double precision only'
        if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T12 is skipped (the references are in double precision only)'
     end if
  end if

  if ( allocated(pc_probe) ) then
     !$acc exit data delete(pc_probe)
     deallocate( pc_probe )
  end if
  call ATMOS_GRID_CARTESC_finalize
  call COMM_finalize
  call PRC_CARTESC_finalize
  call SCALE_finalize

contains

  !-----------------------------------------------------------------------------
  !> the global index in x and y of the local index
  integer function gidx( i )
    integer, intent(in) :: i
    gidx = PRC_2Drank(PRC_myrank,1) * IMAX + i - IS + 1
  end function gidx
  integer function gidy( j )
    integer, intent(in) :: j
    gidy = PRC_2Drank(PRC_myrank,2) * JMAX + j - JS + 1
  end function gidy

  !> a smooth field in [-1,1] of the global index, periodic in the global domain; s selects the field.
  !! The global index is taken modulo the size of the domain in the periodic directions, so that the
  !! values in the halos are those of the inner points bitwise there
  real(RP) function wave( s, k, i, j )
    integer, intent(in) :: s, k, i, j
    real(RP) :: ax, ay
    integer  :: gx, gy
    gx = gidx(i)
    gy = gidy(j)
    if ( PRC_PERIODIC_X ) gx = modulo( gx - 1, IMAX*PRC_NUM_X ) + 1
    if ( PRC_PERIODIC_Y ) gy = modulo( gy - 1, JMAX*PRC_NUM_Y ) + 1
    ax = 2.0_RP * PI * real( gx, RP ) / real( IMAX*PRC_NUM_X, RP )
    ay = 2.0_RP * PI * real( gy, RP ) / real( JMAX*PRC_NUM_Y, RP )
    wave = sin( real(1+mod(s,3),RP) * ax + ay + 0.37_RP * real(k,RP) + 1.3_RP * real(s,RP) ) &
         * cos( ax - real(1+mod(s,2),RP) * ay + 0.11_RP * real(k*s,RP) )
  end function wave

  !> the largest value over all the processes
  real(DP) function gmax( val )
    real(DP), intent(in) :: val
    real(DP) :: sbuf(1), rbuf(1)
    integer :: ierr
    sbuf(1) = val
    call MPI_Allreduce(sbuf, rbuf, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    gmax = rbuf(1)
  end function gmax

  !> |a - b| / |b| in double precision (0 if a == b)
  real(DP) function reldiff( a, b )
    real(RP), intent(in) :: a, b
    if ( a == b ) then
       reldiff = 0.0_DP
    else
       reldiff = abs( real( a, DP ) - real( b, DP ) ) / abs( real( b, DP ) )
       ! a NaN (or an infinite value) must fail the checks that take the maximum of reldiff
       if ( .not. ( reldiff <= huge(1.0_DP) ) ) reldiff = huge(1.0_DP)
    end if
  end function reldiff

  !-----------------------------------------------------------------------------
  subroutine allocate_fields
    allocate( state(KA,IA,JA,5), q(KA,IA,JA,QA), prog(KA,IA,JA,VA) )
    allocate( state_init(KA,IA,JA,5), q_init(KA,IA,JA,QA) )
    allocate( state_av(KA,IA,JA,5), q_av(KA,IA,JA,QA), tend(KA,IA,JA,5), source(KA,IA,JA,QA) )
    allocate( damp(KA,IA,JA,5+QA), alpha(KA,IA,JA,5+QA), bnd_iq(QA) )
    allocate( phi(KA,IA,JA), gsqrt(KA,IA,JA,I_XYZ_MAX), j13g(KA,IA,JA,I_XYZ_MAX), j23g(KA,IA,JA,I_XYZ_MAX) )
    allocate( mapf(IA,JA,2,I_XY_MAX), coriolis(IA,JA) )
    allocate( ref_dens(KA,IA,JA), ref_pott(KA,IA,JA), ref_qv(KA,IA,JA), ref_pres(KA,IA,JA) )
    allocate( offset_x(KA,JA,2), offset_y(KA,IA,2), aq_r(QA), aq_cv(QA), aq_cp(QA), aq_mass(QA) )
    allocate( state0(KA,IA,JA,5), tend_s(KA,IA,JA,5), prog0(KA,IA,JA,VA) )
    allocate( dpres0(KA,IA,JA), rt2p(KA,IA,JA), ref_rhot(KA,IA,JA), num_diff(KA,IA,JA,5,3), ddiv(KA,IA,JA) )
    allocate( wdamp_coef(KA), mflx_init(KA,IA,JA,3) )
    allocate( se_dev(KA,IA,JA,5), se_tse(KA,IA,JA,5) )
    se_dev(:,:,:,:) = 0.0_RP
    se_tse(:,:,:,:) = 0.0_RP
  end subroutine allocate_fields

  !> the fields: a stratified atmosphere with a mean flow and perturbations of a few percent; the
  !! metric and the map factors vary by a few percent
  subroutine set_fields
    real(RP) :: rho, pres
    integer  :: k, i, j, n, m

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       rho = 1.2_RP * exp( - CZ(k) / 8000.0_RP )
       ref_dens(k,i,j) = rho
       ref_pott(k,i,j) = 300.0_RP + 0.003_RP * CZ(k)
       ref_rhot(k,i,j) = rho * ref_pott(k,i,j)
       ref_pres(k,i,j) = P00 * ( Rdry * ref_rhot(k,i,j) / P00 )**( CPdry / CVdry )
       ref_qv  (k,i,j) = 0.0_RP

       state_init(k,i,j,1) = rho * ( 1.0_RP + 0.01_RP * wave(1,k,i,j) )
       state_init(k,i,j,2) = state_init(k,i,j,1) * 0.5_RP * wave(2,k,i,j)
       state_init(k,i,j,3) = state_init(k,i,j,1) * ( 10.0_RP + 2.0_RP * wave(3,k,i,j) )
       state_init(k,i,j,4) = state_init(k,i,j,1) * ( -5.0_RP + 2.0_RP * wave(4,k,i,j) )
       state_init(k,i,j,5) = state_init(k,i,j,1) * ref_pott(k,i,j) * ( 1.0_RP + 0.003_RP * wave(5,k,i,j) )

       do n = 1, 5
          state0(k,i,j,n) = state_init(k,i,j,n) + 0.001_RP * abs(state_init(k,i,j,n)) * wave(5+n,k,i,j)
       end do
       tend_s(k,i,j,1) = 1.0E-5_RP * wave(11,k,i,j)
       tend_s(k,i,j,2) = 1.0E-4_RP * wave(12,k,i,j)
       tend_s(k,i,j,3) = 1.0E-3_RP * wave(13,k,i,j)
       tend_s(k,i,j,4) = 1.0E-3_RP * wave(14,k,i,j)
       tend_s(k,i,j,5) = 1.0E-3_RP * wave(15,k,i,j)

       pres = P00 * ( Rdry * state_init(k,i,j,5) / P00 )**( CPdry / CVdry )
       dpres0(k,i,j) = pres - ref_pres(k,i,j)
       rt2p  (k,i,j) = CPdry / CVdry * pres / state_init(k,i,j,5)
       ddiv  (k,i,j) = 1.0E-4_RP * wave(16,k,i,j)

       phi(k,i,j) = GRAV * CZ(k)
       do m = 1, I_XYZ_MAX
          gsqrt(k,i,j,m) = 1.0_RP + 0.05_RP * wave(20+m,k,i,j)
          j13g (k,i,j,m) = 0.02_RP * wave(30+m,k,i,j)
          j23g (k,i,j,m) = 0.02_RP * wave(40+m,k,i,j)
       end do

       num_diff(k,i,j,1,:) = 1.0E-4_RP * [ wave(51,k,i,j), wave(52,k,i,j), wave(53,k,i,j) ]
       num_diff(k,i,j,2,:) = 1.0E-3_RP * [ wave(54,k,i,j), wave(55,k,i,j), wave(56,k,i,j) ]
       num_diff(k,i,j,3,:) = 1.0E-3_RP * [ wave(57,k,i,j), wave(58,k,i,j), wave(59,k,i,j) ]
       num_diff(k,i,j,4,:) = 1.0E-3_RP * [ wave(60,k,i,j), wave(61,k,i,j), wave(62,k,i,j) ]
       num_diff(k,i,j,5,:) = 0.03_RP   * [ wave(63,k,i,j), wave(64,k,i,j), wave(65,k,i,j) ]

       ! the mass fluxes given (those held at the lateral boundaries are kept by the short step)
       mflx_init(k,i,j,ZDIR) = 0.1_RP * wave(66,k,i,j)
       mflx_init(k,i,j,XDIR) = 12.0_RP + 2.0_RP * wave(67,k,i,j)
       mflx_init(k,i,j,YDIR) = -6.0_RP + 2.0_RP * wave(68,k,i,j)
    end do
    end do
    end do
    ! no vertical momentum at the bottom and the top boundaries
    state_init(1:KS-1,:,:,2) = 0.0_RP
    state_init(KE:KA ,:,:,2) = 0.0_RP
    state0    (1:KS-1,:,:,2) = 0.0_RP
    state0    (KE:KA ,:,:,2) = 0.0_RP

    do j = 1, JA
    do i = 1, IA
       do m = 1, I_XY_MAX
          mapf(i,j,1,m) = 1.0_RP + 0.02_RP * wave(70+m,KS,i,j)
          mapf(i,j,2,m) = 1.0_RP + 0.02_RP * wave(80+m,KS,i,j)
       end do
       coriolis(i,j) = 1.0E-4_RP * ( 1.0_RP + 0.2_RP * wave(90,KS,i,j) )
    end do
    end do

    wdamp_coef(:) = 0.0_RP
    wdamp_coef(KE-2:KE) = 0.05_RP

    do j = 1, JA
    do k = 1, KA
       offset_x(k,j,1) = 0.05_RP * wave(91,k,IS,j)
       offset_x(k,j,2) = 0.05_RP * wave(92,k,IE,j)
    end do
    end do
    do i = 1, IA
    do k = 1, KA
       offset_y(k,i,1) = 0.05_RP * wave(93,k,i,JS)
       offset_y(k,i,2) = 0.05_RP * wave(94,k,i,JE)
    end do
    end do

    q_init(:,:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       q_init(k,i,j,I_QV) = 0.01_RP * ( 1.0_RP + 0.1_RP * wave(95,k,i,j) )
    end do
    end do
    end do

    prog(:,:,:,:)  = 0.0_RP
    prog0(:,:,:,:) = 0.0_RP
    tend(:,:,:,:)  = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       tend(k,i,j,3) = 1.0E-3_RP * wave(96,k,i,j)
       tend(k,i,j,5) = 1.0E-3_RP * wave(97,k,i,j)
    end do
    end do
    end do
    source(:,:,:,:) = 0.0_RP
    damp(:,:,:,:)   = 0.0_RP
    alpha(:,:,:,:)  = 0.0_RP
    bnd_iq(:) = -1
    aq_r    = TRACER_R(1:QA)
    aq_cv   = TRACER_CV(1:QA)
    aq_cp   = TRACER_CP(1:QA)
    aq_mass = TRACER_MASS(1:QA)
  end subroutine set_fields

  !> velocities with jumps (the FCT of the momenta, T8, T9, T11, T20-T23): the momenta of state_init and state0 are
  !! replaced by the density times u = 10 + 6 p, v = -5 + 4 p' and w = 0.5 p'' (w = 0 at KS-1 and KE), where p, p', p''
  !! are products of +-1 patterns constant over two cells in each direction (of the global index, periodic in the
  !! global domain, also in the halos), so that the velocities jump every two cells in the three directions up to
  !! the lateral boundaries; state0 keeps its relative perturbation of 0.1 % (wave), and state is state_init
  subroutine set_jumps
    integer :: k, i, j
    real(RP) :: px, py, pz
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       px = jpat( gidxp(i) )
       py = jpat( gidyp(j) )
       pz = jpat( k )
       state_init(k,i,j,3) = state_init(k,i,j,1) * ( 10.0_RP + 6.0_RP * px * py * pz )
       state_init(k,i,j,4) = state_init(k,i,j,1) * ( -5.0_RP + 4.0_RP * jpat( gidxp(i)+1 ) * py * pz )
       state_init(k,i,j,2) = state_init(k,i,j,1) * 0.5_RP * px * jpat( gidyp(j)+1 ) * jpat( k+1 )
       state0(k,i,j,2:4) = state_init(k,i,j,2:4) + 0.001_RP * abs(state_init(k,i,j,2:4)) * &
            [ wave(7,k,i,j), wave(8,k,i,j), wave(9,k,i,j) ]
    end do
    end do
    end do
    state_init(1:KS-1,:,:,2) = 0.0_RP
    state_init(KE:KA ,:,:,2) = 0.0_RP
    state0    (1:KS-1,:,:,2) = 0.0_RP
    state0    (KE:KA ,:,:,2) = 0.0_RP
    state(:,:,:,:) = state_init(:,:,:,:)
  end subroutine set_jumps

  !> +1 or -1, constant over two values of g
  real(RP) function jpat( g )
    integer, intent(in) :: g
    jpat = real( 1 - 2 * mod( ( g + 1 ) / 2, 2 ), RP )
  end function jpat

  !> the global index in x (y) taken modulo the size of the domain in a periodic direction (as in wave)
  integer function gidxp( i )
    integer, intent(in) :: i
    gidxp = gidx(i)
    if ( PRC_PERIODIC_X ) gidxp = modulo( gidxp - 1, IMAX*PRC_NUM_X ) + 1
  end function gidxp
  integer function gidyp( j )
    integer, intent(in) :: j
    gidyp = gidy(j)
    if ( PRC_PERIODIC_Y ) gidyp = modulo( gidyp - 1, JMAX*PRC_NUM_Y ) + 1
  end function gidyp

  !> set up the dynamics of the type dtype with the short time integration tinteg; the large and the short time
  !! steps are dtl and dts unless dtl_ and dts_ are given; the type of the fluxes (ATMOS_DYN_FVM_FLUX_TYPE) is
  !! ftype_ if given, default_ftype otherwise (CD4 unless the argument "ftype=<type>" is given); tlarge_: the large
  !! time integrator (EULER if not given; RK2 and RK3WS2002 for FVM-HEVI-SplitExplicit, whose short time integrator is
  !! always EULER)
  subroutine setup_dyn( dtype, tinteg, dtl_, dts_, ftype_, tlarge_ )
    character(len=*), intent(in) :: dtype, tinteg
    real(RP),         intent(in), optional :: dtl_, dts_
    character(len=*), intent(in), optional :: ftype_
    character(len=*), intent(in), optional :: tlarge_
    real(RP) :: dl, ds
    character(len=H_SHORT) :: ftype, tshort, tlarge
    integer :: VA_n
    dl = dtl
    ds = dts
    ftype = default_ftype
    tlarge = 'EULER'
    tshort = tinteg
    if ( present(dtl_) ) dl = dtl_
    if ( present(dts_) ) ds = dts_
    if ( present(ftype_) ) ftype = ftype_
    if ( present(tlarge_) ) tlarge = tlarge_
    ! the split-explicit scheme has only the Euler short time integrator
    if ( is_se(dtype) ) tshort = 'EULER'
    setup_type = dtype
    call ATMOS_DYN_Tstep_short_regist(trim(dtype), VA_n, names, descs, units)
    call AssertEqual('VA of '//trim(dtype), VA, VA_n)
    call ATMOS_DYN_setup(trim(tshort), 'RK3WS2002', trim(tlarge), 'FVM-HEVE', 'FVM-HEVE', trim(dtype), &
         trim(ftype), 'UD3KOREN1993', state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, &
         prog, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDX, RCDY, RFDX, RFDY, coriolis, mapf, gsqrt, &
         wdamp_tau, FZ(max(KE-3,KS)), CZ, FZ, dl, ds, J33G=J33G, J13G=j13g, J23G=j23g)
    ! the expectations of the tests depend on the time level of the implicit terms of FVM-HEVI: the configuration file
    ! must select it (but in the jobs of run-dyn-check that only set up the dynamics, which also check the default),
    ! and the scheme must use the one that the tests assume (issue #4111)
    if ( dtype == 'FVM-HEVI' ) then
       if ( index( reject_mode, 'setup:' ) /= 1 .and. index( reject_mode, 'accept:' ) /= 1 ) &
            call AssertEqual( 'the configuration file has PARAM_ATMOS_DYN_TSTEP_FVM_HEVI', .true., hevi_nml_found )
       call AssertEqual( 'IMPLICIT_SCHEME of FVM-HEVI is CENTERED', hevi_centered, &
            ATMOS_DYN_Tstep_short_fvm_hevi_centered )
    end if
  end subroutine setup_dyn

  !> hevi_centered from the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI of the configuration file (the time level of the
  !! vertically implicit terms of FVM-HEVI, issue #4088), as the scheme reads it at its setup
  subroutine hevi_read_nml
    use scale_io, only: IO_FID_CONF
    character(len=H_SHORT) :: IMPLICIT_SCHEME
    real(RP) :: IMPLICIT_STAGE_WEIGHT, IMPLICIT_OFFCENTER
    namelist / PARAM_ATMOS_DYN_TSTEP_FVM_HEVI / IMPLICIT_SCHEME, IMPLICIT_STAGE_WEIGHT, IMPLICIT_OFFCENTER
    integer :: ierr
    ! the defaults of the scheme
    IMPLICIT_SCHEME = 'CENTERED'
    IMPLICIT_STAGE_WEIGHT = -1.0_RP
    IMPLICIT_OFFCENTER = 0.1_RP
    rewind( IO_FID_CONF )
    read( IO_FID_CONF, nml=PARAM_ATMOS_DYN_TSTEP_FVM_HEVI, iostat=ierr )
    hevi_nml_found = ierr == 0
    hevi_centered = IMPLICIT_SCHEME == 'CENTERED'
    if ( PRC_myrank == 0 .and. hevi_centered ) write(*,'(1x,A,ES12.5,A,ES12.5)') &
         'test_atmos_dyn_hevi_massflux: FVM-HEVI with IMPLICIT_SCHEME = CENTERED, IMPLICIT_STAGE_WEIGHT = ', &
         IMPLICIT_STAGE_WEIGHT, ', IMPLICIT_OFFCENTER = ', IMPLICIT_OFFCENTER
  end subroutine hevi_read_nml

  !> the type is that of the split-explicit scheme
  logical function is_se( dtype )
    character(len=*), intent(in) :: dtype
    is_se = ( dtype == 'FVM-HEVI-SplitExplicit' .or. dtype == 'HEVI-SplitExplicit' )
  end function is_se

  !-----------------------------------------------------------------------------
  !> one call of ATMOS_DYN from state_init and q_init (the numerical filter with ND_COEF = 1e-3, the divergence
  !! damping, the Coriolis force and the offsets of the lateral mass flux); the dynamics is set up and released
  !! npc: the number of the persistent variables of the grid after the setup (pc_count)
  !! dtl_, dts_: the large and the short time steps (dtl and dts if not given); ftype_: as setup_dyn
  !! fct_t_, fct_m_: ATMOS_DYN_FLAG_FCT_T and ATMOS_DYN_FLAG_FCT_MOMENTUM (.false. if not given)
  !! hist_step_: the step of the history set after the setup (which puts the history items of the large step at the
  !! step set before; T45)
  !! comp_: the dynamics of develop without the pressure change by the tendencies of the tracers (issue #4111), for the
  !! frozen references written with it: RHOT_tp is tend(:,:,:,5) - X_oracle (x_oracle at the initial state, with
  !! source and tend(:,:,:,1); no nudging), which cancels the composition term added in the stages, and X_oracle dtl is
  !! added to RHOT (and to its average) after the step, as the scheme removes it at the end of the step
  subroutine run_dyn( dtype, tinteg, res, resq, npc, dtl_, dts_, fct_t_, ftype_, fct_m_, tlarge_, use_av_, nd_, filter_, &
                      hist_step_, cd_, comp_ )
    use scale_file_history, only: FILE_HISTORY_Set_NowDate
    character(len=*), intent(in)  :: dtype, tinteg
    real(RP),         intent(out) :: res(KA,IA,JA,5), resq(KA,IA,JA,QA)
    integer,          intent(out), optional :: npc
    real(RP),         intent(in),  optional :: dtl_, dts_
    logical,          intent(in),  optional :: fct_t_
    character(len=*), intent(in),  optional :: ftype_
    logical,          intent(in),  optional :: fct_m_
    character(len=*), intent(in),  optional :: tlarge_
    logical,          intent(in),  optional :: use_av_ ! USE_AVERAGE (.false. if not given): the averages in state_av
    real(RP),         intent(in),  optional :: nd_     ! ND_COEF (1e-3 if not given)
    logical,          intent(in),  optional :: filter_ ! EVAL_TYPE_NUMFILTER = 'FILTER' (.false. if not given)
    integer,          intent(in),  optional :: hist_step_
    real(RP),         intent(in),  optional :: cd_     ! DIVDMP_COEF (divdmp_coef if not given)
    logical,          intent(in),  optional :: comp_   ! the dynamics of develop (issue #4111; .false. if not given)
    real(RP), allocatable :: xo(:,:,:), t5(:,:,:)
    logical :: comp
    real(RP) :: cd
    integer :: fid_f, saved_f, ios_f
    character(len=H_LONG) :: line_f, tmp_f
    logical :: filter
    real(RP) :: dl, ds
    logical :: fct_t, fct_m, use_av
    real(RP) :: nd_coef
    dl = dtl
    ds = dts
    fct_t = .false.
    ! also with KMAX = 2 (the numerical filter reads only KS to KE since issue #3871)
    nd_coef = 1.0E-3_RP
    if ( present(dtl_) ) dl = dtl_
    if ( present(dts_) ) ds = dts_
    if ( present(nd_) ) nd_coef = nd_
    cd = divdmp_coef
    if ( present(cd_) ) cd = cd_
    if ( present(fct_t_) ) fct_t = fct_t_
    fct_m = .false.
    if ( present(fct_m_) ) fct_m = fct_m_
    use_av = .false.
    if ( present(use_av_) ) use_av = use_av_
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    filter = .false.
    if ( present(filter_) ) filter = filter_
    if ( filter ) then
       ! the configuration file with the namelist of the large step that selects the filter (a copy per process,
       ! read by the setup in place of the configuration file and removed after it)
       write(tmp_f,'(A,I0,A)') 'test_se_filter_', PRC_myrank, '.conf'
       open( newunit=fid_f, file=trim(tmp_f), status='replace', form='formatted', action='readwrite' )
       rewind( IO_FID_CONF )
       do
          read(IO_FID_CONF,'(A)',iostat=ios_f) line_f
          if ( ios_f /= 0 ) exit
          write(fid_f,'(A)') trim(line_f)
       end do
       rewind( IO_FID_CONF )
       write(fid_f,'(A)') '&ATMOS_DYN_TSTEP_LARGE_FVM_HEVE'
       write(fid_f,'(A)') ' EVAL_TYPE_NUMFILTER = "FILTER",'
       write(fid_f,'(A)') '/'
       saved_f = IO_FID_CONF
       IO_FID_CONF = fid_f
    end if
    call setup_dyn( dtype, tinteg, dl, ds, ftype_=ftype_, tlarge_=tlarge_ )
    if ( t39_fac /= 0 ) call t39_set_fac( t39_fac )
    if ( filter ) then
       IO_FID_CONF = saved_f
       close( fid_f, status='delete' )
    end if
    if ( present(hist_step_) ) call FILE_HISTORY_Set_NowDate( [ 2000, 1, 1, 0, 0, 0 ], 0.0_DP, hist_step_ )
    if ( present(npc) ) npc = pc_count()
    comp = .false.
    if ( present(comp_) ) comp = comp_
    allocate( xo(KA,IA,JA), t5(KA,IA,JA) )
    t5(:,:,:) = tend(:,:,:,5)
    xo(:,:,:) = 0.0_RP
    if ( comp ) then
       call x_oracle( xo, state_init(:,:,:,5), q_init, state_init(:,:,:,1), tend(:,:,:,1), source )
       t5(:,:,:) = t5(:,:,:) - xo(:,:,:)
    end if
    call ATMOS_DYN( state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, prog, &
         state_av(:,:,:,1), state_av(:,:,:,2), state_av(:,:,:,3), state_av(:,:,:,4), state_av(:,:,:,5), q_av, &
         tend(:,:,:,1), tend(:,:,:,2), tend(:,:,:,3), tend(:,:,:,4), t5, source, &
         coriolis, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         phi, gsqrt, j13g, j23g, J33G, mapf, aq_r, aq_cv, aq_cp, aq_mass, &
         ref_dens, ref_pott, ref_qv, ref_pres, nd_coef, 0.0_RP, 2, 1.0_RP, .true., &
         0, bnd_iq, 0.0_RP, damp(:,:,:,1), damp(:,:,:,2), damp(:,:,:,3), damp(:,:,:,4), damp(:,:,:,5), &
         damp(:,:,:,6:), alpha(:,:,:,1), alpha(:,:,:,2), alpha(:,:,:,3), alpha(:,:,:,4), alpha(:,:,:,5), &
         alpha(:,:,:,6:), offset_x, offset_y, cd, .false., fct_m, fct_t, .true., .true., &
         use_av, I_QV, real(dl,DP), real(ds,DP) )
    if ( comp ) then
       ! on the inner cells, and the halos exchanged (as the scheme does after its subtraction)
       state(:,:,:,5) = state(:,:,:,5) + xo(:,:,:) * dl
       call COMM_vars8( state(:,:,:,5), 1 )
       call COMM_wait ( state(:,:,:,5), 1, .false. )
       if ( use_av ) then
          state_av(:,:,:,5) = state_av(:,:,:,5) + xo(:,:,:) * dl
          call COMM_vars8( state_av(:,:,:,5), 1 )
          call COMM_wait ( state_av(:,:,:,5), 1, .false. )
       end if
    end if
    deallocate( xo, t5 )
    res(:,:,:,:) = state(:,:,:,:)
    resq(:,:,:,:) = q(:,:,:,:)
    call ATMOS_DYN_finalize
  end subroutine run_dyn

  !> one direct call of the short step with the fields of the module (state as the stage, state0 at the
  !! beginning of the large step); the dynamics must be set up.
  !! The short step integrates the new variables of the large step: it is given
  !! the new variables, their tendencies, the references and the factor of the pressure in their form and the mass
  !! flux in [kg/s] (converted here on all the points), and the outputs are converted back to the present form.
  !! divdmp: the coefficient of the divergence damping of the call: a direct short step adds divdmp dx**2 grad(DDIV),
  !! whatever its time step; the integrators (euler, ninteg) give their stages divdmp times the time step of the stage
  !! over dt_ (issue #3999)
  !! dt_: the time step (dts if not given)
  !! euler: if .true., the step is made by the Euler short time integrator (ATMOS_DYN_Tinteg_short_euler, which
  !! updates the variables in place) from the stage; state0 must then equal state
  !! fct_t_: FLAG_FCT_T (.false. if not given)
  !! ninteg: if given, ninteg calls of the short time integrator set up (ATMOS_DYN_Tinteg_short, e.g. RK7s6o), each
  !! from the result of the previous one (the first from the stage), with the mass flux passed from one call to the
  !! next as in the large step (T18)
  !! fct_m_: FLAG_FCT_MOMENTUM, vect_: FLAG_FCT_ALONG_STREAM (.false. and .true. if not given)
  !! rkn_, mflxn_: if given, the outputs of the short step in the new variables and the mass flux in [kg/s] as the
  !! short step returns them (with the halos that the FCT exchanges)
  !! dtshort_: the short time step given to the direct short step with the time step of its RK stage dt_ (dt_ if not
  !! given; that of the integrator in the replays of its stages, for the time level of the implicit terms of FVM-HIVI,
  !! issue #3904)
  subroutine short_step( rk, mflx, tflx, divdmp, dt_, euler, fct_t_, ninteg, fct_m_, vect_, rkn_, mflxn_, momflx_, last_, &
                         dtshort_ )
    use scale_atmos_dyn_tinteg_short_euler, only: ATMOS_DYN_Tinteg_short_euler
    use scale_atmos_dyn_tinteg_short, only: ATMOS_DYN_Tinteg_short
    real(RP), intent(out)   :: rk(KA,IA,JA,5)
    real(RP), intent(inout) :: mflx(KA,IA,JA,3)
    real(RP), intent(out)   :: tflx(KA,IA,JA,3)
    real(RP), intent(in)    :: divdmp
    real(RP), intent(in), optional :: dt_
    logical,  intent(in), optional :: euler
    logical,  intent(in), optional :: fct_t_
    integer,  intent(in), optional :: ninteg
    logical,  intent(in), optional :: fct_m_, vect_
    real(RP), intent(out), optional :: rkn_(KA,IA,JA,5), mflxn_(KA,IA,JA,3)
    ! momflx_: if given, the momentum fluxes of the step (hist_momflx = .true.; T36), as the scheme returns them
    real(RP), intent(out), optional :: momflx_(KA,IA,JA,3,3)
    ! last_: the argument last of the direct short step (.true. if not given; T37)
    logical,  intent(in),  optional :: last_
    real(RP), intent(in),  optional :: dtshort_
    real(RP), allocatable :: prog_rk(:,:,:,:), momflx(:,:,:,:,:), nd(:,:,:,:,:)
    real(RP), allocatable :: s0n(:,:,:,:), sn(:,:,:,:), tn(:,:,:,:), rkn(:,:,:,:), rt2pn(:,:,:), refdn(:,:,:), refrn(:,:,:)
    real(RP) :: dt, dtshort
    logical :: use_euler, fct_t, fct_m, vect, hist, last
    integer :: k, i, j, d, n
    last = .true.
    if ( present(last_) ) last = last_
    dt = dts
    if ( present(dt_) ) dt = dt_
    dtshort = dt
    if ( present(dtshort_) ) dtshort = dtshort_
    use_euler = .false.
    if ( present(euler) ) use_euler = euler
    if ( present(ninteg) ) use_euler = .true.
    fct_t = .false.
    if ( present(fct_t_) ) fct_t = fct_t_
    fct_m = .false.
    if ( present(fct_m_) ) fct_m = fct_m_
    vect = .true.
    if ( present(vect_) ) vect = vect_
    hist = present(momflx_)
    allocate( prog_rk(KA,IA,JA,VA), momflx(KA,IA,JA,3,3), nd(KA,IA,JA,5,3) )
    rk(:,:,:,:) = 0.0_RP
    tflx(:,:,:,:) = 0.0_RP
    ! num_diff in the form of the scheme, as the large step gives it after the numerical filter
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    call numdiff_to_area( nd )
    allocate( s0n(KA,IA,JA,5), sn(KA,IA,JA,5), tn(KA,IA,JA,5), rkn(KA,IA,JA,5) )
    allocate( rt2pn(KA,IA,JA), refdn(KA,IA,JA), refrn(KA,IA,JA) )
    call ATMOS_DYN_FVM_massflux_to_nv( s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
         state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), state0(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
         state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
         tend_s(:,:,:,1), tend_s(:,:,:,2), tend_s(:,:,:,3), tend_s(:,:,:,4), tend_s(:,:,:,5) )
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       rt2pn(k,i,j) = rt2p(k,i,j) * RVOL_XYZ(k,i,j)
       refdn(k,i,j) = VOL_XYZ(k,i,j) * ref_dens(k,i,j)
       refrn(k,i,j) = VOL_XYZ(k,i,j) * ref_rhot(k,i,j)
    end do
    end do
    end do
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    if ( use_euler ) then
       ! the variables are both the input and the output of the integrator
       rkn(:,:,:,:) = sn(:,:,:,:)
       prog_rk(:,:,:,:) = prog(:,:,:,:)
       if ( present(ninteg) ) then
          do n = 1, ninteg
             call ATMOS_DYN_Tinteg_short( &
                  rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), prog_rk, &
                  mflx, tflx, momflx, &
                  tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
                  dpres0, rt2pn, coriolis, &
                  nd, wdamp_coef, divdmp, ddiv, &
                  fct_m, fct_t, vect, &
                  CDZ, FDZ, FDX, FDY, &
                  RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
                  phi, gsqrt, j13g, j23g, J33G, mapf, &
                  refdn, refrn, &
                  BND_W, BND_E, BND_S, BND_N, PRC_TwoD, &
                  dt, hist )
             if ( n == ninteg ) exit
             ! the points that the integrator does not write (its variables are the outputs of the short step,
             ! intent(out)) are undefined after the call: the vertical and lateral halos (MOMZ(KS-1) and
             ! MOMZ(KE) are written) and the faces MOMX(IE) and MOMY(JE) held at the lateral boundaries get the
             ! values of the stage for the next call
             do j = 1, JA
             do i = 1, IA
                if ( i < IS .or. i > IE .or. j < JS .or. j > JE ) then
                   rkn(:,i,j,:) = sn(:,i,j,:)
                   prog_rk(:,i,j,:) = prog(:,i,j,:)
                   cycle
                end if
                do k = 1, KA
                   if ( k < KS .or. k > KE ) then
                      rkn(k,i,j,1) = sn(k,i,j,1)
                      rkn(k,i,j,3:5) = sn(k,i,j,3:5)
                      prog_rk(k,i,j,:) = prog(k,i,j,:)
                   end if
                   if ( k < KS-1 .or. k > KE ) rkn(k,i,j,2) = sn(k,i,j,2)
                end do
                if ( BND_E .and. i == IE .and. ( .not. PRC_TwoD ) ) rkn(:,i,j,3) = sn(:,i,j,3)
                if ( BND_N .and. j == JE ) rkn(:,i,j,4) = sn(:,i,j,4)
             end do
             end do
          end do
       else
       call ATMOS_DYN_Tinteg_short_euler( &
            rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), prog_rk, &
            mflx, tflx, momflx, &
            tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
            dpres0, rt2pn, coriolis, &
            nd, wdamp_coef, divdmp, ddiv, &
            fct_m, fct_t, vect, &
            CDZ, FDZ, FDX, FDY, &
            RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
            phi, gsqrt, j13g, j23g, J33G, mapf, &
            refdn, refrn, &
            BND_W, BND_E, BND_S, BND_N, PRC_TwoD, &
            dt, hist )
       end if
    else
       rkn(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_Tstep_short( &
            rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), &
            prog_rk, &
            mflx, tflx, momflx, &
            s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
            sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
            tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
            prog0, prog, &
            dpres0, rt2pn, coriolis, &
            nd, wdamp_coef, divdmp, ddiv, &
            fct_m, fct_t, vect, &
            CDZ, FDZ, FDX, FDY, &
            RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
            phi, gsqrt, j13g, j23g, J33G, mapf, &
            refdn, refrn, &
            BND_W, BND_E, BND_S, BND_N, PRC_TwoD, &
            dt, dtshort, last, hist )
    end if
    if ( present(rkn_) ) rkn_(:,:,:,:) = rkn(:,:,:,:)
    if ( present(momflx_) ) momflx_(:,:,:,:,:) = momflx(:,:,:,:,:)
    if ( present(mflxn_) ) mflxn_(:,:,:,:) = mflx(:,:,:,:)
    ! back to the present form on the inner columns: the outputs of the short step (also those of the integrator,
    ! which gives its variables to the short step as the outputs) are intent(out), and the halos and the faces
    ! held at the lateral boundaries are not written; the halos of rk stay 0, and the held faces are set by
    ! define_unwritten
    do j = JS, JE
    do i = IS, IE
    do k = 1, KA
       rk(k,i,j,1) = rkn(k,i,j,1) * RVOL_XYZ  (k,i,j)
       rk(k,i,j,2) = rkn(k,i,j,2) * RAREAZ_XY (  i,j)
       if ( .not. ( BND_E .and. i == IE ) ) rk(k,i,j,3) = rkn(k,i,j,3) * RAREAX_UYZ(k,i,j)
       if ( .not. ( BND_N .and. j == JE ) ) rk(k,i,j,4) = rkn(k,i,j,4) * RAREAY_XVZ(k,i,j)
       rk(k,i,j,5) = rkn(k,i,j,5) * RVOL_XYZ  (k,i,j)
    end do
    end do
    end do
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_present( mflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
       call ATMOS_DYN_FVM_massflux_flux_to_present( tflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    deallocate( s0n, sn, tn, rkn, rt2pn, refdn, refrn )
    call define_unwritten( rk, tflx )
    deallocate( prog_rk, momflx, nd )
  end subroutine short_step

  !> define the outputs that the short step does not write, which in OpenACC builds come back from the
  !! device undefined: the faces held at the lateral boundaries, MOMX(IE) and MOMY(JE), get the values at
  !! the start of the step, as Copy_boundary of the RK integrator does, and the flux of RHOT in x is zero
  !! in 2-D
  subroutine define_unwritten( rk, tflx )
    real(RP), intent(inout) :: rk(KA,IA,JA,5), tflx(KA,IA,JA,3)
    if ( BND_E ) rk(:,IE,:,3) = state0(:,IE,:,3)
    if ( BND_N ) rk(:,:,JE,4) = state0(:,:,JE,4)
    if ( PRC_TwoD ) tflx(:,:,:,XDIR) = 0.0_RP
  end subroutine define_unwritten

  !> set up the dynamics, call the short step once with mflx_init and release the dynamics
  subroutine run_short( dtype, rk, mflx, tflx, divdmp, fct_t_, fct_m_, ftype_ )
    character(len=*), intent(in)  :: dtype
    real(RP),         intent(out) :: rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3)
    real(RP),         intent(in)  :: divdmp
    logical,          intent(in), optional :: fct_t_, fct_m_
    character(len=*), intent(in), optional :: ftype_
    call setup_dyn( dtype, 'RK4', ftype_=ftype_ )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp, fct_t_=fct_t_, fct_m_=fct_m_ )
    call ATMOS_DYN_finalize
  end subroutine run_short

  !> the largest absolute value over all the processes
  real(DP) function gmaxabs( a )
    real(RP), intent(in) :: a(:,:,:)
    gmaxabs = gmax( real( maxval(abs(a)), DP ) )
  end function gmaxabs

  !> check that b equals a within tol * epsilon * scale, and print the largest difference in units of epsilon * scale
  subroutine check_scaled( test, label, a, b, scale, tol )
    character(len=*), intent(in) :: test, label
    real(RP),         intent(in) :: a(:,:,:), b(:,:,:)
    real(DP),         intent(in) :: scale
    real(RP),         intent(in) :: tol
    real(DP) :: diff
    diff = gmax( real( maxval(abs(b-a)), DP ) )
    if ( scale > 0.0_DP ) diff = diff / ( scale * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) then
       write(*,'(1x,A,A,1x,A,A,ES10.3,A,ES12.5,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: ', test, label, &
            ': max |diff| / (eps * scale) = ', diff, ', scale = ', scale, ', tolerance = ', tol
    end if
    call AssertEqual( test//' '//label//' within the tolerance', .true., diff <= real(tol,DP) )
  end subroutine check_scaled

  !> the smallest change (in units of epsilon times the scale) that a check requires of a step, so that the check is
  !! not of an unchanged state: in double precision dp_value (far beyond the tolerance), in single precision 10 times
  !! the tolerance tol of the check (the changes are the same physical values, which are fewer units of epsilon)
  real(DP) function chg_min( dp_value, tol )
    real(DP), intent(in) :: dp_value, tol
    if ( RP == DP ) then
       chg_min = dp_value
    else
       chg_min = 10.0_DP * tol
    end if
  end function chg_min

  !> all the values are finite on all the processes
  logical function all_finite( a )
    real(RP), intent(in) :: a(:,:,:)
    all_finite = nint( gmax( real( count( .not. ( abs(a) <= huge(1.0_RP) ) ), DP ) ) ) == 0
  end function all_finite

  !> all the values of a (four dimensions) finite, over all the processes
  logical function all_finite4( a )
    real(RP), intent(in) :: a(:,:,:,:)
    all_finite4 = nint( gmax( real( count( .not. ( abs(a) <= huge(1.0_RP) ) ), DP ) ) ) == 0
  end function all_finite4

  !-----------------------------------------------------------------------------
  !> T4: a uniform velocity in the direction dir (XDIR: MOMX, YDIR: MOMY) is kept
  subroutine test_t4( dir )
    integer, intent(in) :: dir
    real(RP), parameter :: U0 = 10.0_RP, V0 = -5.0_RP
    ! the tolerance: 1e3 in double precision; 30 in single precision (FVM-HEVE; measured 1.2), in which the change
    ! by the step is only a few thousand units of epsilon
    real(RP), parameter :: TOL4 = merge( 1.0E3_RP, 30.0_RP, RP == DP )
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(RP), allocatable :: zf(:,:,:), dv(:,:,:), lhs(:,:,:), rhs(:,:,:), sc(:,:,:), tse(:,:,:,:)
    character(len=4) :: vname
    real(DP) :: scale, change
    integer :: k, i, j, iee_, jee_

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    allocate( zf(KA,IA,JA), dv(KA,IA,JA), lhs(KA,IA,JA), rhs(KA,IA,JA), sc(KA,IA,JA) )
    call set_fields
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    coriolis(:,:) = 0.0_RP
    ! the numerical diffusion only of the density, larger (in all the three directions)
    num_diff(:,:,:,I_MOMZ:I_RHOT,:) = 0.0_RP
    num_diff(:,:,:,I_DENS,:) = 10.0_RP * num_diff(:,:,:,I_DENS,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    state(:,:,:,:) = state_init(:,:,:,:)
    call setup_dyn( trim(scheme), 'RK4' )

    ! no pressure gradient: DPRES = 0
    state(:,:,:,1) = ref_dens(:,:,:)
    state(:,:,:,5) = ref_rhot(:,:,:)
    state(:,:,:,2:4) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( dir == XDIR ) then
          ! U0 times the mass of the cell of MOMX divided by its volume
          if ( PRC_TwoD .or. i == IA ) then
             state(k,i,j,3) = U0 * state(k,i,j,1)
          else
             state(k,i,j,3) = U0 * 0.5_RP * ( state(k,i,j,1) * VOL_XYZ(k,i,j) + state(k,i+1,j,1) * VOL_XYZ(k,i+1,j) ) &
                            / VOL_UYZ(k,i,j)
          end if
       else
          if ( j == JA ) then
             state(k,i,j,4) = V0 * state(k,i,j,1)
          else
             state(k,i,j,4) = V0 * 0.5_RP * ( state(k,i,j,1) * VOL_XYZ(k,i,j) + state(k,i,j+1,1) * VOL_XYZ(k,i,j+1) ) &
                            / VOL_XVZ(k,i,j)
          end if
       end if
    end do
    end do
    end do
    state0(:,:,:,:) = state(:,:,:,:)
    dpres0(:,:,:) = 0.0_RP
    tend_s(:,:,:,:) = 0.0_RP
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) then
       ! the slow terms at the first stage (the stage is the time n): the slow tendencies of the momenta, a step of
       ! dts with them, and the mass flux of the time n returned; no divergence damping (DDIV = 0)
       allocate( tse(KA,IA,JA,5) )
       tse(:,:,:,:) = 0.0_RP
       ddiv(:,:,:) = 0.0_RP
       call se_slow( .true., mflx, tflx, tse )
       rk(:,:,:,:) = state0(:,:,:,:)
       rk(:,:,:,3:4) = state0(:,:,:,3:4) + dts * tse(:,:,:,3:4)
       deallocate( tse )
    else
       call short_step( rk, mflx, tflx, 0.0_RP )
    end if

    ! the mass fluxes at IE+1 and JE+1 are those computed by the neighbour process: exchanged. The halos at the
    ! lateral boundaries are not filled: there the held mass fluxes given are kept, and so are those of the
    ! neighbour in the corners (X(IS-1|IE, JE+1), Y(IE+1, JS-1|JE)), which no process sends
    if ( .not. PRC_TwoD ) call COMM_vars8( mflx(:,:,:,XDIR), 1 )
    call COMM_vars8( mflx(:,:,:,YDIR), 2 )
    if ( .not. PRC_TwoD ) call COMM_wait( mflx(:,:,:,XDIR), 1, .false. )
    call COMM_wait( mflx(:,:,:,YDIR), 2, .false. )

    ! the divergence of the mass fluxes [kg/s]: X and Y returned (the held ones included), and the
    ! explicit vertical mass flux of the stage (only the numerical diffusion: no MOMZ, J13G or J23G);
    ! up to IE+1 and JE+1 (for MOMX at IE and MOMY at JE toward a neighbour process)
    zf(:,:,:) = 0.0_RP
    do j = JS, JE+1
    do i = IS, IE+merge(0,1,PRC_TwoD)
    do k = KS, KE-1
       zf(k,i,j) = gsqrt(k,i,j,I_XYW) * num_diff(k,i,j,I_DENS,ZDIR) / ( mapf(i,j,1,I_XY) * mapf(i,j,2,I_XY) ) &
                 * CDX(i) * CDY(j)
    end do
    end do
    end do
    dv(:,:,:) = 0.0_RP
    do j = JS, JE+1
    do i = IS, IE+merge(0,1,PRC_TwoD)
    do k = KS, KE
       dv(k,i,j) = ( mflx(k,i,j,YDIR) - mflx(k,i,j-1,YDIR) ) * CDZ(k) * CDX(i) + zf(k,i,j) - zf(k-1,i,j)
       if ( .not. PRC_TwoD ) dv(k,i,j) = dv(k,i,j) + ( mflx(k,i,j,XDIR) - mflx(k,i-1,j,XDIR) ) * CDZ(k) * CDY(j)
    end do
    end do
    end do

    lhs(:,:,:) = 0.0_RP
    rhs(:,:,:) = 0.0_RP
    sc (:,:,:) = 0.0_RP
    if ( dir == XDIR ) then
       vname = 'MOMX'
       iee_ = IEH
       if ( PRC_TwoD ) iee_ = IS
       do j = JS, JE
       do i = IS, iee_
       do k = KS, KE
          lhs(k,i,j) = VOL_UYZ(k,i,j) * ( rk(k,i,j,3) - state0(k,i,j,3) )
          if ( PRC_TwoD ) then
             rhs(k,i,j) = - dts * U0 * dv(k,i,j)
          else
             rhs(k,i,j) = - dts * U0 * 0.5_RP * ( dv(k,i,j) + dv(k,i+1,j) )
          end if
          sc(k,i,j) = VOL_UYZ(k,i,j) * abs( state0(k,i,j,3) )
       end do
       end do
       end do
    else
       vname = 'MOMY'
       jee_ = JEH
       do j = JS, jee_
       do i = IS, IE
       do k = KS, KE
          lhs(k,i,j) = VOL_XVZ(k,i,j) * ( rk(k,i,j,4) - state0(k,i,j,4) )
          rhs(k,i,j) = - dts * V0 * 0.5_RP * ( dv(k,i,j) + dv(k,i,j+1) )
          sc(k,i,j) = VOL_XVZ(k,i,j) * abs( state0(k,i,j,4) )
       end do
       end do
       end do
    end if
    call ATMOS_DYN_finalize

    ! (the collective reductions are made on all the processes, not in the output of the rank 0)
    scale = gmaxabs( sc )
    change = gmaxabs( rhs )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T4 ', vname, &
         ': largest change of the mass times the velocity / (eps * scale) = ', &
         change / ( scale * real( epsilon(1.0_RP), DP ) )
    call AssertEqual( 'T4 '//vname//' changed', .true., &
         change > chg_min( 1.0E6_DP, real( TOL4, DP ) ) * real( epsilon(1.0_RP), DP ) * scale )
    call check_scaled( 'T4', vname//' uniform velocity kept', rhs, lhs, scale, TOL4 )

    call set_fields
    deallocate( rk, mflx, tflx, zf, dv, lhs, rhs, sc )
  end subroutine test_t4

  !-----------------------------------------------------------------------------
  !> T11: invariants of ATMOS_DYN (the new variables of the large step)
  subroutine test_t11( tinteg_, fct_t_, fct_m_, tlarge_ )
    use mpi, only: MPI_SUM
    character(len=*), intent(in) :: tinteg_
    character(len=*), intent(in), optional :: tlarge_ ! the large time integrator (FVM-HEVI-SplitExplicit)
    character(len=H_SHORT) :: tinteg
    logical,          intent(in), optional :: fct_t_ ! FLAG_FCT_T (.false. if not given)
    logical,          intent(in), optional :: fct_m_ ! FLAG_FCT_MOMENTUM (.false. if not given): with set_jumps
    ! the tolerance of the totals: 1e3 in double precision, 30 in single precision (FVM-HEVE; measured at most 0.04)
    real(DP), parameter :: TOL11 = merge( 1.0E3_DP, 30.0_DP, RP == DP )
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), vol(:,:,:), res_n(:,:,:,:), res_l(:,:,:,:)
    logical :: fct_m
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    logical,  allocatable :: bnd(:,:,:)
    real(DP) :: ndiff, mass(0:1), theta(0:2), sbuf(5), rbuf(5), rel, relt, chgt
    integer  :: iv, i, j, k, ierr

    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), bnd(IA,JA,5), vol(KA,IA,JA) )
    tinteg = tinteg_
    if ( present(tlarge_) ) tinteg = trim(tinteg_)//'/'//trim(tlarge_)
    fct_m = .false.
    if ( present(fct_m_) ) fct_m = fct_m_
    call set_fields
    if ( fct_m ) call set_jumps
    ! a heating with a non-zero total (that of the periodic waves vanishes); larger in single precision (FVM-HEVE),
    ! so that its change of the total is many units of epsilon
    tend(:,:,:,5) = tend(:,:,:,5) + merge( 1.0E-3_RP, 1.0E-1_RP, RP == DP )
    ! the volumes of the cells of the metric (VOL_XYZ of the setup, which ATMOS_DYN_finalize releases)
    call setup_dyn( trim(scheme), tinteg_ )
    vol(:,:,:) = VOL_XYZ(:,:,:)
    call ATMOS_DYN_finalize
    call run_dyn( trim(scheme), tinteg_, res, resq, fct_t_=fct_t_, fct_m_=fct_m, tlarge_=tlarge_ )
    if ( fct_m ) then
       ! the limiter is active (limiter_regions)
       allocate( res_n(KA,IA,JA,5), res_l(KA,IA,JA,5) )
       call run_dyn( trim(scheme), tinteg_, res_n, resq, fct_t_=fct_t_ )
       call run_dyn( trim(scheme), tinteg_, res_l, resq, ftype_='UD1' )
       call limiter_regions( 'T11', trim(tinteg)//'+FCT_M', res, res_n, res_l )
       deallocate( res_n, res_l )
       ! resq of the run with the FCT
       call run_dyn( trim(scheme), tinteg_, res, resq, fct_t_=fct_t_, fct_m_=fct_m )
    end if

    ! all the results are finite
    do iv = 1, 5
       call AssertEqual( 'T11 '//trim(tinteg)//' '//VNAME(iv)//' finite', .true., all_finite( res(KS:KE,:,:,iv) ) )
    end do
    do iv = 1, QA
       call AssertEqual( 'T11 '//trim(tinteg)//' '//trim(TRACER_NAME(iv))//' finite', .true., all_finite( resq(KS:KE,:,:,iv) ) )
    end do

    ! the columns in the halos at the lateral boundaries, and the boundary faces of MOMX and MOMY
    do j = 1, JA
    do i = 1, IA
       bnd(i,j,:) = ( BND_W .and. i < IS ) .or. ( BND_E .and. i > IE ) .or. ( BND_S .and. j < JS ) .or. ( BND_N .and. j > JE )
       bnd(i,j,3) = bnd(i,j,3) .or. ( BND_E .and. i == IE )
       bnd(i,j,4) = bnd(i,j,4) .or. ( BND_N .and. j == JE )
    end do
    end do
    do iv = 1, 5
       ndiff = 0.0_DP
       do j = 1, JA
       do i = 1, IA
          if ( bnd(i,j,iv) ) ndiff = ndiff + count( res(KS:KE,i,j,iv) /= state_init(KS:KE,i,j,iv) )
       end do
       end do
       ndiff = gmax( ndiff )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,I0)') 'test_atmos_dyn_hevi_massflux: T11 ', trim(tinteg), VNAME(iv), &
            ': points at the lateral boundaries differing from the initial state = ', nint(ndiff)
       call AssertEqual( 'T11 '//trim(tinteg)//' '//VNAME(iv)//' at the lateral boundaries kept', .true., ndiff == 0.0_DP )
    end do

    ! the total mass and the total Theta (VOL_XYZ RHOT): initial, after the step, and the total of the
    ! tendency of RHOT given (constant over the stages: the total Theta changes by dtl times it)
    mass(:) = 0.0_DP
    theta(:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       mass(0) = mass(0) + real( vol(k,i,j), DP ) * real( state_init(k,i,j,1), DP )
       mass(1) = mass(1) + real( vol(k,i,j), DP ) * real( res(k,i,j,1), DP )
       theta(0) = theta(0) + real( vol(k,i,j), DP ) * real( state_init(k,i,j,5), DP )
       theta(1) = theta(1) + real( vol(k,i,j), DP ) * real( res(k,i,j,5), DP )
       theta(2) = theta(2) + real( vol(k,i,j), DP ) * real( tend(k,i,j,5), DP )
    end do
    end do
    end do
    sbuf(1:2) = mass(:)
    sbuf(3:5) = theta(:)
    call MPI_Allreduce(sbuf, rbuf, 5, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    mass(:) = rbuf(1:2)
    theta(:) = rbuf(3:5)
    rel = abs( mass(1) - mass(0) ) / ( mass(0) * real( epsilon(1.0_RP), DP ) )
    relt = abs( theta(1) - theta(0) - real( dtl, DP ) * theta(2) ) / ( theta(0) * real( epsilon(1.0_RP), DP ) )
    chgt = abs( theta(1) - theta(0) ) / ( theta(0) * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES10.3,A,L1)') 'test_atmos_dyn_hevi_massflux: T11 ', &
         trim(tinteg), ' change of the total mass / (eps * mass) = ', rel, &
         ', of the total Theta less dtl * the total RHOT_t / (eps * Theta) = ', relt, ' (the change ', chgt, &
         '); periodic: ', ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y
    if ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) then
       call AssertEqual( 'T11 '//trim(tinteg)//' total mass kept', .true., rel <= TOL11 )
       ! the tendency changes the total Theta, so that the check is not of an unchanged state
       call AssertEqual( 'T11 '//trim(tinteg)//' total Theta changed by the tendency', .true., chgt > chg_min( 1.0E6_DP, TOL11 ) )
       call AssertEqual( 'T11 '//trim(tinteg)//' total Theta kept', .true., relt <= TOL11 )
    end if

    call set_fields
    deallocate( res, resq, bnd, vol )
  end subroutine test_t11

  !-----------------------------------------------------------------------------
  !> T13: the oracle of the advection of the momenta (directions periodic in both x (or 2-D) and y)
  subroutine test_t13
    character(len=3), parameter :: FTYPE(2) = [ 'CD2', 'UD1' ]
    character(len=4), parameter :: VNAME(3) = [ 'MOMX', 'MOMY', 'MOMZ' ]
    real(RP), parameter :: M1 = 1.25_RP, M2 = 0.8_RP ! the map factors, uniform
    ! about 10 times the largest difference measured (4.0, gfortran -O0); 16 in single precision (FVM-HEVE; measured
    ! 3.8), in which the changes by the advection are a few hundred to a few thousand units of epsilon
    real(RP), parameter :: TOL = merge( 50.0_RP, 16.0_RP, RP == DP )
    real(RP), allocatable :: rk(:,:,:,:), rk0(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), mom(:,:,:,:)
    real(RP), allocatable :: inc(:,:,:,:,:), adv(:,:,:,:,:)
    real(RP), allocatable :: cm(:,:,:), vu(:,:,:), vv(:,:,:), fx(:,:,:), fy(:,:,:), fz(:,:,:), u(:,:,:), v(:,:,:)
    real(RP), allocatable :: vw(:,:,:), w(:,:,:), adv2(:,:,:,:,:), fx0(:,:,:), fy0(:,:,:), fz0(:,:,:), tse(:,:,:,:)
    real(RP) :: mm, flx(2)
    real(DP) :: scale(3), diff, change
    integer  :: n, iv, k, i, j, l, iee_, nv, kzs, kze, pass, npass

    allocate( rk(KA,IA,JA,5), rk0(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), mom(KA,IA,JA,3) )
    allocate( inc(KA,IA,JA,3,2), adv(KA,IA,JA,3,2) )
    allocate( cm(KA,IA,JA), vu(KA,IA,JA), vv(KA,IA,JA), fx(KA,IA,JA), fy(KA,IA,JA), fz(KA,IA,JA) )
    allocate( u(KA,IA,JA), v(KA,IA,JA), vw(KA,IA,JA), w(KA,IA,JA) )
    ! FVM-HEVE (explicit core): also MOMZ, on the levels whose two faces in z are inner faces (KS+1 to KE-2; the
    ! faces at the levels KS and KE have their own boundary values in the fluxes)
    nv = 2
    kzs = KS + 1
    kze = KE - 2
    if ( scheme == 'FVM-HEVE' .or. scheme == 'FVM-HEVI-SplitExplicit' ) then
       if ( kze >= kzs ) then
          nv = 3
       else
          if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T13 MOMZ is skipped (KMAX < 4: no inner level)'
       end if
    end if
    call set_fields
    ! flat terrain, no Coriolis force, uniform map factors (no metric term), no numerical diffusion and no Rayleigh
    ! damping (that of MOMZ of the stage, issue #4112); GSQRT varies
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    coriolis(:,:) = 0.0_RP
    mapf(:,:,1,:) = M1
    mapf(:,:,2,:) = M2
    num_diff(:,:,:,:,:) = 0.0_RP
    wdamp_coef(:) = 0.0_RP
    ! the stage: the density varies by 20 %, and the velocities change their signs
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       state(k,i,j,1) = ref_dens(k,i,j) * ( 1.0_RP + 0.2_RP * wave(130,k,i,j) )
       state(k,i,j,2) = ref_dens(k,i,j) * 0.5_RP * wave(131,k,i,j)
       state(k,i,j,3) = ref_dens(k,i,j) * ( 1.0_RP + 3.0_RP * wave(132,k,i,j) )
       state(k,i,j,4) = ref_dens(k,i,j) * ( -0.5_RP + 3.0_RP * wave(133,k,i,j) )
       state(k,i,j,5) = state(k,i,j,1) * ref_pott(k,i,j)
    end do
    end do
    end do
    state(1:KS-1,:,:,2) = 0.0_RP
    state(KE:KA ,:,:,2) = 0.0_RP
    mom(:,:,:,:) = state(:,:,:,2:4)

    ! the short step with the stage momenta and without them (otherwise the same): the difference of MOMX
    ! and MOMY is dts times the advection, the only term of their equations that depends on the momenta of the
    ! stage here (the pressure is that of the stage)
    do n = 1, 2
       call setup_dyn( trim(scheme), 'RK4', ftype_=FTYPE(n) )
       state(:,:,:,2:4) = mom(:,:,:,:)
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       if ( scheme == 'FVM-HEVI-SplitExplicit' ) then
          ! the slow terms of a later stage (first = .false.): the mass flux given (mflx_init, another state) is read
          ! by the momenta only at the held faces (the flux of Theta reads it on all the faces, issue #3894: T44);
          ! dts times the slow tendencies, with and without the momenta of the stage
          allocate( tse(KA,IA,JA,5) )
          state0(:,:,:,:) = state(:,:,:,:)
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx, tflx, tse )
          rk(:,:,:,:) = dts * tse(:,:,:,:)
          state(:,:,:,2:4) = 0.0_RP
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx, tflx, tse )
          rk0(:,:,:,:) = dts * tse(:,:,:,:)
          deallocate( tse )
       else
       call short_step( rk, mflx, tflx, 0.0_RP )
       state(:,:,:,2:4) = 0.0_RP
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk0, mflx, tflx, 0.0_RP )
       end if
       inc(:,:,:,1:2,n) = rk(:,:,:,3:4) - rk0(:,:,:,3:4)
       inc(:,:,:,3,n) = rk(:,:,:,2) - rk0(:,:,:,2)
       call ATMOS_DYN_finalize
    end do
    state(:,:,:,2:4) = mom(:,:,:,:)

    ! the oracle, in the present variables from the definition: the flux of a momentum through a face of its
    ! cell is the mean of the mass fluxes [kg/s] through the two faces of the cells of DENS that it spans
    ! times the velocity at the face (CD2: the mean of the two velocities, UD1: the upwind one by the sign of
    ! that mass flux); the velocity is the momentum times the volume of its cell divided by the mass of the
    ! cell (the mean of the masses of the two cells of DENS; in 2-D the cell of MOMX is that of DENS)
    cm(:,:,:) = 0.0_RP
    vu(:,:,:) = 0.0_RP
    vv(:,:,:) = 0.0_RP
    fx(:,:,:) = 0.0_RP
    fy(:,:,:) = 0.0_RP
    fz(:,:,:) = 0.0_RP
    u (:,:,:) = 0.0_RP
    v (:,:,:) = 0.0_RP
    vw(:,:,:) = 0.0_RP
    w (:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       cm(k,i,j) = state(k,i,j,1) * gsqrt(k,i,j,I_XYZ) * CDZ(k) * CDX(i) * CDY(j) / ( M1 * M2 )
       fy(k,i,j) = mom(k,i,j,3) * gsqrt(k,i,j,I_XVZ) * CDZ(k) * CDX(i) / M1
       if ( PRC_TwoD ) then
          vu(k,i,j) = gsqrt(k,i,j,I_XYZ) * CDZ(k) * CDX(i) * CDY(j) / ( M1 * M2 )
       else
          fx(k,i,j) = mom(k,i,j,2) * gsqrt(k,i,j,I_UYZ) * CDZ(k) * CDY(j) / M2
          if ( i < IA ) vu(k,i,j) = gsqrt(k,i,j,I_UYZ) * CDZ(k) * FDX(i) * CDY(j) / ( M1 * M2 )
       end if
       if ( j < JA ) vv(k,i,j) = gsqrt(k,i,j,I_XVZ) * CDZ(k) * CDX(i) * FDY(j) / ( M1 * M2 )
       ! zero at KS-1 and KE
       if ( k < KE ) fz(k,i,j) = mom(k,i,j,1) * CDX(i) * CDY(j) / ( M1 * M2 ) * J33G
    end do
    end do
    end do
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       if ( PRC_TwoD ) then
          u(k,i,j) = mom(k,i,j,2) / state(k,i,j,1)
       else if ( i < IA ) then
          u(k,i,j) = mom(k,i,j,2) * vu(k,i,j) / ( 0.5_RP * ( cm(k,i,j) + cm(k,i+1,j) ) )
       end if
       if ( j < JA ) v(k,i,j) = mom(k,i,j,3) * vv(k,i,j) / ( 0.5_RP * ( cm(k,i,j) + cm(k,i,j+1) ) )
       ! the cell of MOMZ spans the cells of DENS at k and k+1
       if ( k < KE ) then
          vw(k,i,j) = gsqrt(k,i,j,I_XYW) * FDZ(k) * CDX(i) * CDY(j) / ( M1 * M2 )
          w(k,i,j) = mom(k,i,j,1) * vw(k,i,j) / ( 0.5_RP * ( cm(k,i,j) + cm(k+1,i,j) ) )
       end if
    end do
    end do
    end do

    ! FVM-HEVI-SplitExplicit: the control of the oracle with the mass fluxes given (mflx_init, another state; the
    ! option a2 of the plan) in place of those of the stage, computed first (pass 2)
    npass = 1
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) npass = 2
    allocate( adv2(KA,IA,JA,3,2), fx0(KA,IA,JA), fy0(KA,IA,JA), fz0(KA,IA,JA) )
    fx0(:,:,:) = fx(:,:,:)
    fy0(:,:,:) = fy(:,:,:)
    fz0(:,:,:) = fz(:,:,:)
    do pass = npass, 1, -1
    if ( pass == 2 ) then
       do j = 1, JA
       do i = 1, IA
       do k = KS, KE
          fx(k,i,j) = mflx_init(k,i,j,XDIR) * CDZ(k) * CDY(j)
          fy(k,i,j) = mflx_init(k,i,j,YDIR) * CDZ(k) * CDX(i)
          fz(k,i,j) = mflx_init(k,i,j,ZDIR) * CDX(i) * CDY(j)
       end do
       end do
       end do
    else
       fx(:,:,:) = fx0(:,:,:)
       fy(:,:,:) = fy0(:,:,:)
       fz(:,:,:) = fz0(:,:,:)
    end if
    adv(:,:,:,:,:) = 0.0_RP
    iee_ = IE
    if ( PRC_TwoD ) iee_ = IS
    do n = 1, 2
    do j = JS, JE
    do i = IS, iee_
    do k = KS, KE
       ! MOMX: the faces in x at the centres i and i+1, in y at (u,v) j-1 and j, in z at (u,y,w) k-1 and k
       adv(k,i,j,1,n) = 0.0_RP
       if ( .not. PRC_TwoD ) then
          do l = 0, 1
             mm = 0.5_RP * ( fx(k,i+l-1,j) + fx(k,i+l,j) )
             flx(l+1) = mm * face( n, mm, u(k,i+l-1,j), u(k,i+l,j) )
          end do
          adv(k,i,j,1,n) = adv(k,i,j,1,n) - ( flx(2) - flx(1) )
       end if
       do l = 0, 1
          if ( PRC_TwoD ) then
             mm = fy(k,i,j+l-1)
          else
             mm = 0.5_RP * ( fy(k,i,j+l-1) + fy(k,i+1,j+l-1) )
          end if
          flx(l+1) = mm * face( n, mm, u(k,i,j+l-1), u(k,i,j+l) )
       end do
       adv(k,i,j,1,n) = adv(k,i,j,1,n) - ( flx(2) - flx(1) )
       do l = 0, 1
          flx(l+1) = 0.0_RP
          if ( k+l-1 >= KS .and. k+l-1 <= KE-1 ) then
             if ( PRC_TwoD ) then
                mm = fz(k+l-1,i,j)
             else
                mm = 0.5_RP * ( fz(k+l-1,i,j) + fz(k+l-1,i+1,j) )
             end if
             flx(l+1) = mm * face( n, mm, u(k+l-1,i,j), u(k+l,i,j) )
          end if
       end do
       adv(k,i,j,1,n) = adv(k,i,j,1,n) - ( flx(2) - flx(1) )
       adv(k,i,j,1,n) = dts * adv(k,i,j,1,n) / vu(k,i,j)

       ! MOMY: the faces in x at (u,v) i-1 and i, in y at the centres j and j+1, in z at (x,v,w) k-1 and k
       adv(k,i,j,2,n) = 0.0_RP
       if ( .not. PRC_TwoD ) then
          do l = 0, 1
             mm = 0.5_RP * ( fx(k,i+l-1,j) + fx(k,i+l-1,j+1) )
             flx(l+1) = mm * face( n, mm, v(k,i+l-1,j), v(k,i+l,j) )
          end do
          adv(k,i,j,2,n) = adv(k,i,j,2,n) - ( flx(2) - flx(1) )
       end if
       do l = 0, 1
          mm = 0.5_RP * ( fy(k,i,j+l-1) + fy(k,i,j+l) )
          flx(l+1) = mm * face( n, mm, v(k,i,j+l-1), v(k,i,j+l) )
       end do
       adv(k,i,j,2,n) = adv(k,i,j,2,n) - ( flx(2) - flx(1) )
       do l = 0, 1
          flx(l+1) = 0.0_RP
          if ( k+l-1 >= KS .and. k+l-1 <= KE-1 ) then
             mm = 0.5_RP * ( fz(k+l-1,i,j) + fz(k+l-1,i,j+1) )
             flx(l+1) = mm * face( n, mm, v(k+l-1,i,j), v(k+l,i,j) )
          end if
       end do
       adv(k,i,j,2,n) = adv(k,i,j,2,n) - ( flx(2) - flx(1) )
       adv(k,i,j,2,n) = dts * adv(k,i,j,2,n) / vv(k,i,j)

       ! MOMZ (the inner levels): the faces in x at (u,y,w) i-1 and i, in y at (x,v,w) j-1 and j (the mean of the mass
       ! fluxes at k and k+1), in z at the centres k and k+1 (the mean of the vertical mass fluxes at k-1 and k, k and
       ! k+1)
       adv(k,i,j,3,n) = 0.0_RP
       if ( k >= kzs .and. k <= kze ) then
          if ( .not. PRC_TwoD ) then
             do l = 0, 1
                mm = 0.5_RP * ( fx(k,i+l-1,j) + fx(k+1,i+l-1,j) )
                flx(l+1) = mm * face( n, mm, w(k,i+l-1,j), w(k,i+l,j) )
             end do
             adv(k,i,j,3,n) = adv(k,i,j,3,n) - ( flx(2) - flx(1) )
          end if
          do l = 0, 1
             mm = 0.5_RP * ( fy(k,i,j+l-1) + fy(k+1,i,j+l-1) )
             flx(l+1) = mm * face( n, mm, w(k,i,j+l-1), w(k,i,j+l) )
          end do
          adv(k,i,j,3,n) = adv(k,i,j,3,n) - ( flx(2) - flx(1) )
          do l = 0, 1
             mm = 0.5_RP * ( fz(k+l-1,i,j) + fz(k+l,i,j) )
             flx(l+1) = mm * face( n, mm, w(k+l-1,i,j), w(k+l,i,j) )
          end do
          adv(k,i,j,3,n) = adv(k,i,j,3,n) - ( flx(2) - flx(1) )
          adv(k,i,j,3,n) = dts * adv(k,i,j,3,n) / vw(k,i,j)
       end if
    end do
    end do
    end do
    end do
    if ( pass == 2 ) adv2(:,:,:,:,:) = adv(:,:,:,:,:)
    end do

    ! the scale: the largest momentum at the beginning of the step, to which the change is added
    do iv = 1, 2
       scale(iv) = gmaxabs( state0(KS:KE,IS:iee_,JS:JE,2+iv) )
    end do
    ! MOMZ: the largest of the three momenta (its fluxes are the horizontal mass fluxes times the vertical velocity,
    ! which is much smaller than the horizontal ones)
    scale(3) = max( gmaxabs( state0(KS:KE-1,IS:iee_,JS:JE,2) ), scale(1), scale(2) )
    if ( npass == 2 ) then
       do n = 1, 2
       do iv = 1, 2
          diff = gmaxabs( adv2(KS:KE,IS:iee_,JS:JE,iv,n) - inc(KS:KE,IS:iee_,JS:JE,iv,n) ) &
               / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T13 ', FTYPE(n), &
               VNAME(iv), ': control, the oracle with the mass flux given / (eps * scale) = ', diff
          call AssertEqual( 'T13 '//FTYPE(n)//' '//VNAME(iv)//' control the mass flux given', .true., &
               diff > chg_min( 1.0E3_DP * real( TOL, DP ), real( TOL, DP ) ) )
       end do
       end do
    end if
    deallocate( adv2, fx0, fy0, fz0 )
    do n = 1, 2
    do iv = 1, nv
       if ( iv == 3 ) then
          change = gmaxabs( adv(kzs:kze,IS:iee_,JS:JE,iv,n) ) / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
       else
          change = gmaxabs( adv(KS:KE,IS:iee_,JS:JE,iv,n) ) / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
       end if
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T13 ', FTYPE(n), &
            VNAME(iv), ': largest change by the advection / (eps * scale) = ', change
       call AssertEqual( 'T13 '//FTYPE(n)//' '//VNAME(iv)//' changed', .true., change > chg_min( 1.0E6_DP, real( TOL, DP ) ) )
       if ( iv == 3 ) then
          call check_scaled( 'T13', FTYPE(n)//' '//VNAME(iv)//' advection', adv(kzs:kze,IS:iee_,JS:JE,iv,n), &
               inc(kzs:kze,IS:iee_,JS:JE,iv,n), scale(iv), TOL )
       else
          call check_scaled( 'T13', FTYPE(n)//' '//VNAME(iv)//' advection', adv(KS:KE,IS:iee_,JS:JE,iv,n), &
               inc(KS:KE,IS:iee_,JS:JE,iv,n), scale(iv), TOL )
       end if
    end do
    end do
    ! the two schemes differ beyond the tolerance, so that the oracle distinguishes them
    do iv = 1, nv
       if ( iv == 3 ) then
          diff = gmaxabs( inc(kzs:kze,IS:iee_,JS:JE,iv,2) - inc(kzs:kze,IS:iee_,JS:JE,iv,1) ) &
               / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
       else
          diff = gmaxabs( inc(KS:KE,IS:iee_,JS:JE,iv,2) - inc(KS:KE,IS:iee_,JS:JE,iv,1) ) &
               / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
       end if
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T13 ', VNAME(iv), &
            ': largest difference of UD1 from CD2 / (eps * scale) = ', diff
       call AssertEqual( 'T13 '//VNAME(iv)//' UD1 differs from CD2', .true., &
            diff > chg_min( 1.0E3_DP * real( TOL, DP ), real( TOL, DP ) ) )
    end do

    call set_fields
    deallocate( rk, rk0, mflx, tflx, mom, inc, adv, cm, vu, vv, fx, fy, fz, u, v, vw, w )
  end subroutine test_t13

  !> the velocity at a face between the values a (lower index) and b: CD2 (n = 1) the mean, UD1 (n = 2) the
  !! upwind one by the sign of the mass flux mm through the face
  real(RP) function face( n, mm, a, b )
    integer,  intent(in) :: n
    real(RP), intent(in) :: mm, a, b
    if ( n == 1 ) then
       face = 0.5_RP * ( a + b )
    else if ( mm >= 0.0_RP ) then
       face = a
    else
       face = b
    end if
  end function face

  !-----------------------------------------------------------------------------
  !> T9: the short step does not depend on IBLOCK and JBLOCK
  subroutine test_t9( fct_t, fct_m_ )
    logical, intent(in) :: fct_t ! FLAG_FCT_T
    logical, intent(in), optional :: fct_m_ ! FLAG_FCT_MOMENTUM (.false. if not given): with the velocities with jumps
    integer, parameter :: NC = 7
    integer, parameter :: IBL(NC) = [ 5, 10, 1, 2, 1, 1, 0 ] ! 0: IMAX
    integer, parameter :: JBL(NC) = [ 1,  2, 1, 2, 2, 0, 0 ] ! 0: JMAX
    logical :: fct_m
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(RP), allocatable :: rk_ref(:,:,:,:), mflx_ref(:,:,:,:), tflx_ref(:,:,:,:), rk_n(:,:,:,:), rk_l(:,:,:,:)
    character(len=H_MID) :: label
    integer :: ib, jb, ib_save, jb_save, c, iv, d
    logical :: first

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    allocate( rk_ref(KA,IA,JA,5), mflx_ref(KA,IA,JA,3), tflx_ref(KA,IA,JA,3) )
    fct_m = .false.
    if ( present(fct_m_) ) fct_m = fct_m_
    call set_fields
    if ( fct_m ) call set_jumps
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    ib_save = IBLOCK
    jb_save = JBLOCK
    first = .true.
    if ( fct_m ) then
       ! the limiter is active (M3 of the plan of issue #3869 PR 5): the results without the FCT of the momenta and of
       ! the low-order run (UD1 without the FCT)
       allocate( rk_n(KA,IA,JA,5), rk_l(KA,IA,JA,5) )
       call run_short( trim(scheme), rk_n, mflx, tflx, divdmp_coef, fct_t, .false. )
       call run_short( trim(scheme), rk_l, mflx, tflx, divdmp_coef, .false., .false., ftype_='UD1' )
    end if
    do c = 1, NC
       ib = IBL(c)
       jb = JBL(c)
       if ( ib == 0 ) ib = IMAX
       if ( jb == 0 ) jb = JMAX
       if ( mod(IMAX,ib) /= 0 .or. mod(JMAX,jb) /= 0 ) cycle
       IBLOCK = ib
       JBLOCK = jb
       call run_short( trim(scheme), rk, mflx, tflx, divdmp_coef, fct_t, fct_m )
       if ( first ) then
          rk_ref(:,:,:,:) = rk(:,:,:,:)
          mflx_ref(:,:,:,:) = mflx(:,:,:,:)
          tflx_ref(:,:,:,:) = tflx(:,:,:,:)
          first = .false.
          if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T9 reference: IBLOCK = ', ib, &
               ', JBLOCK = ', jb
          if ( fct_m ) call limiter_regions( 'T9', 'FCT_MOMENTUM', rk, rk_n, rk_l )
          cycle
       end if
       write(label,'(A,I0,A,I0,A,A)') 'IBLOCK=', ib, ' JBLOCK=', jb, trim(merge(' FCT_T','      ',fct_t)), &
            trim(merge(' FCT_MOMENTUM','             ',fct_m))
       do iv = 1, 5
          call check_scaled( 'T9', trim(label)//' '//VNAME(iv), rk_ref(KS:KE,IS:IE,JS:JE,iv), rk(KS:KE,IS:IE,JS:JE,iv), &
               gmaxabs( rk_ref(KS:KE,IS:IE,JS:JE,iv) ), 4.0_RP )
       end do
       do d = 1, 3
          call check_scaled( 'T9', trim(label)//' mass flux '//DNAME(d), mflx_ref(:,:,:,d), mflx(:,:,:,d), &
               gmaxabs( mflx_ref(:,:,:,d) ), 4.0_RP )
          call check_scaled( 'T9', trim(label)//' RHOT flux '//DNAME(d), tflx_ref(KS:KE,IS:IE,JS:JE,d), &
               tflx(KS:KE,IS:IE,JS:JE,d), gmaxabs( tflx_ref(KS:KE,IS:IE,JS:JE,d) ), 4.0_RP )
       end do
    end do
    IBLOCK = ib_save
    JBLOCK = jb_save
    call set_fields

    if ( fct_m ) deallocate( rk_n, rk_l )
    deallocate( rk, mflx, tflx, rk_ref, mflx_ref, tflx_ref )
  end subroutine test_t9

  !> the limiter of the momenta is active (M3 of the plan of issue #3869 PR 5): the fraction of the updated cells of
  !! the three momenta in which the result res_f (with the FCT of the momenta) differs beyond T20TOL epsilon times the
  !! scale (the largest value of the momentum without the FCT) both from res_n (without the FCT) and from res_l (the
  !! low-order run, UD1 without the FCT) is at least T9FRAC in each region: (i) the two cells next to a process seam,
  !! (ii) the cells next to a lateral boundary (i >= IE-2 and j >= JE-2 at the east and north, the held faces of
  !! MOMX and MOMY being at IE and JE), (iii) MOMZ at KS and KE-1, (iv) the rest. Which of (i) and (ii) must have
  !! cells follows from the configuration (decomposition, periodicity, 2-D); (iii) always; (iv) is asserted where it
  !! has cells. The fractions are printed
  subroutine limiter_regions( test, label, res_f, res_n, res_l )
    character(len=*), intent(in) :: test, label
    real(RP),         intent(in) :: res_f(KA,IA,JA,5), res_n(KA,IA,JA,5), res_l(KA,IA,JA,5)
    character(len=6), parameter :: RNAME(4) = [ 'seam  ', 'bound ', 'KS/KE ', 'rest  ' ]
    real(DP) :: ncell(4), nact(4), sc, tol
    logical  :: reg(4), need(4)
    integer  :: m, sd, iv, k, i, j, r
    character(len=4) :: name
    ncell(:) = 0.0_DP
    nact(:) = 0.0_DP
    do m = 1, 3
       call t20_mom( m, sd, iv, name )
       sc = gmaxabs( res_n(KS:KE,IS:IE,JS:JE,iv) )
       tol = real( T20TOL * epsilon(1.0_RP), DP ) * sc
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( .not. t20_upd( m, k, i, j ) ) cycle
          reg(1) = ( ( .not. PRC_TwoD ) .and. PRC_NUM_X > 1 .and. &
                     ( ( PRC_HAS_W .and. i <= IS+1 ) .or. ( PRC_HAS_E .and. i >= IE-1 ) ) ) &
                   .or. ( PRC_NUM_Y > 1 .and. ( ( PRC_HAS_S .and. j <= JS+1 ) .or. ( PRC_HAS_N .and. j >= JE-1 ) ) )
          reg(2) = ( BND_W .and. i <= IS+1 ) .or. ( BND_E .and. i >= IE-2 ) &
                   .or. ( BND_S .and. j <= JS+1 ) .or. ( BND_N .and. j >= JE-2 )
          reg(3) = m == 1 .and. ( k == KS .or. k == KE-1 )
          reg(4) = .not. ( reg(1) .or. reg(2) .or. reg(3) )
          do r = 1, 4
             if ( .not. reg(r) ) cycle
             ncell(r) = ncell(r) + 1.0_DP
             if ( abs( real( res_f(k,i,j,iv), DP ) - real( res_n(k,i,j,iv), DP ) ) > tol .and. &
                  abs( real( res_f(k,i,j,iv), DP ) - real( res_l(k,i,j,iv), DP ) ) > tol ) nact(r) = nact(r) + 1.0_DP
          end do
       end do
       end do
       end do
    end do
    need(1) = ( PRC_NUM_X > 1 .and. ( .not. PRC_TwoD ) ) .or. PRC_NUM_Y > 1
    need(2) = ( ( .not. PRC_PERIODIC_X ) .and. ( .not. PRC_TwoD ) ) .or. ( .not. PRC_PERIODIC_Y )
    need(3) = .true.
    do r = 1, 4
       ncell(r) = gsum( ncell(r) )
       nact(r) = gsum( nact(r) )
    end do
    need(4) = ncell(4) > 0.0_DP
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,4(1x,A,A,F7.4,A,I0,A))') 'test_atmos_dyn_hevi_massflux: ', test, label, &
         ': the limiter active in', ( trim(RNAME(r)), ' ', nact(r) / max( ncell(r), 1.0_DP ), ' (', nint(ncell(r)), ')', r = 1, 4 )
    do r = 1, 4
       if ( .not. need(r) ) cycle
       call AssertEqual( test//' '//label//' the limiter active: '//trim(RNAME(r)), .true., &
            ncell(r) > 0.0_DP .and. nact(r) >= T9FRAC * ncell(r) )
    end do
  end subroutine limiter_regions

  !-----------------------------------------------------------------------------
  !> T14: the Euler short time integrator equals one direct call of the short step from the same state (issue #3382)
  subroutine test_t14
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(RP), allocatable :: rk_e(:,:,:,:), mflx_e(:,:,:,:), tflx_e(:,:,:,:)
    integer :: iv, d

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    allocate( rk_e(KA,IA,JA,5), mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3) )
    call set_fields
    ! the Euler integrator starts the step from the stage
    state(:,:,:,:) = state0(:,:,:,:)
    call setup_dyn( trim(scheme), 'RK4' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp_coef )
    mflx_e(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk_e, mflx_e, tflx_e, divdmp_coef, euler=.true. )
    call ATMOS_DYN_finalize

    ! the same operations on the same values: bitwise
    do iv = 1, 5
       call check_scaled( 'T14', 'Euler '//VNAME(iv), rk(KS:KE,IS:IE,JS:JE,iv), rk_e(KS:KE,IS:IE,JS:JE,iv), &
            gmaxabs( rk(KS:KE,IS:IE,JS:JE,iv) ), 0.0_RP )
    end do
    do d = 1, 3
       call check_scaled( 'T14', 'Euler mass flux '//DNAME(d), mflx(KS:KE,IS:IE,JS:JE,d), mflx_e(KS:KE,IS:IE,JS:JE,d), &
            gmaxabs( mflx(KS:KE,IS:IE,JS:JE,d) ), 0.0_RP )
       call check_scaled( 'T14', 'Euler RHOT flux '//DNAME(d), tflx(KS:KE,IS:IE,JS:JE,d), tflx_e(KS:KE,IS:IE,JS:JE,d), &
            gmaxabs( tflx(KS:KE,IS:IE,JS:JE,d) ), 0.0_RP )
    end do

    deallocate( rk, mflx, tflx, rk_e, mflx_e, tflx_e )
    call set_fields
  end subroutine test_t14

  !-----------------------------------------------------------------------------
  !> T41: the lateral halos and the held faces after one call of the short time integrator (issue #3884)
  subroutine test_t41
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=9), parameter :: TINTS(5) = [ 'RK4      ', 'RK3      ', 'RK3WS2002', 'RK7s6o   ', 'RK11s8o  ' ]
    real(RP), allocatable :: sn(:,:,:,:), rkn(:,:,:,:), rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(RP), allocatable :: c1(:,:,:,:), c2(:,:,:,:)
    real(RP) :: a, h
    real(DP) :: nbnd(5), ndiff(5), nheld, nctl
    integer  :: t, nt, iv, k, i, j

    if ( .not. ( BND_W .or. BND_E .or. BND_S .or. BND_N ) ) then
       nbnd(1) = 0.0_DP
    else
       nbnd(1) = 1.0_DP
    end if
    if ( gsum( nbnd(1) ) == 0.0_DP ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T41 is skipped (no lateral boundary)'
       return
    end if

    allocate( sn(KA,IA,JA,5), rkn(KA,IA,JA,5), rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    allocate( c1(KA,IA,JA,5), c2(KA,IA,JA,5) )
    nt = 3
    if ( scheme == 'FVM-HEVE' ) nt = 5
    do t = 1, nt
       call set_fields
       state(:,:,:,:) = state_init(:,:,:,:)
       state0(:,:,:,:) = state(:,:,:,:)
       call setup_dyn( trim(scheme), trim(TINTS(t)) )
       ! the input of the integrator in the new variables (as short_step converts it; the metric is set up by
       ! setup_dyn)
       call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
            state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5) )
       c1(:,:,:,:) = sn(:,:,:,:)
       c2(:,:,:,:) = sn(:,:,:,:)
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef, ninteg=1, rkn_=rkn )
       call ATMOS_DYN_finalize

       nbnd(:) = 0.0_DP
       ndiff(:) = 0.0_DP
       ! the lateral halos at the boundaries (the points of ATMOS_DYN_Copy_boundary)
       do j = 1, JA
       do i = 1, IA
          if ( .not. ( ( BND_W .and. i < IS ) .or. ( BND_E .and. i > IE ) &
                  .or. ( BND_S .and. j < JS ) .or. ( BND_N .and. j > JE ) ) ) cycle
          do iv = 1, 5
          do k = KS, KE
             nbnd(iv) = nbnd(iv) + 1.0_DP
             if ( rkn(k,i,j,iv) /= sn(k,i,j,iv) ) ndiff(iv) = ndiff(iv) + 1.0_DP
          end do
          end do
       end do
       end do
       do iv = 1, 5
          nbnd(iv) = gsum( nbnd(iv) )
          ndiff(iv) = gsum( ndiff(iv) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,I0,A,I0,A)') 'test_atmos_dyn_hevi_massflux: T41 ', &
               trim(TINTS(t)), VNAME(iv), ': the lateral halos differ from the input on ', nint(ndiff(iv)), &
               ' of ', nint(nbnd(iv)), ' points'
          call AssertEqual( 'T41 '//trim(TINTS(t))//' the lateral halos '//VNAME(iv), 0, nint(ndiff(iv)) )
       end do

       ! the held faces MOMX(IE) (eastern boundary, 3-D) and MOMY(JE) (northern boundary)
       nheld = 0.0_DP
       ndiff(1) = 0.0_DP
       nctl = 0.0_DP
       do j = JS, JE
       do i = IS, IE
          do iv = 3, 4
             if ( iv == 3 .and. .not. ( BND_E .and. i == IE .and. ( .not. PRC_TwoD ) ) ) cycle
             if ( iv == 4 .and. .not. ( BND_N .and. j == JE ) ) cycle
             do k = KS, KE
                nheld = nheld + 1.0_DP
                a = sn(k,i,j,iv)
                if ( rkn(k,i,j,iv) /= a ) ndiff(1) = ndiff(1) + 1.0_DP
                ! the control: Heun's combination of RK3 of the same value
                h = ( a * 3.0_RP + c1(k,i,j,iv) * 3.0_RP - c2(k,i,j,iv) * 2.0_RP ) / 4.0_RP
                if ( h /= a ) nctl = nctl + 1.0_DP
             end do
          end do
       end do
       end do
       nheld = gsum( nheld )
       ndiff(1) = gsum( ndiff(1) )
       nctl = gsum( nctl )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,I0,A,I0,A,I0,A)') 'test_atmos_dyn_hevi_massflux: T41 ', &
            trim(TINTS(t)), ': the held faces differ from the input on ', nint(ndiff(1)), ' of ', nint(nheld), &
            ' points (the control, Heun''s combination of the input, on ', nint(nctl), ')'
       call AssertEqual( 'T41 '//trim(TINTS(t))//' the held faces', 0, nint(ndiff(1)) )
       if ( nheld > 0.0_DP ) &
            call AssertEqual( 'T41 '//trim(TINTS(t))//' control: Heun''s combination of the held faces', .true., &
                 nctl > 0.0_DP )
    end do

    deallocate( sn, rkn, rk, mflx, tflx, c1, c2 )
    call set_fields
  end subroutine test_t41

  !-----------------------------------------------------------------------------
  !> T15: one short step does not depend on the point of the linearization of the pressure (issue #3514)
  subroutine test_t15
    ! RT2P ( RHOT - REF_rhot ) is rounded relative to RT2P RHOT, about the full pressure, not to the deviation:
    ! measured at most 86 (MOMZ, the vertical mass flux 78), the lateral mass fluxes 0
    ! in single precision (FVM-HEVE) 300: measured 95 (MOMZ), and the control differs by a few thousand units of
    ! epsilon only
    real(RP), parameter :: TOL = merge( 1.0E3_RP, 300.0_RP, RP == DP )
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    real(RP), allocatable :: rk_a(:,:,:,:), mflx_a(:,:,:,:), tflx_a(:,:,:,:)
    real(RP), allocatable :: rk_b(:,:,:,:), mflx_b(:,:,:,:), tflx_b(:,:,:,:)
    real(RP), allocatable :: dpres0_a(:,:,:), ref_rhot_a(:,:,:)
    real(DP) :: scale(5), ctl, ctl_max
    integer :: iv, d

    allocate( rk_a(KA,IA,JA,5), mflx_a(KA,IA,JA,3), tflx_a(KA,IA,JA,3) )
    allocate( rk_b(KA,IA,JA,5), mflx_b(KA,IA,JA,3), tflx_b(KA,IA,JA,3) )
    allocate( dpres0_a(KA,IA,JA), ref_rhot_a(KA,IA,JA) )
    call set_fields
    state(:,:,:,:) = state_init(:,:,:,:)
    dpres0_a(:,:,:) = dpres0(:,:,:)
    ref_rhot_a(:,:,:) = ref_rhot(:,:,:)
    call setup_dyn( trim(scheme), 'RK4' )

    ! run A: the fields of set_fields (REF_rhot differs from RHOT of the stage, RT2P varies in k, i and j)
    mflx_a(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk_a, mflx_a, tflx_a, divdmp_coef )
    do iv = 1, 5
       scale(iv) = gmaxabs( rk_a(KS:KE,IS:IE,JS:JE,iv) )
    end do

    ! run B: REF_rhot equal to RHOT of the stage and the same pressure at the stage; below (above) the domain
    ! DPRES0 is that at KS+1 (KE-1) plus the same offset as in A
    call t15_set_b( dpres0_a, ref_rhot_a, .true. )
    mflx_b(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk_b, mflx_b, tflx_b, divdmp_coef )
    ! the pressures at the stage are equal up to rounding (the arithmetic differs)
    do iv = 1, 5
       call check_scaled( 'T15', 'linearization '//VNAME(iv), rk_a(KS:KE,IS:IE,JS:JE,iv), rk_b(KS:KE,IS:IE,JS:JE,iv), &
            scale(iv), TOL )
    end do
    do d = 1, 3
       call check_scaled( 'T15', 'linearization mass flux '//DNAME(d), mflx_a(KS:KE,IS:IE,JS:JE,d), &
            mflx_b(KS:KE,IS:IE,JS:JE,d), gmaxabs( mflx_a(KS:KE,IS:IE,JS:JE,d) ), TOL )
    end do

    ! control: DPRES0 below (above) the domain kept from A, so that it does not follow the level KS+1 (KE-1):
    ! the pressure there, read by the metric terms at KS (KE), differs, and so do MOMX and MOMY
    call t15_set_b( dpres0_a, ref_rhot_a, .false. )
    mflx_b(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk_b, mflx_b, tflx_b, divdmp_coef )
    ctl_max = 0.0_DP
    do iv = 3, 4
       ctl = gmaxabs( rk_b(KS:KE,IS:IE,JS:JE,iv) - rk_a(KS:KE,IS:IE,JS:JE,iv) ) / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T15 control ', VNAME(iv), &
            ': max |diff| / (eps * scale) = ', ctl
       ctl_max = max( ctl_max, ctl )
    end do
    call AssertEqual( 'T15 control beyond the tolerance', .true., &
         ctl_max > chg_min( 1.0E3_DP * real(TOL,DP), real(TOL,DP) ) )

    call ATMOS_DYN_finalize
    deallocate( rk_a, mflx_a, tflx_a, rk_b, mflx_b, tflx_b, dpres0_a, ref_rhot_a )
    call set_fields

  end subroutine test_t15

  !> T15: DPRES0 and REF_rhot of run B from those of run A (dpres0_a, ref_rhot_a): REF_rhot is RHOT of the stage and
  !! the pressure at the stage is the same; follow: DPRES0 below (above) the domain is that at KS+1 (KE-1) plus the
  !! offset of A, otherwise that of A
  subroutine t15_set_b( dpres0_a, ref_rhot_a, follow )
    real(RP), intent(in) :: dpres0_a(KA,IA,JA), ref_rhot_a(KA,IA,JA)
    logical,  intent(in) :: follow
    integer :: k, i, j
    do j = 1, JA
    do i = 1, IA
       do k = 1, KA
          ref_rhot(k,i,j) = state(k,i,j,5)
          dpres0  (k,i,j) = dpres0_a(k,i,j) + rt2p(k,i,j) * ( state(k,i,j,5) - ref_rhot_a(k,i,j) )
       end do
       if ( follow ) then
          dpres0(KS-1,i,j) = dpres0(KS+1,i,j) + ( dpres0_a(KS-1,i,j) - dpres0_a(KS+1,i,j) )
          dpres0(KE+1,i,j) = dpres0(KE-1,i,j) + ( dpres0_a(KE+1,i,j) - dpres0_a(KE-1,i,j) )
       else
          dpres0(KS-1,i,j) = dpres0_a(KS-1,i,j)
          dpres0(KE+1,i,j) = dpres0_a(KE+1,i,j)
       end if
    end do
    end do
  end subroutine t15_set_b

  !-----------------------------------------------------------------------------
  !> T5: the exchange of the velocities, after two calls of the short step with different velocities
  subroutine test_t5
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), uexp(:,:,:,:), vexp(:,:,:,:)
    real(DP) :: scale, change
    integer :: n, k, i, j

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), uexp(KA,IA,JA,2), vexp(KA,IA,JA,2) )
    call set_fields
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    call setup_dyn( trim(scheme), 'RK4' )
    do n = 1, 2
       ! the velocities of the call n (functions of the global index): the momenta are the velocities times the
       ! masses of their cells divided by their volumes (times the density at i = IA and j = JA, where the cell
       ! is not complete; the velocities there are those of the neighbour process or of the lateral boundary)
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          uexp(k,i,j,n) = 10.0_RP + 3.0_RP * wave(100+2*n,k,i,j)
          vexp(k,i,j,n) = -5.0_RP + 3.0_RP * wave(101+2*n,k,i,j)
          if ( PRC_TwoD .or. i == IA ) then
             state(k,i,j,3) = uexp(k,i,j,n) * state(k,i,j,1)
          else
             state(k,i,j,3) = uexp(k,i,j,n) &
                            * 0.5_RP * ( state(k,i,j,1) * VOL_XYZ(k,i,j) + state(k,i+1,j,1) * VOL_XYZ(k,i+1,j) ) &
                            / VOL_UYZ(k,i,j)
          end if
          if ( j == JA ) then
             state(k,i,j,4) = vexp(k,i,j,n) * state(k,i,j,1)
          else
             state(k,i,j,4) = vexp(k,i,j,n) &
                            * 0.5_RP * ( state(k,i,j,1) * VOL_XYZ(k,i,j) + state(k,i,j+1,1) * VOL_XYZ(k,i,j+1) ) &
                            / VOL_XVZ(k,i,j)
          end if
       end do
       end do
       end do
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef )
    end do
    !$acc update host(VELX, VELY)

    ! VELX on the inner rows, i = 1 to IA (3-D: IA from the eastern neighbour or at the eastern boundary)
    scale = gmaxabs( uexp(KS:KE,:,JS:JE,2) )
    if ( .not. PRC_TwoD ) then
       change = gmaxabs( uexp(KS:KE,IA:IA,JS:JE,2) - uexp(KS:KE,IA:IA,JS:JE,1) ) / ( scale * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
            'test_atmos_dyn_hevi_massflux: T5 VELX at IA: change from the first call / (eps * scale) = ', change
       call AssertEqual( 'T5 VELX at IA changed', .true., change > chg_min( 1.0E6_DP, 16.0_DP ) )
    end if
    call check_scaled( 'T5', 'VELX', uexp(KS:KE,:,JS:JE,2), VELX(KS:KE,:,JS:JE), scale, 16.0_RP )
    ! VELY on the inner columns, j = 1 to JA (JA from the northern neighbour or at the northern boundary)
    scale = gmaxabs( vexp(KS:KE,IS:IE,:,2) )
    change = gmaxabs( vexp(KS:KE,IS:IE,JA:JA,2) - vexp(KS:KE,IS:IE,JA:JA,1) ) / ( scale * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
         'test_atmos_dyn_hevi_massflux: T5 VELY at JA: change from the first call / (eps * scale) = ', change
    call AssertEqual( 'T5 VELY at JA changed', .true., change > chg_min( 1.0E6_DP, 16.0_DP ) )
    call check_scaled( 'T5', 'VELY', vexp(KS:KE,IS:IE,:,2), VELY(KS:KE,IS:IE,:), scale, 16.0_RP )
    call ATMOS_DYN_finalize

    call set_fields
    deallocate( rk, mflx, tflx, uexp, vexp )
  end subroutine test_t5

  !-----------------------------------------------------------------------------
  !> the number of the persistent variables of the grid, the probe registered here included (-1 without
  !! persistent communication); the probe is released by ATMOS_DYN_finalize (COMM_vars_finalize)
  integer function pc_count()
    integer :: vid
    if ( .not. allocated(pc_probe) ) then
       allocate( pc_probe(KA,IA,JA) )
       pc_probe(:,:,:) = 0.0_RP
       !$acc enter data copyin(pc_probe)
    end if
    vid = 1
    call COMM_vars8_init( 'probe', pc_probe, vid )
    pc_count = -1
    if ( vid > COMM_get_vsize_max() ) pc_count = vid - COMM_get_vsize_max()
  end function pc_count

  !> T7: the setup again (FVM-HEVE, FVM-HEVI twice, FVM-HEVE)
  subroutine test_t7
    integer, parameter :: NSEQ = 4
    character(len=H_SHORT), parameter :: SEQ(NSEQ) = [ character(len=H_SHORT) :: 'FVM-HEVE', 'FVM-HEVI', 'FVM-HEVI', &
                                                        'FVM-HEVE' ]
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    real(RP), allocatable :: res(:,:,:,:,:), resq(:,:,:,:,:)
    integer :: npc(NSEQ), n, iv
    real(DP) :: ndiff

    allocate( res(KA,IA,JA,5,NSEQ), resq(KA,IA,JA,QA,NSEQ) )
    call set_fields
    do n = 1, NSEQ
       call run_dyn( trim(SEQ(n)), 'RK4', res(:,:,:,:,n), resq(:,:,:,:,n), npc(n) )
    end do

    do iv = 1, 5
       ndiff = gmax( real( count( res(:,:,:,iv,3) /= res(:,:,:,iv,2) ), DP ) )
       call AssertEqual( 'T7 FVM-HEVI set up again '//VNAME(iv)//' bitwise', .true., ndiff == 0.0_DP )
       ndiff = gmax( real( count( res(:,:,:,iv,4) /= res(:,:,:,iv,1) ), DP ) )
       call AssertEqual( 'T7 FVM-HEVE set up again '//VNAME(iv)//' bitwise', .true., ndiff == 0.0_DP )
    end do
    ndiff = gmax( real( count( resq(:,:,:,:,3) /= resq(:,:,:,:,2) ) + count( resq(:,:,:,:,4) /= resq(:,:,:,:,1) ), DP ) )
    call AssertEqual( 'T7 tracers set up again bitwise', .true., ndiff == 0.0_DP )
    ! the schemes differ, so that the comparisons above are not of the same results
    call AssertEqual( 'T7 FVM-HEVI differs from FVM-HEVE', .true., &
         gmaxabs( res(KS:KE,IS:IE,JS:JE,3,2) - res(KS:KE,IS:IE,JS:JE,3,1) ) > 0.0_DP )

    if ( PRC_myrank == 0 ) write(*,'(1x,A,4(1x,I0))') &
         'test_atmos_dyn_hevi_massflux: T7 persistent variables of the grid at the setups (FVM-HEVE, FVM-HEVI x2,'// &
         ' FVM-HEVE):', npc(:)
    if ( npc(1) >= 0 ) then
       ! FVM-HEVE and FVM-HEVI register the same persistent variables (the velocities and the held mass fluxes);
       ! FVM-HEVI with IMPLICIT_SCHEME = CENTERED also the pressure of the implicit level (issue #4088)
       call AssertEqual( 'T7 persistent variables of FVM-HEVI set up again', npc(2), npc(3) )
       call AssertEqual( 'T7 persistent variables of FVM-HEVE set up again', npc(1), npc(4) )
       call AssertEqual( 'T7 persistent variables of FVM-HEVI - FVM-HEVE', merge( 1, 0, hevi_centered ), &
            npc(2) - npc(1) )
    else
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T7 persistent variables not checked', &
            ' (no persistent communication)'
    end if

    deallocate( res, resq )
  end subroutine test_t7

  !-----------------------------------------------------------------------------
  !> T8: ATMOS_DYN with RK4 and RK3; the inner values of the global domain are written
  !! (mode "write") or compared with those written (mode "compare")
  subroutine test_t8( mode )
    character(len=*), intent(in) :: mode
    character(len=4), parameter :: VNAME(6) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT', 'QV  ' ]
    real(RP), parameter :: T8TOL = 0.0_RP
    character(len=H_SHORT) :: T8TYPE
    ! the runs: the short time integrator, its label and FLAG_FCT_T; FVM-HEVE also with the FCT of RHOT and
    ! RK7s6o and RK11s8o
    character(len=H_SHORT) :: TINTEGS(6), TLABELS(6), TLARGES(6)
    logical :: TFCT(6), TFCTM(6)
    real(RP), allocatable :: res_n(:,:,:,:), res_l(:,:,:,:)
    integer :: nrun
    character(len=H_LONG) :: fname
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), buf(:,:,:), recv(:,:,:,:), glob(:,:,:), ref(:,:,:)
    integer :: hdr(4), t, iv, p, px, py, fid
    real(DP) :: diff, scale
    logical :: write_mode

    T8TYPE = scheme
    TINTEGS(1:2) = [ character(len=H_SHORT) :: 'RK4', 'RK3' ]
    TLABELS(1:2) = TINTEGS(1:2)
    TFCT(:) = .false.
    TFCTM(:) = .false.
    TLARGES(:) = 'EULER'
    nrun = 2
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) then
       ! the large time integrators (the short one is EULER)
       nrun = 3
       TINTEGS(1:3) = 'EULER'
       TLARGES(1:3) = [ character(len=H_SHORT) :: 'EULER', 'RK2', 'RK3WS2002' ]
       TLABELS(1:3) = TLARGES(1:3)
    end if
    if ( scheme == 'FVM-HEVE' ) then
       nrun = 4
       TINTEGS(3) = 'RK4'
       TLABELS(3) = 'RK4+FCT_T'
       TFCT(3) = .true.
       ! the FCT of the momenta and of RHOT, with the velocities with jumps (set_jumps)
       TINTEGS(4) = 'RK4'
       TLABELS(4) = 'RK4+FCT_M+FCT_T'
       TFCT(4) = .true.
       TFCTM(4) = .true.
       nrun = 6
       TINTEGS(5:6) = [ character(len=H_SHORT) :: 'RK7s6o', 'RK11s8o' ]
       TLABELS(5:6) = TINTEGS(5:6)
    end if

    write_mode = mode == 'write'
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) then
       write(fname,'(A,L1,L1,A)') 'test_atmos_dyn_se_massflux_t8_', PRC_PERIODIC_X, PRC_PERIODIC_Y, '.dat'
    else if ( scheme == 'FVM-HEVE' ) then
       write(fname,'(A,L1,L1,A)') 'test_atmos_dyn_heve_massflux_t8_', PRC_PERIODIC_X, PRC_PERIODIC_Y, '.dat'
    else if ( hevi_centered ) then
       ! IMPLICIT_SCHEME = CENTERED (issue #4088): also in 2-D
       write(fname,'(A,L1,L1,L1,A)') 'test_atmos_dyn_hevi_centered_t8_', PRC_TwoD, PRC_PERIODIC_X, PRC_PERIODIC_Y, '.dat'
    else
       write(fname,'(A,L1,L1,A)') 'test_atmos_dyn_hevi_massflux_t8_', PRC_PERIODIC_X, PRC_PERIODIC_Y, '.dat'
    end if
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
    allocate( buf(KMAX,IMAX,JMAX), recv(KMAX,IMAX,JMAX,PRC_NUM_X*PRC_NUM_Y) )
    allocate( glob(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y), ref(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y) )

    if ( PRC_myrank == 0 ) then
       if ( write_mode ) then
          open( newunit=fid, file=trim(fname), access='stream', form='unformatted', status='replace', action='write' )
          write(fid) KMAX, IMAX*PRC_NUM_X, JMAX*PRC_NUM_Y, storage_size(1.0_RP)
       else
          open( newunit=fid, file=trim(fname), access='stream', form='unformatted', status='old', action='read' )
          read(fid) hdr
          call AssertEqual( 'T8 the grid and the precision of '//trim(fname), .true., &
               all( hdr == [ KMAX, IMAX*PRC_NUM_X, JMAX*PRC_NUM_Y, storage_size(1.0_RP) ] ) )
       end if
    end if

    call set_fields
    do t = 1, nrun
       if ( TFCTM(t) ) then
          call set_jumps
          ! the limiter is active (limiter_regions): the runs without the FCT of the momenta and of UD1 without the FCT
          allocate( res_n(KA,IA,JA,5), res_l(KA,IA,JA,5) )
          call run_dyn( trim(T8TYPE), trim(TINTEGS(t)), res_n, resq, fct_t_=TFCT(t) )
          call run_dyn( trim(T8TYPE), trim(TINTEGS(t)), res_l, resq, ftype_='UD1' )
       end if
       call run_dyn( trim(T8TYPE), trim(TINTEGS(t)), res, resq, fct_t_=TFCT(t), fct_m_=TFCTM(t), tlarge_=trim(TLARGES(t)) )
       if ( TFCTM(t) ) then
          call limiter_regions( 'T8', trim(TLABELS(t)), res, res_n, res_l )
          deallocate( res_n, res_l )
          call set_fields
       end if
       do iv = 1, 6
          if ( iv <= 5 ) then
             buf(:,:,:) = res(KS:KE,IS:IE,JS:JE,iv)
          else
             buf(:,:,:) = resq(KS:KE,IS:IE,JS:JE,I_QV)
          end if
          call AssertEqual( 'T8 '//trim(TLABELS(t))//' '//trim(T8TYPE)//' '//trim(VNAME(iv))//' finite', .true., &
               all_finite( buf ) )
          call COMM_gather( KMAX, IMAX, JMAX, buf, recv )
          diff = 0.0_DP
          scale = 0.0_DP
          if ( PRC_myrank == 0 ) then
             do p = 0, PRC_NUM_X*PRC_NUM_Y-1
                px = PRC_2Drank(p,1)
                py = PRC_2Drank(p,2)
                glob(:,px*IMAX+1:(px+1)*IMAX,py*JMAX+1:(py+1)*JMAX) = recv(:,:,:,p+1)
             end do
             if ( write_mode ) then
                write(fid) glob
             else
                read(fid) ref
                scale = real( maxval(abs(ref)), DP )
                diff  = real( maxval(abs(glob-ref)), DP )
                if ( scale > 0.0_DP ) diff = diff / ( scale * real( epsilon(1.0_RP), DP ) )
             end if
          end if
          if ( .not. write_mode ) then
             diff = gmax( diff ) ! the value of the rank 0
             scale = gmax( scale )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,1x,A,A,ES10.3,A,ES12.5,A,ES9.2)') &
                  'test_atmos_dyn_hevi_massflux: T8 ', trim(TLABELS(t)), trim(T8TYPE), trim(VNAME(iv)), &
                  ': max |diff from the reference| / (eps * scale) = ', diff, ', scale = ', scale, ', tolerance = ', T8TOL
             call AssertEqual( 'T8 '//trim(TLABELS(t))//' '//trim(T8TYPE)//' '//trim(VNAME(iv))//' decomposition', &
                  .true., diff <= real(T8TOL,DP) )
          end if
       end do
    end do

    if ( PRC_myrank == 0 ) then
       close( fid )
       if ( write_mode ) then
          write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: T8 written: ', trim(fname)
       else
          write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: T8 compared with ', trim(fname)
       end if
    end if

    deallocate( res, resq, buf, recv, glob, ref )
  end subroutine test_t8


  !-----------------------------------------------------------------------------
  !> T10: the conversions of the new variables of the large step
  subroutine test_t10
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    real(RP), allocatable :: var(:,:,:,:), orig(:,:,:,:), nv(:,:,:,:), view(:,:,:,:), work(:,:,:,:)
    real(RP), allocatable :: coef(:,:,:,:), flx(:,:,:), flx0(:,:,:)
    logical,  allocatable :: inview(:,:,:,:), heldnbr(:,:,:,:)
    logical  :: held_x, held_y
    real(DP), parameter :: TOL10C = 4.0_DP
    real(DP) :: nfail, dmax
    integer  :: iis, iie, iex, jjs, jje, jey, iisf
    integer  :: k, i, j, iv, d, n

    allocate( var(KA,IA,JA,5), orig(KA,IA,JA,5), nv(KA,IA,JA,5), view(KA,IA,JA,5), work(KA,IA,JA,5) )
    allocate( coef(KA,IA,JA,5), inview(KA,IA,JA,5), heldnbr(KA,IA,JA,5), flx(KA,IA,JA), flx0(KA,IA,JA) )

    call set_fields
    ! F2H of the metric module is used for the coefficients of the short step
    call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, RCDX, RCDY, RFDX, RFDY )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )

    ! the coefficients on all the points, as computed locally (the halos are not changed by the exchange at the setup)
    ! within TOL10C epsilon relative (an optimizing compiler may evaluate the expressions differently, e.g. with
    ! reciprocals; the decomposition is tested bitwise below and by T8)
    dmax = 0.0_DP
    do j = 1, JA
    do i = 1, IA
       dmax = max( dmax, reldiff( AREAZ_XY(i,j), CDX(i) * CDY(j) / ( mapf(i,j,1,I_XY) * mapf(i,j,2,I_XY) ) ) )
       dmax = max( dmax, reldiff( AREAZJ_XY(i,j), J33G * AREAZ_XY(i,j) ) )
       dmax = max( dmax, reldiff( RAREAZ_XY(i,j), 1.0_RP / AREAZJ_XY(i,j) ) )
       dmax = max( dmax, reldiff( CAREAZ_XY(i,j), CDX(i) * CDY(j) ) )
       do k = 1, KA
          dmax = max( dmax, reldiff( AREAX_UYZ(k,i,j), gsqrt(k,i,j,I_UYZ) * CDZ(k) * CDY(j) / mapf(i,j,2,I_UY) ) )
          dmax = max( dmax, reldiff( AREAY_XVZ(k,i,j), gsqrt(k,i,j,I_XVZ) * CDZ(k) * CDX(i) / mapf(i,j,1,I_XV) ) )
          dmax = max( dmax, reldiff( VOL_XYZ(k,i,j), gsqrt(k,i,j,I_XYZ) * CDZ(k) * AREAZ_XY(i,j) ) )
          dmax = max( dmax, reldiff( RVOL_XYZ  (k,i,j), 1.0_RP / VOL_XYZ  (k,i,j) ) )
          dmax = max( dmax, reldiff( RAREAX_UYZ(k,i,j), 1.0_RP / AREAX_UYZ(k,i,j) ) )
          dmax = max( dmax, reldiff( RAREAY_XVZ(k,i,j), 1.0_RP / AREAY_XVZ(k,i,j) ) )
          dmax = max( dmax, reldiff( CAREAX_ZY(k,j), CDZ(k) * CDY(j) ) )
          dmax = max( dmax, reldiff( CAREAY_ZX(k,i), CDZ(k) * CDX(i) ) )
       end do
    end do
    end do
    dmax = gmax( dmax ) / real( epsilon(1.0_RP), DP )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
         'test_atmos_dyn_hevi_massflux: T10 coefficients: max relative difference from the local computation / eps =', dmax
    call AssertEqual( 'T10 coefficients as computed locally on all the points', .true., dmax <= TOL10C )

    ! the coefficients of the forward conversion
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       coef(k,i,j,1) = VOL_XYZ  (k,i,j)
       coef(k,i,j,2) = AREAZJ_XY(  i,j)
       coef(k,i,j,3) = AREAX_UYZ(k,i,j)
       coef(k,i,j,4) = AREAY_XVZ(k,i,j)
       coef(k,i,j,5) = VOL_XYZ  (k,i,j)
    end do
    end do
    end do

    ! the ranges of the views
    if ( PRC_TwoD ) then
       iis = IS; iie = IE; iex = IE
    else
       iis = merge( IS, 1, BND_W ); iie = merge( IE, IA, BND_E ); iex = merge( IE-1, IA, BND_E )
    end if
    jjs = merge( JS, 1, BND_S ); jje = merge( JE, JA, BND_N ); jey = merge( JE-1, JA, BND_N )
    ! the held face of the neighbour process at the eastern (northern) boundary of the domain in the halo toward it
    ! (IMAX = IHALO, JMAX = JHALO): not written, it keeps the value given by the neighbour
    held_x = ( .not. PRC_TwoD ) .and. ( .not. PRC_PERIODIC_X ) .and. PRC_HAS_E &
         .and. PRC_2Drank(PRC_myrank,1) == PRC_NUM_X - 2 .and. IMAX == IHALO
    held_y = ( .not. PRC_PERIODIC_Y ) .and. PRC_HAS_N &
         .and. PRC_2Drank(PRC_myrank,2) == PRC_NUM_Y - 2 .and. JMAX == JHALO
    if ( held_x ) iex = IA - 1
    if ( held_y ) jey = JA - 1
    heldnbr(:,:,:,:) = .false.
    if ( held_x ) heldnbr(KS:KE,IA,jjs:jje,3) = .true.
    if ( held_y ) heldnbr(KS:KE,iis:iie,JA,4) = .true.
    nfail = gmax( real( count( heldnbr ), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') &
         'test_atmos_dyn_hevi_massflux: T10 held faces of the neighbour in the halo (max over ranks): ', nint(nfail)
    inview(:,:,:,:) = .false.
    inview(KS:KE,  iis:iie,jjs:jje,1) = .true.
    inview(KS:KE-1,iis:iie,jjs:jje,2) = .true.
    inview(KS:KE,  iis:iex,jjs:jje,3) = .true.
    inview(KS:KE,  iis:iie,jjs:jey,4) = .true.
    inview(KS:KE,  iis:iie,jjs:jje,5) = .true.

    ! the state (all the points)
    orig(:,:,:,:) = state0(:,:,:,:)

    ! forward conversion: one multiplication on all the points
    call ATMOS_DYN_FVM_massflux_to_nv( nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                       orig(:,:,:,1), orig(:,:,:,2), orig(:,:,:,3), orig(:,:,:,4), orig(:,:,:,5) )
    do iv = 1, 5
       nfail = gmax( real( count( nv(:,:,:,iv) /= coef(:,:,:,iv) * orig(:,:,:,iv) ), DP ) )
       call AssertEqual( 'T10 forward conversion '//VNAME(iv), .true., nfail == 0.0_DP )
    end do

    ! round trip: exchange of the new variables (as in the large step: FILL_BND = .false.), and the views
    call exchange5( nv )
    view(:,:,:,:) = orig(:,:,:,:)
    call ATMOS_DYN_FVM_massflux_to_views( view(:,:,:,1), view(:,:,:,2), view(:,:,:,3), view(:,:,:,4), view(:,:,:,5), &
                                          nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                          BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
    do iv = 1, 5
       nfail = gmax( real( count( inview(:,:,:,iv) .and. &
                                  abs( view(:,:,:,iv) - orig(:,:,:,iv) ) > spacing( abs( orig(:,:,:,iv) ) ) ), DP ) )
       call AssertEqual( 'T10 round trip within 1 ulp '//VNAME(iv), .true., nfail == 0.0_DP )
       nfail = gmax( real( count( ( .not. inview(:,:,:,iv) ) .and. view(:,:,:,iv) /= orig(:,:,:,iv) ), DP ) )
       call AssertEqual( 'T10 round trip: not changed outside the views '//VNAME(iv), .true., nfail == 0.0_DP )
    end do
    nfail = 0.0_DP
    do iv = 1, 5
       nfail = nfail + count( inview(:,:,:,iv) .and. view(:,:,:,iv) /= orig(:,:,:,iv) )
    end do
    nfail = gmax( nfail )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') &
         'test_atmos_dyn_hevi_massflux: T10 points of the views changed by the round trip (max over ranks): ', nint(nfail)

    ! a change of the new variables on the inner cells (as by the short steps), and their exchange
    call ATMOS_DYN_FVM_massflux_to_nv( nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                       orig(:,:,:,1), orig(:,:,:,2), orig(:,:,:,3), orig(:,:,:,4), orig(:,:,:,5) )
    do iv = 1, 5
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          nv(k,i,j,iv) = nv(k,i,j,iv) * ( 1.0_RP + 0.01_RP * wave(100+iv,k,i,j) )
       end do
       end do
       end do
    end do
    call exchange5( nv )
    view(:,:,:,:) = orig(:,:,:,:)
    call ATMOS_DYN_FVM_massflux_to_views( view(:,:,:,1), view(:,:,:,2), view(:,:,:,3), view(:,:,:,4), view(:,:,:,5), &
                                          nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                          BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
    ! the views of the neighbours: those of the inner cells exchanged
    work(:,:,:,:) = view(:,:,:,:)
    call exchange5( work )
    do iv = 1, 5
       nfail = gmax( real( count( ( inview(:,:,:,iv) .or. heldnbr(:,:,:,iv) ) .and. view(:,:,:,iv) /= work(:,:,:,iv) ), DP ) )
       call AssertEqual( 'T10 views in the halos equal those of the neighbours bitwise '//VNAME(iv), .true., nfail == 0.0_DP )
       nfail = gmax( real( count( ( .not. inview(:,:,:,iv) ) .and. view(:,:,:,iv) /= orig(:,:,:,iv) ), DP ) )
       call AssertEqual( 'T10 views: not changed outside the views '//VNAME(iv), .true., nfail == 0.0_DP )
       nfail = gmax( real( count( inview(:,:,:,iv) .and. view(:,:,:,iv) == orig(:,:,:,iv) ), DP ) )
       call AssertEqual( 'T10 views: the change is seen on the views '//VNAME(iv), .true., nfail < real( count(inview(:,:,:,iv)), DP ) )
    end do
    ! the view of DENS alone and the other four views (the large step) give the same values on all the points
    work(:,:,:,:) = orig(:,:,:,:)
    call ATMOS_DYN_FVM_massflux_to_view_dens( work(:,:,:,1), nv(:,:,:,1), BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
    nfail = gmax( real( count( work(:,:,:,1) /= view(:,:,:,1) ) + count( work(:,:,:,2:5) /= orig(:,:,:,2:5) ), DP ) )
    call AssertEqual( 'T10 view of DENS alone', .true., nfail == 0.0_DP )
    call ATMOS_DYN_FVM_massflux_to_views_nodens( work(:,:,:,2), work(:,:,:,3), work(:,:,:,4), work(:,:,:,5), &
                                                 nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                                 BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
    nfail = gmax( real( count( work(:,:,:,:) /= view(:,:,:,:) ), DP ) )
    call AssertEqual( 'T10 views of DENS and of the others equal the views', .true., nfail == 0.0_DP )

    ! the fluxes: present form -> [kg/s] -> present form on a range (no halo in x in 2-D)
    iisf = merge( IS, IS-1, PRC_TwoD )
    do d = 1, 3
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          flx0(k,i,j) = wave(120+d,k,i,j)
       end do
       end do
       end do
       flx(:,:,:) = flx0(:,:,:)
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( flx, d, KS, KE, iisf, IE, JS-1, JE )
       nfail = 0.0_DP
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          if ( KS <= k .and. k <= KE .and. iisf <= i .and. i <= IE .and. JS-1 <= j .and. j <= JE ) then
             select case( d )
             case( ZDIR )
                if ( flx(k,i,j) /= flx0(k,i,j) * CAREAZ_XY(i,j) ) nfail = nfail + 1.0_DP
             case( XDIR )
                if ( flx(k,i,j) /= flx0(k,i,j) * CAREAX_ZY(k,j) ) nfail = nfail + 1.0_DP
             case( YDIR )
                if ( flx(k,i,j) /= flx0(k,i,j) * CAREAY_ZX(k,i) ) nfail = nfail + 1.0_DP
             end select
          else
             if ( flx(k,i,j) /= flx0(k,i,j) ) nfail = nfail + 1.0_DP
          end if
       end do
       end do
       end do
       nfail = gmax( nfail )
       call AssertEqual( 'T10 flux to [kg/s]', .true., nfail == 0.0_DP )
       call ATMOS_DYN_FVM_massflux_flux_to_present( flx, d, KS, KE, iisf, IE, JS-1, JE )
       nfail = gmax( real( count( abs( flx(:,:,:) - flx0(:,:,:) ) > spacing( abs( flx0(:,:,:) ) ) ), DP ) )
       call AssertEqual( 'T10 flux round trip within 1 ulp', .true., nfail == 0.0_DP )
    end do

    call check_numfilter_area( 1, .true.  )
    call check_numfilter_area( 2, .false. )
    call check_numfilter_area_stretched ! issue #4019

    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    call check_round_trip_drift

    call check_numfilter_flux_q( 2, .false., .false. )
    call check_numfilter_flux_q( 1, .true.,  .true.  )
    call check_numfilter_flux_q( 2, .true.,  .false. ) ! QV without ND_USE_RS (issues #3947 and #4048)
    call check_numfilter_flux_q( 3, .false., .true.  ) ! the higher orders (issue #4019)
    call check_numfilter_flux_q( 4, .true.,  .true.  )
    call check_numfilter_qv_dev( 1 ) ! the deviation from the smoothed field without ND_USE_RS (issue #4048)
    call check_numfilter_qv_dev( 2 )
    call check_numfilter_q_def( 1 ) ! issue #4019
    call check_numfilter_q_def( 2 )
    call check_numfilter_q_def( 3 )
    call check_numfilter_q_def( 4 )
    call check_numfilter_range ! issue #4019
    if ( nfq_mode /= '' ) call check_nfq_ref

    call check_massflux_scale_halo10

    if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 passed'

    deallocate( var, orig, nv, view, work, coef, inview, heldnbr, flx, flx0 )
  end subroutine test_t10

  !> T10: repeated round trips (the forward conversion and the views) do not drift the totals. The metric module is
  !! set up again on a uniform grid (500 m cells, GSQRT = map factors = 1), where all the cells share the
  !! coefficients, so that a bias of the back conversion adds up over the cells and the trips (a multiplication by the
  !! stored reciprocal changes each value by c fl(1/c) - 1 on average: about -0.24 epsilon in single and +0.28 in
  !! double precision for the volume 1.25e8 m3). NTRIP10 trips, each from the views of the previous one changed by a
  !! relative 1e-6 (as by the physics between the large steps, so that the roundings do not stick): the change of the
  !! total of each variable times its coefficient (VOL_XYZ DENS etc., summed over the inner cells in double precision)
  !! by the round trips, relative to the total of the absolute values, is within TOL10D epsilon
  subroutine check_round_trip_drift
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    integer,  parameter :: NTRIP10 = 1000
    real(DP), parameter :: TOL10D  = 50.0_DP
    real(RP), parameter :: DX10    = 500.0_RP
    real(RP), allocatable :: gsqrt_u(:,:,:,:), j13g_u(:,:,:,:), j23g_u(:,:,:,:), mapf_u(:,:,:,:)
    real(RP), allocatable :: cdz_u(:), cdx_u(:), cdy_u(:), fdz_u(:), fdx_u(:), fdy_u(:)
    real(RP), allocatable :: rcdx_u(:), rcdy_u(:), rfdx_u(:), rfdy_u(:), coriolis_u(:,:)
    real(RP), allocatable :: view(:,:,:,:), prev(:,:,:,:), nv(:,:,:,:), coef(:,:,:,:)
    real(DP) :: acc(5), tot(5), drift(5)
    integer  :: k, i, j, iv, n

    allocate( gsqrt_u(KA,IA,JA,I_XYZ_MAX), j13g_u(KA,IA,JA,I_XYZ_MAX), j23g_u(KA,IA,JA,I_XYZ_MAX) )
    allocate( mapf_u(IA,JA,2,I_XY_MAX), coriolis_u(IA,JA) )
    allocate( cdz_u(KA), cdx_u(IA), cdy_u(JA), fdz_u(KA-1), fdx_u(IA-1), fdy_u(JA-1) )
    allocate( rcdx_u(IA), rcdy_u(JA), rfdx_u(IA-1), rfdy_u(JA-1) )
    allocate( view(KA,IA,JA,5), prev(KA,IA,JA,5), nv(KA,IA,JA,5), coef(KA,IA,JA,5) )
    gsqrt_u(:,:,:,:) = 1.0_RP
    j13g_u (:,:,:,:) = 0.0_RP
    j23g_u (:,:,:,:) = 0.0_RP
    mapf_u (:,:,:,:) = 1.0_RP
    coriolis_u(:,:)  = 0.0_RP
    cdz_u(:) = DX10; cdx_u(:) = DX10; cdy_u(:) = DX10
    fdz_u(:) = DX10; fdx_u(:) = DX10; fdy_u(:) = DX10
    rcdx_u(:) = 1.0_RP / DX10; rcdy_u(:) = 1.0_RP / DX10; rfdx_u(:) = 1.0_RP / DX10; rfdy_u(:) = 1.0_RP / DX10

    call ATMOS_DYN_FVM_metric_setup( coriolis_u, mapf_u, gsqrt_u, cdz_u, rcdx_u, rcdy_u, rfdx_u, rfdy_u )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt_u, mapf_u, cdz_u, cdx_u, cdy_u, fdz_u, fdx_u, fdy_u, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g_u, J23G = j23g_u )

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       coef(k,i,j,1) = VOL_XYZ  (k,i,j)
       coef(k,i,j,2) = AREAZJ_XY(  i,j)
       coef(k,i,j,3) = AREAX_UYZ(k,i,j)
       coef(k,i,j,4) = AREAY_XVZ(k,i,j)
       coef(k,i,j,5) = VOL_XYZ  (k,i,j)
    end do
    end do
    end do

    view(:,:,:,:) = state0(:,:,:,:)
    acc(:) = 0.0_DP
    tot(:) = 0.0_DP
    do iv = 1, 5
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          tot(iv) = tot(iv) + real( coef(k,i,j,iv), DP ) * abs( real( view(k,i,j,iv), DP ) )
       end do
       end do
       end do
    end do
    do n = 1, NTRIP10
       ! a small change of the views (on all the points)
       do iv = 1, 5
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
             view(k,i,j,iv) = view(k,i,j,iv) &
                  * ( 1.0_RP + 1.0E-6_RP * sin( 0.7_RP * real(n,RP) + 1.3_RP * real(k,RP) + 2.1_RP * real(gidx(i),RP) &
                                               + 2.9_RP * real(gidy(j),RP) + 0.5_RP * real(iv,RP) ) )
          end do
          end do
          end do
       end do
       prev(:,:,:,:) = view(:,:,:,:)
       call ATMOS_DYN_FVM_massflux_to_nv( nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                          view(:,:,:,1), view(:,:,:,2), view(:,:,:,3), view(:,:,:,4), view(:,:,:,5) )
       call ATMOS_DYN_FVM_massflux_to_views( view(:,:,:,1), view(:,:,:,2), view(:,:,:,3), view(:,:,:,4), view(:,:,:,5), &
                                             nv(:,:,:,1), nv(:,:,:,2), nv(:,:,:,3), nv(:,:,:,4), nv(:,:,:,5), &
                                             BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
       ! the change of the totals by the round trip (the points outside the views are not changed)
       do iv = 1, 5
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             acc(iv) = acc(iv) + real( coef(k,i,j,iv), DP ) * ( real( view(k,i,j,iv), DP ) - real( prev(k,i,j,iv), DP ) )
          end do
          end do
          end do
       end do
    end do

    do iv = 1, 5
       drift(iv) = gsum( acc(iv) ) / gsum( tot(iv) ) / real( epsilon(1.0_RP), DP )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T10 ', NTRIP10, &
            ' round trips: relative change of the total of ', VNAME(iv), ' / eps =', drift(iv)
       call AssertEqual( 'T10 round trips do not drift the total of '//VNAME(iv), .true., abs( drift(iv) ) <= TOL10D )
    end do

    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    deallocate( gsqrt_u, j13g_u, j23g_u, mapf_u, coriolis_u, cdz_u, cdx_u, cdy_u, fdz_u, fdx_u, fdy_u )
    deallocate( rcdx_u, rcdy_u, rfdx_u, rfdy_u, view, prev, nv, coef )
  end subroutine check_round_trip_drift

  !> num_diff of the numerical filter in the present form to the form of the short step in the new variables,
  !! integrated over the faces, on all the points: the values times the coefficients in this order (as
  !! ATMOS_DYN_fvm_numfilter_flux with GSQRT), 0 at the levels where the flux is not computed, at i = IA for MOMX in
  !! z and y in 3-D and at j = JA for MOMY in z and x
  subroutine numdiff_to_area( nd )
    real(RP), intent(inout) :: nd(KA,IA,JA,5,3)
    real(RP) :: dx
    integer  :: k, i, j
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       ! FDX is CDX in 2-D
       if ( PRC_TwoD ) then
          dx = CDX(i)
       else if ( i < IA ) then
          dx = FDX(i)
       else
          dx = 0.0_RP
       end if
       if ( KS <= k .and. k <= KE-1 ) then
          nd(k,i,j,I_DENS,ZDIR) = nd(k,i,j,I_DENS,ZDIR) * gsqrt(k,i,j,I_XYW) * AREAZ_XY(i,j)
          nd(k,i,j,I_RHOT,ZDIR) = nd(k,i,j,I_RHOT,ZDIR) * gsqrt(k,i,j,I_XYW) * CAREAZ_XY(i,j)
          nd(k,i,j,I_MOMZ,ZDIR) = nd(k,i,j,I_MOMZ,ZDIR) * gsqrt(k,i,j,I_XYZ) * CDX(i) * CDY(j) * MAPF_R12(i,j,I_XY)
          nd(k,i,j,I_MOMZ,XDIR) = nd(k,i,j,I_MOMZ,XDIR) * gsqrt(k,i,j,I_UYW) * FDZ(k) * CDY(j)
          nd(k,i,j,I_MOMZ,YDIR) = nd(k,i,j,I_MOMZ,YDIR) * gsqrt(k,i,j,I_XVW) * FDZ(k) * CDX(i)
          nd(k,i,j,I_MOMX,ZDIR) = nd(k,i,j,I_MOMX,ZDIR) * gsqrt(k,i,j,I_UYW) * dx * CDY(j) * MAPF_R12(i,j,I_UY)
          if ( j < JA ) then
             nd(k,i,j,I_MOMY,ZDIR) = nd(k,i,j,I_MOMY,ZDIR) * gsqrt(k,i,j,I_XVW) * CDX(i) * FDY(j) * MAPF_R12(i,j,I_XV)
          else
             nd(k,i,j,I_MOMY,ZDIR) = 0.0_RP
          end if
       else
          nd(k,i,j,:,ZDIR) = 0.0_RP
          nd(k,i,j,I_MOMZ,:) = 0.0_RP
       end if
       if ( KS <= k .and. k <= KE ) then
          nd(k,i,j,I_DENS,XDIR) = nd(k,i,j,I_DENS,XDIR) * AREAX_UYZ(k,i,j)
          nd(k,i,j,I_DENS,YDIR) = nd(k,i,j,I_DENS,YDIR) * AREAY_XVZ(k,i,j)
          nd(k,i,j,I_RHOT,XDIR) = nd(k,i,j,I_RHOT,XDIR) * gsqrt(k,i,j,I_UYZ) * CAREAX_ZY(k,j)
          nd(k,i,j,I_RHOT,YDIR) = nd(k,i,j,I_RHOT,YDIR) * gsqrt(k,i,j,I_XVZ) * CAREAY_ZX(k,i)
          nd(k,i,j,I_MOMX,XDIR) = nd(k,i,j,I_MOMX,XDIR) * gsqrt(k,i,j,I_XYZ) * CDZ(k) * CDY(j)
          nd(k,i,j,I_MOMX,YDIR) = nd(k,i,j,I_MOMX,YDIR) * gsqrt(k,i,j,I_UVZ) * CDZ(k) * dx
          if ( j < JA ) then
             nd(k,i,j,I_MOMY,XDIR) = nd(k,i,j,I_MOMY,XDIR) * gsqrt(k,i,j,I_UVZ) * CDZ(k) * FDY(j)
          else
             nd(k,i,j,I_MOMY,XDIR) = 0.0_RP
          end if
          nd(k,i,j,I_MOMY,YDIR) = nd(k,i,j,I_MOMY,YDIR) * gsqrt(k,i,j,I_XYZ) * CDZ(k) * CDX(i)
       else
          nd(k,i,j,I_DENS:I_RHOT:4,XDIR) = 0.0_RP
          nd(k,i,j,I_DENS:I_RHOT:4,YDIR) = 0.0_RP
          nd(k,i,j,I_MOMX:I_MOMY,XDIR) = 0.0_RP
          nd(k,i,j,I_MOMX:I_MOMY,YDIR) = 0.0_RP
       end if
    end do
    end do
    end do
  end subroutine numdiff_to_area

  !> T10: the numerical filter with GSQRT (num_diff integrated over the faces) against the filter without it
  !! (the present form) times the coefficients (numdiff_to_area), from state_init of set_fields; the
  !! filter is set up here with its own num_diff (registered for the persistent communication) and released.
  !! swap (the control of check_numfilter_area_stretched, issue #4019): the filter with GSQRT called with the widths
  !! at the centres (CD*) and the spacings of the faces (FD*) swapped must differ from the present form by more than
  !! 1E3 times the tolerance in each variable and direction (of a flux not zero)
  subroutine check_numfilter_area( lap, use_rs, swap )
    integer, intent(in) :: lap    ! ND_LAPLACIAN_NUM
    logical, intent(in) :: use_rs ! ND_USE_RS
    logical, intent(in), optional :: swap
    real(RP), parameter :: sentinel = 301.0_RP
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: ndp(:,:,:,:,:)
    real(RP), allocatable :: swz(:), swx(:), swy(:), swfz(:), swfx(:), swfy(:)
    logical  :: xbnd, ybnd, xnbr, ynbr, sw
    real(DP) :: nfail, dmx(5,3), pmx(5,3), cmin
    integer  :: k, i, j, iv, d
    character(len=H_SHORT) :: label

    sw = .false.
    if ( present(swap) ) sw = swap
    allocate( swz(KA), swx(IA), swy(JA), swfz(KA-1), swfx(IA-1), swfy(JA-1) )
    if ( sw ) then
       swz(1:KA-1) = FDZ(:)
       swz(KA) = FDZ(KA-1)
       if ( IA > 1 ) then
          swx(1:IA-1) = FDX(:)
          swx(IA) = FDX(IA-1)
       else
          swx(:) = CDX(:) ! 2-D: no x direction to swap
       end if
       if ( JA > 1 ) then
          swy(1:JA-1) = FDY(:)
          swy(JA) = FDY(JA-1)
       else
          swy(:) = CDY(:)
       end if
       swfz(:) = CDZ(1:KA-1)
       swfx(:) = CDX(1:IA-1)
       swfy(:) = CDY(1:JA-1)
    else
       swz(:) = CDZ(:)
       swx(:) = CDX(:)
       swy(:) = CDY(:)
       swfz(:) = FDZ(:)
       swfx(:) = FDX(:)
       swfy(:) = FDY(:)
    end if

    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3), ndp(KA,IA,JA,5,3) )
    ndf(:,:,:,:,:) = 0.0_RP
    if ( PRC_TwoD ) ndf(:,:,:,:,XDIR) = sentinel
    ndfq(:,:,:,:) = 0.0_RP
    !$acc enter data copyin(ndf, ndfq)
    call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
    call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, CDZ, CDX, CDY, FDZ, FDX, FDY, CZ, FZ )

    call ATMOS_DYN_fvm_numfilter_flux( ndf, &
         state_init(:,:,:,1), state_init(:,:,:,2), state_init(:,:,:,3), state_init(:,:,:,4), state_init(:,:,:,5), &
         CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, dts, ref_dens, ref_pott, &
         1.0E-3_RP, lap, 0.5_RP, use_rs )
    !$acc update host(ndf)
    if ( PRC_TwoD ) call AssertEqual( 'T10 filter retains 2-D x fluxes without GSQRT', .true., &
                                     all( ndf(:,:,:,:,XDIR) == sentinel ) )
    ndp(:,:,:,:,:) = ndf(:,:,:,:,:)
    call numdiff_to_area( ndp )
    ! Supply GSQRT on the host after checking the path where it is absent.
    call ATMOS_DYN_fvm_numfilter_flux( ndf, &
         state_init(:,:,:,1), state_init(:,:,:,2), state_init(:,:,:,3), state_init(:,:,:,4), state_init(:,:,:,5), &
         swz, swx, swy, swfz, swfx, swfy, PRC_TwoD, dts, ref_dens, ref_pott, &
         1.0E-3_RP, lap, 0.5_RP, use_rs, GSQRT = gsqrt )
    !$acc update host(ndf)
    if ( PRC_TwoD ) call AssertEqual( 'T10 filter retains 2-D x fluxes with GSQRT', .true., &
                                     all( ndf(:,:,:,:,XDIR) == sentinel ) )

    nfail = 0.0_DP
    dmx(:,:) = 0.0_DP
    pmx(:,:) = 0.0_DP
    do j = 1, JA
    do i = 1, IA
       if ( PRC_TwoD .and. i /= IS ) cycle
       ! the corners of the halo between a lateral boundary and a neighbour process are not written by the filter
       ! (they hold the values exchanged from the neighbour) and are not compared here
       xbnd = ( .not. PRC_TwoD ) .and. ( ( i < IS .and. BND_W ) .or. ( i > IE .and. BND_E ) )
       ybnd = ( j < JS .and. BND_S ) .or. ( j > JE .and. BND_N )
       xnbr = ( i < IS .and. .not. BND_W ) .or. ( i > IE .and. .not. BND_E )
       ynbr = ( j < JS .and. .not. BND_S ) .or. ( j > JE .and. .not. BND_N )
       if ( ( xbnd .and. ynbr ) .or. ( ybnd .and. xnbr ) ) cycle
       do d = 1, 3
       do iv = 1, 5
          ! the fluxes in x, not written in 2-D (above)
          if ( PRC_TwoD .and. d == XDIR ) cycle
          ! the last column (row) of the halo of the fluxes of MOMX (MOMY) at the faces of FDX (FDY) toward a neighbour
          ! process: the exchanged value of the neighbour (0 in numdiff_to_area, which has no FDX(IA)); not read
          if ( iv == I_MOMX .and. d /= XDIR .and. i == IA .and. .not. ( PRC_TwoD .or. BND_E ) ) cycle
          if ( iv == I_MOMY .and. d /= YDIR .and. j == JA .and. .not. BND_N ) cycle
       do k = 1, KA
          ! within 4 epsilon relative: the device and optimizing compilers (e.g. fj -Kfast) contract or reorder the
          ! expressions of the two paths differently (a NaN fails)
          if ( .not. ( abs( ndf(k,i,j,iv,d) - ndp(k,i,j,iv,d) ) <= 4.0_RP * epsilon(1.0_RP) * abs( ndp(k,i,j,iv,d) ) ) ) &
               nfail = nfail + 1.0_DP
          dmx(iv,d) = max( dmx(iv,d), real( abs( ndf(k,i,j,iv,d) - ndp(k,i,j,iv,d) ), DP ) )
          pmx(iv,d) = max( pmx(iv,d), real( abs( ndp(k,i,j,iv,d) ), DP ) )
       end do
       end do
       end do
    end do
    end do
    nfail = gmax( nfail )
    write(label,'(A,I0,A,L1)') 'lap = ', lap, ', use_rs = ', use_rs
    if ( sw ) then
       ! the control: the smallest of the largest differences of each variable and direction relative to the largest
       ! flux, in units of the tolerance
       cmin = huge(1.0_DP)
       do d = 1, 3
          if ( PRC_TwoD .and. d == XDIR ) cycle
       do iv = 1, 5
          pmx(iv,d) = gmax( pmx(iv,d) )
          dmx(iv,d) = gmax( dmx(iv,d) )
          if ( pmx(iv,d) > 0.0_DP ) &
             cmin = min( cmin, dmx(iv,d) / ( pmx(iv,d) * 4.0_DP * real( epsilon(1.0_RP), DP ) ) )
       end do
       end do
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 numerical filter integrated over the ', &
            'faces, control (CD and FD swapped; ', trim(label), '): the smallest difference / tolerance: ', cmin
       call AssertEqual( 'T10 numerical filter integrated over the faces: control (CD and FD swapped) '//trim(label), &
                         .true., cmin > 1.0E3_DP )
    else
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 numerical filter integrated over the faces (', &
            trim(label), '): points that differ: ', nint(nfail)
       call AssertEqual( 'T10 numerical filter integrated over the faces '//trim(label), .true., nfail == 0.0_DP )
    end if

    call COMM_vars_finalize( gid = gid )
    call ATMOS_DYN_fvm_numfilter_finalize
    !$acc exit data delete(ndf, ndfq)
    deallocate( ndf, ndfq, ndp, swz, swx, swy, swfz, swfx, swfy )
  end subroutine check_numfilter_area

  !> T10: check_numfilter_area on a stretched grid (issue #4019): the widths of the cells of z (200 to 280 m, from the
  !! index), x and y (500 m varying by 20 %, width10) set in the grid of the test, the metric set up with them, the
  !! orders 1 to 4; the controls: the filter with GSQRT called with the widths at the centres and at the faces swapped
  !! must differ from the present form in every variable and direction. The grid and the metric are restored after
  subroutine check_numfilter_area_stretched
    real(RP), allocatable :: cdz0(:), fdz0(:), rcdz0(:), rfdz0(:), cdx0(:), fdx0(:), rcdx0(:), rfdx0(:)
    real(RP), allocatable :: cdy0(:), fdy0(:), rcdy0(:), rfdy0(:), cz0(:), fz0(:)
    integer :: k, i, j, lap

    allocate( cdz0(KA), fdz0(KA-1), rcdz0(KA), rfdz0(KA-1), cdx0(IA), fdx0(IA-1), rcdx0(IA), rfdx0(IA-1) )
    allocate( cdy0(JA), fdy0(JA-1), rcdy0(JA), rfdy0(JA-1), cz0(KA), fz0(0:KA) )
    cdz0(:) = CDZ(:); fdz0(:) = FDZ(:); rcdz0(:) = RCDZ(:); rfdz0(:) = RFDZ(:); cz0(:) = CZ(:); fz0(:) = FZ(:)
    cdx0(:) = CDX(:); fdx0(:) = FDX(:); rcdx0(:) = RCDX(:); rfdx0(:) = RFDX(:)
    cdy0(:) = CDY(:); fdy0(:) = FDY(:); rcdy0(:) = RCDY(:); rfdy0(:) = RFDY(:)
    do k = 1, KA
       CDZ(k) = real( 200 + 20 * mod( 7 * k, 5 ), RP )
    end do
    do k = 1, KA-1
       FDZ(k) = 0.5_RP * ( CDZ(k) + CDZ(k+1) )
    end do
    call nf4049_zpos( CDZ, CZ, FZ ) ! the positions in z of the stretched grid, the centres at the midpoints (#4049)
    if ( .not. PRC_TwoD ) then
       do i = 1, IA
          CDX(i) = width10( gidx(i), IMAX*PRC_NUM_X, PRC_PERIODIC_X, 0.4_RP )
       end do
       do i = 1, IA-1
          FDX(i) = 0.5_RP * ( CDX(i) + CDX(i+1) )
       end do
    end if
    do j = 1, JA
       CDY(j) = width10( gidy(j), JMAX*PRC_NUM_Y, PRC_PERIODIC_Y, 1.1_RP )
    end do
    do j = 1, JA-1
       FDY(j) = 0.5_RP * ( CDY(j) + CDY(j+1) )
    end do
    RCDZ(:) = 1.0_RP / CDZ(:); RFDZ(:) = 1.0_RP / FDZ(:)
    RCDX(:) = 1.0_RP / CDX(:); RFDX(:) = 1.0_RP / FDX(:)
    RCDY(:) = 1.0_RP / CDY(:); RFDY(:) = 1.0_RP / FDY(:)
    !$acc update device(CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize
    call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, RCDX, RCDY, RFDX, RFDY )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    do lap = 1, 4
       call check_numfilter_area( lap, mod( lap, 2 ) == 1 )
    end do
    call check_numfilter_area( 2, .false., swap = .true. )
    call check_numfilter_area( 3, .true.,  swap = .true. )

    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize
    CDZ(:) = cdz0(:); FDZ(:) = fdz0(:); RCDZ(:) = rcdz0(:); RFDZ(:) = rfdz0(:); CZ(:) = cz0(:); FZ(:) = fz0(:)
    CDX(:) = cdx0(:); FDX(:) = fdx0(:); RCDX(:) = rcdx0(:); RFDX(:) = rfdx0(:)
    CDY(:) = cdy0(:); FDY(:) = fdy0(:); RCDY(:) = rcdy0(:); RFDY(:) = rfdy0(:)
    !$acc update device(CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY)
    call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, RCDX, RCDY, RFDX, RFDY )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    deallocate( cdz0, fdz0, rcdz0, rfdz0, cdx0, fdx0, rcdx0, rfdx0, cdy0, fdy0, rcdy0, rfdy0, cz0, fz0 )
  end subroutine check_numfilter_area_stretched

  !> T10: the stretched grid of the checks of the numerical filter of issue #4019 (test-local): z 200 to 280 m from the
  !! index, x and y 500 m varying by 20 % (width10); FD* the means of the neighbouring CD*; sc multiplies x and y
  subroutine nf4019_grid( sc, cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l )
    real(RP), intent(in)  :: sc
    real(RP), intent(out) :: cdz_l(KA), cdx_l(IA), cdy_l(JA), fdz_l(KA-1), fdx_l(IA-1), fdy_l(JA-1)
    integer :: k, i, j
    do k = 1, KA
       cdz_l(k) = real( 200 + 20 * mod( 7 * k, 5 ), RP )
    end do
    do i = 1, IA
       cdx_l(i) = sc * width10( gidx(i), IMAX*PRC_NUM_X, PRC_PERIODIC_X, 0.4_RP )
    end do
    do j = 1, JA
       cdy_l(j) = sc * width10( gidy(j), JMAX*PRC_NUM_Y, PRC_PERIODIC_Y, 1.1_RP )
    end do
    do k = 1, KA-1
       fdz_l(k) = 0.5_RP * ( cdz_l(k) + cdz_l(k+1) )
    end do
    do i = 1, IA-1
       fdx_l(i) = 0.5_RP * ( cdx_l(i) + cdx_l(i+1) )
    end do
    do j = 1, JA-1
       fdy_l(j) = 0.5_RP * ( cdy_l(j) + cdy_l(j+1) )
    end do
  end subroutine nf4019_grid

  !> The positions in z of a grid of the thicknesses cdz (issue #4049, for ATMOS_DYN_fvm_numfilter_setup): the faces
  !! fz from 0 and the centres cz at the midpoints of their layers, so that the spacings across the mirror levels of
  !! the vertical filter are exactly those of cdz
  subroutine nf4049_zpos( cdz, cz, fz )
    real(RP), intent(in)  :: cdz(KA)
    real(RP), intent(out) :: cz(KA), fz(0:KA)
    integer :: k
    fz(0) = 0.0_RP
    do k = 1, KA
       fz(k) = fz(k-1) + cdz(k)
       cz(k) = 0.5_RP * ( fz(k) + fz(k-1) )
    end do
  end subroutine nf4049_zpos

  !> T10: the numerical diffusion of the tracers on the stretched grid of nf4019_grid (issue #4019), on the metric with
  !! unit factors (the present form), for the order lap: (b) a tracer q with the density 1 against the mass flux of
  !! the filter (ATMOS_DYN_fvm_numfilter_flux, ND_USE_RS, REF_dens = 1) of the density 1 + q, on the inner points (z: the
  !! faces KS to KE-1, x and y: the levels KS to KE): equal within 4 epsilon of the largest flux of the direction (q
  !! and 1 + q exact: q is a multiple of 2^-23 within 1/8); (a) at the order 1, both against the closed form
  !! - ND_COEF / (4 dt) FD (q(+1) - q) (FD: the spacing at the face) within 16 epsilon. The controls: the tracer with
  !! the widths at the centres given as the spacings of the faces (CD* before issue #4019) must differ from (b) and,
  !! at the order 1, the closed form with CD from the result, by more than 1E3 times the tolerance in each direction
  subroutine check_numfilter_q_def( lap )
    integer, intent(in) :: lap
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: q(:,:,:), d1(:,:,:), dq(:,:,:), mz(:,:,:), mx(:,:,:), my(:,:,:), rt(:,:,:)
    real(RP), allocatable :: refd(:,:,:), refp(:,:,:), refqv(:,:,:), outq(:,:,:,:), outc(:,:,:,:)
    real(RP), allocatable :: gsqrt_u(:,:,:,:), mapf_u(:,:,:,:), coriolis_u(:,:)
    real(RP), allocatable :: one_z(:), one_x(:), one_y(:), one_fz(:), one_fx(:), one_fy(:)
    real(RP) :: cdz_l(KA), cdx_l(IA), cdy_l(JA), fdz_l(KA-1), fdx_l(IA-1), fdy_l(JA-1)
    real(RP) :: cz_l(KA), fz_l(0:KA)
    real(RP) :: cf, ex, exc, dl, dlc
    real(DP) :: smax(3), eb(3), cb(3), ea(3), ca(3)
    integer  :: k, i, j, d, k0, k1
    character(len=H_SHORT) :: label

    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3) )
    allocate( q(KA,IA,JA), d1(KA,IA,JA), dq(KA,IA,JA), mz(KA,IA,JA), mx(KA,IA,JA), my(KA,IA,JA), rt(KA,IA,JA) )
    allocate( refd(KA,IA,JA), refp(KA,IA,JA), refqv(KA,IA,JA), outq(KA,IA,JA,3), outc(KA,IA,JA,3) )
    allocate( gsqrt_u(KA,IA,JA,I_XYZ_MAX), mapf_u(IA,JA,2,I_XY_MAX), coriolis_u(IA,JA) )
    allocate( one_z(KA), one_x(IA), one_y(JA), one_fz(KA-1), one_fx(IA-1), one_fy(JA-1) )
    call nf4019_grid( 1.0_RP, cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l )
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       q(k,i,j) = nfq_hval( 41, k, gidx(i), gidy(j), 0.0_RP, 0.125_RP )
    end do
    end do
    end do
    d1(:,:,:) = 1.0_RP + q(:,:,:)
    dq(:,:,:) = 1.0_RP
    refd(:,:,:) = 1.0_RP
    refp(:,:,:) = 300.0_RP
    refqv(:,:,:) = 0.0_RP
    mz(:,:,:) = 0.0_RP
    mx(:,:,:) = 0.0_RP
    my(:,:,:) = 0.0_RP
    rt(:,:,:) = 300.0_RP * d1(:,:,:)
    gsqrt_u(:,:,:,:) = 1.0_RP
    mapf_u (:,:,:,:) = 1.0_RP
    coriolis_u(:,:)  = 0.0_RP
    one_z (:) = 1.0_RP; one_x (:) = 1.0_RP; one_y (:) = 1.0_RP
    one_fz(:) = 1.0_RP; one_fx(:) = 1.0_RP; one_fy(:) = 1.0_RP

    ndf (:,:,:,:,:) = 0.0_RP
    ndfq(:,:,:,:)   = 0.0_RP
    !$acc enter data copyin(ndf, ndfq)
    call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
    call nf4049_zpos( cdz_l, cz_l, fz_l )
    call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l, cz_l, fz_l )
    call ATMOS_DYN_FVM_metric_setup( coriolis_u, mapf_u, gsqrt_u, one_z, one_x, one_y, one_fx, one_fy )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt_u, mapf_u, one_z, one_x, one_y, one_fz, one_fx, one_fy, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    call ATMOS_DYN_fvm_numfilter_flux( ndf, d1, mz, mx, my, rt, cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l, PRC_TwoD, &
                                       dts, refd, refp, 1.0E-3_RP, lap, 1.0_RP, .true. )
    !$acc update host(ndf)
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dq, q, .false., gsqrt_u, fdz_l, fdx_l, fdy_l, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 1.0_RP, .true. )
    !$acc update host(ndfq)
    outq(:,:,:,:) = ndfq(:,:,:,:)
    ! the control: the widths at the centres as the spacings of the faces
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dq, q, .false., gsqrt_u, &
                                         cdz_l(1:KA-1), cdx_l(1:IA-1), cdy_l(1:JA-1), &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 1.0_RP, .true. )
    !$acc update host(ndfq)
    outc(:,:,:,:) = ndfq(:,:,:,:)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    cf = - 1.0E-3_RP / ( 4.0_RP * dts )
    smax(:) = 0.0_DP
    eb(:) = 0.0_DP
    cb(:) = 0.0_DP
    ea(:) = 0.0_DP
    ca(:) = 0.0_DP
    do d = 1, 3
       if ( PRC_TwoD .and. d == XDIR ) cycle
       k0 = KS
       k1 = KE
       if ( d == ZDIR ) k1 = KE - 1
       do j = JS, JE
       do i = IS, IE
       do k = k0, k1
          smax(d) = max( smax(d), real( abs( ndf(k,i,j,1,d) ), DP ) )
          if ( .not. ( abs( outq(k,i,j,d) - ndf(k,i,j,1,d) ) <= huge(1.0_RP) ) ) then
             eb(d) = huge(1.0_DP)
          else
             eb(d) = max( eb(d), real( abs( outq(k,i,j,d) - ndf(k,i,j,1,d) ), DP ) )
          end if
          cb(d) = max( cb(d), real( abs( outc(k,i,j,d) - ndf(k,i,j,1,d) ), DP ) )
          if ( lap == 1 ) then
             select case( d )
             case( ZDIR )
                dl = fdz_l(k)
                dlc = cdz_l(k)
                ex = q(k+1,i,j) - q(k,i,j)
             case( XDIR )
                dl = fdx_l(i)
                dlc = cdx_l(i)
                ex = q(k,i+1,j) - q(k,i,j)
             case default
                dl = fdy_l(j)
                dlc = cdy_l(j)
                ex = q(k,i,j+1) - q(k,i,j)
             end select
             exc = cf * dlc**2 / dl * ex
             ex = cf * dl * ex
             ea(d) = max( ea(d), real( max( abs( outq(k,i,j,d) - ex ), abs( ndf(k,i,j,1,d) - ex ) ), DP ) )
             if ( .not. ( ea(d) <= huge(1.0_DP) ) ) ea(d) = huge(1.0_DP)
             ca(d) = max( ca(d), real( abs( outq(k,i,j,d) - exc ), DP ) )
          end if
       end do
       end do
       end do
       smax(d) = gmax( smax(d) ) * real( epsilon(1.0_RP), DP )
       eb(d) = gmax( eb(d) ) / smax(d)
       cb(d) = gmax( cb(d) ) / smax(d)
       ea(d) = gmax( ea(d) ) / smax(d)
       ca(d) = gmax( ca(d) ) / smax(d)
    end do
    if ( PRC_TwoD ) then
       eb(XDIR) = 0.0_DP
       cb(XDIR) = huge(1.0_DP)
       ea(XDIR) = 0.0_DP
       ca(XDIR) = huge(1.0_DP)
    end if
    write(label,'(A,I0)') 'lap = ', lap
    if ( PRC_myrank == 0 ) then
       write(*,'(1x,A,A,3ES10.3,A,3ES10.3)') 'test_atmos_dyn_hevi_massflux: T10 tracer against the mass flux on a ', &
            'stretched grid ('//trim(label)//'), z x y / eps:', eb(:), ', controls (CD):', cb(:)
       if ( lap == 1 ) write(*,'(1x,A,3ES10.3,A,3ES10.3)') 'test_atmos_dyn_hevi_massflux: T10 order 1 against the '// &
            'closed form, z x y / eps:', ea(:), ', controls (CD):', ca(:)
    end if
    call AssertEqual( 'T10 tracer against the mass flux on a stretched grid '//trim(label), .true., &
                      maxval( eb(:) ) <= 4.0_DP )
    call AssertEqual( 'T10 tracer against the mass flux on a stretched grid: control (CD) '//trim(label), .true., &
                      minval( cb(:) ) > 4.0E3_DP )
    if ( lap == 1 ) then
       call AssertEqual( 'T10 order 1 against the closed form', .true., maxval( ea(:) ) <= 16.0_DP )
       call AssertEqual( 'T10 order 1 against the closed form: control (CD)', .true., minval( ca(:) ) > 16.0E3_DP )
    end if

    call COMM_vars_finalize( gid = gid )
    call ATMOS_DYN_fvm_numfilter_finalize
    !$acc exit data delete(ndf, ndfq)
    deallocate( ndf, ndfq, q, d1, dq, mz, mx, my, rt, refd, refp, refqv, outq, outc, gsqrt_u, mapf_u, coriolis_u )
    deallocate( one_z, one_x, one_y, one_fz, one_fx, one_fy )
  end subroutine check_numfilter_q_def

  !> T10: the range of the numerical filter (issue #4019): the filter (ATMOS_DYN_fvm_numfilter_flux, the present form)
  !! of a state on the stretched grid of nf4019_grid, set up and called again with the widths in x and y times 256
  !! (in 2-D y only): its fluxes in x and y must be 256 times those of the first bitwise and those in z equal bitwise
  !! (the reference lengths are powers of two: the scaled spacings are the same), at the orders 1, 2, 3, 4, 6 and 8,
  !! on the inner points; in single precision the powers of the spacings of the higher orders overflow without the
  !! reference lengths (develop: (500 m x 256)^16 at the order 8). So that fluxes underflowed to zero on both grids
  !! do not pass, the fluxes of each variable and direction must have values not zero and not subnormal on both grids
  !! (except MOMZ in z with KMAX = 2: it has none),
  !! and at the order 1 the fluxes of DENS in x and y (ND_USE_RS) on the first grid must equal
  !! - ND_COEF FD (DENS(+1) - DENS) / (4 dt) computed in double precision, times the surface factor at KS and KS+1
  !! (ND_SFC_FACT = 0.5: 0.5 and 0.75), within 16 epsilon relative
  subroutine check_numfilter_range
    integer, parameter :: LAPS(6) = [ 1, 2, 3, 4, 6, 8 ]
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: st(:,:,:,:), refd(:,:,:), refp(:,:,:), f1(:,:,:,:,:)
    real(RP) :: cdz_l(KA), cdx_l(IA), cdy_l(JA), fdz_l(KA-1), fdx_l(IA-1), fdy_l(JA-1)
    real(RP) :: cz_l(KA), fz_l(0:KA)
    real(DP) :: nf, nfin, nz, no, nop, orc, sfc
    integer  :: k, i, j, n, il, d, ig
    logical  :: nzv(5,3)
    character(len=H_SHORT) :: label

    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3), st(KA,IA,JA,5), refd(KA,IA,JA), refp(KA,IA,JA), f1(KA,IA,JA,5,3) )
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       st(k,i,j,1) = 1.0_RP + nfq_hval( 51, k, gidx(i), gidy(j), 0.0_RP, 0.125_RP )
       st(k,i,j,2) = nfq_hval( 52, k, gidx(i), gidy(j), 0.0_RP, 2.0_RP )
       st(k,i,j,3) = nfq_hval( 53, k, gidx(i), gidy(j), 10.0_RP, 2.0_RP )
       st(k,i,j,4) = nfq_hval( 54, k, gidx(i), gidy(j), -5.0_RP, 2.0_RP )
       st(k,i,j,5) = st(k,i,j,1) * nfq_hval( 55, k, gidx(i), gidy(j), 300.0_RP, 1.0_RP )
    end do
    end do
    end do
    refd(:,:,:) = 1.0_RP
    refp(:,:,:) = 300.0_RP
    do il = 1, size(LAPS)
       do ig = 1, 2
          call nf4019_grid( merge( 1.0_RP, 256.0_RP, ig == 1 ), cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l )
          ndf (:,:,:,:,:) = 0.0_RP
          ndfq(:,:,:,:)   = 0.0_RP
          !$acc enter data copyin(ndf, ndfq)
          call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
          call nf4049_zpos( cdz_l, cz_l, fz_l )
          call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l, cz_l, fz_l )
          call ATMOS_DYN_fvm_numfilter_flux( ndf, st(:,:,:,1), st(:,:,:,2), st(:,:,:,3), st(:,:,:,4), st(:,:,:,5), &
                                             cdz_l, cdx_l, cdy_l, fdz_l, fdx_l, fdy_l, PRC_TwoD, dts, refd, refp, &
                                             1.0E-3_RP, LAPS(il), 0.5_RP, .true. )
          !$acc update host(ndf)
          if ( ig == 1 ) f1(:,:,:,:,:) = ndf(:,:,:,:,:)
          ! the order 1 against its definition on the first grid (dens_diff = DENS - REF_dens with ND_USE_RS)
          if ( ig == 1 .and. LAPS(il) == 1 ) then
             no = 0.0_DP
             nop = 0.0_DP
             do j = JS, JE-1
             do i = IS, IE
             do k = KS, KE
                sfc = 1.0_DP
                if ( k == KS   ) sfc = 0.5_DP
                if ( k == KS+1 ) sfc = 0.75_DP
                orc = - 1.0E-3_DP * sfc * real( fdy_l(j), DP ) &
                      * ( real( st(k,i,j+1,1), DP ) - real( st(k,i,j,1), DP ) ) / ( 4.0_DP * real( dts, DP ) )
                if ( .not. ( abs( ndf(k,i,j,I_DENS,YDIR) - orc ) <= 16.0_DP * real( epsilon(1.0_RP), DP ) * abs( orc ) ) ) &
                     no = no + 1.0_DP
                nop = nop + 1.0_DP
                if ( PRC_TwoD .or. i == IE ) cycle
                orc = - 1.0E-3_DP * sfc * real( fdx_l(i), DP ) &
                      * ( real( st(k,i+1,j,1), DP ) - real( st(k,i,j,1), DP ) ) / ( 4.0_DP * real( dts, DP ) )
                if ( .not. ( abs( ndf(k,i,j,I_DENS,XDIR) - orc ) <= 16.0_DP * real( epsilon(1.0_RP), DP ) * abs( orc ) ) ) &
                     no = no + 1.0_DP
                nop = nop + 1.0_DP
             end do
             end do
             end do
             no = gmax( no )
             nop = gmax( nop )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T10 range of the filter '// &
                  '(lap = 1): DENS in x and y against the definition, points that differ ', nint(no), ' of ', nint(nop)
             call AssertEqual( 'T10 range of the filter: DENS against the definition (lap = 1)', .true., &
                               no == 0.0_DP .and. nop > 0.0_DP )
          end if
          call COMM_vars_finalize( gid = gid )
          call ATMOS_DYN_fvm_numfilter_finalize
          !$acc exit data delete(ndf, ndfq)
       end do
       nf = 0.0_DP
       nfin = 0.0_DP
       nzv(:,:) = .false.
       do d = 1, 3
          if ( PRC_TwoD .and. d == XDIR ) cycle
       do n = 1, 5
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( .not. ( abs( ndf(k,i,j,n,d) ) <= huge(1.0_RP) .and. abs( f1(k,i,j,n,d) ) <= huge(1.0_RP) ) ) &
               nfin = nfin + 1.0_DP
          ! not zero and not subnormal on both grids
          if ( abs( ndf(k,i,j,n,d) ) >= tiny(1.0_RP) .and. abs( f1(k,i,j,n,d) ) >= tiny(1.0_RP) ) nzv(n,d) = .true.
          if ( d == ZDIR ) then
             if ( ndf(k,i,j,n,d) /= f1(k,i,j,n,d) ) nf = nf + 1.0_DP
          else
             if ( ndf(k,i,j,n,d) /= 256.0_RP * f1(k,i,j,n,d) ) nf = nf + 1.0_DP
          end if
       end do
       end do
       end do
       end do
       end do
       nf = gmax( nf )
       nfin = gmax( nfin )
       ! the variables and directions without a flux not zero (and not subnormal) on any process
       nz = 0.0_DP
       do d = 1, 3
          if ( PRC_TwoD .and. d == XDIR ) cycle
       do n = 1, 5
          ! MOMZ in z: the fluxes at KS+1 to KE-1 only (none with KMAX = 2)
          if ( n == I_MOMZ .and. d == ZDIR .and. KE - KS < 2 ) cycle
          if ( gmax( merge( 1.0_DP, 0.0_DP, nzv(n,d) ) ) == 0.0_DP ) nz = nz + 1.0_DP
       end do
       end do
       write(label,'(A,I0)') 'lap = ', LAPS(il)
       if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T10 range of the filter ('// &
            trim(label)//'): values not finite ', nint(nfin), ', not scaled bitwise ', nint(nf), &
            ', variables and directions with zero (or subnormal) fluxes only ', nint(nz)
       call AssertEqual( 'T10 range of the filter: finite '//trim(label), .true., nfin == 0.0_DP )
       call AssertEqual( 'T10 range of the filter: fluxes not zero '//trim(label), .true., nz == 0.0_DP )
       call AssertEqual( 'T10 range of the filter: x and y times 256, z equal, bitwise '//trim(label), .true., nf == 0.0_DP )
    end do
    deallocate( ndf, ndfq, st, refd, refp, f1 )
  end subroutine check_numfilter_range

  !> T10: the numerical diffusion of the tracers (ATMOS_DYN_fvm_numfilter_flux_q with GSQRT) integrated over the faces.
  !! The filter of the present form is that of the routine run on a metric with unit factors (GSQRT, the map factors and
  !! the widths given to the metric are 1, so that GSQRT(I_XYW) AREAZ_XY, AREAX_UYZ and AREAY_XVZ are 1), with the
  !! same arguments otherwise; on the grid of set_fields (GSQRT and the map factors vary by a few percent) with cells of
  !! widths varying by 20 % in x and y (the halos at the lateral boundaries of the domain 1.5 times as wide), num_diff_q
  !! must be it times the factors of the faces from their definitions (z: GSQRT(I_XYW) CDX CDY / (m1 m2); x:
  !! GSQRT(I_UYZ) CDZ CDY / m2; y: GSQRT(I_XVZ) CDZ CDX / m1) on all the points and levels: the inner points, the halos
  !! toward the neighbour processes (exchanged) and those at the lateral boundaries (written with the factors of the
  !! halo point, not filled), i = IS only in 2-D (no x). The filter is set up here with its own num_diff_q and released
  subroutine check_numfilter_flux_q( lap, is_qv, use_rs )
    integer, intent(in) :: lap    ! ND_LAPLACIAN_NUM
    logical, intent(in) :: is_qv  ! the tracer is QV
    logical, intent(in) :: use_rs ! ND_USE_RS
    real(RP), parameter :: TOL10Q = 6.0_RP ! in epsilon, relative to the largest value of each direction (measured 1.6)
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: ref(:,:,:,:), out(:,:,:,:), orc(:,:,:,:), fac(:,:,:,:), ref1(:,:,:,:)
    real(RP), allocatable :: dens(:,:,:), qtrc(:,:,:), refqv(:,:,:), gsqrt_u(:,:,:,:), mapf_u(:,:,:,:), coriolis_u(:,:)
    real(RP), allocatable :: cdx_l(:), cdy_l(:), fdx_l(:), fdy_l(:), rcdx_l(:), rcdy_l(:), rfdx_l(:), rfdy_l(:)
    real(RP), allocatable :: one_z(:), one_x(:), one_y(:), one_fz(:), one_fx(:), one_fy(:)
    real(DP) :: smax(3), emax(3), cmax(5), nbnd
    real(DP) :: err, ctl(5)
    logical  :: bnd, host_output
    integer  :: k, i, j, d, ii, jj
    character(len=H_SHORT) :: label

    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3) )
    allocate( ref(KA,IA,JA,3), out(KA,IA,JA,3), orc(KA,IA,JA,3), fac(KA,IA,JA,3) )
    allocate( dens(KA,IA,JA), qtrc(KA,IA,JA), refqv(KA,IA,JA) )
    allocate( gsqrt_u(KA,IA,JA,I_XYZ_MAX), mapf_u(IA,JA,2,I_XY_MAX), coriolis_u(IA,JA) )
    allocate( cdx_l(IA), cdy_l(JA), fdx_l(IA-1), fdy_l(JA-1), rcdx_l(IA), rcdy_l(JA), rfdx_l(IA-1), rfdy_l(JA-1) )
    allocate( one_z(KA), one_x(IA), one_y(JA), one_fz(KA-1), one_fx(IA-1), one_fy(JA-1) )

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       dens (k,i,j) = state_init(k,i,j,1)
       qtrc (k,i,j) = 0.01_RP * ( 1.0_RP + 0.3_RP * wave(98,k,i,j) )
       refqv(k,i,j) = 0.01_RP * ( 1.0_RP + 0.1_RP * wave(99,k,i,j) )
    end do
    end do
    end do
    ! the widths of the cells: functions of the global index, the halos at the lateral boundaries 1.5 times as wide
    do i = 1, IA
       cdx_l(i) = width10( gidx(i), IMAX*PRC_NUM_X, PRC_PERIODIC_X, 0.4_RP )
    end do
    do j = 1, JA
       cdy_l(j) = width10( gidy(j), JMAX*PRC_NUM_Y, PRC_PERIODIC_Y, 1.1_RP )
    end do
    do i = 1, IA-1
       fdx_l(i) = 0.5_RP * ( cdx_l(i) + cdx_l(i+1) )
    end do
    do j = 1, JA-1
       fdy_l(j) = 0.5_RP * ( cdy_l(j) + cdy_l(j+1) )
    end do
    rcdx_l(:) = 1.0_RP / cdx_l(:)
    rcdy_l(:) = 1.0_RP / cdy_l(:)
    rfdx_l(:) = 1.0_RP / fdx_l(:)
    rfdy_l(:) = 1.0_RP / fdy_l(:)
    gsqrt_u(:,:,:,:) = 1.0_RP
    mapf_u (:,:,:,:) = 1.0_RP
    coriolis_u(:,:)  = 0.0_RP
    one_z (:) = 1.0_RP; one_x (:) = 1.0_RP; one_y (:) = 1.0_RP
    one_fz(:) = 1.0_RP; one_fx(:) = 1.0_RP; one_fy(:) = 1.0_RP

    ndf (:,:,:,:,:) = 0.0_RP
    ndfq(:,:,:,:)   = 0.0_RP
    ! Exercise copyback from a temporary device mapping in one 2-D case.
    host_output = PRC_TwoD .and. .not. is_qv .and. lap == 2
    !$acc enter data copyin(ndf)
    !$acc enter data copyin(ndfq) if(.not. host_output)
    call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
    call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, CDZ, cdx_l, cdy_l, FDZ, fdx_l, fdy_l, CZ, FZ )

    ! the present form: the factors of the faces are 1
    call ATMOS_DYN_FVM_metric_setup( coriolis_u, mapf_u, gsqrt_u, one_z, one_x, one_y, one_fx, one_fy )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt_u, mapf_u, one_z, one_x, one_y, one_fz, one_fx, one_fy, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, is_qv, gsqrt_u, FDZ, fdx_l, fdy_l, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 0.5_RP, use_rs )
    !$acc update host(ndfq) if(.not. host_output)
    ref(:,:,:,:) = ndfq(:,:,:,:)
    ! N2: the same with ND_SFC_FACT = 1, the component in x set to a sentinel before (not written in 2-D)
    allocate( ref1(KA,IA,JA,3) )
    ndfq(:,:,:,:) = 0.0_RP
    ndfq(:,:,:,XDIR) = NFQ_SENTINEL
    !$acc update device(ndfq) if(.not. host_output)
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, is_qv, gsqrt_u, FDZ, fdx_l, fdy_l, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 1.0_RP, use_rs )
    !$acc update host(ndfq) if(.not. host_output)
    if ( host_output ) call AssertEqual( 'T10 tracer filter retains host 2-D x fluxes', .true., &
                                          all( ndfq(:,:,:,XDIR) == NFQ_SENTINEL ) )
    ref1(:,:,:,:) = ndfq(:,:,:,:)
    write(label,'(A,I0,2(A,L1))') 'lap = ', lap, ', is_qv = ', is_qv, ', use_rs = ', use_rs
    call nfq_struct_checks( ref, ref1, label )
    deallocate( ref1 )
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    ! integrated over the faces
    call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, rcdx_l, rcdy_l, rfdx_l, rfdy_l )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, cdx_l, cdy_l, FDZ, fdx_l, fdy_l, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    ndfq(:,:,:,:) = 0.0_RP
    !$acc update device(ndfq) if(.not. host_output)
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, is_qv, gsqrt, FDZ, fdx_l, fdy_l, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 0.5_RP, use_rs )
    !$acc update host(ndfq) if(.not. host_output)
    out(:,:,:,:) = ndfq(:,:,:,:)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    ! the factors of the faces from their definitions, and the oracle
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       fac(k,i,j,ZDIR) = gsqrt(k,i,j,I_XYW) * cdx_l(i) * cdy_l(j) / ( mapf(i,j,1,I_XY) * mapf(i,j,2,I_XY) )
       fac(k,i,j,XDIR) = gsqrt(k,i,j,I_UYZ) * CDZ(k) * cdy_l(j) / mapf(i,j,2,I_UY)
       fac(k,i,j,YDIR) = gsqrt(k,i,j,I_XVZ) * CDZ(k) * cdx_l(i) / mapf(i,j,1,I_XV)
    end do
    end do
    end do
    orc(:,:,:,:) = ref(:,:,:,:) * fac(:,:,:,:)

    ! the differences; the controls (each against the result): (1) z without GSQRT, (2) z, (3) x and (4) y without the
    ! area (the present form), (5) the halos at the lateral boundaries with the value of the nearest inner point
    ! (filled), the smallest over the directions
    smax(:) = 0.0_DP
    emax(:) = 0.0_DP
    cmax(:) = 0.0_DP
    ctl(5)  = huge(1.0_DP)
    do d = 1, 3
       if ( PRC_TwoD .and. d == XDIR ) cycle
       nbnd = 0.0_DP
       do j = 1, JA
       do i = 1, IA
          if ( PRC_TwoD .and. i /= IS ) cycle
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          bnd = ( ( i < IS .and. BND_W ) .or. ( i > IE .and. BND_E ) .or. ( j < JS .and. BND_S ) .or. ( j > JE .and. BND_N ) )
          if ( bnd ) nbnd = nbnd + 1.0_DP
       do k = 1, KA
          smax(d) = max( smax(d), real( abs( orc(k,i,j,d) ), DP ) )
          ! a NaN fails
          if ( .not. ( abs( out(k,i,j,d) - orc(k,i,j,d) ) <= huge(1.0_RP) ) ) then
             emax(d) = huge(1.0_DP)
          else
             emax(d) = max( emax(d), real( abs( out(k,i,j,d) - orc(k,i,j,d) ), DP ) )
          end if
          select case( d )
          case( ZDIR )
             cmax(1) = max( cmax(1), real( abs( out(k,i,j,d) - orc(k,i,j,d) / gsqrt(k,i,j,I_XYW) ), DP ) )
             cmax(2) = max( cmax(2), real( abs( out(k,i,j,d) - ref(k,i,j,d) * gsqrt(k,i,j,I_XYW) ), DP ) )
          case( XDIR )
             cmax(3) = max( cmax(3), real( abs( out(k,i,j,d) - ref(k,i,j,d) ), DP ) )
          case( YDIR )
             cmax(4) = max( cmax(4), real( abs( out(k,i,j,d) - ref(k,i,j,d) ), DP ) )
          end select
          if ( bnd ) cmax(5) = max( cmax(5), real( abs( out(k,i,j,d) - orc(k,ii,jj,d) ), DP ) )
       end do
       end do
       end do
       smax(d) = gmax( smax(d) )
       emax(d) = gmax( emax(d) ) / ( smax(d) * real( epsilon(1.0_RP), DP ) )
       ! the halos at the lateral boundaries, where the domain has them
       if ( gmax( nbnd ) > 0.0_DP ) ctl(5) = min( ctl(5), gmax( cmax(5) ) / ( smax(d) * real( epsilon(1.0_RP), DP ) ) )
       cmax(5) = 0.0_DP
    end do
    err = maxval( emax(:) )
    ctl(1) = gmax( cmax(1) ) / ( smax(ZDIR) * real( epsilon(1.0_RP), DP ) )
    ctl(2) = gmax( cmax(2) ) / ( smax(ZDIR) * real( epsilon(1.0_RP), DP ) )
    if ( PRC_TwoD ) then
       ctl(3) = huge(1.0_DP)
    else
       ctl(3) = gmax( cmax(3) ) / ( smax(XDIR) * real( epsilon(1.0_RP), DP ) )
    end if
    ctl(4) = gmax( cmax(4) ) / ( smax(YDIR) * real( epsilon(1.0_RP), DP ) )

    write(label,'(A,I0,2(A,L1))') 'lap = ', lap, ', is_qv = ', is_qv, ', use_rs = ', use_rs
    if ( PRC_myrank == 0 ) then
       write(*,'(1x,A,A,A,ES10.3,A,F4.1)') 'test_atmos_dyn_hevi_massflux: T10 numerical diffusion of the tracers ', &
            'integrated over the faces (', trim(label)//'): max difference / eps =', err, ', tolerance ', TOL10Q
       write(*,'(1x,A,5ES11.3E3)') 'test_atmos_dyn_hevi_massflux: T10   controls / eps (z without GSQRT, '// &
            'z, x, y without the area, boundary halos filled; the largest real where there is none) =', ctl(:)
    end if
    call AssertEqual( 'T10 numerical diffusion of the tracers integrated over the faces '//trim(label), &
                      .true., err <= real( TOL10Q, DP ) )
    call AssertEqual( 'T10 numerical diffusion of the tracers integrated over the faces: controls '//trim(label), &
                      .true., minval( ctl(:) ) > 100.0_DP * real( TOL10Q, DP ) )

    call COMM_vars_finalize( gid = gid )
    call ATMOS_DYN_fvm_numfilter_finalize
    !$acc exit data delete(ndf)
    !$acc exit data delete(ndfq) if(.not. host_output)
    deallocate( ndf, ndfq, ref, out, orc, fac, dens, qtrc, refqv, gsqrt_u, mapf_u, coriolis_u )
    deallocate( cdx_l, cdy_l, fdx_l, fdy_l, rcdx_l, rcdy_l, rfdx_l, rfdy_l, one_z, one_x, one_y, one_fz, one_fx, one_fy )
  end subroutine check_numfilter_flux_q

  !> T10: the numerical diffusion of QV without the reference state (ND_USE_RS = .false.; issue #4048) is that of the
  !! deviation from the smoothed field, D = QTRC - S(QTRC) (nfqv_dev_def), for the order lap: given as the reference
  !! state, REF_qv = QTRC - D, with ND_USE_RS = .true., the fluxes of ATMOS_DYN_fvm_numfilter_flux_q (on the metric
  !! with unit factors, the present form) must agree with those without the reference state on the inner points (z:
  !! the faces KS to KE-1, x and y: the levels KS to KE) within 32 epsilon of max|QTRC| times max|flux| / max|D| of each
  !! direction (D and QTRC - REF_qv differ by the rounding of QTRC). The smoothed field itself as the deviation (the
  !! filter before issue #4048) fails it by far (the control is the test run against that kernel)
  subroutine check_numfilter_qv_dev( lap )
    integer, intent(in) :: lap
    real(RP), parameter :: TOLQD = 32.0_RP
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: dens(:,:,:), qtrc(:,:,:), dq(:,:,:), refqv(:,:,:), out0(:,:,:,:), out1(:,:,:,:)
    real(RP), allocatable :: gsqrt_u(:,:,:,:), mapf_u(:,:,:,:), coriolis_u(:,:)
    real(RP), allocatable :: one_z(:), one_x(:), one_y(:), one_fz(:), one_fx(:), one_fy(:)
    real(DP) :: smax(3), emax(3), dmax, qmax, ratio(3)
    integer  :: k, i, j, d, k1
    character(len=H_SHORT) :: label

    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3) )
    allocate( dens(KA,IA,JA), qtrc(KA,IA,JA), dq(KA,IA,JA), refqv(KA,IA,JA), out0(KA,IA,JA,3), out1(KA,IA,JA,3) )
    allocate( gsqrt_u(KA,IA,JA,I_XYZ_MAX), mapf_u(IA,JA,2,I_XY_MAX), coriolis_u(IA,JA) )
    allocate( one_z(KA), one_x(IA), one_y(JA), one_fz(KA-1), one_fx(IA-1), one_fy(JA-1) )

    ! a smooth field with a two-grid noise, decreasing with height
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       dens(k,i,j) = state_init(k,i,j,1)
       qtrc(k,i,j) = 0.01_RP * exp( - 0.1_RP * real(k,RP) ) &
                   * ( 1.0_RP + 0.3_RP * wave(97,k,i,j) + 0.05_RP * real( 1 - 2 * modulo( k+gidx(i)+gidy(j), 2 ), RP ) )
    end do
    end do
    end do
    ! the deviation from its definition, exchanged before the filter is set up (its exchanges are not declared yet)
    call nfqv_dev_def( qtrc, dq )
    refqv(:,:,:) = qtrc(:,:,:) - dq(:,:,:)
    gsqrt_u(:,:,:,:) = 1.0_RP
    mapf_u (:,:,:,:) = 1.0_RP
    coriolis_u(:,:)  = 0.0_RP
    one_z (:) = 1.0_RP; one_x (:) = 1.0_RP; one_y (:) = 1.0_RP
    one_fz(:) = 1.0_RP; one_fx(:) = 1.0_RP; one_fy(:) = 1.0_RP

    ndf (:,:,:,:,:) = 0.0_RP
    ndfq(:,:,:,:)   = 0.0_RP
    !$acc enter data copyin(ndf, ndfq)
    call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
    call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, CDZ, CDX, CDY, FDZ, FDX, FDY, CZ, FZ )
    call ATMOS_DYN_FVM_metric_setup( coriolis_u, mapf_u, gsqrt_u, one_z, one_x, one_y, one_fx, one_fy )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt_u, mapf_u, one_z, one_x, one_y, one_fz, one_fx, one_fy, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, .true., gsqrt_u, FDZ, FDX, FDY, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 1.0_RP, .false. )
    !$acc update host(ndfq)
    out0(:,:,:,:) = ndfq(:,:,:,:)
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, .true., gsqrt_u, FDZ, FDX, FDY, &
                                         PRC_TwoD, dts, refqv, 1, 1.0E-3_RP, lap, 1.0_RP, .true. )
    !$acc update host(ndfq)
    out1(:,:,:,:) = ndfq(:,:,:,:)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize

    dmax = 0.0_DP
    qmax = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       dmax = max( dmax, real( abs( dq(k,i,j) ), DP ) )
       qmax = max( qmax, real( abs( qtrc(k,i,j) ), DP ) )
    end do
    end do
    end do
    dmax = gmax( dmax )
    qmax = gmax( qmax )
    smax(:) = 0.0_DP
    emax(:) = 0.0_DP
    do d = 1, 3
       if ( PRC_TwoD .and. d == XDIR ) cycle
       k1 = KE
       if ( d == ZDIR ) k1 = KE - 1
       do j = JS, JE
       do i = IS, IE
       do k = KS, k1
          smax(d) = max( smax(d), real( abs( out1(k,i,j,d) ), DP ) )
          ! a NaN fails
          if ( .not. ( abs( out0(k,i,j,d) - out1(k,i,j,d) ) <= huge(1.0_RP) ) ) then
             emax(d) = huge(1.0_DP)
          else
             emax(d) = max( emax(d), real( abs( out0(k,i,j,d) - out1(k,i,j,d) ), DP ) )
          end if
       end do
       end do
       end do
       smax(d) = gmax( smax(d) )
       emax(d) = gmax( emax(d) )
    end do
    ! the error / tolerance of each direction
    ratio(:) = 0.0_DP
    do d = 1, 3
       if ( PRC_TwoD .and. d == XDIR ) cycle
       ratio(d) = emax(d) / ( real( TOLQD * epsilon(1.0_RP), DP ) * qmax * smax(d) / dmax )
    end do
    write(label,'(A,I0)') 'lap = ', lap
    if ( PRC_myrank == 0 ) &
       write(*,'(1x,A,3ES10.3)') 'test_atmos_dyn_hevi_massflux: T10 QV without the reference state against the '// &
            'deviation from the smoothed field ('//trim(label)//'), z x y error / tolerance:', ratio(:)
    call AssertEqual( 'T10 QV without the reference state: the fluxes not zero '//trim(label), .true., &
                      smax(ZDIR) > 0.0_DP .and. smax(YDIR) > 0.0_DP .and. dmax > 0.0_DP )
    call AssertEqual( 'T10 QV without the reference state against the deviation from the smoothed field '//trim(label), &
                      .true., maxval( ratio(:) ) <= 1.0_DP )

    call COMM_vars_finalize( gid = gid )
    call ATMOS_DYN_fvm_numfilter_finalize
    !$acc exit data delete(ndf, ndfq)
    deallocate( ndf, ndfq, dens, qtrc, dq, refqv, out0, out1, gsqrt_u, mapf_u, coriolis_u )
    deallocate( one_z, one_x, one_y, one_fz, one_fx, one_fy )
  end subroutine check_numfilter_qv_dev

  !> The deviation of x from its smoothed field (issue #4048) from its definition: d = x - S(x) on the inner points, S
  !! the average over 19 points (13 in 2-D, without x) with the weights 3 (the point), 2 (the nearest neighbours in each
  !! direction) and 1 (the second-nearest in x and y), the values at KS-1 and KE+1 extrapolated linearly
  !! (2 x(KS) - x(KS+1), 2 x(KE) - x(KE-1)); the halos of d exchanged (those at the lateral boundaries filled), zero
  !! outside KS to KE
  subroutine nfqv_dev_def( x, d )
    real(RP), intent(in)  :: x(KA,IA,JA)
    real(RP), intent(out) :: d(KA,IA,JA)
    real(RP) :: c(KA), sm
    integer  :: k, i, j
    d(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
       c(:) = 0.0_RP
       c(KS:KE) = x(KS:KE,i,j)
       c(KS-1) = 2.0_RP * x(KS,i,j) - x(KS+1,i,j)
       c(KE+1) = 2.0_RP * x(KE,i,j) - x(KE-1,i,j)
       do k = KS, KE
          if ( PRC_TwoD ) then
             sm = ( 3.0_RP * c(k) + 2.0_RP * ( x(k,i,j-1) + x(k,i,j+1) + c(k-1) + c(k+1) ) &
                  + x(k,i,j-2) + x(k,i,j+2) ) / 13.0_RP
          else
             sm = ( 3.0_RP * c(k) &
                  + 2.0_RP * ( x(k,i-1,j) + x(k,i+1,j) + x(k,i,j-1) + x(k,i,j+1) + c(k-1) + c(k+1) ) &
                  + x(k,i-2,j) + x(k,i+2,j) + x(k,i,j-2) + x(k,i,j+2) ) / 19.0_RP
          end if
          d(k,i,j) = x(k,i,j) - sm
       end do
    end do
    end do
    call COMM_vars8( d, 1 )
    call COMM_wait ( d, 1 )
  end subroutine nfqv_dev_def

  !> T10 (N2): the structure of the numerical diffusion of the tracers (ATMOS_DYN_fvm_numfilter_flux_q) by its
  !! definitions, independent of the kernel, on the metric with unit factors (the areas 1): o05 with ND_SFC_FACT = 0.5,
  !! o1 with 1 (and the component in x set to NFQ_SENTINEL before the call). On all the points written (i = IS only in
  !! 2-D): (a) the columns of the halos at the lateral boundaries of the domain equal those of the nearest inner point
  !! (the clamping) within 16 eps of the largest |o05| of the direction: the two values are computed from the same
  !! inputs by different iterations, which a compiler may evaluate in a different order (Fujitsu -Kfast differs at the
  !! rounding, a few eps of the value: v GSQRT AREA has about five roundings, each at most eps / 2); (b) x and y: at KS o05 = o1 0.5, at KS+1 o05 = ( o1 1.5 ) 0.5, elsewhere o05 = o1, bitwise
  !! (the factors applied to the same value: v F and ( v ( 1 + F ) ) 0.5, with v ( 1 + 1 ) 0.5 = v); z: o05 = o1;
  !! (c) zero (bitwise) at the levels not written by the filter: z at 1 to KS-2 and KE+1 to KA, x and y at 1 to KS-1
  !! and KE+1 to KA; (d) in 2-D the component in x untouched (the sentinel). Controls: the factor of KS+1 applied at
  !! KS+2 must not hold (with KMAX >= 3), and the columns of the halos at the lateral boundaries must differ from the
  !! inner column next to the nearest one (IS+1, JS+1, IE-1, JE-1) by more than 1000 times the tolerance of (a), so
  !! that (a) is not satisfied by a uniform field.
  subroutine nfq_struct_checks( o05, o1, label )
    real(RP),         intent(in) :: o05(KA,IA,JA,3), o1(KA,IA,JA,3)
    character(len=*), intent(in) :: label
    real(DP), parameter :: TOLA = 16.0_DP ! the tolerance of (a) [eps of the largest |o05| of the direction]
    real(DP) :: nf(4), nctl(2), nb
    real(DP) :: scl(3)  ! the largest |o05| of each direction
    real(DP) :: tola_d  ! the tolerance of (a) of the direction
    real(DP) :: dmax(2) ! the largest difference of (a) and of its control [in units of tola_d]
    integer  :: k, i, j, d, ii, jj, i2, j2
    logical  :: bnd
    nf(:) = 0.0_DP
    nctl(:) = 0.0_DP
    nb = 0.0_DP
    dmax(:) = 0.0_DP
    do d = 1, 3
       scl(d) = 0.0_DP
       if ( PRC_TwoD .and. d == XDIR ) cycle
       do j = 1, JA
       do i = 1, IA
          if ( PRC_TwoD .and. i /= IS ) cycle
          do k = 1, KA
             scl(d) = max( scl(d), abs( real( o05(k,i,j,d), DP ) ) )
          end do
       end do
       end do
       scl(d) = gmax( scl(d) )
    end do
    do d = 1, 3
       tola_d = TOLA * real( epsilon(1.0_RP), DP ) * scl(d)
       do j = 1, JA
       do i = 1, IA
          if ( PRC_TwoD .and. i /= IS ) cycle
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          ! the points written by the kernel outside the inner domain: in each direction inside or in the halo at a
          ! lateral boundary (the other halo points are exchanged, e.g. the corners with a periodic direction)
          bnd = ( ( IS <= i .and. i <= IE ) .or. ( i < IS .and. BND_W ) .or. ( i > IE .and. BND_E ) ) &
                .and. ( ( JS <= j .and. j <= JE ) .or. ( j < JS .and. BND_S ) .or. ( j > JE .and. BND_N ) ) &
                .and. .not. ( IS <= i .and. i <= IE .and. JS <= j .and. j <= JE )
          ! (d) 2-D: x untouched
          if ( PRC_TwoD .and. d == XDIR ) then
             do k = 1, KA
                if ( o1(k,i,j,d) /= NFQ_SENTINEL ) nf(4) = nf(4) + 1.0_DP
             end do
             cycle
          end if
          do k = 1, KA
             ! (a) the clamping, and its control: the column next to the nearest inner one
             if ( bnd ) then
                if ( abs( real( o05(k,i,j,d), DP ) - real( o05(k,ii,jj,d), DP ) ) > tola_d ) nf(1) = nf(1) + 1.0_DP
                if ( tola_d > 0.0_DP ) dmax(1) = max( dmax(1), &
                     abs( real( o05(k,i,j,d), DP ) - real( o05(k,ii,jj,d), DP ) ) / tola_d )
                i2 = ii
                j2 = jj
                if ( i < IS ) i2 = min( IS+1, IE )
                if ( i > IE ) i2 = max( IE-1, IS )
                if ( j < JS ) j2 = min( JS+1, JE )
                if ( j > JE ) j2 = max( JE-1, JS )
                nb = nb + 1.0_DP
                if ( abs( real( o05(k,i,j,d), DP ) - real( o05(k,i2,j2,d), DP ) ) > tola_d ) nctl(2) = nctl(2) + 1.0_DP
                if ( tola_d > 0.0_DP ) dmax(2) = max( dmax(2), &
                     abs( real( o05(k,i,j,d), DP ) - real( o05(k,i2,j2,d), DP ) ) / tola_d )
             end if
             ! (b) the surface factors
             if ( d == ZDIR ) then
                if ( o05(k,i,j,d) /= o1(k,i,j,d) ) nf(2) = nf(2) + 1.0_DP
             else if ( k == KS ) then
                if ( o05(k,i,j,d) /= o1(k,i,j,d) * 0.5_RP ) nf(2) = nf(2) + 1.0_DP
             else if ( k == KS+1 .and. k <= KE ) then
                if ( o05(k,i,j,d) /= ( o1(k,i,j,d) * 1.5_RP ) * 0.5_RP ) nf(2) = nf(2) + 1.0_DP
             else
                if ( o05(k,i,j,d) /= o1(k,i,j,d) ) nf(2) = nf(2) + 1.0_DP
             end if
             ! the control of (b): the factor of KS+1 at KS+2
             if ( d /= ZDIR .and. k == KS+2 .and. KS+2 <= KE ) then
                if ( o05(k,i,j,d) /= ( o1(k,i,j,d) * 1.5_RP ) * 0.5_RP ) nctl(1) = nctl(1) + 1.0_DP
             end if
             ! (c) the levels not written
             if ( d == ZDIR ) then
                if ( ( k <= KS-2 .or. k >= KE+1 ) .and. ( o05(k,i,j,d) /= 0.0_RP .or. o1(k,i,j,d) /= 0.0_RP ) ) &
                     nf(3) = nf(3) + 1.0_DP
             else
                if ( ( k <= KS-1 .or. k >= KE+1 ) .and. ( o05(k,i,j,d) /= 0.0_RP .or. o1(k,i,j,d) /= 0.0_RP ) ) &
                     nf(3) = nf(3) + 1.0_DP
             end if
          end do
       end do
       end do
    end do
    do d = 1, 4
       nf(d) = gmax( nf(d) )
    end do
    nctl(1) = gmax( nctl(1) )
    nctl(2) = gmax( nctl(2) )
    nb = gmax( nb )
    dmax(1) = gmax( dmax(1) )
    dmax(2) = gmax( dmax(2) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,4I8,A,2I8,A,I8)') 'test_atmos_dyn_hevi_massflux: T10 (N2) the structure of ', &
         'the numerical diffusion of the tracers (', trim(label)//'): points that differ (clamping, surface factors, '// &
         'zero levels, x in 2-D) =', nint(nf(:)), '; controls (factor at KS+2, next column) =', nint(nctl(:)), &
         '; boundary points =', nint(nb)
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,ES10.3,A,ES10.3,A,F5.1,A)') 'test_atmos_dyn_hevi_massflux: T10 (N2) ', &
         'largest difference of the clamping', dmax(1), ' and of its control (next column)', dmax(2), &
         ' [', TOLA, ' eps of the largest value]'
    call AssertEqual( 'T10 (N2) numerical diffusion of the tracers: the halos at the lateral boundaries clamped '//trim(label), &
                      .true., nf(1) == 0.0_DP )
    call AssertEqual( 'T10 (N2) numerical diffusion of the tracers: the surface factors '//trim(label), &
                      .true., nf(2) == 0.0_DP )
    call AssertEqual( 'T10 (N2) numerical diffusion of the tracers: the levels not written are zero '//trim(label), &
                      .true., nf(3) == 0.0_DP )
    call AssertEqual( 'T10 (N2) numerical diffusion of the tracers: x untouched in 2-D '//trim(label), &
                      .true., nf(4) == 0.0_DP )
    if ( KMAX >= 3 ) then
       call AssertEqual( 'T10 (N2) control: the factor of KS+1 does not hold at KS+2 '//trim(label), &
                         .true., nctl(1) > 0.0_DP )
    else
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 (N2) control of KS+2 skipped (KMAX < 3)'
    end if
    if ( nb > 0.0_DP ) then
       call AssertEqual( 'T10 (N2) control: the halos at the lateral boundaries differ from the next inner column '// &
                         trim(label), .true., nctl(2) > 0.0_DP .and. dmax(2) > 1.0E3_DP )
    else
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 (N2) no lateral boundary: clamping not checked'
    end if
  end subroutine nfq_struct_checks

  !> T10 (N1): the hash of the inputs of N1 (exact in double precision: a + b m / 2^20 with b a power of two)
  real(RP) function nfq_hval( s, k, i, j, a, b )
    use iso_fortran_env, only: int64
    integer,  intent(in) :: s, k, i, j
    real(RP), intent(in) :: a, b
    integer(int64), parameter :: M31 = 2147483648_int64
    integer(int64) :: h
    integer :: n
    h = mod( int(s,int64) * 1000003_int64 + int(k,int64) * 7919_int64 + int(i,int64) * 104729_int64 &
             + int(j,int64) * 1299709_int64, M31 )
    do n = 1, 3
       h = mod( h * 1103515245_int64 + 12345_int64, M31 )
    end do
    h = h / 2048_int64 ! 20 bits
    nfq_hval = a + b * ( real( 2_int64 * h - 1048576_int64, RP ) / 1048576.0_RP )
  end function nfq_hval

  !> T10 (N1): the frozen reference of the numerical diffusion of the tracers integrated over the faces
  !! (ATMOS_DYN_fvm_numfilter_flux_q), written by the kernel of develop 4a8cc5740 (issue #3869 PR 9b; the definition),
  !! except the records of QV without ND_USE_RS, written by the kernel of issue #3947 (the library of develop, optimized
  !! and without the bounds check, writes the same bits), and regenerated for issue #4019, which scales the fluxes with
  !! the spacings at the faces (FD*; CD* before): each value of the columns of the file of develop times (FD/CD)^(2 lap)
  !! at its point equals the new one within 3 epsilon; the records of QV without ND_USE_RS regenerated for issue #4048,
  !! the filter of the deviation from the smoothed field (check_numfilter_qv_dev), the other records unchanged),
  !! test_atmos_dyn_nfq_ref_{3d,2d}_dp.txt, double precision, one
  !! process, not periodic (argument "nfq"; written with "freeze_nfq=<commit>"). The inputs (the density, the tracer,
  !! its reference, GSQRT, the map factors and the widths of the cells) are given by an integer hash, exact in double
  !! precision (no libm, the same with every compiler), checked by their checksums. NFQREC records: ND_LAPLACIAN_NUM 1
  !! and 2, ND_USE_RS or not, the tracer QV or not (QV without ND_USE_RS: added with issue #3947, the deviation from the
  !! smoothed field since issue #4048),
  !! ND_SFC_FACT 0.5 and 1; of each record and direction (x not in 2-D): the largest |value| (the scale), the sums over
  !! all the points written (the halos at the lateral boundaries included) of each class of levels (1:KS-2, KS-1, KS,
  !! KS+1, KS+2:KE-1, KE, KE+1:KA), and the full columns at the corners, the middle of each band of the halos and an
  !! inner point. Compared within NFQTOL epsilon of the scale (the columns) and of the scale times the number of the
  !! points (the sums); the number of the values that are not bitwise equal is printed. The control: the tracer at one
  !! point (KS+2 of the inner column) times 1 + 2^-8 moves a column beyond 1E3 times the tolerance.
  subroutine check_nfq_ref
    use iso_fortran_env, only: int64
    integer,  parameter :: NFQREC = 16, NCLS = 7, NIN = 8
    real(DP), parameter :: NFQTOL = 64.0_DP
    character(len=*), parameter :: NFQ_MAGIC = 'N1 of test_atmos_dyn_hevi_massflux (issue #3869), format 2'
    character(len=8), parameter :: INNAME(NIN) = [ 'dens    ', 'qtrc    ', 'refqv   ', 'gsqrt   ', 'mapf    ', &
                                                   'cdz     ', 'cdx     ', 'cdy     ' ]
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: dens(:,:,:), qtrc(:,:,:), refqv(:,:,:), gsqrt_h(:,:,:,:), mapf_h(:,:,:,:), j0(:,:,:,:)
    real(RP), allocatable :: cor0(:,:), cdz_h(:), fdz_h(:), cdx_h(:), fdx_h(:), cdy_h(:), fdy_h(:)
    real(RP), allocatable :: rcdx_h(:), rcdy_h(:), rfdx_h(:), rfdy_h(:)
    real(RP) :: cz_h(KA), fz_h(0:KA)
    real(DP), allocatable :: vals(:), refv(:), vals1(:)
    integer(int64) :: cx(NIN), cp(NIN), rcx, rcp
    integer  :: ncol, icol(7), jcol(7), nv, nv1, irec, lap, isqv, irs, ifct, d, k, i, j, c, m, fid, ios, n
    integer  :: rv(6), nnb
    real(RP) :: fct
    real(DP) :: sc, dmax, dctl, npts
    logical  :: freeze, is_qv, use_rs
    character(len=H_LONG) :: fname, line
    character(len=H_MID)  :: key

    if ( RP /= DP ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 (N1) skipped (double precision only)'
       return
    end if
    call t12_require( PRC_NUM_X * PRC_NUM_Y == 1 .and. .not. ( ( PRC_PERIODIC_X .and. .not. PRC_TwoD ) .or. PRC_PERIODIC_Y ), &
                      'N1 runs on one process, not periodic' )
    freeze = nfq_mode == 'freeze_nfq'
    if ( freeze ) call t12_require( nfq_commit /= '', 'freeze_nfq needs the commit (freeze_nfq=<commit>)' )
    fname = 'test_atmos_dyn_nfq_ref_'//trim( merge( '2d', '3d', PRC_TwoD ) )//'_dp.txt'

    ! the inputs
    allocate( ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3) )
    allocate( dens(KA,IA,JA), qtrc(KA,IA,JA), refqv(KA,IA,JA), gsqrt_h(KA,IA,JA,I_XYZ_MAX), mapf_h(IA,JA,2,I_XY_MAX) )
    allocate( j0(KA,IA,JA,I_XYZ_MAX), cor0(IA,JA) )
    allocate( cdz_h(KA), fdz_h(KA-1), cdx_h(IA), fdx_h(IA-1), cdy_h(JA), fdy_h(JA-1) )
    allocate( rcdx_h(IA), rcdy_h(JA), rfdx_h(IA-1), rfdy_h(JA-1) )
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       dens (k,i,j) = nfq_hval( 1, k, i, j, 1.0_RP,       0.125_RP )
       qtrc (k,i,j) = nfq_hval( 2, k, i, j, 0.0078125_RP, 0.001953125_RP )
       refqv(k,i,j) = nfq_hval( 3, k, i, j, 0.0078125_RP, 0.00048828125_RP )
       do n = 1, I_XYZ_MAX
          gsqrt_h(k,i,j,n) = nfq_hval( 10+n, k, i, j, 1.0_RP, 0.03125_RP )
       end do
    end do
    do n = 1, I_XY_MAX
       mapf_h(i,j,1,n) = nfq_hval( 20+n, 1, i, j, 1.0_RP, 0.0625_RP )
       mapf_h(i,j,2,n) = nfq_hval( 30+n, 1, i, j, 1.0_RP, 0.0625_RP )
    end do
    end do
    end do
    j0(:,:,:,:) = 0.0_RP
    cor0(:,:) = 0.0_RP
    do k = 1, KA
       cdz_h(k) = real( 200 + 20 * mod( 7 * k, 5 ), RP )
    end do
    do i = 1, IA
       cdx_h(i) = real( 400 + 25 * mod( 3 * i, 7 ), RP )
    end do
    do j = 1, JA
       cdy_h(j) = real( 300 + 20 * mod( 5 * j, 6 ), RP )
    end do
    do k = 1, KA-1
       fdz_h(k) = 0.5_RP * ( cdz_h(k) + cdz_h(k+1) )
    end do
    do i = 1, IA-1
       fdx_h(i) = 0.5_RP * ( cdx_h(i) + cdx_h(i+1) )
    end do
    do j = 1, JA-1
       fdy_h(j) = 0.5_RP * ( cdy_h(j) + cdy_h(j+1) )
    end do
    rcdx_h(:) = 1.0_RP / cdx_h(:)
    rcdy_h(:) = 1.0_RP / cdy_h(:)
    rfdx_h(:) = 1.0_RP / fdx_h(:)
    rfdy_h(:) = 1.0_RP / fdy_h(:)
    call t12_csum( dens,    size(dens),    cx(1), cp(1) )
    call t12_csum( qtrc,    size(qtrc),    cx(2), cp(2) )
    call t12_csum( refqv,   size(refqv),   cx(3), cp(3) )
    call t12_csum( gsqrt_h, size(gsqrt_h), cx(4), cp(4) )
    call t12_csum( mapf_h,  size(mapf_h),  cx(5), cp(5) )
    call t12_csum( cdz_h,   size(cdz_h),   cx(6), cp(6) )
    call t12_csum( cdx_h,   size(cdx_h),   cx(7), cp(7) )
    call t12_csum( cdy_h,   size(cdy_h),   cx(8), cp(8) )

    ! the columns: the corners, the middle of each band of the halos, an inner point (2-D: i = IS)
    if ( PRC_TwoD ) then
       ncol = 3
       icol(1:3) = [ IS, IS, IS ]
       jcol(1:3) = [ 1, JA, (JS+JE)/2 ]
    else
       ncol = 7
       icol(1:7) = [ 1, IA, 1,          IA,         (IS+IE)/2, (IS+IE)/2, (IS+IE)/2 ]
       jcol(1:7) = [ 1, JA, (JS+JE)/2,  (JS+JE)/2,  1,         JA,        (JS+JE)/2 ]
    end if
    nv = 1 + NCLS + ncol * KA
    allocate( vals(nv), refv(nv), vals1(nv) )

    ndf (:,:,:,:,:) = 0.0_RP
    ndfq(:,:,:,:)   = 0.0_RP
    !$acc enter data copyin(ndf, ndfq)
    call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
    call nf4049_zpos( cdz_h, cz_h, fz_h )
    call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, cz_h, fz_h )
    call ATMOS_DYN_FVM_metric_setup( cor0, mapf_h, gsqrt_h, cdz_h, rcdx_h, rcdy_h, rfdx_h, rfdy_h )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt_h, mapf_h, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, PRC_TwoD, &
                                              J33G, j0, j0 )

    if ( freeze ) then
       open( newunit=fid, file=trim(fname), status='replace', form='formatted', action='write', iostat=ios )
       call t12_require( ios == 0, 'cannot write '//trim(fname) )
       write(fid,'(A)') 'magic '//NFQ_MAGIC
       write(fid,'(A)') '# N1 (T10 of test_atmos_dyn_hevi_massflux): ATMOS_DYN_fvm_numfilter_flux_q, written with'
       write(fid,'(A)') '# "freeze_nfq=<commit>" on one process by the library of the commit below (the kernel of'
       write(fid,'(A)') '# develop 4a8cc5740 is the definition, the records of QV without ND_USE_RS those of the kernel'
       write(fid,'(A)') '# of issue #3947, with the fluxes scaled with the spacings at the faces since issue #4019: the'
       write(fid,'(A)') '# values of develop times (FD/CD)^(2 lap) at each point; the deviation of QV from the smoothed'
       write(fid,'(A)') '# field since issue #4048), the DEBUG build of the unit tests.'
       write(fid,'(A)') '# rec: lap, QV, ND_USE_RS, ND_SFC_FACT x 10, direction; then the scale, the sums of the classes'
       write(fid,'(A)') '# of levels and the columns (bits of the double precision values in hexadecimal).'
       write(fid,'(A,3(1x,I0),2(1x,I0),1x,L1)') 'grid', KMAX, IMAX, JMAX, IHALO, JHALO, PRC_TwoD
       do m = 1, NIN
          write(fid,'(A,1x,A,2(1x,I0))') 'input', trim(INNAME(m)), cx(m), cp(m)
       end do
       write(fid,'(A,1x,A)') 'commit', trim(nfq_commit)
    else
       open( newunit=fid, file=trim(fname), status='old', form='formatted', action='read', iostat=ios )
       call t12_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
       call nfq_line( fid, fname, line )
       call t12_require( trim(line) == 'magic '//NFQ_MAGIC, trim(fname)//': not an N1 reference (magic)' )
       call nfq_line( fid, fname, line )
       read(line,*,iostat=ios) key, rv(1:5)
       call t12_require( ios == 0 .and. key == 'grid' .and. all( rv(1:5) == [ KMAX, IMAX, JMAX, IHALO, JHALO ] ), &
                         trim(fname)//': the grid differs' )
       do m = 1, NIN
          call nfq_line( fid, fname, line )
          read(line,*,iostat=ios) key, key, rcx, rcp
          call t12_require( ios == 0 .and. trim(key) == trim(INNAME(m)) .and. rcx == cx(m) .and. rcp == cp(m), &
                            trim(fname)//': the input '//trim(INNAME(m))//' differs from that of the reference (checksum)' )
       end do
       call nfq_line( fid, fname, line )
       read(line,*,iostat=ios) key, key
       call t12_require( ios == 0 .and. line(1:6) == 'commit', trim(fname)//': no commit' )
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 (N1) ', trim(fname), ': ', trim(line)
    end if

    dmax = 0.0_DP
    dctl = huge(1.0_DP)
    nnb  = 0
    irec = 0
    ! (is_qv, use_rs) = (F,F), (T,F), (F,T), (T,T): is_qv without ND_USE_RS filters the deviation of QV from its smoothed
    ! field (issue #4048; the smoothed field itself before, which before issue #3947 read QTRC out of its bounds at the
    ! halos, whose values the exchange then replaced)
    do lap = 1, 2
    do irs = 0, 1
    do isqv = 0, 1
    do ifct = 1, 2
       irec = irec + 1
       is_qv  = isqv == 1
       use_rs = irs == 1
       fct = merge( 0.5_RP, 1.0_RP, ifct == 1 )
       call nfq_run( ndfq, dens, qtrc, is_qv, gsqrt_h, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, refqv, lap, fct, &
                   use_rs )
       do d = 1, 3
          if ( PRC_TwoD .and. d == XDIR ) cycle
          call nfq_values( ndfq, d, ncol, icol, jcol, vals, sc, npts )
          if ( freeze ) then
             write(fid,'(A,5(1x,I0))') 'rec', lap, isqv, irs, nint( 10.0_RP * fct ), d
             write(fid,'(4(Z16.16,1x))') ( transfer( vals(m), 0_int64 ), m = 1, nv )
             refv(:) = vals(:)
          else
             call nfq_line( fid, fname, line )
             read(line,*,iostat=ios) key, rv(1:5)
             call t12_require( ios == 0 .and. key == 'rec' .and. all( rv(1:5) == [ lap, isqv, irs, nint( 10.0_RP * fct ), d ] ), &
                               trim(fname)//': unexpected record' )
             call nfq_values_read( fid, fname, nv, refv )
          end if
          nnb = nnb + count( vals(:) /= refv(:) )
          dmax = max( dmax, nfq_diff( vals, refv, sc, npts ) )
          ! the control: the tracer at one inner point (KS+2 of the inner column) changed, the first record
          if ( irec == 1 ) then
             qtrc(KS+2,icol(ncol),jcol(ncol)) = qtrc(KS+2,icol(ncol),jcol(ncol)) * ( 1.0_RP + 2.0_RP**(-8) )
             call nfq_run( ndfq, dens, qtrc, is_qv, gsqrt_h, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, refqv, lap, fct, &
                   use_rs )
             call nfq_values( ndfq, d, ncol, icol, jcol, vals1, sc, npts )
             dctl = min( dctl, nfq_diff( vals1, refv, sc, npts ) )
             qtrc(:,:,:) = 0.0_RP
             do j = 1, JA
             do i = 1, IA
             do k = 1, KA
                qtrc(k,i,j) = nfq_hval( 2, k, i, j, 0.0078125_RP, 0.001953125_RP )
             end do
             end do
             end do
             call nfq_run( ndfq, dens, qtrc, is_qv, gsqrt_h, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, refqv, lap, fct, &
                   use_rs )
          end if
       end do
    end do
    end do
    end do
    end do
    call t12_require( irec == NFQREC, 'N1: the number of the records' )
    close( fid )

    if ( PRC_myrank == 0 ) then
       write(*,'(1x,A,A,ES10.3,A,F5.1,A,I0,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T10 (N1) the frozen reference of ', &
            'the numerical diffusion of the tracers: largest difference / (eps scale) =', dmax, ', tolerance ', NFQTOL, &
            ', values not bitwise equal: ', nnb, ', control / (eps scale) =', dctl
       if ( freeze ) write(*,*) 'test_atmos_dyn_hevi_massflux: T10 (N1) written ', trim(fname)
    end if
    call AssertEqual( 'T10 (N1) numerical diffusion of the tracers against the frozen reference', .true., dmax <= NFQTOL )
    call AssertEqual( 'T10 (N1) control: a changed tracer moves the values', .true., dctl > 1.0E3_DP * NFQTOL )

    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize
    call COMM_vars_finalize( gid = gid )
    call ATMOS_DYN_fvm_numfilter_finalize
    !$acc exit data delete(ndf, ndfq)
    deallocate( ndf, ndfq, dens, qtrc, refqv, gsqrt_h, mapf_h, j0, cor0, cdz_h, fdz_h, cdx_h, fdx_h, cdy_h, fdy_h )
    deallocate( rcdx_h, rcdy_h, rfdx_h, rfdy_h, vals, refv, vals1 )

  end subroutine check_nfq_ref

  !-----------------------------------------------------------------------------
  !> N1: one call of ATMOS_DYN_fvm_numfilter_flux_q (dt = 2 s, ND_COEF_Q = 1E-3) with the inputs of check_nfq_ref
  subroutine nfq_run( ndfq, dens, qtrc, is_qv, gsqrt_h, cdz_h, cdx_h, cdy_h, fdz_h, fdx_h, fdy_h, refqv, lap, f, use_rs )
    real(RP), intent(inout) :: ndfq(KA,IA,JA,3)
    real(RP), intent(in)    :: dens(KA,IA,JA), qtrc(KA,IA,JA), refqv(KA,IA,JA), gsqrt_h(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: cdz_h(KA), cdx_h(IA), cdy_h(JA), fdz_h(KA-1), fdx_h(IA-1), fdy_h(JA-1)
    logical,  intent(in)    :: is_qv, use_rs
    integer,  intent(in)    :: lap
    real(RP), intent(in)    :: f
    ndfq(:,:,:,:) = 0.0_RP
    !$acc update device(ndfq)
    call ATMOS_DYN_fvm_numfilter_flux_q( ndfq, dens, qtrc, is_qv, gsqrt_h, fdz_h, fdx_h, fdy_h, &
                                         PRC_TwoD, 2.0_RP, refqv, 1, 1.0E-3_RP, lap, f, use_rs )
    !$acc update host(ndfq)
  end subroutine nfq_run

  !-----------------------------------------------------------------------------
  !> N1: the values of the direction dd: the scale, the sums of the NCLS classes of levels, the columns; np: the
  !! number of the points summed; s = -huge (and v(1) = s) when a cell summed or sampled is not finite
  subroutine nfq_values( ndfq, dd, ncol, icol, jcol, v, s, np )
    real(RP), intent(in)  :: ndfq(KA,IA,JA,3)
    integer,  intent(in)  :: dd, ncol, icol(:), jcol(:)
    real(DP), intent(out) :: v(:), s, np
    integer, parameter :: NCLS = 7
    integer :: kk, ii, jj, cl, cc, ib0, ib1, nbad
    ib0 = 1
    ib1 = IA
    if ( PRC_TwoD ) then
       ib0 = IS
       ib1 = IS
    end if
    v(:) = 0.0_DP
    s = 0.0_DP
    np = 0.0_DP
    nbad = 0
    do jj = 1, JA
    do ii = ib0, ib1
    do kk = 1, KA
       np = np + 1.0_DP
       if ( .not. ( abs( ndfq(kk,ii,jj,dd) ) <= huge(1.0_RP) ) ) nbad = nbad + 1
       s = max( s, abs( real( ndfq(kk,ii,jj,dd), DP ) ) )
       if ( kk <= KS-2 ) then
          cl = 1
       else if ( kk == KS-1 ) then
          cl = 2
       else if ( kk == KS ) then
          cl = 3
       else if ( kk == KS+1 .and. kk < KE ) then
          cl = 4
       else if ( kk < KE ) then
          cl = 5
       else if ( kk == KE ) then
          cl = 6
       else
          cl = 7
       end if
       v(1+cl) = v(1+cl) + real( ndfq(kk,ii,jj,dd), DP )
    end do
    end do
    end do
    do cc = 1, ncol
       do kk = 1, KA
          if ( .not. ( abs( ndfq(kk,icol(cc),jcol(cc),dd) ) <= huge(1.0_RP) ) ) nbad = nbad + 1
          v(1+NCLS+(cc-1)*KA+kk) = real( ndfq(kk,icol(cc),jcol(cc),dd), DP )
       end do
    end do
    ! max() may drop NaN: a cell not finite marks the scale
    if ( nbad > 0 ) s = - huge(1.0_DP)
    v(1) = s
  end subroutine nfq_values

  !-----------------------------------------------------------------------------
  !> N1: the largest difference in epsilon of the scale (the columns) and of the scale times the points (the sums)
  real(DP) function nfq_diff( v, r, s, np )
    real(DP), intent(in) :: v(:), r(:), s, np
    integer, parameter :: NCLS = 7
    integer :: mm
    ! NaN must fail: a cell not finite (s < 0, from nfq_values) or a value not finite
    if ( .not. ( s >= 0.0_DP ) .or. .not. all( abs( v(:) ) <= huge(1.0_DP) ) ) then
       nfq_diff = huge(1.0_DP)
       return
    end if
    nfq_diff = abs( v(1) - r(1) ) / ( epsilon(1.0_DP) * r(1) )
    do mm = 2, 1+NCLS
       nfq_diff = max( nfq_diff, abs( v(mm) - r(mm) ) / ( epsilon(1.0_DP) * r(1) * np ) )
    end do
    do mm = 2+NCLS, size(v)
       nfq_diff = max( nfq_diff, abs( v(mm) - r(mm) ) / ( epsilon(1.0_DP) * r(1) ) )
    end do
    if ( .not. ( nfq_diff <= huge(1.0_DP) ) ) nfq_diff = huge(1.0_DP)
  end function nfq_diff

  !> T10 (N1): the next line of the reference file that is not a comment
  subroutine nfq_line( fid, fname, line )
    integer,          intent(in)  :: fid
    character(len=*), intent(in)  :: fname
    character(len=*), intent(out) :: line
    integer :: ios
    do
       read(fid,'(A)',iostat=ios) line
       call t12_require( ios == 0, 'unexpected end of '//trim(fname) )
       if ( line(1:1) /= '#' ) exit
    end do
  end subroutine nfq_line

  !> T10 (N1): n values (bits in hexadecimal, four per line)
  subroutine nfq_values_read( fid, fname, n, v )
    use iso_fortran_env, only: int64
    integer,          intent(in)  :: fid, n
    character(len=*), intent(in)  :: fname
    real(DP),         intent(out) :: v(:)
    integer(int64) :: x(4)
    integer :: m, l, ios
    m = 0
    do while ( m < n )
       read(fid,'(4(Z16,1x))',iostat=ios) x(1:min(4,n-m))
       call t12_require( ios == 0, 'unexpected end of the values in '//trim(fname) )
       do l = 1, min( 4, n - m )
          v(m+l) = transfer( x(l), 1.0_DP )
       end do
       m = m + min( 4, n - m )
    end do
  end subroutine nfq_values_read

  !> T10: the halos of the mass flux of the large step in [kg/s] at the lateral boundaries of the domain
  !! (ATMOS_DYN_FVM_massflux_scale_halo), also in 2-D (no x component, BND_W and BND_E false, the vertical component
  !! scaled by HALO_FACY only), on the cells of check_numfilter_flux_q (the halos at the lateral boundaries 1.5 times
  !! as wide). The present path (A: the mass flux in the present form exchanged, its vertical component with
  !! FILL_BND, ATMOS_DYN_fill_mass_flux_halo, then times CAREA at every point) against that of the large step (B: the
  !! flux times CAREA on ISB:IEB, JSB:JEB, the same exchange and fill, then the scaling), on k = KS to KE of all the
  !! points (i = IS only in 2-D), within 6 epsilon of the largest value of each component. The control: B without the
  !! scaling differs by more than 100 times the tolerance where the domain has a lateral boundary, and equals B
  !! bitwise otherwise.
  subroutine check_massflux_scale_halo10
    real(RP), parameter :: TOL = 6.0_RP ! in epsilon, relative to max|A| of each component
    real(RP), allocatable :: cdx_l(:), cdy_l(:), fdx_l(:), fdy_l(:), rcdx_l(:), rcdy_l(:), rfdx_l(:), rfdy_l(:)
    real(RP), allocatable :: P(:,:,:,:), A(:,:,:,:), B(:,:,:,:), B0(:,:,:,:)
    real(DP) :: err, ctl, amax, anybnd
    integer  :: k, i, j, n, i0, i1

    allocate( cdx_l(IA), cdy_l(JA), fdx_l(IA-1), fdy_l(JA-1), rcdx_l(IA), rcdy_l(JA), rfdx_l(IA-1), rfdy_l(JA-1) )
    allocate( P(KA,IA,JA,3), A(KA,IA,JA,3), B(KA,IA,JA,3), B0(KA,IA,JA,3) )
    do i = 1, IA
       cdx_l(i) = width10( gidx(i), IMAX*PRC_NUM_X, PRC_PERIODIC_X, 0.4_RP )
    end do
    do j = 1, JA
       cdy_l(j) = width10( gidy(j), JMAX*PRC_NUM_Y, PRC_PERIODIC_Y, 1.1_RP )
    end do
    do i = 1, IA-1
       fdx_l(i) = 0.5_RP * ( cdx_l(i) + cdx_l(i+1) )
    end do
    do j = 1, JA-1
       fdy_l(j) = 0.5_RP * ( cdy_l(j) + cdy_l(j+1) )
    end do
    rcdx_l(:) = 1.0_RP / cdx_l(:)
    rcdy_l(:) = 1.0_RP / cdy_l(:)
    rfdx_l(:) = 1.0_RP / fdx_l(:)
    rfdy_l(:) = 1.0_RP / fdy_l(:)
    call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, rcdx_l, rcdy_l, rfdx_l, rfdy_l )
    call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, cdx_l, cdy_l, FDZ, fdx_l, fdy_l, PRC_TwoD, &
                                              J33G = J33G, J13G = j13g, J23G = j23g )

    P(:,:,:,:) = 0.0_RP
    do n = 1, 3
    do j = JSB, JEB
    do i = ISB, IEB
    do k = KS, KE
       P(k,i,j,n) = 10.0_RP * ( 1.0_RP + 0.3_RP * wave(90+n,k,i,j) )
    end do
    end do
    end do
    end do
    A(:,:,:,:) = P(:,:,:,:)
    call exchange_fill( A )
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       A(k,i,j,ZDIR) = A(k,i,j,ZDIR) * CAREAZ_XY(i,j)
       A(k,i,j,XDIR) = A(k,i,j,XDIR) * CAREAX_ZY(k,j)
       A(k,i,j,YDIR) = A(k,i,j,YDIR) * CAREAY_ZX(k,i)
    end do
    end do
    end do
    B(:,:,:,:) = 0.0_RP
    do j = JSB, JEB
    do i = ISB, IEB
    do k = KS, KE
       B(k,i,j,ZDIR) = P(k,i,j,ZDIR) * CAREAZ_XY(i,j)
       B(k,i,j,XDIR) = P(k,i,j,XDIR) * CAREAX_ZY(k,j)
       B(k,i,j,YDIR) = P(k,i,j,YDIR) * CAREAY_ZX(k,i)
    end do
    end do
    end do
    call exchange_fill( B )
    B0(:,:,:,:) = B(:,:,:,:)
    call ATMOS_DYN_FVM_massflux_scale_halo( B, BND_W, BND_E, BND_S, BND_N, PRC_TwoD )

    i0 = 1
    i1 = IA
    if ( PRC_TwoD ) then
       i0 = IS
       i1 = IS
    end if
    err = 0.0_DP
    ctl = 0.0_DP
    do n = 1, 3
       if ( n == XDIR .and. PRC_TwoD ) cycle
       amax = gmax( real( maxval( abs( A(KS:KE,i0:i1,:,n) ) ), DP ) )
       err = max( err, gmax( real( maxval( abs( B (KS:KE,i0:i1,:,n) - A(KS:KE,i0:i1,:,n) ) ), DP ) ) / amax )
       ctl = max( ctl, gmax( real( maxval( abs( B0(KS:KE,i0:i1,:,n) - A(KS:KE,i0:i1,:,n) ) ), DP ) ) / amax )
    end do
    err = err / real( epsilon(1.0_RP), DP )
    ctl = ctl / real( epsilon(1.0_RP), DP )
    anybnd = gmax( merge( 1.0_DP, 0.0_DP, BND_W .or. BND_E .or. BND_S .or. BND_N ) )
    if ( PRC_myrank == 0 ) then
       write(*,'(1x,A,ES10.3,A,ES10.3,A,F4.1,A,L1)') 'test_atmos_dyn_hevi_massflux: T10 halos of the mass flux in '// &
            'kg/s: difference / eps =', err, ', control without the scaling / eps =', ctl, ', tolerance ', TOL, &
            ', lateral boundaries ', anybnd > 0.0_DP
    end if
    call AssertEqual( 'T10 halos of the mass flux in kg/s', .true., err <= real( TOL, DP ) )
    if ( anybnd > 0.0_DP ) then
       call AssertEqual( 'T10 halos of the mass flux in kg/s: control without the scaling', .true., &
                         ctl > 100.0_DP * real( TOL, DP ) )
    else
       call AssertEqual( 'T10 halos of the mass flux in kg/s: no change without lateral boundaries', .true., &
                         all( B0(KS:KE,:,:,:) == B(KS:KE,:,:,:) ) )
    end if

    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_finalize
    deallocate( cdx_l, cdy_l, fdx_l, fdy_l, rcdx_l, rcdy_l, rfdx_l, rfdy_l, P, A, B, B0 )
  end subroutine check_massflux_scale_halo10

  !> check_massflux_scale_halo10: the exchange and the fill of the halos of the large step
  subroutine exchange_fill( v )
    real(RP), intent(inout) :: v(KA,IA,JA,3)
    integer :: m
    do m = 1, 3
       if ( m == XDIR .and. PRC_TwoD ) cycle
       call COMM_vars8( v(:,:,:,m), m )
       call COMM_wait ( v(:,:,:,m), m, m == ZDIR )
    end do
    ! ATMOS_DYN_fill_mass_flux_halo launches its kernels asynchronously and closes its data region without a wait:
    ! keep v on the device around the call and wait before it is copied back.
    !$acc data copy(v)
    call ATMOS_DYN_fill_mass_flux_halo( v, BND_W, BND_E, BND_S, BND_N, PRC_TwoD )
    !$acc wait
    !$acc end data
  end subroutine exchange_fill

  !> the width of the cells of check_numfilter_flux_q at the global index g (n cells): 500 m varying by 20 %,
  !! 1.5 times as wide outside a non-periodic domain
  real(RP) function width10( g, n, periodic, phase )
    integer,  intent(in) :: g, n
    logical,  intent(in) :: periodic
    real(RP), intent(in) :: phase
    width10 = 500.0_RP * ( 1.0_RP + 0.2_RP * sin( 2.0_RP * PI * real(g,RP) / real(n,RP) + phase ) )
    if ( ( .not. periodic ) .and. ( g < 1 .or. g > n ) ) width10 = 1.5_RP * width10
  end function width10

  !=============================================================================
  ! T12: frozen references (issue #3869), double precision only
  !
  ! R1-R3 were written with the library of develop 0fd179166 by its FVM-HEVI (the momentum form), which was replaced
  ! by the mass-flux scheme after that commit: test_atmos_dyn_hevi_ref_{3d,2d}_dp.txt can be regenerated only at the
  ! commit that added T12 (its mode "freeze=0fd179166" was removed with the old FVM-HEVI) and must NEVER be changed.
  ! R4 is the self-reference of the mass-flux scheme (FVM-HEVI) in test_atmos_dyn_hevi_ref4_{3d,2d}_dp.txt; only the
  ! mode "freeze_r4=<commit>" writes it again, for a reviewed change of the results.
  !-----------------------------------------------------------------------------

  !> T12: a hash of (s, k, i, j) mapped to a multiple of 2^-8 in [-1, 1], by modular arithmetic of int64 without
  !! overflow (all the values below 2^62); the global index is taken as in wave
  real(RP) function hw( s, k, i, j )
    use iso_fortran_env, only: int64
    integer, intent(in) :: s, k, i, j
    integer(int64), parameter :: P = 2147483647_int64
    integer(int64) :: x
    integer :: gx, gy
    gx = gidx(i)
    gy = gidy(j)
    if ( PRC_PERIODIC_X ) gx = modulo( gx - 1, IMAX*PRC_NUM_X ) + 1
    if ( PRC_PERIODIC_Y ) gy = modulo( gy - 1, JMAX*PRC_NUM_Y ) + 1
    x = 1000003_int64 * s + 7919_int64 * k + 104729_int64 * ( gx + 64 ) + 1299709_int64 * ( gy + 64 )
    x = modulo( x, P )
    x = modulo( x * x + 12345_int64, P )
    x = modulo( x * 48271_int64, P )
    hw = real( modulo( x, 513_int64 ) - 256_int64, RP ) / 256.0_RP
  end function hw

  !> T12 (R6): jumps of the potential temperature [K]: -4, 0 or 4, constant over two cells in each direction (in
  !! the global index; periodic as hw), so that the neighbouring cells differ by 0, 4 or 8 K
  real(RP) function tjump( k, i, j )
    integer, intent(in) :: k, i, j
    integer :: gx, gy
    gx = gidx(i)
    gy = gidy(j)
    if ( PRC_PERIODIC_X ) gx = modulo( gx - 1, IMAX*PRC_NUM_X ) + 1
    if ( PRC_PERIODIC_Y ) gy = modulo( gy - 1, JMAX*PRC_NUM_Y ) + 1
    tjump = 4.0_RP * real( modulo( ( gx + 64 ) / 2 + ( gy + 64 ) / 2 + k / 2, 3 ) - 1, RP )
  end function tjump

  !> T12: the inputs of the case r, exactly representable and computed without libm: sums and at most two products
  !! of dyadic numbers with few bits (the hash is a multiple of 2^-8), so that every compiler gives them bitwise.
  !! The exceptions are PHI (GRAV * CZ, one rounded product) and REF_pres (with **, rounded to a multiple of 2^-4,
  !! which the checksums of the reference check). DPRES0 and RT2P are given directly (RT2P varies in k, DPRES0 at the
  !! levels KS-1 and KE+1 is offset from that at KS+1 and KE-1), REF_rhot /= RHOT, and J13G, J23G /= 0 at all the
  !! levels (the bottom and the top faces included).
  !! r = 1 (R1): the rest state, no momenta at the stage; the full metric, map factors, num_diff of all the variables,
  !!             divergence damping, Coriolis force, the held mass fluxes and the physics tendencies.
  !! r = 2 (R2): the same with no momenta in the initial state of ATMOS_DYN (the offsets of the lateral mass flux and QV).
  !! r = 3 (R3): the configuration of T2: GSQRT = MAPF = 1, J13G = J23G = 0, no numerical diffusion, uniform density at
  !!             the stage, the held mass fluxes equal to the momenta; with momenta and the Coriolis force.
  !! r = 4 (R4): the full fields, with momenta.
  !! r = 5 (R5): the same as R4 (for a direct short step).
  !! r = 6 (R6): R5 with a potential temperature with jumps (tjump) in RHOT of the initial state, of the state at the
  !!             beginning of the step and of the stage (DPRES0 is that of R5).
  subroutine set_fields_t12( r )
    integer, intent(in) :: r
    real(RP), parameter :: E2 = 0.25_RP, E3 = 0.125_RP, E4 = 0.0625_RP, E5 = 0.03125_RP, E6 = 0.015625_RP
    real(RP), parameter :: E7 = 0.0078125_RP, E8 = 0.00390625_RP, E10 = 0.0009765625_RP
    real(RP), parameter :: E13 = 0.0001220703125_RP, E16 = 0.0000152587890625_RP
    real(RP), parameter :: C0(5) = [ E10, E6, E6, E6, E4 ]           ! state0 - state_init
    real(RP), parameter :: CT(5) = [ E16, E13, E10, E10, E10 ]       ! the tendencies of the short step
    real(RP), parameter :: CN(5) = [ E13, E10, E10, E10, E5 ]        ! num_diff
    integer :: k, i, j, n, m

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       ref_dens(k,i,j) = 1.25_RP - E6 * real(k,RP)
       ref_pott(k,i,j) = 300.0_RP + 0.5_RP * real(k,RP)
       ref_rhot(k,i,j) = ref_dens(k,i,j) * ref_pott(k,i,j)
       ref_pres(k,i,j) = anint( P00 * ( Rdry * ref_rhot(k,i,j) / P00 )**( CPdry / CVdry ) * 16.0_RP ) / 16.0_RP
       ref_qv  (k,i,j) = 0.0_RP

       state_init(k,i,j,1) = ref_dens(k,i,j) + E8 * hw(1,k,i,j)
       state_init(k,i,j,2) = E2 * hw(2,k,i,j)
       state_init(k,i,j,3) = state_init(k,i,j,1) * ( 10.0_RP + 2.0_RP * hw(3,k,i,j) )
       state_init(k,i,j,4) = state_init(k,i,j,1) * ( -5.0_RP + 2.0_RP * hw(4,k,i,j) )
       state_init(k,i,j,5) = state_init(k,i,j,1) * ref_pott(k,i,j) + 0.5_RP * hw(5,k,i,j)
       do n = 1, 5
          state0(k,i,j,n) = state_init(k,i,j,n) + C0(n) * hw(5+n,k,i,j)
          tend_s(k,i,j,n) = CT(n) * hw(10+n,k,i,j)
       end do

       rt2p  (k,i,j) = 400.0_RP - 2.0_RP * real(k,RP) + 2.0_RP * hw(16,k,i,j)
       dpres0(k,i,j) = rt2p(k,i,j) * ( state_init(k,i,j,5) - ref_rhot(k,i,j) )
       ddiv  (k,i,j) = E13 * hw(17,k,i,j)

       phi(k,i,j) = GRAV * CZ(k)
       do m = 1, I_XYZ_MAX
          gsqrt(k,i,j,m) = 1.0_RP + E5 * hw(20+m,k,i,j)
          j13g (k,i,j,m) = E6 * hw(30+m,k,i,j)
          j23g (k,i,j,m) = E6 * hw(40+m,k,i,j)
       end do
       do n = 1, 5
          do m = 1, 3
             num_diff(k,i,j,n,m) = CN(n) * hw(50+3*(n-1)+m,k,i,j)
          end do
       end do

       mflx_init(k,i,j,ZDIR) = E3 * hw(66,k,i,j)
       mflx_init(k,i,j,XDIR) = 12.0_RP + 2.0_RP * hw(67,k,i,j)
       mflx_init(k,i,j,YDIR) = -6.0_RP + 2.0_RP * hw(68,k,i,j)
    end do
    end do
    end do
    do j = 1, JA
    do i = 1, IA
       ! the pressure below and above the domain: offset from that at KS+1 and KE-1
       dpres0(KS-1,i,j) = dpres0(KS+1,i,j) + 6.0_RP + hw(18,KS,i,j)
       dpres0(KE+1,i,j) = dpres0(KE-1,i,j) - 5.0_RP + hw(19,KE,i,j)
    end do
    end do
    ! no vertical momentum at the bottom and the top boundaries
    state_init(1:KS-1,:,:,2) = 0.0_RP
    state_init(KE:KA ,:,:,2) = 0.0_RP
    state0    (1:KS-1,:,:,2) = 0.0_RP
    state0    (KE:KA ,:,:,2) = 0.0_RP

    do j = 1, JA
    do i = 1, IA
       do m = 1, I_XY_MAX
          mapf(i,j,1,m) = 1.0_RP + E6 * hw(70+m,KS,i,j)
          mapf(i,j,2,m) = 1.0_RP + E6 * hw(80+m,KS,i,j)
       end do
       coriolis(i,j) = E13 * ( 1.0_RP + E2 * hw(90,KS,i,j) )
    end do
    end do

    wdamp_coef(:) = 0.0_RP
    wdamp_coef(KE-2:KE) = E4

    do j = 1, JA
    do k = 1, KA
       offset_x(k,j,1) = E4 * hw(91,k,IS,j)
       offset_x(k,j,2) = E4 * hw(92,k,IE,j)
    end do
    end do
    do i = 1, IA
    do k = 1, KA
       offset_y(k,i,1) = E4 * hw(93,k,i,JS)
       offset_y(k,i,2) = E4 * hw(94,k,i,JE)
    end do
    end do

    q_init(:,:,:,:) = 0.0_RP
    tend(:,:,:,:)  = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       q_init(k,i,j,I_QV) = E7 * ( 1.0_RP + E3 * hw(95,k,i,j) )
       tend(k,i,j,3) = E10 * hw(96,k,i,j)
       tend(k,i,j,5) = E10 * hw(97,k,i,j)
    end do
    end do
    end do

    prog(:,:,:,:)  = 0.0_RP
    prog0(:,:,:,:) = 0.0_RP
    source(:,:,:,:) = 0.0_RP
    damp(:,:,:,:)   = 0.0_RP
    alpha(:,:,:,:)  = 0.0_RP
    bnd_iq(:) = -1
    aq_r    = TRACER_R(1:QA)
    aq_cv   = TRACER_CV(1:QA)
    aq_cp   = TRACER_CP(1:QA)
    aq_mass = TRACER_MASS(1:QA)

    select case ( r )
    case ( 2 )
       state_init(:,:,:,2:4) = 0.0_RP
    case ( 3 )
       gsqrt(:,:,:,:) = 1.0_RP
       j13g(:,:,:,:)  = 0.0_RP
       j23g(:,:,:,:)  = 0.0_RP
       mapf(:,:,:,:)  = 1.0_RP
       num_diff(:,:,:,:,:) = 0.0_RP
    case ( 6 )
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          state_init(k,i,j,5) = state_init(k,i,j,1) * ( ref_pott(k,i,j) + tjump(k,i,j) ) + 0.5_RP * hw(5,k,i,j)
          state0(k,i,j,5) = state_init(k,i,j,5) + C0(5) * hw(10,k,i,j)
       end do
       end do
       end do
    end select
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    select case ( r )
    case ( 1 )
       state(:,:,:,2:4) = 0.0_RP
    case ( 3 )
       state(:,:,:,1) = 1.25_RP
       mflx_init(:,:,:,XDIR) = state(:,:,:,3)
       mflx_init(:,:,:,YDIR) = state(:,:,:,4)
    end select
  end subroutine set_fields_t12

  !> T12: the checksums of an array (as stored in the reference files): the xor of the bits, and a polynomial
  !! hash of the bits modulo 2^31 - 1 in the order of the elements
  subroutine t12_csum( a, n, cx, cp )
    use iso_fortran_env, only: int64
    integer,        intent(in)  :: n
    real(RP),       intent(in)  :: a(n)
    integer(int64), intent(out) :: cx, cp
    integer(int64), parameter :: P = 2147483647_int64
    integer(int64) :: x
    integer :: m
    cx = 0_int64
    cp = 0_int64
    do m = 1, n
       x = transfer( real( a(m), DP ), 0_int64 )
       cx = ieor( cx, x )
       cp = modulo( cp * 31_int64 + modulo( x, P ), P )
    end do
  end subroutine t12_csum

  !> T12: the checksums of the inputs (T12IN) of the case set by set_fields_t12
  subroutine t12_checksums( cx, cp )
    use iso_fortran_env, only: int64
    integer(int64), intent(out) :: cx(T12NIN), cp(T12NIN)
    call t12_csum( state_init, size(state_init), cx( 1), cp( 1) )
    call t12_csum( state0,     size(state0),     cx( 2), cp( 2) )
    call t12_csum( state,      size(state),      cx( 3), cp( 3) )
    call t12_csum( tend_s,     size(tend_s),     cx( 4), cp( 4) )
    call t12_csum( q_init,     size(q_init),     cx( 5), cp( 5) )
    call t12_csum( tend,       size(tend),       cx( 6), cp( 6) )
    call t12_csum( dpres0,     size(dpres0),     cx( 7), cp( 7) )
    call t12_csum( rt2p,       size(rt2p),       cx( 8), cp( 8) )
    call t12_csum( ref_dens,   size(ref_dens),   cx( 9), cp( 9) )
    call t12_csum( ref_rhot,   size(ref_rhot),   cx(10), cp(10) )
    call t12_csum( ref_pott,   size(ref_pott),   cx(11), cp(11) )
    call t12_csum( ref_pres,   size(ref_pres),   cx(12), cp(12) )
    call t12_csum( ref_qv,     size(ref_qv),     cx(13), cp(13) )
    call t12_csum( num_diff,   size(num_diff),   cx(14), cp(14) )
    call t12_csum( ddiv,       size(ddiv),       cx(15), cp(15) )
    call t12_csum( phi,        size(phi),        cx(16), cp(16) )
    call t12_csum( gsqrt,      size(gsqrt),      cx(17), cp(17) )
    call t12_csum( j13g,       size(j13g),       cx(18), cp(18) )
    call t12_csum( j23g,       size(j23g),       cx(19), cp(19) )
    call t12_csum( mapf,       size(mapf),       cx(20), cp(20) )
    call t12_csum( coriolis,   size(coriolis),   cx(21), cp(21) )
    call t12_csum( mflx_init,  size(mflx_init),  cx(22), cp(22) )
    call t12_csum( offset_x,   size(offset_x),   cx(23), cp(23) )
    call t12_csum( offset_y,   size(offset_y),   cx(24), cp(24) )
    call t12_csum( wdamp_coef, size(wdamp_coef), cx(25), cp(25) )
  end subroutine t12_checksums

  !> T12: the code of the field f of the case r: 1-5 the increments of DENS, MOMZ, MOMX, MOMY, RHOT, 6 that of QV,
  !! 7-9 the mass fluxes (z, x, y) and 10-12 the fluxes of RHOT (z, x, y), as values; 0 if the case has no field f.
  !! In 2-D, R5 and R6 have no fluxes in x
  integer function t12_code( r, f )
    integer, intent(in) :: r, f
    integer, parameter :: C1(8) = [ 1, 2, 3, 4, 5, 7, 8, 9 ]
    integer, parameter :: C2(6) = [ 1, 2, 3, 4, 5, 6 ]
    integer, parameter :: C5(8) = [ 1, 5, 7, 8, 9, 10, 11, 12 ], C5TWOD(6) = [ 1, 5, 7, 9, 10, 12 ]
    integer, parameter :: C6(4) = [ 5, 10, 11, 12 ], C6TWOD(3) = [ 5, 10, 12 ]
    t12_code = 0
    select case ( r )
    case ( 1 )
       if ( f <= size(C1) ) t12_code = C1(f)
    case ( 2, 4 )
       if ( f <= size(C2) ) t12_code = C2(f)
    case ( 3 )
       if ( f <= 5 ) t12_code = f
    case ( 5 )
       if ( PRC_TwoD ) then
          if ( f <= size(C5TWOD) ) t12_code = C5TWOD(f)
       else
          if ( f <= size(C5) ) t12_code = C5(f)
       end if
    case ( 6 )
       if ( PRC_TwoD ) then
          if ( f <= size(C6TWOD) ) t12_code = C6TWOD(f)
       else
          if ( f <= size(C6) ) t12_code = C6(f)
       end if
    end select
  end function t12_code

  !> T12: the number of the fields of the case r
  integer function t12_nf( r )
    integer, intent(in) :: r
    integer :: f
    t12_nf = 0
    do f = 1, T12NF
       if ( t12_code(r,f) > 0 ) t12_nf = f
    end do
  end function t12_nf

  !> T12: the name of the field f of the case r
  character(len=8) function t12_fname( r, f )
    integer, intent(in) :: r, f
    character(len=8), parameter :: VN(12) = [ 'DENS ', 'MOMZ ', 'MOMX ', 'MOMY ', 'RHOT ', 'QV   ', &
                                              'MFLXZ', 'MFLXX', 'MFLXY', 'TFLXZ', 'TFLXX', 'TFLXY' ]
    t12_fname = VN( t12_code(r,f) )
  end function t12_fname

  !> T12: the fixed scales of the fields of the case r (from its inputs): max|DENS| for DENS, max|RHOT| for RHOT,
  !! max|QV| for QV, max|DENS| times 10 m/s for the momenta and the mass fluxes, and max|RHOT| times 10 m/s for the
  !! fluxes of RHOT; of the state at the beginning of the step (state0 in the direct short steps R1, R3, R5 and R6,
  !! the initial state in R2 and R4) on the inner cells
  subroutine t12_scales( r, scl )
    integer,  intent(in)  :: r
    real(DP), intent(out) :: scl(:)
    real(DP) :: sd, sr, sq
    integer  :: f
    if ( r == 2 .or. r == 4 ) then
       sd = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,1) )
       sr = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,5) )
    else
       sd = gmaxabs( state0(KS:KE,IS:IE,JS:JE,1) )
       sr = gmaxabs( state0(KS:KE,IS:IE,JS:JE,5) )
    end if
    sq = gmaxabs( q_init(KS:KE,IS:IE,JS:JE,I_QV) )
    scl(:) = 10.0_DP * sd
    do f = 1, t12_nf(r)
       select case ( t12_code(r,f) )
       case ( 1 )
          scl(f) = sd
       case ( 5 )
          scl(f) = sr
       case ( 6 )
          scl(f) = sq
       case ( 10:12 )
          scl(f) = 10.0_DP * sr
       end select
    end do
  end subroutine t12_scales

  !> T12: run the case r with the dynamical core dtype; the time steps are
  !! multiplied by fac (and in R1, R5 and R6 also num_diff of the density and the mass fluxes given, on which the
  !! lateral mass fluxes depend, not on the time step). out: the increments of the five variables (and of QV) from
  !! the state at the beginning of the step, and in R1, R5 and R6 the mass fluxes and the fluxes of RHOT (values), on
  !! the inner points (the fields of the case, t12_code).
  !! ftype_: ATMOS_DYN_FVM_FLUX_TYPE (CD4 if not given); fct_t_: FLAG_FCT_T of the direct short step (.true. in R6
  !! and .false. otherwise if not given)
  subroutine t12_run( r, dtype, fac, out, ftype_, fct_t_ )
    integer,          intent(in)  :: r
    character(len=*), intent(in)  :: dtype
    real(RP),         intent(in)  :: fac
    real(DP),         intent(out) :: out(:,:)
    character(len=*), intent(in), optional :: ftype_
    logical,          intent(in), optional :: fct_t_
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), res(:,:,:,:), resq(:,:,:,:)
    real(RP), allocatable :: wsave(:), tsave(:,:,:)
    character(len=H_SHORT) :: ftype
    logical :: fct_t
    integer :: n, f, c

    n = KMAX * IMAX * JMAX
    ftype = 'CD4'
    if ( present(ftype_) ) ftype = ftype_
    fct_t = ( r == 6 )
    if ( present(fct_t_) ) fct_t = fct_t_
    out(:,:) = 0.0_DP
    call set_fields_t12( r )
    select case ( r )
    case ( 1, 3, 5, 6 )
       allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
       if ( r /= 3 ) then
          num_diff(:,:,:,I_DENS,:) = num_diff(:,:,:,I_DENS,:) * fac
          mflx_init(:,:,:,:) = mflx_init(:,:,:,:) * fac
       end if
       call setup_dyn( dtype, 'RK4', ftype_=ftype )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       ! the records were written with the Rayleigh damping of MOMZ of the time n (issue #4112)
       allocate( wsave(KA), tsave(KA,IA,JA) )
       call old_wdamp_push( wsave, tsave )
       call short_step( rk, mflx, tflx, divdmp_coef, dts * fac, fct_t_=fct_t )
       call old_wdamp_pop( wsave, tsave )
       deallocate( wsave, tsave )
       call ATMOS_DYN_finalize
       do f = 1, t12_nf(r)
          c = t12_code(r,f)
          select case ( c )
          case ( 1:5 )
             out(:,f) = reshape( real( rk(KS:KE,IS:IE,JS:JE,c) - state0(KS:KE,IS:IE,JS:JE,c), DP ), [ n ] )
          case ( 7:9 )
             out(:,f) = reshape( real( mflx(KS:KE,IS:IE,JS:JE,c-6), DP ), [ n ] )
          case ( 10:12 )
             out(:,f) = reshape( real( tflx(KS:KE,IS:IE,JS:JE,c-9), DP ), [ n ] )
          end select
       end do
       deallocate( rk, mflx, tflx )
    case ( 2, 4 )
       allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
       if ( r == 2 ) then
          ! EULER with one short step
          call run_dyn( dtype, 'EULER', res, resq, dtl_ = dts * fac, dts_ = dts * fac )
       else
          call run_dyn( dtype, 'RK4', res, resq, dtl_ = dtl * fac, dts_ = dts * fac )
       end if
       do f = 1, 5
          out(:,f) = reshape( real( res(KS:KE,IS:IE,JS:JE,f) - state_init(KS:KE,IS:IE,JS:JE,f), DP ), [ n ] )
       end do
       out(:,6) = reshape( real( resq(KS:KE,IS:IE,JS:JE,I_QV) - q_init(KS:KE,IS:IE,JS:JE,I_QV), DP ), [ n ] )
       deallocate( res, resq )
    end select
  end subroutine t12_run

  !> T12 (R1, R3, R5, R6) and the frozen references H1 and H1b of FVM-HIVI: their direct short steps were written with
  !! the Rayleigh damping of develop before issue #4112, - wdamp_coef MOMZ of the time n (state0), in place of that of
  !! the stage. old_wdamp_push gives it as the tendency of MOMZ (tend_s, on KS to KE-1) with wdamp_coef = 0, so that
  !! the step reproduces the records; wsave and tsave keep wdamp_coef and the tendency of MOMZ for old_wdamp_pop,
  !! which restores them
  subroutine old_wdamp_push( wsave, tsave )
    real(RP), intent(out) :: wsave(KA), tsave(KA,IA,JA)
    integer :: k, i, j
    wsave(:) = wdamp_coef(:)
    tsave(:,:,:) = tend_s(:,:,:,I_MOMZ)
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE-1
       tend_s(k,i,j,I_MOMZ) = tend_s(k,i,j,I_MOMZ) - wdamp_coef(k) * state0(k,i,j,I_MOMZ)
    end do
    end do
    end do
    wdamp_coef(:) = 0.0_RP
  end subroutine old_wdamp_push
  subroutine old_wdamp_pop( wsave, tsave )
    real(RP), intent(in) :: wsave(KA), tsave(KA,IA,JA)
    wdamp_coef(:) = wsave(:)
    tend_s(:,:,:,I_MOMZ) = tsave(:,:,:)
  end subroutine old_wdamp_pop

  !> T12: abort with the message unless cond (the reference files are read fail-closed)
  subroutine t12_require( cond, msg )
    logical,          intent(in) :: cond
    character(len=*), intent(in) :: msg
    if ( .not. cond ) then
       LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'T12 ERROR: ', trim(msg)
       write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: T12 ERROR: ', trim(msg)
    end if
    call AssertEqual( 'T12 '//trim(msg), .true., cond )
  end subroutine t12_require

  !> T12: write the cases rs to the file fname (status: 'new', which refuses an existing file, or 'replace'); hdr:
  !! the comment lines
  subroutine t12_write( fname, status, hdr, commit, rs, cx, cp, ref )
    use iso_fortran_env, only: int64, compiler_version
    character(len=*), intent(in) :: fname, status, hdr(:), commit
    integer,          intent(in) :: rs(:)
    integer(int64),   intent(in) :: cx(:,:), cp(:,:)
    real(DP),         intent(in) :: ref(:,:,:)
    integer :: fid, ios, r, f, m, l, n
    open( newunit=fid, file=trim(fname), form='formatted', status=status, action='write', iostat=ios )
    call t12_require( ios == 0, 'cannot write '//trim(fname)//' (status '//trim(status)//')' )
    do l = 1, size(hdr)
       write(fid,'(A,A)') '# ', trim(hdr(l))
    end do
    write(fid,'(A,A)') 'magic ', T12_MAGIC
    write(fid,'(A,I0)') 'precision ', storage_size(1.0_RP)
    write(fid,'(A,3(1x,I0))') 'grid', KMAX, IMAX, JMAX
    write(fid,'(A,A)') 'commit ', trim(commit)
    write(fid,'(A,A)') 'compiler ', compiler_version()
    do n = 1, size(rs)
       r = rs(n)
       write(fid,'(A,I0,A,I0,A,I0)') 'case ', r, ' nfield ', t12_nf(r), ' ninput ', T12NIN
       do m = 1, T12NIN
          write(fid,'(A,A,1x,Z16.16,1x,I0)') 'input ', trim(T12IN(m)), cx(m,r), cp(m,r)
       end do
       do f = 1, t12_nf(r)
          write(fid,'(A,A,1x,I0)') 'field ', trim(t12_fname(r,f)), size(ref,1)
          do m = 1, size(ref,1)
             write(fid,'(Z16.16)') transfer( ref(m,f,r), 0_int64 )
          end do
       end do
    end do
    write(fid,'(A)') 'end'
    close( fid )
    write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: T12 written: ', trim(fname)
  end subroutine t12_write

  !> T12: the next line of the file that is not a comment
  subroutine t12_line( fid, fname, line )
    integer,          intent(in)  :: fid
    character(len=*), intent(in)  :: fname
    character(len=*), intent(out) :: line
    integer :: ios
    do
       read(fid,'(A)',iostat=ios) line
       call t12_require( ios == 0, 'unexpected end of '//trim(fname) )
       if ( line(1:1) /= '#' ) exit
    end do
  end subroutine t12_line

  !> T12: read the cases rs of the file fname into ref; the header must match the precision, the grid, the
  !! cases and their fields, and the checksums of the inputs (cx, cp of this run) before any value is compared
  subroutine t12_read( fname, rs, cx, cp, ref )
    use iso_fortran_env, only: int64
    character(len=*), intent(in)    :: fname
    integer,          intent(in)    :: rs(:)
    integer(int64),   intent(in)    :: cx(:,:), cp(:,:)
    real(DP),         intent(inout) :: ref(:,:,:)
    character(len=1024) :: line
    character(len=H_SHORT) :: key, name, s1, s2
    integer(int64) :: x, p
    integer :: fid, ios, r, f, m, n, v(3)
    logical :: ok
    open( newunit=fid, file=trim(fname), form='formatted', status='old', action='read', iostat=ios )
    call t12_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'magic '//T12_MAGIC, trim(fname)//': not a reference file of T12 (magic)' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1)
    call t12_require( ios == 0 .and. key == 'precision' .and. v(1) == storage_size(1.0_RP), &
         trim(fname)//': the precision differs' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1:3)
    call t12_require( ios == 0 .and. key == 'grid' .and. all( v(1:3) == [ KMAX, IMAX, JMAX ] ), &
         trim(fname)//': the grid differs' )
    call t12_line( fid, fname, line )
    call t12_require( line(1:7) == 'commit ', trim(fname)//': no commit' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'T12 ', trim(fname), ': ', trim(line)
    call t12_line( fid, fname, line )
    call t12_require( line(1:9) == 'compiler ', trim(fname)//': no compiler' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'T12 ', trim(fname), ': ', trim(line)
    do n = 1, size(rs)
       r = rs(n)
       call t12_line( fid, fname, line )
       read(line,*,iostat=ios) key, v(1), s1, v(2), s2, v(3)
       call t12_require( ios == 0 .and. key == 'case' .and. v(1) == r .and. s1 == 'nfield' .and. v(2) == t12_nf(r) &
            .and. s2 == 'ninput' .and. v(3) == T12NIN, trim(fname)//': the cases or the fields differ' )
       ok = .true.
       do m = 1, T12NIN
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, s1, p
          if ( ios == 0 ) read(s1,'(Z16)',iostat=ios) x
          call t12_require( ios == 0 .and. key == 'input' .and. name == T12IN(m), trim(fname)//': the list of the inputs differs' )
          if ( x /= cx(m,r) .or. p /= cp(m,r) ) then
             ok = .false.
             write(*,'(1x,A,I0,A,A)') 'test_atmos_dyn_hevi_massflux: T12 the input differs from that of the reference: R', &
                  r, ' ', trim(name)
          end if
       end do
       call t12_require( ok, trim(fname)//': the inputs differ from those of the reference (checksums)' )
       do f = 1, t12_nf(r)
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, v(1)
          call t12_require( ios == 0 .and. key == 'field' .and. name == t12_fname(r,f) .and. v(1) == size(ref,1), &
               trim(fname)//': the fields differ' )
          do m = 1, size(ref,1)
             call t12_line( fid, fname, line )
             read(line,'(Z16)',iostat=ios) x
             call t12_require( ios == 0, trim(fname)//': a value cannot be read' )
             ref(m,f,r) = transfer( x, 1.0_DP )
          end do
       end do
    end do
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'end', trim(fname)//': no end' )
    close( fid )
  end subroutine t12_read

  !> the frozen references (T12, SE, HIVI): whether the field of the code c (5 RHOT, 6 QV, as in t12_code, se_code and
  !! hv_code) is left out of the comparison of a run with its record. dyn: the run calls ATMOS_DYN (run_dyn, which sets
  !! FLAG_FCT_TRACER and FLAG_FCT_ALONG_STREAM: QV passes through the FCT along the stream); fct_t: the run uses the FCT
  !! of RHOT along the stream (R6 of T12). The limiter of the FCT along the stream was changed by issue #3889 after the
  !! references were frozen; it is checked by T24(c), T40 and T25
  logical function ref_fct_skip( c, dyn, fct_t )
    integer, intent(in) :: c
    logical, intent(in) :: dyn, fct_t
    ref_fct_skip = ( dyn .and. c == 6 ) .or. ( fct_t .and. c == 5 )
  end function ref_fct_skip

  !> print that the field lab is left out of the comparison with its frozen record (ref_fct_skip)
  subroutine ref_fct_skip_note( lab )
    character(len=*), intent(in) :: lab
    write(*,'(1x,A,A,A)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
         ': not compared with the record (the FCT along the stream, changed by issue #3889)'
  end subroutine ref_fct_skip_note

  !> T12: compare the run out of the case r with the reference ref: the largest difference of each field in units of
  !! epsilon times its scale must be within the tolerance (beyond = .false.), or larger than it (beyond = .true.: the
  !! perturbation control). QV of R2 and R4 (ATMOS_DYN) and RHOT of R6 are not compared (ref_fct_skip)
  subroutine t12_compare( r, label, out, ref, scl, beyond )
    integer,          intent(in) :: r
    character(len=*), intent(in) :: label
    real(DP),         intent(in) :: out(:,:), ref(:,:), scl(:)
    logical,          intent(in) :: beyond
    real(DP) :: d
    integer  :: f
    character(len=H_MID) :: lab
    do f = 1, t12_nf(r)
       write(lab,'(A,I0,1x,A,1x,A)') 'T12 R', r, trim(label), trim(t12_fname(r,f))
       ! the limiter of the FCT along the stream was changed by issue #3889 after the references were frozen; it is
       ! checked by T24(c), T40 and T25
       if ( ref_fct_skip( t12_code(r,f), r == 2 .or. r == 4, r == 6 ) ) then
          call ref_fct_skip_note( lab )
          cycle
       end if
       d = maxval( abs( out(:,f) - ref(:,f) ) ) / ( scl(f) * real( epsilon(1.0_RP), DP ) )
       write(*,'(1x,A,A,A,ES10.3,A,ES12.5,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': max |diff from the reference| / (eps * scale) = ', d, ', scale = ', scl(f), ', tolerance = ', T12TOL(r), &
            ', / tolerance = ', d / T12TOL(r)
       if ( beyond ) then
          call AssertEqual( trim(lab)//' differs beyond the tolerance', .true., d > T12TOL(r) )
       else
          call AssertEqual( trim(lab)//' within the tolerance', .true., d <= T12TOL(r) )
       end if
    end do
  end subroutine t12_compare

  !> T12 (R6): the controls of the FCT of RHOT. RHOT of the step with FCT (out) must differ beyond the tolerance of R6
  !! from that of the other step (other: without FCT, or the low-order update) on at least T12FRAC of the inner cells;
  !! the fractions of the fluxes of RHOT are printed
  subroutine t12_fct_control( label, out, other, scl )
    character(len=*), intent(in) :: label
    real(DP),         intent(in) :: out(:,:), other(:,:), scl(:)
    real(DP) :: frac
    integer  :: f
    character(len=H_MID) :: lab
    do f = 1, t12_nf(6)
       frac = real( count( abs( out(:,f) - other(:,f) ) > T12TOL(6) * scl(f) * real( epsilon(1.0_RP), DP ) ), DP ) &
            / real( size(out,1), DP )
       write(lab,'(A,1x,A,1x,A)') 'T12 R6 FCT', trim(label), trim(t12_fname(6,f))
       write(*,'(1x,A,A,A,F8.5,A,F8.5)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': the fraction of the inner points that differ beyond the tolerance = ', frac, ', required (RHOT) ', T12FRAC
       if ( t12_code(6,f) == 5 ) then
          call AssertEqual( trim(lab)//' differs on enough cells', .true., frac >= T12FRAC )
       end if
    end do
  end subroutine t12_fct_control

  !> T12: frozen references of the short step and of ATMOS_DYN, on one process (KMAX = 10, IMAX = 8, JMAX = 4,
  !! run_dyn_hevi_ref_1x1.conf, or the 2-D run_dyn_hevi_massflux_2d_1.conf), in double precision only, of the scheme
  !! under test (scheme).
  !! Mode "ref": the references are read (fail-closed) and compared with the scheme; "freeze_r4=<commit>": R4, the
  !! self-reference of the scheme, is written again (the other cases are never written).
  !! FVM-HEVI: R1-R3 of the old FVM-HEVI and R4. FVM-HEVE: R1-R3, R5 and R6 of FVM-HEVE (the momentum form) of develop
  !! 636128005 and R4, with the controls of R6.
  subroutine test_t12( mode, commit )
    use iso_fortran_env, only: int64
    character(len=*), intent(in) :: mode, commit
    character(len=H_LONG) :: f13, f4
    character(len=H_LONG) :: hdr4(7)
    real(DP), allocatable :: ref(:,:,:), out(:,:), other(:,:)
    integer(int64) :: cx(T12NIN,T12NC), cp(T12NIN,T12NC)
    real(DP) :: scl(T12NF,T12NC)
    integer, allocatable :: cases(:)
    integer  :: npts, r, n
    logical  :: heve

    call t12_require( PRC_NUM_X * PRC_NUM_Y == 1, 'T12 runs on one process' )
    heve = ( scheme == 'FVM-HEVE' )
    npts = KMAX * IMAX * JMAX
    if ( heve ) then
       f13 = 'test_atmos_dyn_heve_ref_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
       f4  = 'test_atmos_dyn_heve_ref4_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
       allocate( cases(6) )
       cases(:) = [ 1, 2, 3, 4, 5, 6 ]
    else
       f13 = 'test_atmos_dyn_hevi_ref_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
       f4  = 'test_atmos_dyn_hevi_ref4_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
       allocate( cases(4) )
       cases(:) = [ 1, 2, 3, 4 ]
    end if
    hdr4(1) = 'Self-reference R4 of T12 of test_atmos_dyn_hevi_massflux.f90 (issue #3869), double precision.'
    hdr4(2) = 'The results of '//trim(scheme)//' (the mass-flux scheme), one call of ATMOS_DYN (RK4), at the commit below,'
    hdr4(3) = 'written with "freeze_r4=<commit>" on one process, the DEBUG build of the unit tests with gfortran'
    hdr4(4) = '(Linux64-gnu-ompi).'
    hdr4(5) = 'Regenerate it only for a reviewed change of the results ([results change]), with the commit given.'
    hdr4(6) = 'Values: the increments from the initial state, Z16.16 of transfer(x, 0_int64).'
    hdr4(7) = 'The inputs are checked by their checksums (input: name, xor of the bits, polynomial hash).'

    ! the inputs of the cases (without the perturbation of the control)
    do r = 1, T12NC
       call set_fields_t12( r )
       call t12_checksums( cx(:,r), cp(:,r) )
       call t12_scales( r, scl(:,r) )
    end do
    allocate( ref(npts,T12NF,T12NC), out(npts,T12NF), other(npts,T12NF) )
    ref(:,:,:) = 0.0_DP

    select case ( mode )
    case ( 'freeze_r4' )
       call t12_require( commit /= '', 'freeze_r4 needs the commit (freeze_r4=<commit>)' )
       call t12_run( 4, scheme, 1.0_RP, ref(:,:,4) )
       call t12_write( f4, 'replace', hdr4, commit, [ 4 ], cx, cp, ref )
    case ( 'ref' )
       if ( heve ) then
          call t12_read( f13, [ 1, 2, 3, 5, 6 ], cx, cp, ref )
       else
          call t12_read( f13, [ 1, 2, 3 ], cx, cp, ref )
       end if
       call t12_read( f4, [ 4 ], cx, cp, ref )
       do n = 1, size(cases)
          r = cases(n)
          ! FVM-HEVI: R1-R3 the old FVM-HEVI (within the tolerance), R4 the self-reference (0 expected with its
          ! compiler); FVM-HEVE: R1-R3, R5, R6 the present FVM-HEVE of develop, R4 the self-reference
          call t12_run( r, scheme, 1.0_RP, out )
          call t12_compare( r, scheme, out, ref(:,:,r), scl(:,r), .false. )
          if ( r == 6 ) then
             ! the limiter is active: RHOT differs from that without FCT and from the low-order update
             call t12_run( r, scheme, 1.0_RP, other, fct_t_=.false. )
             call t12_fct_control( 'against no FCT', out, other, scl(:,r) )
             call t12_run( r, scheme, 1.0_RP, other, ftype_='UD1', fct_t_=.false. )
             call t12_fct_control( 'against UD1 without FCT', out, other, scl(:,r) )
          end if
          ! the perturbation control: the time steps times 1 + 2^-20 (in R1, R5 and R6 also num_diff of the density
          ! and the mass fluxes given) must differ from the reference beyond the tolerance in every field
          call t12_run( r, scheme, 1.0_RP + 2.0_RP**(-20), out )
          call t12_compare( r, 'control', out, ref(:,:,r), scl(:,r), .true. )
       end do
    case default
       call t12_require( .false., 'unknown mode '//trim(mode) )
    end select

    deallocate( ref, out, other, cases )
    call set_fields
  end subroutine test_t12

  !-----------------------------------------------------------------------------
  !> T16: FVM-HEVE against FVM-HEVI from the same stage, one direct short step of each (double precision only:
  !! FVM-HEVI), for every type of the fluxes that the halos allow; and the linear terms of FVM-HEVE
  subroutine test_t16
    integer, parameter :: NFT = 9, NDT = 3
    character(len=12), parameter :: FTS(NFT) = [ character(len=12) :: 'UD1', 'CD2', 'UD3', 'UD3KOREN1993', 'CD4', &
                                                   'UD5', 'CD6', 'UD7', 'CD8' ]
    ! the halo that each type needs
    integer, parameter :: NHALO(NFT) = [ 1, 1, 2, 2, 2, 3, 3, 4, 4 ]
    logical, parameter :: CENTRAL(NFT) = [ .false., .true., .false., .false., .true., .false., .true., .false., .true. ]
    character(len=8), parameter :: SCH(2) = [ 'FVM-HEVI', 'FVM-HEVE' ]
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    integer, parameter :: IVB(3) = [ 1, 2, 5 ]
    real(RP), allocatable :: rka(:,:,:,:,:), mfa(:,:,:,:,:), rkb(:,:,:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(DP) :: d(NDT), q(NDT), scale, r1, r2
    integer :: n, s, m, iv, l, ke_, iee_
    logical :: asserted

    allocate( rka(KA,IA,JA,5,2), mfa(KA,IA,JA,3,2), rkb(KA,IA,JA,5,NDT,2), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    iee_ = IE
    if ( PRC_TwoD ) iee_ = IS
    do n = 1, NFT
       if ( NHALO(n) > JHALO .or. ( ( .not. PRC_TwoD ) .and. NHALO(n) > IHALO ) ) then
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A)') 'test_atmos_dyn_hevi_massflux: T16 ', trim(FTS(n)), &
               ' is skipped (the halo)'
          cycle
       end if
       do s = 1, 2
          call set_fields
          state(:,:,:,:) = state_init(:,:,:,:)
          call setup_dyn( SCH(s), 'RK4', ftype_=trim(FTS(n)) )
          ! (a) with the divergence damping
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rka(:,:,:,:,s), mflx, tflx, divdmp_coef )
          mfa(:,:,:,:,s) = mflx(:,:,:,:)
          ! (b) the time steps T16DT0, T16DT0/2 and T16DT0/4, without the divergence damping (its term in the equation of Z is
          ! divided by the time step, so that Z of FVM-HEVI would differ from the stage at O(1))
          do m = 1, NDT
             mflx(:,:,:,:) = mflx_init(:,:,:,:)
             call short_step( rkb(:,:,:,:,m,s), mflx, tflx, 0.0_RP, dt_=T16DT0*0.5_RP**(m-1) )
          end do
          call ATMOS_DYN_finalize
       end do

       ! (a) MOMX, MOMY and the horizontal mass fluxes: the same equations from the same stage
       do iv = 3, 4
          call check_scaled( 'T16', trim(FTS(n))//' '//VNAME(iv)//' FVM-HEVE vs FVM-HEVI', &
               rka(KS:KE,IS:iee_,JS:JE,iv,1), rka(KS:KE,IS:iee_,JS:JE,iv,2), &
               gmaxabs( rka(KS:KE,IS:iee_,JS:JE,iv,1) ), TOL16A )
       end do
       do l = 2, 3
          if ( l == XDIR .and. PRC_TwoD ) cycle
          call check_scaled( 'T16', trim(FTS(n))//' mass flux '//DNAME(l)//' FVM-HEVE vs FVM-HEVI', &
               mfa(KS:KE,IS:IE,JS:JE,l,1), mfa(KS:KE,IS:IE,JS:JE,l,2), &
               gmaxabs( mfa(KS:KE,IS:IE,JS:JE,l,1) ), TOL16A )
       end do

       ! (b) DENS, MOMZ (and RHOT with the central fluxes): the difference by the implicit vertical terms is O(dt^2)
       do l = 1, 3
          iv = IVB(l)
          ke_ = KE
          if ( iv == 2 ) ke_ = KE - 1
          scale = gmaxabs( rkb(KS:ke_,IS:IE,JS:JE,iv,1,1) )
          ! the largest difference, and the ratios of the root mean squares of the differences (the ratios of the
          ! largest differences vary with the point where they are largest)
          do m = 1, NDT
             d(m) = gmaxabs( rkb(KS:ke_,IS:IE,JS:JE,iv,m,2) - rkb(KS:ke_,IS:IE,JS:JE,iv,m,1) ) &
                  / ( scale * real( epsilon(1.0_RP), DP ) )
             q(m) = sqrt( gsum( sum( real( rkb(KS:ke_,IS:IE,JS:JE,iv,m,2) - rkb(KS:ke_,IS:IE,JS:JE,iv,m,1), DP )**2 ) ) )
          end do
          r1 = q(1) / max( q(2), tiny(1.0_DP) )
          r2 = q(2) / max( q(3), tiny(1.0_DP) )
          asserted = iv /= 5 .or. CENTRAL(n)
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,3ES10.3,A,2F9.5,A,L1)') 'test_atmos_dyn_hevi_massflux: T16 ', &
               trim(FTS(n)), VNAME(iv), ': max |HEVE - HEVI| / (eps * scale) at dt, dt/2, dt/4 = ', d(:), &
               ', ratios of the RMS = ', r1, r2, ', asserted: ', asserted
          if ( .not. asserted ) cycle
          ! far beyond the rounding at the smallest time step, so that the ratios are those of the truncation
          call AssertEqual( 'T16 '//trim(FTS(n))//' '//VNAME(iv)//' differs beyond the rounding', .true., d(NDT) > 1.0E5_DP )
          call AssertEqual( 'T16 '//trim(FTS(n))//' '//VNAME(iv)//' O(dt^2) dt/(dt/2)', .true., abs( r1 - 4.0_DP ) <= W16 )
          call AssertEqual( 'T16 '//trim(FTS(n))//' '//VNAME(iv)//' O(dt^2) (dt/2)/(dt/4)', .true., &
               abs( r2 - 4.0_DP ) <= 0.5_DP * W16 )
       end do
    end do

    deallocate( rka, mfa, rkb, mflx, tflx )
    call t16_linear
    call set_fields
  end subroutine test_t16

  !> T16 (c): the linear terms of FVM-HEVE: the Rayleigh damping, the divergence damping and the tendencies given,
  !! each switched off in turn: the difference from the step with all of them is the term of the present form
  !! (the definition of FVM-HEVE in the present form) to rounding, and the other variables do not change (bitwise).
  !! The Rayleigh damping is - wdamp_coef MOMZ of the stage (issue #4112); control: that of MOMZ of the time n differs
  !! by more than 1E3 times the tolerance
  subroutine t16_linear
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=22), parameter :: TNAME(3) = [ character(len=22) :: 'Rayleigh damping', 'divergence damping', &
                                                  'tendencies' ]
    real(RP), allocatable :: rk0(:,:,:,:), rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), e(:,:,:,:), keep(:,:,:,:)
    real(RP), allocatable :: wsave(:)
    real(DP) :: scale(5), change, chmax, ctl16
    integer :: t, iv, k, i, j, ke_, ixe, jye, iee_
    logical :: affected

    allocate( rk0(KA,IA,JA,5), rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), e(KA,IA,JA,5), keep(KA,IA,JA,5) )
    allocate( wsave(KA) )
    call set_fields
    state(:,:,:,:) = state_init(:,:,:,:)
    call setup_dyn( 'FVM-HEVE', 'RK4' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk0, mflx, tflx, divdmp_coef )
    ! the updated points: MOMZ below KE, MOMX (MOMY) not at the held faces IE (JE)
    iee_ = IE
    if ( PRC_TwoD ) iee_ = IS
    ixe = iee_
    if ( BND_E ) ixe = IE - 1
    jye = JE
    if ( BND_N ) jye = JE - 1
    do iv = 1, 5
       ke_ = KE
       if ( iv == 2 ) ke_ = KE - 1
       scale(iv) = gmaxabs( rk0(KS:ke_,IS:iee_,JS:JE,iv) )
    end do

    do t = 1, 3
       e(:,:,:,:) = 0.0_RP
       select case ( t )
       case ( 1 )
          wsave(:) = wdamp_coef(:)
          wdamp_coef(:) = 0.0_RP
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk, mflx, tflx, divdmp_coef )
          wdamp_coef(:) = wsave(:)
          ! the damping of MOMZ of the stage (issue #4112); the control: that of the time n (develop) differs
          ctl16 = 0.0_DP
          do j = JS, JE
          do i = IS, iee_
          do k = KS, KE-1
             e(k,i,j,2) = - dts * wdamp_coef(k) * state(k,i,j,2)
             ctl16 = max( ctl16, abs( real( rk0(k,i,j,2) - rk(k,i,j,2), DP ) &
                                    + real( dts * wdamp_coef(k) * state0(k,i,j,2), DP ) ) )
          end do
          end do
          end do
          ctl16 = gmax( ctl16 ) / ( scale(2) * real( epsilon(1.0_RP), DP ) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T16 Rayleigh damping '// &
               'control: the damping of MOMZ of the time n, max |diff| / (eps * scale) = ', ctl16
          call AssertEqual( 'T16 Rayleigh damping control: the damping of the time n differs beyond 1E3 times the '// &
               'tolerance', .true., ctl16 > 1.0E3_DP * real( TOL16C, DP ) )
       case ( 2 )
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk, mflx, tflx, 0.0_RP )
          call divdmp_change( e, divdmp_coef )
       case ( 3 )
          keep(:,:,:,:) = tend_s(:,:,:,:)
          tend_s(:,:,:,:) = 0.0_RP
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk, mflx, tflx, divdmp_coef )
          tend_s(:,:,:,:) = keep(:,:,:,:)
          do iv = 1, 5
          do j = JS, JE
          do i = IS, iee_
          do k = KS, KE
             e(k,i,j,iv) = dts * tend_s(k,i,j,iv)
          end do
          end do
          end do
          end do
       end select
       ! the held faces and the top are not updated
       e(KE,:,:,2) = 0.0_RP
       if ( ixe < iee_ ) e(:,IE,:,3) = 0.0_RP
       if ( jye < JE ) e(:,:,JE,4) = 0.0_RP
       chmax = 0.0_DP
       do iv = 1, 5
          ke_ = KE
          if ( iv == 2 ) ke_ = KE - 1
          ! the variables whose equations have the term
          select case ( t )
          case ( 1 )
             affected = iv == 2
          case ( 2 )
             affected = iv == 2 .or. ( iv == 3 .and. ( .not. PRC_TwoD ) ) .or. iv == 4
          case default
             affected = .true.
          end select
          if ( affected ) then
             change = gmaxabs( e(KS:ke_,IS:iee_,JS:JE,iv) ) / ( scale(iv) * real( epsilon(1.0_RP), DP ) )
             chmax = max( chmax, change )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T16 ', &
                  trim(TNAME(t)), VNAME(iv), ': the term / (eps * scale) = ', change
             call check_scaled( 'T16', trim(TNAME(t))//' '//VNAME(iv), e(KS:ke_,IS:iee_,JS:JE,iv), &
                  rk0(KS:ke_,IS:iee_,JS:JE,iv) - rk(KS:ke_,IS:iee_,JS:JE,iv), scale(iv), TOL16C )
          else
             ! not changed by the term: the same operations on the same values
             call check_scaled( 'T16', trim(TNAME(t))//' '//VNAME(iv)//' not changed', rk0(KS:ke_,IS:iee_,JS:JE,iv), &
                  rk(KS:ke_,IS:iee_,JS:JE,iv), scale(iv), 0.0_RP )
          end if
       end do
       ! the control: the term is not zero (some of its parts may vanish with small domains, e.g. the divergence
       ! damping of MOMY with JMAX = 2 on one process, where DDIV is the same at the two rows)
       call AssertEqual( 'T16 '//trim(TNAME(t))//' term non-zero', .true., chmax > 1.0E6_DP )
    end do
    call ATMOS_DYN_finalize

    deallocate( rk0, rk, mflx, tflx, e, keep, wsave )
  end subroutine t16_linear

  !> the change of the momenta (the present form) by the divergence damping of the coefficient coef in one direct call
  !! of the short step, of any time step (T16 (c), T50): coef dx**2 grad(DDIV), coef FDZ GSQRT / J33G dDDIV (MOMZ),
  !! coef FDX / m1 dDDIV (MOMX, 3-D) and coef FDY / m2 dDDIV (MOMY), on the updated points (MOMZ below KE, MOMX (MOMY)
  !! not at the held faces IE (JE)); 0 elsewhere and for DENS and RHOT
  subroutine divdmp_change( e, coef )
    real(RP), intent(out) :: e(KA,IA,JA,5)
    real(RP), intent(in)  :: coef
    integer :: k, i, j, iee_
    iee_ = IE
    if ( PRC_TwoD ) iee_ = IS
    e(:,:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, iee_
    do k = KS, KE
       if ( k < KE ) e(k,i,j,2) = coef * FDZ(k) * gsqrt(k,i,j,I_XYW) / J33G * ( ddiv(k+1,i,j) - ddiv(k,i,j) )
       if ( .not. PRC_TwoD ) &
       e(k,i,j,3) = coef * FDX(i) / mapf(i,j,1,I_UY) * ( ddiv(k,i+1,j) - ddiv(k,i,j) )
       e(k,i,j,4) = coef * FDY(j) / mapf(i,j,2,I_XV) * ( ddiv(k,i,j+1) - ddiv(k,i,j) )
    end do
    end do
    end do
    ! the held faces and the top are not updated
    e(KE,:,:,2) = 0.0_RP
    if ( BND_E ) e(:,IE,:,3) = 0.0_RP
    if ( BND_N ) e(:,:,JE,4) = 0.0_RP
  end subroutine divdmp_change

  !> T50: the short time integrators that T50 runs with the scheme under test (EULER, RK3, RK3WS2002, RK4; with
  !! FVM-HEVE also RK7s6o and RK11s8o), and the factor of the rounding of their stages, sum |b_i|
  !! (10.5 for RK7s6o of Lawson 1967, 1 otherwise; T18, T36-d)
  subroutine t50_tints( nt, tints, sumb )
    use scale_atmos_dyn_tinteg_short_rk7s6o, only: RKCoef_b_7s6o_Lawson1967
    integer,          intent(out) :: nt
    character(len=9), intent(out) :: tints(6)
    real(DP),         intent(out) :: sumb(6)
    tints(:) = [ 'EULER    ', 'RK3      ', 'RK3WS2002', 'RK4      ', 'RK7s6o   ', 'RK11s8o  ' ]
    sumb(:) = 1.0_DP
    nt = 4
    if ( scheme == 'FVM-HEVI' .and. hevi_centered ) then
       ! IMPLICIT_SCHEME = CENTERED is not available with EULER (issue #4088)
       nt = 3
       tints(1:3) = tints(2:4)
    end if
    if ( scheme == 'FVM-HEVE' ) then
       nt = 6
       sumb(5) = max( 1.0_DP, real( sum( abs( RKCoef_b_7s6o_Lawson1967 ) ), DP ) )
    end if
  end subroutine t50_tints

  !> T50: one call of the short time integrator tint (ATMOS_DYN_Tinteg_short, short_step with ninteg = 1) of the scheme
  !! under test from the fields of the module (state = state0, the time n), the dynamics set up with the short time step
  !! dt_ (dts if not given) and released after; cd: the coefficient of the divergence damping; with dmom, the
  !! tendencies of the momenta are those of the module plus dmom. For FVM-HIVI, the solver gave no warning and its
  !! true residual is within the bound of T32 (tres: tau / 2 of T32)
  subroutine t50_run( tint, cd, r, m, t, dt_, dmom, tres )
    use iso_fortran_env, only: int64
    character(len=*), intent(in)  :: tint
    real(RP),         intent(in)  :: cd
    real(RP),         intent(out) :: r(KA,IA,JA,5), m(KA,IA,JA,3), t(KA,IA,JA,3)
    real(RP),         intent(in), optional :: dt_
    real(RP),         intent(in), optional :: dmom(KA,IA,JA,2:4)
    real(DP),         intent(in), optional :: tres
    real(RP), allocatable :: keep(:,:,:,:)
    real(RP) :: dt
    real(DP) :: tresn, rhon, epsd
    integer(int64) :: ncall, ntot
    integer :: nmax, nwarn
    dt = dts
    if ( present(dt_) ) dt = dt_
    allocate( keep(KA,IA,JA,2:4) )
    keep(:,:,:,:) = tend_s(:,:,:,2:4)
    if ( present(dmom) ) tend_s(:,:,:,2:4) = tend_s(:,:,:,2:4) + dmom(:,:,:,:)
    call setup_dyn( trim(scheme), tint, dts_=dt )
    m(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( r, m, t, cd, dt_=dt, ninteg=1 )
    if ( scheme == 'FVM-HIVI' ) then
       call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall, ntot, nmax, nwarn, tres_max=tresn, rho_last=rhon )
       epsd = merge( 1.0E-10_DP, 1.0E-6_DP, RP == DP )
       call AssertEqual( 'T50 '//tint//' FVM-HIVI no warning of the solver', 0, nwarn )
       if ( present(tres) ) call AssertEqual( 'T50 '//tint//' FVM-HIVI true residual within the bound', .true., &
            tresn <= max( 2.0_DP * tres, hv_silent( rhon, epsd ) ) )
    end if
    call ATMOS_DYN_finalize
    tend_s(:,:,:,2:4) = keep(:,:,:,:)
    deallocate( keep )
  end subroutine t50_run

  !-----------------------------------------------------------------------------
  !> T50 (a) (issue #3999): the divergence damping is the tendency divdmp_coef dx**2 / dts grad(DDIV) in every stage of
  !! the short time integrator. For each integrator (t50_tints), one call of the integrator from the fields of
  !! set_fields (the time n is the initial state; DDIV times T50AMP for FVM-HEVE and FVM-HEVI) with the divergence
  !! damping (A) against one without it and with the tendencies of the momenta plus e / dts (B), e the change by the
  !! damping in one direct short step (divdmp_change; T16 (c)): the five variables, the mass fluxes and the fluxes of
  !! RHOT equal within the rounding (FVM-HEVE and FVM-HEVI: T50TOL epsilon times the largest value of the field, times
  !! sum |b_i|; FVM-HIVI: the solver tolerance of T32 on the increments of A). Controls: e is far beyond the rounding
  !! (the largest over the momenta: 1E6 epsilon times the scale, chg_min), and B with 1.5 e (the damping of develop with
  !! RK4 and RK3) differs from A by more than 1E3 times the tolerance (chg_min; measured at least 2.3E3 with FVM-HIVI,
  !! whose DDIV is not amplified, 2.9E11 otherwise in double and 540 in single precision). Against the library of develop,
  !! EULER passes and RK3, RK3WS2002, RK4, RK7s6o and RK11s8o fail (by 1E10 or more times the tolerance; FVM-HIVI 300).
  !! Not for FVM-HEVI-SplitExplicit, whose damping is of another form (issue #3986).
  subroutine test_t50a
    character(len=5), parameter :: VN(11) = [ 'DENS ', 'MOMZ ', 'MOMX ', 'MOMY ', 'RHOT ', 'MFLXZ', 'MFLXX', &
                                              'MFLXY', 'TFLXZ', 'TFLXX', 'TFLXY' ]
    real(RP), parameter :: FAC(2) = [ 1.0_RP, 1.5_RP ]
    real(RP), allocatable :: s0(:,:,:,:), zero(:,:,:,:), e(:,:,:,:), ra(:,:,:,:), ma(:,:,:,:), ta(:,:,:,:)
    real(RP), allocatable :: rb(:,:,:,:), mb(:,:,:,:), tb(:,:,:,:)
    character(len=9) :: tints(6)
    real(DP) :: sumb(6), scl(11), tol(11), d, dmax, chmax, ctl, kv(11), tres, kfile(11), tfile
    integer  :: nt, it, v, run
    logical  :: hivi, need(11)
    character(len=H_MID) :: lab

    allocate( s0(KA,IA,JA,5), zero(KA,IA,JA,5), e(KA,IA,JA,5), ra(KA,IA,JA,5), ma(KA,IA,JA,3), ta(KA,IA,JA,3) )
    allocate( rb(KA,IA,JA,5), mb(KA,IA,JA,3), tb(KA,IA,JA,3) )
    zero(:,:,:,:) = 0.0_RP
    hivi = scheme == 'FVM-HIVI'
    tres = 0.0_DP
    if ( hivi ) then
       ! K and tau of T32 from the frozen references (hv_read_k)
       need(:) = .true.
       if ( PRC_TwoD ) need([3,7,10]) = .false.
       call hv_read_k( VN, need, kfile, tfile )
       kv(:) = KFAC32 * kfile(:)
       tres = TFAC32 * tfile
    end if
    call t50_tints( nt, tints, sumb )
    do it = 1, nt
       call set_fields
       ! FVM-HIVI: not amplified (double precision only: its tolerance is that of the solver)
       if ( .not. hivi ) ddiv(:,:,:) = ddiv(:,:,:) * T50AMP
       state(:,:,:,:) = state_init(:,:,:,:)
       state0(:,:,:,:) = state(:,:,:,:)
       s0(:,:,:,:) = state(:,:,:,:)
       call divdmp_change( e, divdmp_coef )
       ! A: the divergence damping
       call t50_run( trim(tints(it)), divdmp_coef, ra, ma, ta, tres=tres )
       do v = 1, 11
          if ( hivi ) then
             ! the increments of the states and the values of the fluxes (T32)
             scl(v) = t32_max( v, ra, ma, ta, s0 )
             tol(v) = kv(v) * 2.0_DP * tres * scl(v) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scl(v)
          else
             scl(v) = t32_max( v, ra, ma, ta, zero )
             tol(v) = T50TOL * sumb(it) * real( epsilon(1.0_RP), DP ) * scl(v)
          end if
          ! an Inf in A would give an infinite tolerance, which passes any difference
          call AssertEqual( 'T50 (a) '//trim(tints(it))//' '//trim(VN(v))//' the tolerance is finite', .true., &
               tol(v) <= huge(1.0_DP) )
       end do
       ! the control of e: the largest change by the damping over the momenta, in units of epsilon times the scale
       chmax = 0.0_DP
       do v = 2, 4
          if ( PRC_TwoD .and. v == 3 ) cycle
          chmax = max( chmax, t32_max( v, e, ma, ta, zero ) / ( scl(v) * real( epsilon(1.0_RP), DP ) ) )
       end do
       write(lab,'(A,A,A)') 'T50 (a) ', trim(tints(it)), ' '//trim(scheme)
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': the largest change by the damping / (eps * scale) = ', chmax
       call AssertEqual( trim(lab)//' the damping is far beyond the rounding', .true., &
            chmax > chg_min( 1.0E6_DP, T50TOL ) )
       ! B (run 1) and the control (run 2): the damping as the tendencies FAC e / dts, without the damping
       do run = 1, 2
          call t50_run( trim(tints(it)), 0.0_RP, rb, mb, tb, dmom=e(:,:,:,2:4)*(FAC(run)/dts), tres=tres )
          dmax = 0.0_DP
          ctl = 0.0_DP
          do v = 1, 11
             if ( PRC_TwoD .and. ( v == 3 .or. v == 7 .or. v == 10 ) ) cycle
             d = t32_diff( v, ra, ma, ta, rb, mb, tb ) / tol(v)
             if ( run == 1 ) then
                if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', &
                     trim(lab), ' '//trim(VN(v)), ': max |A - B| / tolerance = ', d, &
                     ', tolerance / (eps * scale) = ', tol(v) / ( max( scl(v), tiny(1.0_DP) ) * real( epsilon(1.0_RP), DP ) )
                call AssertEqual( trim(lab)//' '//trim(VN(v))//' the damping is the tendency e / dts in every stage', &
                     .true., d <= 1.0_DP )
                dmax = max( dmax, d )
             else if ( v >= 2 .and. v <= 4 ) then
                ctl = max( ctl, d )
             end if
          end do
          if ( run == 1 ) then
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
                  ': the largest |A - B| / tolerance = ', dmax
          else
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
                  ': the control (1.5 e) |A - B| / tolerance = ', ctl
             call AssertEqual( trim(lab)//' control: 1.5 e differs far beyond the tolerance', .true., &
                  ctl > chg_min( 1.0E3_DP, 1.0_DP ) )
          end if
       end do
    end do
    deallocate( s0, zero, e, ra, ma, ta, rb, mb, tb )
    call set_fields
  end subroutine test_t50a

  !-----------------------------------------------------------------------------
  !> T50 (b) (issue #3999): the divergence damping changes the momenta by divdmp_coef dx**2 grad(DDIV) per short step
  !! with every short time integrator (t50_tints). With the short time step dt50 = T50CFL min(dx, dy, dz) / 350 m/s,
  !! so that the coupling of the damping with the other terms over the stages is negligible, the difference of one call
  !! of the integrator with and without the damping from the fields of set_fields (DDIV times T50AMP for FVM-HEVE and
  !! FVM-HEVI) equals e (divdmp_change) within T50TOLB times the largest |e| over the momenta (times sum |b_i|).
  !! Controls: 1.5 e (RK4 and RK3 of develop) and, for RK7s6o and RK11s8o, dt50 e (develop) differ by more than 1E3
  !! times the tolerance (against the library of develop, RK3, RK4, RK7s6o and RK11s8o fail; EULER and RK3WS2002 damped
  !! by divdmp_coef per short step there too). It sees only the weighted sum of the stages: the stages are checked by
  !! T50 (a), T32 and T36-d.
  subroutine test_t50b
    character(len=5), parameter :: VN(4) = [ 'DENS ', 'MOMZ ', 'MOMX ', 'MOMY ' ]
    real(RP), allocatable :: e(:,:,:,:), r1(:,:,:,:), r0(:,:,:,:), m(:,:,:,:), t(:,:,:,:), dl(:,:,:,:)
    character(len=9) :: tints(6)
    real(DP) :: sumb(6), emax, d, dc, tol, dmax, cmax
    real(RP) :: dt50, cfac
    integer  :: nt, it, v
    character(len=H_MID) :: lab

    allocate( e(KA,IA,JA,5), r1(KA,IA,JA,5), r0(KA,IA,JA,5), m(KA,IA,JA,3), t(KA,IA,JA,3), dl(KA,IA,JA,5) )
    dt50 = T50CFL * min( minval( CDZ(KS:KE) ), minval( CDX(IS:IE) ), minval( CDY(JS:JE) ) ) / 350.0_RP
    call AssertEqual( 'T50 (b) the time step is below 0.5 s', .true., dt50 < 0.5_RP )
    call t50_tints( nt, tints, sumb )
    do it = 1, nt
       call set_fields
       if ( scheme /= 'FVM-HIVI' ) ddiv(:,:,:) = ddiv(:,:,:) * T50AMP
       state(:,:,:,:) = state_init(:,:,:,:)
       state0(:,:,:,:) = state(:,:,:,:)
       call divdmp_change( e, divdmp_coef )
       call t50_run( trim(tints(it)), divdmp_coef, r1, m, t, dt_=dt50 )
       call t50_run( trim(tints(it)), 0.0_RP, r0, m, t, dt_=dt50 )
       dl(:,:,:,:) = r1(:,:,:,:) - r0(:,:,:,:)
       emax = 0.0_DP
       do v = 2, 4
          if ( PRC_TwoD .and. v == 3 ) cycle
          emax = max( emax, t32_max( v, e, m, t, 0.0_RP * e ) )
       end do
       ! an Inf in e would give an infinite scale, which passes any difference
       call AssertEqual( 'T50 (b) '//trim(tints(it))//' the scale is finite', .true., emax <= huge(1.0_DP) )
       tol = T50TOLB * sumb(it)
       ! the control: the damping of develop (1.5 e with RK4 and RK3, dt50 e with RK7s6o and RK11s8o)
       cfac = 1.5_RP
       if ( tints(it) == 'RK7s6o' .or. tints(it) == 'RK11s8o' ) cfac = dt50
       write(lab,'(A,A,A)') 'T50 (b) ', trim(tints(it)), ' '//trim(scheme)
       dmax = 0.0_DP
       cmax = 0.0_DP
       do v = 2, 4
          if ( PRC_TwoD .and. v == 3 ) cycle
          d = t32_diff( v, dl, m, t, e, m, t ) / emax
          dc = t32_diff( v, dl, m, t, e * cfac, m, t ) / emax
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ' '//trim(VN(v)), ': max |the change by the damping - e| / max |e| = ', d, ', the control ', dc
          call AssertEqual( trim(lab)//' '//trim(VN(v))//' the change by the damping per short step', .true., d <= tol )
          dmax = max( dmax, d )
          cmax = max( cmax, dc )
       end do
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', &
            trim(lab), ': the largest / max |e| = ', dmax, ', the control ', cmax, ', tolerance = ', tol, ', dt50 = ', dt50
       call AssertEqual( trim(lab)//' control: the damping of develop differs beyond 1E3 times the tolerance', .true., &
            cmax > 1.0E3_DP * tol )
    end do
    deallocate( e, r1, r0, m, t, dl )
    call set_fields
  end subroutine test_t50b

  !-----------------------------------------------------------------------------
  !> T51 (issue #4112): the Rayleigh damping of W is the tendency - wdamp_coef MOMZ of the stage. One direct short step
  !! of the scheme under test from the fields of R5 of T12 (set_fields_t12(5): the stage differs from the time n, MOMZ by
  !! about 6 %; the full metric, map factors, num_diff, the divergence damping, the Coriolis force and the tendencies)
  !! with wdamp_coef = T51COEF on the levels KE-3 to KE (A) against the step with wdamp_coef = 0 and the tendency of MOMZ
  !! less wdamp_coef MOMZ of the stage on KS to KE-1 (B): the five variables, the mass fluxes and the fluxes of RHOT
  !! equal within the rounding (FVM-HEVE and FVM-HEVI: T51TOL epsilon times the largest value of the field; FVM-HIVI:
  !! the solver tolerance of T32 on the increments of A). Controls: the damping is far beyond the rounding (A against
  !! the step without it, MOMZ: 1E6 epsilon times the scale, chg_min), and B with MOMZ of the time n (the damping of
  !! develop) differs from A by more than 1E3 times the tolerance (chg_min). Against the library of develop the check
  !! fails and the control passes.
  subroutine test_t51
    character(len=5), parameter :: VN(11) = [ 'DENS ', 'MOMZ ', 'MOMX ', 'MOMY ', 'RHOT ', 'MFLXZ', 'MFLXX', &
                                              'MFLXY', 'TFLXZ', 'TFLXX', 'TFLXY' ]
    real(RP), allocatable :: s0(:,:,:,:), zero(:,:,:,:), ra(:,:,:,:), ma(:,:,:,:), ta(:,:,:,:)
    real(RP), allocatable :: rb(:,:,:,:), mb(:,:,:,:), tb(:,:,:,:), coef(:), dw(:,:,:)
    real(DP) :: scl(11), tol(11), d, dmax, ctl, kv(11), tres, kfile(11), tfile, chg
    integer  :: v, run, k
    logical  :: hivi, need(11)
    character(len=H_MID) :: lab

    allocate( s0(KA,IA,JA,5), zero(KA,IA,JA,5), ra(KA,IA,JA,5), ma(KA,IA,JA,3), ta(KA,IA,JA,3) )
    allocate( rb(KA,IA,JA,5), mb(KA,IA,JA,3), tb(KA,IA,JA,3), coef(KA), dw(KA,IA,JA) )
    zero(:,:,:,:) = 0.0_RP
    hivi = scheme == 'FVM-HIVI'
    tres = 0.0_DP
    if ( hivi ) then
       ! K and tau of T32 from the frozen references (hv_read_k)
       need(:) = .true.
       if ( PRC_TwoD ) need([3,7,10]) = .false.
       call hv_read_k( VN, need, kfile, tfile )
       kv(:) = KFAC32 * kfile(:)
       tres = TFAC32 * tfile
    end if
    write(lab,'(A,A)') 'T51 ', trim(scheme)
    call set_fields_t12( 5 )
    s0(:,:,:,:) = state0(:,:,:,:)
    coef(:) = 0.0_RP
    coef(max(KE-3,KS):KE) = T51COEF
    ! A: the damping
    wdamp_coef(:) = coef(:)
    call t51_run( ra, ma, ta )
    do v = 1, 11
       if ( hivi ) then
          scl(v) = t32_max( v, ra, ma, ta, s0 )
          tol(v) = kv(v) * 2.0_DP * tres * scl(v) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scl(v)
       else
          scl(v) = t32_max( v, ra, ma, ta, zero )
          tol(v) = T51TOL * real( epsilon(1.0_RP), DP ) * scl(v)
       end if
       call AssertEqual( trim(lab)//' '//trim(VN(v))//' the tolerance is finite', .true., tol(v) <= huge(1.0_DP) )
    end do
    ! the control of the damping: A against the step without it
    wdamp_coef(:) = 0.0_RP
    call t51_run( rb, mb, tb )
    chg = t32_diff( 2, ra, ma, ta, rb, mb, tb ) / ( scl(2) * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
         ': the change of MOMZ by the damping / (eps * scale) = ', chg
    call AssertEqual( trim(lab)//' the damping is far beyond the rounding', .true., chg > chg_min( 1.0E6_DP, T51TOL ) )
    ! B (run 1): the damping of the stage as the tendency; the control (run 2): that of the time n
    do run = 1, 2
       dw(:,:,:) = 0.0_RP
       do k = KS, KE-1
          if ( run == 1 ) then
             dw(k,:,:) = - coef(k) * state(k,:,:,I_MOMZ)
          else
             dw(k,:,:) = - coef(k) * state0(k,:,:,I_MOMZ)
          end if
       end do
       call t51_run( rb, mb, tb, dw )
       dmax = 0.0_DP
       ctl = 0.0_DP
       do v = 1, 11
          if ( PRC_TwoD .and. ( v == 3 .or. v == 7 .or. v == 10 ) ) cycle
          d = t32_diff( v, ra, ma, ta, rb, mb, tb ) / tol(v)
          if ( run == 1 ) then
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', &
                  trim(lab), ' '//trim(VN(v)), ': max |A - B| / tolerance = ', d, &
                  ', tolerance / (eps * scale) = ', tol(v) / ( max( scl(v), tiny(1.0_DP) ) * real( epsilon(1.0_RP), DP ) )
             call AssertEqual( trim(lab)//' '//trim(VN(v))//' the damping is - wdamp_coef MOMZ of the stage', &
                  .true., d <= 1.0_DP )
             dmax = max( dmax, d )
          else
             ctl = max( ctl, d )
          end if
       end do
       if ( run == 1 ) then
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ': the largest |A - B| / tolerance = ', dmax
       else
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ': the control (MOMZ of the time n) |A - B| / tolerance = ', ctl
          call AssertEqual( trim(lab)//' control: the damping of the time n differs far beyond the tolerance', .true., &
               ctl > chg_min( 1.0E3_DP, 1.0_DP ) )
       end if
    end do
    deallocate( s0, zero, ra, ma, ta, rb, mb, tb, coef, dw )
    call set_fields
  end subroutine test_t51

  !> T51: one direct short step of the scheme under test from the fields of the module with wdamp_coef of the module;
  !! with dw, the tendency of MOMZ is that of the module plus dw. For FVM-HIVI the solver gave no warning
  subroutine t51_run( r, m, t, dw )
    use iso_fortran_env, only: int64
    real(RP), intent(out) :: r(KA,IA,JA,5), m(KA,IA,JA,3), t(KA,IA,JA,3)
    real(RP), intent(in), optional :: dw(KA,IA,JA)
    real(RP), allocatable :: keep(:,:,:)
    real(DP) :: tresn, rhon
    integer(int64) :: ncall, ntot
    integer :: nmax, nwarn
    allocate( keep(KA,IA,JA) )
    keep(:,:,:) = tend_s(:,:,:,I_MOMZ)
    if ( present(dw) ) tend_s(:,:,:,I_MOMZ) = tend_s(:,:,:,I_MOMZ) + dw(:,:,:)
    call setup_dyn( trim(scheme), 'RK4' )
    m(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( r, m, t, divdmp_coef )
    if ( scheme == 'FVM-HIVI' ) then
       call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall, ntot, nmax, nwarn, tres_max=tresn, rho_last=rhon )
       call AssertEqual( 'T51 FVM-HIVI no warning of the solver', 0, nwarn )
    end if
    call ATMOS_DYN_finalize
    tend_s(:,:,:,I_MOMZ) = keep(:,:,:)
    deallocate( keep )
  end subroutine t51_run

  !=============================================================================
  ! T52 (issue #4111): the change of the pressure by the tendencies of the tracers during the large step
  !-----------------------------------------------------------------------------

  !> T52: the oracle of the tendency of rho*theta equivalent to the change of the pressure by the tendencies of the
  !! tracers at fixed rho*theta (ATMOS_DYN_prep_pres_composition), from the derivative of the equation of state
  !! p = P00 ( Rtot rhot / P00 )**( CPtot / CVtot ), written with the rates of Rtot, CPtot and CVtot (the scheme sums
  !! the derivative per tracer):
  !!   d ln(p) / dt = d kappa / dt ln( Rtot rhot / P00 ) + kappa ( d Rtot / dt ) / Rtot,   X = rhot / kappa d ln(p) / dt,
  !! with kappa = CPtot / CVtot and d q_i / dt = ( rhoq_t_i - q_i dens_t ) / dens; in double precision, on the inner
  !! cells (zero elsewhere)
  subroutine x_oracle( xo, rhot, qq, dens, dens_t, rhoq_t )
    real(RP), intent(out) :: xo(KA,IA,JA)
    real(RP), intent(in)  :: rhot(KA,IA,JA), qq(KA,IA,JA,QA), dens(KA,IA,JA), dens_t(KA,IA,JA), rhoq_t(KA,IA,JA,QA)
    real(DP) :: rt, cv, cp, drt, dcv, dcp, qd, kap, dkap, dlnp, rd, cvd, cpd
    integer  :: k, i, j, iq
    rd  = real( Rdry, DP )
    cvd = real( CVdry, DP )
    cpd = real( CPdry, DP )
    xo(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       rt = rd
       cv = cvd
       cp = cpd
       drt = 0.0_DP
       dcv = 0.0_DP
       dcp = 0.0_DP
       do iq = 1, QA
          qd = ( real( rhoq_t(k,i,j,iq), DP ) - real( qq(k,i,j,iq), DP ) * real( dens_t(k,i,j), DP ) ) &
             / real( dens(k,i,j), DP )
          rt  = rt  + real( qq(k,i,j,iq), DP ) * ( real( aq_r (iq), DP ) - rd  * real( aq_mass(iq), DP ) )
          cv  = cv  + real( qq(k,i,j,iq), DP ) * ( real( aq_cv(iq), DP ) - cvd * real( aq_mass(iq), DP ) )
          cp  = cp  + real( qq(k,i,j,iq), DP ) * ( real( aq_cp(iq), DP ) - cpd * real( aq_mass(iq), DP ) )
          drt = drt + qd * ( real( aq_r (iq), DP ) - rd  * real( aq_mass(iq), DP ) )
          dcv = dcv + qd * ( real( aq_cv(iq), DP ) - cvd * real( aq_mass(iq), DP ) )
          dcp = dcp + qd * ( real( aq_cp(iq), DP ) - cpd * real( aq_mass(iq), DP ) )
       end do
       kap  = cp / cv
       dkap = ( dcp * cv - cp * dcv ) / cv**2
       dlnp = dkap * log( rt * real( rhot(k,i,j), DP ) / real( P00, DP ) ) + kap * drt / rt
       xo(k,i,j) = real( real( rhot(k,i,j), DP ) / kap * dlnp, RP )
    end do
    end do
    end do
  end subroutine x_oracle

  !> T52: the pressure of the equation of state (that of ATMOS_DYN_prep_pres_linearization) in double precision, with
  !! rho*theta rhot and the tracers qq(k,i,j,:)
  real(DP) function t52_pres( rhot, qq, k, i, j )
    real(RP), intent(in) :: rhot, qq(KA,IA,JA,QA)
    integer,  intent(in) :: k, i, j
    real(DP) :: rt, cv, cp
    integer  :: iq
    rt = real( Rdry, DP )
    cv = real( CVdry, DP )
    cp = real( CPdry, DP )
    do iq = 1, QA
       rt = rt + real( qq(k,i,j,iq), DP ) * ( real( aq_r (iq), DP ) - real( Rdry,  DP ) * real( aq_mass(iq), DP ) )
       cv = cv + real( qq(k,i,j,iq), DP ) * ( real( aq_cv(iq), DP ) - real( CVdry, DP ) * real( aq_mass(iq), DP ) )
       cp = cp + real( qq(k,i,j,iq), DP ) * ( real( aq_cp(iq), DP ) - real( CPdry, DP ) * real( aq_mass(iq), DP ) )
    end do
    t52_pres = real( P00, DP ) * ( rt * real( rhot, DP ) / real( P00, DP ) )**( cp / cv )
  end function t52_pres

  !> T52: a moist column at rest, horizontally uniform (with u0 /= 0 a uniform velocity in x), flat, with uniform map
  !! factors and no Coriolis force; the reference state is the state, so that the state at rest stays at rest (the
  !! dynamics sees only the deviations from the reference). No forcing (tend, source, the nudging are zero)
  subroutine t52_fields( u0 )
    real(RP), intent(in) :: u0
    integer :: k, i, j
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    coriolis(:,:) = 0.0_RP
    offset_x(:,:,:) = 0.0_RP
    offset_y(:,:,:) = 0.0_RP
    tend(:,:,:,:) = 0.0_RP
    source(:,:,:,:) = 0.0_RP
    damp(:,:,:,:) = 0.0_RP
    alpha(:,:,:,:) = 0.0_RP
    bnd_iq(:) = -1
    prog(:,:,:,:) = 0.0_RP
    q_init(:,:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       phi(k,i,j) = GRAV * CZ(k)
       state_init(k,i,j,1) = 1.2_RP * exp( - CZ(k) / 8000.0_RP )
       state_init(k,i,j,2) = 0.0_RP
       state_init(k,i,j,3) = state_init(k,i,j,1) * u0
       state_init(k,i,j,4) = 0.0_RP
       state_init(k,i,j,5) = state_init(k,i,j,1) * ( 300.0_RP + 0.004_RP * CZ(k) )
       q_init(k,i,j,I_QV) = 0.012_RP * exp( - CZ(k) / 3000.0_RP )
       q_init(k,i,j,I_QV+1) = 1.0E-3_RP
       ref_dens(k,i,j) = state_init(k,i,j,1)
       ref_pott(k,i,j) = state_init(k,i,j,5) / state_init(k,i,j,1)
       ref_qv  (k,i,j) = q_init(k,i,j,I_QV)
       ref_pres(k,i,j) = real( t52_pres( state_init(k,i,j,5), q_init, k, i, j ), RP )
    end do
    end do
    end do
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
  end subroutine t52_fields

  !> T52: nsteps calls of ATMOS_DYN of the scheme under test (set up once; the large time integrator tlarge, the time
  !! steps dl and ds; no numerical filter and no divergence damping unless nd_ and cd_ are given) from state_init and
  !! q_init, with the forcing of the module: source (RHOQ_tp), tend(:,:,:,1) (DENS_tp), tend(:,:,:,5) (RHOT_tp) and,
  !! with nud_, the nudging of QV towards damp(:,:,:,5+I_QV) with the coefficient alpha(:,:,:,5+I_QV) (and of the
  !! density towards damp(:,:,:,1) with alpha(:,:,:,1), zero unless the test sets it). The mode:
  !!   'A' the forcing as given;
  !!   'B' no forcing of the tracers and of the density (no nudging); RHOT_tp = tend(5) + X_oracle of the forcing of A at
  !!       the state of each step;
  !!   'E' the library of develop emulated: the forcing, RHOT_tp = tend(5) - X_oracle at the state of each step, and
  !!       X_oracle dl added to RHOT after the step (the dynamics without the composition term);
  !!   'C' no forcing of the tracers and of the density (RHOT_tp = tend(5)).
  !! alt_: the forcing (and X_oracle) alternates its sign every step, positive at the first step.
  !! ps_: the pressure (t52_pres) after each step at the cell (KS+KMAX/2, IS, JS).
  !! res1_, resq1_: the state after the first step. use_av_: USE_AVERAGE (the averages in state_av).
  !! sums_: the totals over the domain of VOL_XYZ times DENS, RHOT, DENS QV and DENS QC before the run (1:4) and after it
  !! (5:8), dl times those of VOL_XYZ times DENS_tp, RHOT_tp, RHOQ_tp(QV) and RHOQ_tp(QC) (9:12) and dl times that of
  !! VOL_XYZ X_oracle at the initial state (13)
  !! hist_step_: the step of the history set after the setup (the large step puts its items at it).
  !! xo1_: X_oracle of the forcing of the first step (with the nudging) at the initial state.
  !! The nudging of QV (nud_) adds the mass of QV to the density with the weight of the large step,
  !! w = 1 - alpha_DENS / alpha_QV where alpha_QV > alpha_DENS, 1 where alpha_DENS = 0 and 0 elsewhere (alpha(:,:,:,1)).
  subroutine t52_run( tlarge, dl, ds, mode, nsteps, res, resq, nud_, alt_, ps_, res1_, resq1_, use_av_, sums_, nd_, cd_, &
                      hist_step_, xo1_ )
    use scale_file_history, only: FILE_HISTORY_Set_NowDate
    character(len=*), intent(in)  :: tlarge
    real(RP),         intent(in)  :: dl, ds
    character,        intent(in)  :: mode
    integer,          intent(in)  :: nsteps
    real(RP),         intent(out) :: res(KA,IA,JA,5), resq(KA,IA,JA,QA)
    logical,          intent(in),  optional :: nud_, alt_, use_av_
    real(DP),         intent(out), optional :: ps_(nsteps)
    real(RP),         intent(out), optional :: res1_(KA,IA,JA,5), resq1_(KA,IA,JA,QA)
    real(DP),         intent(out), optional :: sums_(13)
    real(RP),         intent(in),  optional :: nd_, cd_
    integer,          intent(in),  optional :: hist_step_
    real(RP),         intent(out), optional :: xo1_(KA,IA,JA)
    real(RP), allocatable :: src(:,:,:,:), dtp(:,:,:), ttp(:,:,:), xo(:,:,:), sre(:,:,:,:), dte(:,:,:), dqn(:,:,:)
    real(RP), allocatable :: wn(:,:,:)
    real(RP), allocatable :: tq(:,:,:,:), td(:,:,:), tr(:,:,:)
    real(RP) :: sgn, nd, cd
    real(DP) :: sl(13), sg(13)
    logical  :: nud, alt, use_av
    integer  :: n, k, i, j, kp, bqa, ierr
    nud = .false.
    alt = .false.
    use_av = .false.
    nd = 0.0_RP
    cd = 0.0_RP
    if ( present(nud_) ) nud = nud_
    if ( present(alt_) ) alt = alt_
    if ( present(use_av_) ) use_av = use_av_
    if ( present(nd_) ) nd = nd_
    if ( present(cd_) ) cd = cd_
    allocate( src(KA,IA,JA,QA), dtp(KA,IA,JA), ttp(KA,IA,JA), xo(KA,IA,JA), sre(KA,IA,JA,QA), dte(KA,IA,JA) )
    allocate( dqn(KA,IA,JA), tq(KA,IA,JA,QA), td(KA,IA,JA), tr(KA,IA,JA) )
    src(:,:,:,:) = source(:,:,:,:)
    dtp(:,:,:) = tend(:,:,:,1)
    ttp(:,:,:) = tend(:,:,:,5)
    ! the nudging of QV in the runs with the forcing (A and E)
    bqa = 0
    bnd_iq(:) = -1
    if ( nud .and. ( mode == 'A' .or. mode == 'E' ) ) then
       bqa = 1
       bnd_iq(I_QV) = 1
    end if
    kp = KS + KMAX / 2
    call setup_dyn( trim(scheme), 'RK4', dl, ds, ftype_='CD4', tlarge_=tlarge )
    if ( present(hist_step_) ) call FILE_HISTORY_Set_NowDate( [ 2000, 1, 1, 0, 0, 0 ], 0.0_DP, hist_step_ )
    ! the weight of the mass of the nudged QV added to the density
    allocate( wn(KA,IA,JA) )
    where ( alpha(:,:,:,5+I_QV) > alpha(:,:,:,1) )
       wn(:,:,:) = 1.0_RP - alpha(:,:,:,1) / alpha(:,:,:,5+I_QV)
    else where ( alpha(:,:,:,1) == 0.0_RP )
       wn(:,:,:) = 1.0_RP
    else where
       wn(:,:,:) = 0.0_RP
    end where
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
    if ( present(sums_) ) call t52_sums( sl(1:4) )
    sl(9:12) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       sl( 9) = sl( 9) + real( VOL_XYZ(k,i,j) * dtp(k,i,j), DP )
       sl(10) = sl(10) + real( VOL_XYZ(k,i,j) * ttp(k,i,j), DP )
       sl(11) = sl(11) + real( VOL_XYZ(k,i,j) * src(k,i,j,I_QV), DP )
       sl(12) = sl(12) + real( VOL_XYZ(k,i,j) * src(k,i,j,I_QV+1), DP )
    end do
    end do
    end do
    sl(9:12) = sl(9:12) * real( dl, DP )
    ! the total of X_oracle dl at the initial state
    sl(13) = 0.0_DP
    if ( present(sums_) ) then
       call x_oracle( xo, state(:,:,:,5), q, state(:,:,:,1), dtp, src )
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          sl(13) = sl(13) + real( VOL_XYZ(k,i,j) * xo(k,i,j), DP ) * real( dl, DP )
       end do
       end do
       end do
    end if
    do n = 1, nsteps
       sgn = 1.0_RP
       if ( alt .and. mod( n, 2 ) == 0 ) sgn = -1.0_RP
       ! the forcing of A at this step, and its effective tendencies of the tracers and of the density for the
       ! oracle (with the nudging of QV: - alpha ( q - target ) DENS0, the mass added to the density with the weight wn;
       ! BND_SMOOTHER_FACT = 0)
       sre(:,:,:,:) = sgn * src(:,:,:,:)
       dte(:,:,:) = sgn * dtp(:,:,:)
       if ( nud ) then
          dqn(:,:,:) = - alpha(:,:,:,5+I_QV) * ( q(:,:,:,I_QV) - damp(:,:,:,5+I_QV) ) * state(:,:,:,1)
          sre(:,:,:,I_QV) = sre(:,:,:,I_QV) + dqn(:,:,:)
          dte(:,:,:) = dte(:,:,:) + dqn(:,:,:) * aq_mass(I_QV) * wn(:,:,:)
       end if
       if ( n == 1 .and. present(xo1_) ) call x_oracle( xo1_, state(:,:,:,5), q, state(:,:,:,1), dte, sre )
       if ( mode /= 'A' ) call x_oracle( xo, state(:,:,:,5), q, state(:,:,:,1), dte, sre )
       select case ( mode )
       case ( 'A' )
          tq(:,:,:,:) = sgn * src(:,:,:,:)
          td(:,:,:) = sgn * dtp(:,:,:)
          tr(:,:,:) = ttp(:,:,:)
       case ( 'B' )
          tq(:,:,:,:) = 0.0_RP
          td(:,:,:) = 0.0_RP
          tr(:,:,:) = ttp(:,:,:) + xo(:,:,:)
       case ( 'E' )
          tq(:,:,:,:) = sgn * src(:,:,:,:)
          td(:,:,:) = sgn * dtp(:,:,:)
          tr(:,:,:) = ttp(:,:,:) - xo(:,:,:)
       case default
          tq(:,:,:,:) = 0.0_RP
          td(:,:,:) = 0.0_RP
          tr(:,:,:) = ttp(:,:,:)
       end select
       call ATMOS_DYN( state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, prog, &
            state_av(:,:,:,1), state_av(:,:,:,2), state_av(:,:,:,3), state_av(:,:,:,4), state_av(:,:,:,5), q_av, &
            td, tend(:,:,:,2), tend(:,:,:,3), tend(:,:,:,4), tr, tq, &
            coriolis, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
            phi, gsqrt, j13g, j23g, J33G, mapf, aq_r, aq_cv, aq_cp, aq_mass, &
            ref_dens, ref_pott, ref_qv, ref_pres, nd, 0.0_RP, 2, 1.0_RP, .true., &
            bqa, bnd_iq, 0.0_RP, damp(:,:,:,1), damp(:,:,:,2), damp(:,:,:,3), damp(:,:,:,4), damp(:,:,:,5), &
            damp(:,:,:,6:), alpha(:,:,:,1), alpha(:,:,:,2), alpha(:,:,:,3), alpha(:,:,:,4), alpha(:,:,:,5), &
            alpha(:,:,:,6:), &
            offset_x, offset_y, cd, .false., .false., .false., .true., .true., &
            use_av, I_QV, real(dl,DP), real(ds,DP) )
       if ( mode == 'E' ) then
          ! on the inner cells, and the halos exchanged (as the scheme does after its subtraction)
          state(:,:,:,5) = state(:,:,:,5) + xo(:,:,:) * dl
          call COMM_vars8( state(:,:,:,5), 1 )
          call COMM_wait ( state(:,:,:,5), 1, .false. )
          if ( use_av ) then
             state_av(:,:,:,5) = state_av(:,:,:,5) + xo(:,:,:) * dl
             call COMM_vars8( state_av(:,:,:,5), 1 )
             call COMM_wait ( state_av(:,:,:,5), 1, .false. )
          end if
       end if
       if ( present(ps_) ) ps_(n) = t52_pres( state(kp,IS,JS,5), q, kp, IS, JS )
       if ( n == 1 .and. present(res1_) ) res1_(:,:,:,:) = state(:,:,:,:)
       if ( n == 1 .and. present(resq1_) ) resq1_(:,:,:,:) = q(:,:,:,:)
    end do
    if ( present(sums_) ) then
       call t52_sums( sl(5:8) )
       call MPI_Allreduce( sl, sg, 13, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
       sums_(:) = sg(:)
    end if
    res(:,:,:,:) = state(:,:,:,:)
    resq(:,:,:,:) = q(:,:,:,:)
    call ATMOS_DYN_finalize
    bnd_iq(:) = -1
    deallocate( src, dtp, ttp, xo, sre, dte, dqn, tq, td, tr, wn )
  end subroutine t52_run

  !> T52: the totals over the inner cells of this process of VOL_XYZ times DENS, RHOT, DENS QV and DENS QC of state and q
  subroutine t52_sums( s )
    real(DP), intent(out) :: s(4)
    integer :: k, i, j
    s(:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       s(1) = s(1) + real( VOL_XYZ(k,i,j) * state(k,i,j,1), DP )
       s(2) = s(2) + real( VOL_XYZ(k,i,j) * state(k,i,j,5), DP )
       s(3) = s(3) + real( VOL_XYZ(k,i,j) * state(k,i,j,1) * q(k,i,j,I_QV), DP )
       s(4) = s(4) + real( VOL_XYZ(k,i,j) * state(k,i,j,1) * q(k,i,j,I_QV+1), DP )
    end do
    end do
    end do
  end subroutine t52_sums

  !> T52 (issue #4111): the dynamics sees the pressure of the composition that the tracer step gives to the tendencies
  !! of the tracers (ATMOS_DYN_prep_pres_composition: the tendency of RHOT equivalent to it, X, added in the stages and
  !! removed at the end of the large step). X_oracle: x_oracle. The large EULER for the schemes without the split and the
  !! large RK3WS2002 for FVM-HEVI-SplitExplicit. See the README of the unit tests for the measured values.
  !!  (a) At rest (t52_fields), with a source of the tracers (condensation, QV to QC), nstep = 1 and 3: A (the source)
  !!      equals B (RHOT_tp = X_oracle, no source) after one step, MOMZ within T52EQ times the response to X (B against
  !!      E, the library of develop emulated: the source and RHOT_tp = - X_oracle, X_oracle dtl added to RHOT after the
  !!      step); the pressure of A, p(RHOT_A, QTRC_A), equals that of B, p(RHOT_B, QTRC_0), within T52C dq times the
  !!      jump of develop p(RHOT_B, QTRC_A) - p(RHOT_B, QTRC_0) (dq: the largest change of the mixing ratios); after
  !!      20 steps (double precision) MOMZ of A and B within 10 dq_rel times that of B and E (from the second step A
  !!      linearizes with the new tracers).
  !!  (b) IMPLICIT_SCHEME = "CENTERED" (double precision): a source alternating its sign every step, 20 steps of
  !!      20 s (omega dt about 28 for the highest vertical acoustic mode): the Nyquist component sum (-1)^n (p_n - p_B,n)
  !!      of the pressure at one cell of A within 10 T52C dq times that of E (where the pressure jumps every step); the
  !!      departure from B, as the pressure of the closed column follows the alternating source itself (in all three).
  !!  (c) The fields of set_fields with flow, a source of the tracers and a tendency of the density, nstep = 3: in the
  !!      periodic layouts the totals of VOL DENS, VOL RHOT and VOL DENS q (QV, QC) change by dtl times the totals of
  !!      DENS_tp, RHOT_tp and RHOQ_tp within T52CONS epsilon times the total of the absolute values; in every layout
  !!      the halos of RHOT equal those of its exchange (bitwise: the composition term is removed before the exchange).
  !!  (d) USE_AVERAGE at rest, nstep = 1 and 3: the average of RHOT of A equals that of B minus X_oracle dtl within
  !!      T52AV epsilon times the scale; controls: without the correction of the average (minus X_oracle dtl / nstep)
  !!      and with the whole X_oracle dtl (minus X_oracle dtl (1 + 1 / nstep)) differ beyond 1E3 times the tolerance.
  !!  (e) Flow (double precision, 3-D, periodic in x, at least 20 cells in x): a uniform velocity u of +-10 m/s across
  !!      a periodic bump of the source in x: the part odd in u of RHOT after one step, (RHOT(+u) - RHOT(-u)) / 2, is
  !!      - ( dtl**2 / 2 ) u dX/dx, the residual of the local subtraction of X dtl (X is advected in the step), within
  !!      10 %, and its ratio between dtl = 0.5 s and 0.25 s is 4 +- 0.4 (the acoustic response to X is even in u).
  !!  (f) The schemes without the split (commit of the linearization at the time level n): the large RK2 and RK3WS2002 equal
  !!      the large EULER after one step (DENS, the momenta, RHOT) with a source of the tracers and a tendency of the
  !!      density, within T52RK epsilon times the scale.
  !!  (g) X of the library, the history item RHOT_t_comp of the large step read at its put by the truncate procedure
  !!      test_truncate_3D_capture (the history set up as in T45, the item requested alone; every build and layout),
  !!      equals X_oracle of the forcing at the initial state (at rest, one large step) within T52X epsilon times
  !!      max |X_oracle|, with the forcing that B cannot give: the nudging of QV alone (DAMP_alpha_QTRC = 0.01 1/s
  !!      towards 80 % of QV, the density not nudged: its mass goes to DENS_tqd with the weight 1; RHOQ_t /= RHOQ_tp),
  !!      and the tendency of the density (QC leaving the air, DENS_tp) with the nudging of QV and of the density
  !!      (DAMP_alpha_DENS = 0.005 1/s: the weight 1/2). Controls: X_oracle without DENS_tqd (the first) and with the
  !!      weight 1 (the second) differ beyond 1E3 times the tolerance (single precision 10 times).
  subroutine test_t52
    character(len=4), parameter :: SNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    character(len=4), parameter :: SUMNAME(4) = [ 'DENS', 'RHOT', 'D QV', 'D QC' ]
    real(RP), allocatable :: ra(:,:,:,:), rb(:,:,:,:), re(:,:,:,:)
    real(RP), allocatable :: qra(:,:,:,:), qrb(:,:,:,:), qre(:,:,:,:)
    real(RP), allocatable :: ra1(:,:,:,:), rb1(:,:,:,:), re1(:,:,:,:), qra1(:,:,:,:), qrb1(:,:,:,:)
    real(RP), allocatable :: xo(:,:,:), avb(:,:,:), v(:,:,:), odd(:,:,:,:), ex(:,:,:,:), rk0(:,:,:,:), qk0(:,:,:,:)
    real(DP), allocatable :: psa(:), pse(:), psb(:)
    real(DP) :: d, r, dq, dqrel, rp_, jmax, pa, pb, pj, sums(13), sabs(4), tol, na, ne, dd(2), dmax(2), sc
    real(RP) :: dl, ds, u0, sgn, x, xl, beta, wk, g
    character(len=H_SHORT) :: tl
    character(len=H_MID)   :: lab
    integer  :: nst, n, k, i, j, iq, m, v5
    real(DP), parameter :: T52EQ = merge( 1.0E-9_DP, 1.0E-3_DP, RP == DP )
    real(DP), parameter :: T52C = 4.0_DP
    real(DP), parameter :: T52X = 16.0_DP
    real(DP), parameter :: T52CONS = merge( 64.0_DP, 4.0_DP, RP == DP )
    real(DP), parameter :: T52AV = 16.0_DP
    real(DP), parameter :: T52RK = 4.0_DP
    real(RP), parameter :: QDOT = 5.0E-5_RP ! the rate of the condensation [1/s]

    allocate( ra(KA,IA,JA,5), rb(KA,IA,JA,5), re(KA,IA,JA,5) )
    allocate( qra(KA,IA,JA,QA), qrb(KA,IA,JA,QA), qre(KA,IA,JA,QA) )
    allocate( ra1(KA,IA,JA,5), rb1(KA,IA,JA,5), re1(KA,IA,JA,5), qra1(KA,IA,JA,QA), qrb1(KA,IA,JA,QA) )
    allocate( xo(KA,IA,JA), avb(KA,IA,JA), v(KA,IA,JA), odd(KA,IA,JA,2), ex(KA,IA,JA,2) )
    allocate( rk0(KA,IA,JA,5), qk0(KA,IA,JA,QA), psa(20), pse(20), psb(20) )
    tl = 'EULER'
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) tl = 'RK3WS2002'
    ! the Rayleigh damping of W is not tested here (the steps of 20 s of (b))
    wdamp_tau = 1.0E3_RP

    !---- (a) at rest: the equivalence with RHOT_tp = X_oracle
    do nst = 1, 3, 2
       write(lab,'(A,A,A,I0)') 'T52 (a) ', trim(scheme), ' nstep = ', nst
       dl = 1.5_RP
       ds = dl / real( nst, RP )
       call t52_fields( 0.0_RP )
       call t52_condensation( QDOT )
       n = merge( 20, 1, RP == DP )
       call t52_run( tl, dl, ds, 'A', n, ra, qra, res1_=ra1, resq1_=qra1 )
       call t52_run( tl, dl, ds, 'B', n, rb, qrb, res1_=rb1, resq1_=qrb1 )
       call t52_run( tl, dl, ds, 'E', n, re, qre, res1_=re1 )
       ! gmaxabs and max may drop NaN: the states compared below are asserted finite first
       call AssertEqual( trim(lab)//' step 1 the states of A, B and E finite', .true., &
            all_finite4( ra1(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( rb1(KS:KE,IS:IE,JS:JE,:) ) &
            .and. all_finite4( re1(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( qra1(KS:KE,IS:IE,JS:JE,:) ) &
            .and. all_finite4( qrb1(KS:KE,IS:IE,JS:JE,:) ) )
       ! step 1: MOMZ of A and B against the response to X (B - E)
       d = gmaxabs( ra1(KS:KE-1,IS:IE,JS:JE,2) - rb1(KS:KE-1,IS:IE,JS:JE,2) )
       r = gmaxabs( rb1(KS:KE-1,IS:IE,JS:JE,2) - re1(KS:KE-1,IS:IE,JS:JE,2) )
       sc = gmaxabs( rb1(KS:KE,IS:IE,JS:JE,1) ) * 10.0_DP
       call t52_print( lab, 'step 1: max |MOMZ_A - MOMZ_B| / max |MOMZ_B - MOMZ_E|', d / max( r, tiny(1.0_DP) ) )
       call t52_print( lab, 'step 1: the response to X, max |MOMZ_B - MOMZ_E| / (eps * 10 max DENS)', &
            r / ( sc * real( epsilon(1.0_RP), DP ) ) )
       call AssertEqual( trim(lab)//' step 1 the response to X is far beyond the rounding', .true., &
            r > 1.0E3_DP * sc * real( epsilon(1.0_RP), DP ) )
       call AssertEqual( trim(lab)//' step 1 MOMZ of A equals that of RHOT_tp = X_oracle', .true., d <= T52EQ * r )
       ! step 1: the pressure of A (with the new tracers) against that of B (the old tracers), relative to the jump
       rp_ = 0.0_DP
       jmax = 0.0_DP
       dq = 0.0_DP
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          pa = t52_pres( ra1(k,i,j,5), qra1, k, i, j )
          pb = t52_pres( rb1(k,i,j,5), qrb1, k, i, j )
          pj = t52_pres( rb1(k,i,j,5), qra1, k, i, j ) - pb
          rp_ = max( rp_, abs( pa - pb ) )
          jmax = max( jmax, abs( pj ) )
          do iq = 1, QA
             dq = max( dq, abs( real( qra1(k,i,j,iq), DP ) - real( qrb1(k,i,j,iq), DP ) ) )
          end do
       end do
       end do
       end do
       rp_ = gmax( rp_ )
       jmax = gmax( jmax )
       dq = gmax( dq )
       call t52_print( lab, 'step 1: max |p_A - p_B| / max |jump| / dq', rp_ / jmax / dq )
       call t52_print( lab, 'step 1: dq', dq )
       call t52_print( lab, 'step 1: the jump of develop / (eps * p) [the largest]', jmax / ( 1.0E5_DP * real( epsilon(1.0_RP), DP ) ) )
       if ( RP == DP ) then
          call AssertEqual( trim(lab)//' step 1 the pressure of A is that of B', .true., rp_ <= T52C * dq * jmax )
          ! 20 steps
          call AssertEqual( trim(lab)//' 20 steps the states of A, B and E finite', .true., &
               all_finite4( ra(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( rb(KS:KE,IS:IE,JS:JE,:) ) &
               .and. all_finite4( re(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( qra(KS:KE,IS:IE,JS:JE,:) ) )
          d = gmaxabs( ra(KS:KE-1,IS:IE,JS:JE,2) - rb(KS:KE-1,IS:IE,JS:JE,2) )
          r = gmaxabs( rb(KS:KE-1,IS:IE,JS:JE,2) - re(KS:KE-1,IS:IE,JS:JE,2) )
          dqrel = gmaxabs( qra(KS:KE,IS:IE,JS:JE,I_QV+1) - q_init(KS:KE,IS:IE,JS:JE,I_QV+1) ) &
                / gmaxabs( q_init(KS:KE,IS:IE,JS:JE,I_QV+1) )
          call t52_print( lab, '20 steps: max |MOMZ_A - MOMZ_B| / max |MOMZ_B - MOMZ_E| / dq_rel', d / r / dqrel )
          call AssertEqual( trim(lab)//' 20 steps MOMZ of A and B within 10 dq_rel of the response', .true., &
               d <= 10.0_DP * dqrel * r )
       end if
    end do

    !---- (b) CENTERED: the Nyquist component of the pressure, relative to that of B (the equivalent tendency of
    !     RHOT: the pressure of a closed column follows the alternating heating; the ring is the departure from it)
    if ( hevi_centered .and. RP == DP ) then
       write(lab,'(A,A)') 'T52 (b) ', trim(scheme)
       call t52_fields( 0.0_RP )
       call t52_condensation( QDOT )
       call t52_run( 'EULER', 20.0_RP, 20.0_RP, 'A', 20, ra, qra, alt_=.true., ps_=psa )
       call t52_run( 'EULER', 20.0_RP, 20.0_RP, 'E', 20, re, qre, alt_=.true., ps_=pse )
       call t52_run( 'EULER', 20.0_RP, 20.0_RP, 'B', 20, rb, qrb, alt_=.true., ps_=psb )
       na = 0.0_DP
       ne = 0.0_DP
       do n = 1, 20
          na = na + real( (-1)**n, DP ) * ( psa(n) - psb(n) )
          ne = ne + real( (-1)**n, DP ) * ( pse(n) - psb(n) )
       end do
       ! the largest change of the mixing ratios in a step (the source varies by 1 +- 0.5 in k)
       dq = 1.5_DP * real( QDOT, DP ) * 20.0_DP
       call t52_print( lab, 'the Nyquist component of p_E - p_B / (eps * p * 20)', &
            abs(ne) / ( psa(1) * 20.0_DP * real( epsilon(1.0_RP), DP ) ) )
       call t52_print( lab, 'the Nyquist component of p_A - p_B / that of p_E - p_B / dq', abs(na) / abs(ne) / dq )
       call AssertEqual( trim(lab)//' the Nyquist component of E is far beyond the rounding', .true., &
            abs(ne) >= 1.0E3_DP * psa(1) * 20.0_DP * real( epsilon(1.0_RP), DP ) )
       call AssertEqual( trim(lab)//' the Nyquist component of A within 10 C dq of that of E', .true., &
            abs(na) <= 10.0_DP * T52C * dq * abs(ne) )
    end if

    !---- (c) conservation and the halos, with flow
    do m = 1, merge( 2, 1, scheme == 'FVM-HEVI-SplitExplicit' )
       call set_fields
       call t52_set_moist_forcing
       if ( m == 2 ) tl = 'EULER'
       write(lab,'(A,A,A,A)') 'T52 (c) ', trim(scheme), ' ', trim(tl)
       call t52_run( tl, dtl, dtl / 3.0_RP, 'A', 1, ra, qra, sums_=sums, nd_=1.0E-3_RP, cd_=divdmp_coef )
       ! the halos of RHOT against its exchange
       v(:,:,:) = ra(:,:,:,5)
       call COMM_vars8( v, 1 )
       call COMM_wait ( v, 1, .false. )
       call AssertEqual( trim(lab)//' RHOT and its exchange finite', .true., &
            all_finite( ra(KS:KE,:,:,5) ) .and. all_finite( v(KS:KE,:,:) ) )
       d = gmaxabs( v(KS:KE,:,:) - ra(KS:KE,:,:,5) )
       call t52_print( lab, 'max |RHOT - its exchange| (halos)', d )
       call AssertEqual( trim(lab)//' the halos of RHOT are those of the exchange', .true., d == 0.0_DP )
       if ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) then
          do n = 1, 4
             sabs(n) = max( abs( sums(n) ), abs( sums(4+n) ) )
             d = abs( ( sums(4+n) - sums(n) ) - sums(8+n) ) / ( sabs(n) * real( epsilon(1.0_RP), DP ) )
             r = abs( sums(8+n) ) / ( sabs(n) * real( epsilon(1.0_RP), DP ) )
             call t52_print( lab, 'conservation of '//trim(SUMNAME(n))//': |change - dtl total tendency| / (eps total)', d )
             call t52_print( lab, 'conservation of '//trim(SUMNAME(n))//': |dtl total tendency| / (eps total)', r )
             call AssertEqual( trim(lab)//' conservation of '//trim(SUMNAME(n)), .true., d <= T52CONS )
          end do
          ! control: the composition term integrated over the step is far beyond the tolerance of RHOT
          d = abs( sums(13) ) / ( sabs(2) * real( epsilon(1.0_RP), DP ) )
          call t52_print( lab, 'control: |dtl total X| / (eps total RHOT)', d )
          call AssertEqual( trim(lab)//' control: the total of X is far beyond the tolerance', .true., &
               d > chg_min( 1.0E4_DP, T52CONS ) )
       end if
    end do
    tl = 'EULER'
    if ( scheme == 'FVM-HEVI-SplitExplicit' ) tl = 'RK3WS2002'

    !---- (d) USE_AVERAGE
    do nst = 1, 3, 2
       write(lab,'(A,A,A,I0)') 'T52 (d) ', trim(scheme), ' nstep = ', nst
       dl = 1.5_RP
       ds = dl / real( nst, RP )
       call t52_fields( 0.0_RP )
       call t52_condensation( QDOT )
       call x_oracle( xo, state_init(:,:,:,5), q_init, state_init(:,:,:,1), tend(:,:,:,1), source )
       call t52_run( tl, dl, ds, 'B', 1, rb, qrb, use_av_=.true. )
       avb(:,:,:) = state_av(:,:,:,5)
       call t52_run( tl, dl, ds, 'A', 1, ra, qra, use_av_=.true. )
       ! gmaxabs may drop NaN: the averages of A and B and X_oracle are asserted finite first
       call AssertEqual( trim(lab)//' the averages of RHOT of A and B and X_oracle finite', .true., &
            all_finite( state_av(KS:KE,IS:IE,JS:JE,5) ) .and. all_finite( avb(KS:KE,IS:IE,JS:JE) ) &
            .and. all_finite( xo(KS:KE,IS:IE,JS:JE) ) )
       sc = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,5) ) * real( epsilon(1.0_RP), DP )
       tol = T52AV * sc
       d = gmaxabs( state_av(KS:KE,IS:IE,JS:JE,5) - ( avb(KS:KE,IS:IE,JS:JE) - xo(KS:KE,IS:IE,JS:JE) * dl ) )
       call t52_print( lab, 'max |RHOT_av_A - ( RHOT_av_B - X dtl )| / (eps * scale)', d / sc )
       call AssertEqual( trim(lab)//' the average of RHOT', .true., d <= tol )
       ! the controls: without the correction of the average, and with the whole X dtl
       dd(1) = gmaxabs( state_av(KS:KE,IS:IE,JS:JE,5) &
                      - ( avb(KS:KE,IS:IE,JS:JE) - xo(KS:KE,IS:IE,JS:JE) * dl / real( nst, RP ) ) )
       dd(2) = gmaxabs( state_av(KS:KE,IS:IE,JS:JE,5) &
                      - ( avb(KS:KE,IS:IE,JS:JE) - xo(KS:KE,IS:IE,JS:JE) * dl * ( 1.0_RP + 1.0_RP / real( nst, RP ) ) ) )
       call t52_print( lab, 'control: without the correction of the average / tolerance', dd(1) / tol )
       call t52_print( lab, 'control: the whole X dtl / tolerance', dd(2) / tol )
       if ( nst > 1 ) call AssertEqual( trim(lab)//' control: without the correction', .true., &
            dd(1) > chg_min( 1.0E3_DP, 1.0_DP ) * tol )
       call AssertEqual( trim(lab)//' control: the whole X dtl', .true., dd(2) > chg_min( 1.0E3_DP, 1.0_DP ) * tol )
    end do

    !---- (e) flow: the advection of X in the step
    if ( RP == DP .and. PRC_PERIODIC_X .and. ( .not. PRC_TwoD ) .and. IMAX * PRC_NUM_X >= 20 ) then
       write(lab,'(A,A)') 'T52 (e) ', trim(scheme)
       u0 = 10.0_RP
       xl = real( IMAX * PRC_NUM_X, RP ) * 500.0_RP
       beta = ( xl / ( 2.0_RP * PI * 1250.0_RP ) )**2
       wk = 2.0_RP * PI / xl
       do n = 1, 2
          dl = 0.5_RP / real( n, RP )
          ds = dl / 2.0_RP
          do m = 1, 2
             sgn = real( 3 - 2 * m, RP )
             call t52_fields( sgn * u0 )
             call t52_condensation( QDOT )
             do i = 1, IA
                x = ( real( gidxp(i), RP ) - 0.5_RP ) * 500.0_RP - 0.5_RP * xl
                g = exp( beta * ( cos( wk * x ) - 1.0_RP ) )
                source(:,i,:,:) = source(:,i,:,:) * g
             end do
             call t52_run( tl, dl, ds, 'A', 1, ra, qra )
             if ( m == 1 ) then
                odd(:,:,:,n) = 0.5_RP * ra(:,:,:,5)
             else
                odd(:,:,:,n) = odd(:,:,:,n) - 0.5_RP * ra(:,:,:,5)
             end if
          end do
          ! the expectation: - dtl**2 / 2 u dX/dx, X = X_col g(x) (X does not depend on u), dg/dx = - beta wk sin(wk x) g
          call x_oracle( xo, state_init(:,:,:,5), q_init, state_init(:,:,:,1), tend(:,:,:,1), source )
          ex(:,:,:,n) = 0.0_RP
          do i = IS, IE
             x = ( real( gidxp(i), RP ) - 0.5_RP ) * 500.0_RP - 0.5_RP * xl
             ex(:,i,:,n) = - 0.5_RP * dl**2 * u0 * ( - beta * wk * sin( wk * x ) ) * xo(:,i,:)
          end do
          call AssertEqual( trim(lab)//' the odd part and the expectation finite', .true., &
               all_finite( odd(KS:KE,IS:IE,JS:JE,n) ) .and. all_finite( ex(KS:KE,IS:IE,JS:JE,n) ) )
          dmax(n) = gmaxabs( odd(KS:KE,IS:IE,JS:JE,n) - ex(KS:KE,IS:IE,JS:JE,n) ) / gmaxabs( ex(KS:KE,IS:IE,JS:JE,n) )
          call t52_print( lab, 'dtl = '//trim(merge('0.5 ','0.25',n==1))//': max |odd - expected| / max |expected|', &
               dmax(n) )
          call AssertEqual( trim(lab)//' the odd part is - dtl**2 / 2 u dX/dx within 10 %', .true., dmax(n) <= 0.1_DP )
       end do
       d = gmaxabs( odd(KS:KE,IS:IE,JS:JE,1) ) / gmaxabs( odd(KS:KE,IS:IE,JS:JE,2) )
       call t52_print( lab, 'the ratio of the odd parts (dtl = 0.5 s and 0.25 s)', d )
       call AssertEqual( trim(lab)//' the ratio of the odd parts is 4 +- 0.4', .true., abs( d - 4.0_DP ) <= 0.4_DP )
    end if

    !---- (f) the schemes without the split: the large RK2 and RK3WS2002 equal the large EULER
    if ( scheme /= 'FVM-HEVI-SplitExplicit' ) then
       call set_fields
       call t52_set_moist_forcing
       call t52_run( 'EULER', dtl, dts, 'A', 1, rk0, qk0, nd_=1.0E-3_RP, cd_=divdmp_coef )
       do m = 1, 2
          write(lab,'(A,A,A,A)') 'T52 (f) ', trim(scheme), ' ', trim(merge('RK2      ','RK3WS2002',m==1))
          call t52_run( trim(merge('RK2      ','RK3WS2002',m==1)), dtl, dts, 'A', 1, ra, qra, nd_=1.0E-3_RP, cd_=divdmp_coef )
          ! (not the tracers: the large RK advects them with the mass flux of the stages)
          call AssertEqual( trim(lab)//' the states of RK and EULER finite', .true., &
               all_finite4( ra(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( rk0(KS:KE,IS:IE,JS:JE,:) ) )
          do v5 = 1, 5
             sc = gmaxabs( rk0(KS:KE,IS:IE,JS:JE,v5) ) * real( epsilon(1.0_RP), DP )
             d = gmaxabs( ra(KS:KE,IS:IE,JS:JE,v5) - rk0(KS:KE,IS:IE,JS:JE,v5) ) / sc
             call t52_print( lab, 'max |'//trim(SNAME(v5))//' - that of EULER| / (eps * scale)', d )
             call AssertEqual( trim(lab)//' '//trim(SNAME(v5))//' equals that of EULER', .true., d <= T52RK )
          end do
       end do
    end if

    !---- (g) X of the library (the history item RHOT_t_comp) against X_oracle, with the nudging
    call t52_lib_x( T52X )

    deallocate( ra, rb, re, qra, qrb, qre, ra1, rb1, re1, qra1, qrb1 )
    deallocate( xo, avb, v, odd, ex, rk0, qk0, psa, pse, psb )
    wdamp_tau = 10.0_RP
    call set_fields
  end subroutine test_t52

  !> T52 (g): X of the library, read from the history item RHOT_t_comp at its put, against X_oracle (see test_t52)
  subroutine t52_lib_x( tol )
    use scale_file_history, only: FILE_HISTORY_Setup, FILE_HISTORY_Set_Dim, FILE_HISTORY_Set_NowDate, &
         FILE_HISTORY_truncate_3D, FILE_HISTORY_Finalize
    use test_file_history_truncate, only: test_truncate_3D_capture, test_truncate_3D_captured, &
         test_truncate_3D_ncaptured
    use scale_io, only: IO_get_available_fid
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(DP),         intent(in) :: tol
    character(len=5), parameter :: DIMS(7) = [ 'ZXY  ', 'ZHXY ', 'ZXHY ', 'ZXYH ', 'ZHXHY', 'ZHXYH', 'ZXHYH' ]
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), xo(:,:,:), xc(:,:,:), xl(:,:,:), dqn(:,:,:), dtc(:,:,:)
    real(RP), allocatable :: rqc(:,:,:,:)
    real(DP) :: sc, d, dc
    integer  :: m, n, k, fid, saved, ios, step, nbad
    character(len=H_LONG) :: line, tmp
    character(len=H_SHORT) :: dn(3,1)
    character(len=H_MID)   :: lab

    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), xo(KA,IA,JA), xc(KA,IA,JA), xl(KA,IA,JA), dqn(KA,IA,JA) )
    allocate( dtc(KA,IA,JA), rqc(KA,IA,JA,QA) )

    ! the history: RHOT_t_comp requested (a copy of the configuration file with HISTORY_ITEM, read by the setup; a
    ! positive unit, as T45)
    write(tmp,'(A,I0,A)') 'test_t52_history_', PRC_myrank, '.conf'
    fid = IO_get_available_fid()
    open( unit=fid, file=trim(tmp), status='replace', form='formatted', action='readwrite' )
    rewind( IO_FID_CONF )
    do
       read(IO_FID_CONF,'(A)',iostat=ios) line
       if ( ios /= 0 ) exit
       write(fid,'(A)') trim(line)
    end do
    rewind( IO_FID_CONF )
    write(fid,'(A)') '&HISTORY_ITEM name="RHOT_t_comp" /'
    saved = IO_FID_CONF
    IO_FID_CONF = fid
    call FILE_HISTORY_Setup( 'T52', 'SCALE', 'RIKEN', 0.0_DP, 1.0_DP, default_basename = 'test_t52_history', &
                             default_zcoord = 'model', default_tinterval = 1.0_DP, default_tunit = 'SEC', &
                             default_datatype = merge( 'REAL8', 'REAL4', RP == DP ), myrank = PRC_myrank )
    IO_FID_CONF = saved
    close( fid, status='delete' )
    dn(:,1) = [ character(len=H_SHORT) :: 'z', 'x', 'y' ]
    do n = 1, 7
       call FILE_HISTORY_Set_Dim( trim(DIMS(n)), 3, 1, dn, [ character(len=H_SHORT) :: 'model' ], &
                                  reshape( [1,1,1], [3,1] ), reshape( [1,1,1], [3,1] ) )
    end do
    FILE_HISTORY_truncate_3D => test_truncate_3D_capture

    ! the item is put from the step 2 on and never written: the setup of the run puts zeros at a step, the large step
    ! X at the next (hist_step_)
    step = 0
    do m = 1, 2
       call t52_fields( 0.0_RP )
       ! the nudging of QV: to 80 % of QV with 1 / alpha = 100 s
       damp(:,:,:,5+I_QV) = 0.8_RP * q_init(:,:,:,I_QV)
       alpha(:,:,:,5+I_QV) = 0.01_RP
       if ( m == 1 ) then
          write(lab,'(A,A,A)') 'T52 (g) ', trim(scheme), ' the nudging of QV'
       else
          write(lab,'(A,A,A)') 'T52 (g) ', trim(scheme), ' DENS_tp and the nudging of QV and DENS'
          do k = 1, KA
             source(k,:,:,I_QV+1) = - 2.0E-4_RP * state_init(k,:,:,1)
          end do
          tend(:,:,:,1) = source(:,:,:,I_QV+1)
          ! the density nudged towards itself (no tendency at the first step), weight 1 - 0.005 / 0.01
          damp(:,:,:,1) = state_init(:,:,:,1)
          alpha(:,:,:,1) = 0.005_RP
       end if
       step = step + 2
       call FILE_HISTORY_Set_NowDate( [ 2000, 1, 1, 0, 0, 0 ], 0.0_DP, step )
       test_truncate_3D_ncaptured(:) = 0
       call t52_run( 'EULER', 1.5_RP, 0.5_RP, 'A', 1, res, resq, nud_=.true., hist_step_=step+1, xo1_=xo )
       ! the zeros of the setup, then X of the large step (the last kept)
       call AssertEqual( trim(lab)//' RHOT_t_comp put by the setup and by the large step', 2, &
            test_truncate_3D_ncaptured(4) )
       if ( test_truncate_3D_ncaptured(4) /= 2 ) cycle
       xl(:,:,:) = test_truncate_3D_captured(:,:,:,4)
       ! gmaxabs may drop NaN: the non-finite values of X of the library and of X_oracle are counted and asserted apart
       nbad = count( .not. ieee_is_finite( xl(KS:KE,IS:IE,JS:JE) ) ) + count( .not. ieee_is_finite( xo(KS:KE,IS:IE,JS:JE) ) )
       nbad = nint( gsum( real( nbad, DP ) ) )
       call AssertEqual( trim(lab)//' X of the library and X_oracle finite', 0, nbad )
       sc = gmaxabs( xo(KS:KE,IS:IE,JS:JE) ) * real( epsilon(1.0_RP), DP )
       d = gmaxabs( xl(KS:KE,IS:IE,JS:JE) - xo(KS:KE,IS:IE,JS:JE) ) / sc
       call t52_print( lab, 'max |X of the library - X_oracle| / (eps max |X_oracle|)', d )
       call AssertEqual( trim(lab)//' X of the library is X_oracle', .true., d <= tol )
       ! control: the oracle without DENS_tqd (m = 1) or with the weight 1 (m = 2)
       dqn(:,:,:) = - alpha(:,:,:,5+I_QV) * ( q_init(:,:,:,I_QV) - damp(:,:,:,5+I_QV) ) * state_init(:,:,:,1)
       rqc(:,:,:,:) = source(:,:,:,:)
       rqc(:,:,:,I_QV) = rqc(:,:,:,I_QV) + dqn(:,:,:)
       if ( m == 1 ) then
          dtc(:,:,:) = tend(:,:,:,1)
       else
          dtc(:,:,:) = tend(:,:,:,1) + dqn(:,:,:) * aq_mass(I_QV)
       end if
       call x_oracle( xc, state_init(:,:,:,5), q_init, state_init(:,:,:,1), dtc, rqc )
       dc = gmaxabs( xc(KS:KE,IS:IE,JS:JE) - xo(KS:KE,IS:IE,JS:JE) ) / sc
       call t52_print( lab, 'control: max |X_oracle '//trim(merge('without DENS_tqd ','with the weight 1',m==1))// &
            ' - X_oracle| / (eps max |X_oracle|)', dc )
       call AssertEqual( trim(lab)//' control: the oracle of the mass of the nudging differs far beyond the tolerance', &
            .true., dc > chg_min( 1.0E3_DP * tol, tol ) )
    end do
    ! the step of the history is kept after its finalization: back to the step 1 (no output due), so that the setups
    ! of later tests put nothing before they set their steps (T45 begins at the step 2)
    call FILE_HISTORY_Set_NowDate( [ 2000, 1, 1, 0, 0, 0 ], 0.0_DP, 1 )
    call FILE_HISTORY_Finalize
    deallocate( res, resq, xo, xc, xl, dqn, dtc, rqc )
  end subroutine t52_lib_x

  !> T52: the condensation at the rate qdot [1/s] of QV (QV to QC, no change of the density), varying in k
  subroutine t52_condensation( qdot )
    real(RP), intent(in) :: qdot
    integer :: k
    source(:,:,:,:) = 0.0_RP
    do k = 1, KA
       source(k,:,:,I_QV)   = - qdot * ( 1.0_RP + 0.5_RP * sin( 0.7_RP * real(k,RP) ) ) * state_init(k,:,:,1)
       source(k,:,:,I_QV+1) = - source(k,:,:,I_QV)
    end do
  end subroutine t52_condensation

  !> T52: on the fields of set_fields, a source of QV and QC and a tendency of the density varying in space (the
  !! source of QC leaves the air, as precipitation)
  subroutine t52_set_moist_forcing
    integer :: k, i, j
    q_init(:,:,:,I_QV+1) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       q_init(k,i,j,I_QV+1) = 1.0E-3_RP * ( 1.0_RP + 0.5_RP * wave(98,k,i,j) )
       source(k,i,j,I_QV)   = 1.0E-4_RP * wave(99,k,i,j) * state_init(k,i,j,1)
       source(k,i,j,I_QV+1) = - 5.0E-5_RP * ( 1.0_RP + 0.5_RP * wave(100,k,i,j) ) * state_init(k,i,j,1)
       tend(k,i,j,1) = source(k,i,j,I_QV+1)
    end do
    end do
    end do
  end subroutine t52_set_moist_forcing

  !> T52: print a measured value (rank 0)
  subroutine t52_print( lab, what, val )
    character(len=*), intent(in) :: lab, what
    real(DP),         intent(in) :: val
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), ': ', trim(what) &
         //' = ', val
  end subroutine t52_print

  !-----------------------------------------------------------------------------
  !> T17 (a): the FCT of RHOT in the new variables, the call of ATMOS_DYN_fvm_fct of FVM-HEVE (GSQRT := the volume,
  !! RD* := s, MAPF := (1/s, 1), the fluxes integrated over the faces, the densities of the present form), against
  !! the present call, on the same inputs
  subroutine test_t17
    use scale_atmos_dyn_fvm_fct, only: ATMOS_DYN_fvm_fct
    integer, parameter :: NG = 2, NF = 2
    character(len=6), parameter :: GNAME(NG) = [ '1 cm  ', '5 km  ' ]
    character(len=6), parameter :: FNAME(NF) = [ 'weak  ', 'strong' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    ! the widths of the cells (vertical, horizontal) [m], the time steps [s] and the velocities [m/s] (weak, strong)
    real(RP), parameter :: HZ(NG) = [ 0.01_RP, 200.0_RP ], HX(NG) = [ 0.01_RP, 5000.0_RP ]
    real(RP), parameter :: DTG(NG) = [ 0.003_RP, 10.0_RP ]
    real(RP), parameter :: UF(NF,NG) = reshape( [ 0.01_RP, 1.0_RP, 0.5_RP, 30.0_RP ], [ NF, NG ] )
    real(RP), allocatable :: cdz_(:), cdx_(:), cdy_(:), rdz_(:), rdx_(:), rdy_(:), rdn(:), one(:)
    real(RP), allocatable :: gs(:,:,:), vol(:,:,:), one3(:,:,:), mp(:,:,:), mpn(:,:,:), mp1(:,:,:)
    real(RP), allocatable :: dn0p(:,:,:), dnp(:,:,:), d0n(:,:,:), dn(:,:,:), d0u(:,:,:), du(:,:,:), pt(:,:,:)
    real(RP), allocatable :: mfp(:,:,:,:), mfn(:,:,:,:), qhp(:,:,:,:), qlp(:,:,:,:), qhn(:,:,:,:), qln(:,:,:,:)
    real(RP), allocatable :: anp(:,:,:,:), ann(:,:,:,:), anu(:,:,:,:), ca(:,:,:,:)
    real(RP) :: s, vmin, u, v, w, rho
    real(DP) :: sc, vdiff, hl, nface, nlim, nmis, nmisu
    integer :: g, f, l, k, i, j, d, ks_, ke_, is_, ie_, js_, je_
    logical :: vect

    allocate( cdz_(KA), cdx_(IA), cdy_(JA), rdz_(KA), rdx_(IA), rdy_(JA), rdn(max(KA,IA,JA)), one(max(KA,IA,JA)) )
    allocate( gs(KA,IA,JA), vol(KA,IA,JA), one3(KA,IA,JA), mp(IA,JA,2), mpn(IA,JA,2), mp1(IA,JA,2) )
    allocate( dn0p(KA,IA,JA), dnp(KA,IA,JA), d0n(KA,IA,JA), dn(KA,IA,JA), d0u(KA,IA,JA), du(KA,IA,JA), pt(KA,IA,JA) )
    allocate( mfp(KA,IA,JA,3), mfn(KA,IA,JA,3), qhp(KA,IA,JA,3), qlp(KA,IA,JA,3), qhn(KA,IA,JA,3), qln(KA,IA,JA,3) )
    allocate( anp(KA,IA,JA,3), ann(KA,IA,JA,3), anu(KA,IA,JA,3), ca(KA,IA,JA,3) )
    one(:) = 1.0_RP
    one3(:,:,:) = 1.0_RP
    mp1(:,:,:) = 1.0_RP

    do g = 1, NG
    do f = 1, NF
       ! the grid: the widths vary by 10 %, GSQRT by 5 %, the map factors by 2 %
       do k = 1, KA
          cdz_(k) = HZ(g) * ( 1.0_RP + 0.1_RP * sin( 0.7_RP * real(k,RP) ) )
       end do
       do i = 1, IA
          cdx_(i) = HX(g) * ( 1.0_RP + 0.1_RP * sin( 0.9_RP * real(gidx(i),RP) ) )
       end do
       do j = 1, JA
          cdy_(j) = HX(g) * ( 1.0_RP + 0.1_RP * sin( 1.1_RP * real(gidy(j),RP) ) )
       end do
       rdz_(:) = 1.0_RP / cdz_(:)
       rdx_(:) = 1.0_RP / cdx_(:)
       rdy_(:) = 1.0_RP / cdy_(:)
       do j = 1, JA
       do i = 1, IA
          mp(i,j,1) = 1.0_RP + 0.02_RP * wave(152,KS,i,j)
          mp(i,j,2) = 1.0_RP + 0.02_RP * wave(153,KS,i,j)
          do k = 1, KA
             gs(k,i,j) = 1.0_RP + 0.05_RP * wave(151,k,i,j)
             vol(k,i,j) = gs(k,i,j) * cdz_(k) * cdx_(i) * cdy_(j) / ( mp(i,j,1) * mp(i,j,2) )
             dn0p(k,i,j) = 1.2_RP * ( 1.0_RP + 0.05_RP * wave(154,k,i,j) )
             dnp (k,i,j) = dn0p(k,i,j) * ( 1.0_RP + 0.01_RP * wave(155,k,i,j) )
             ! jumps of 4 K
             pt(k,i,j) = 300.0_RP + 4.0_RP * real( nint( 1.5_RP * wave(156,k,i,j) ), RP ) + 0.1_RP * wave(157,k,i,j)
          end do
       end do
       end do
       ! the mass fluxes of the present form at the faces (k+1/2, i+1/2, j+1/2), the velocities change their signs
       mfp(:,:,:,:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
       do k = KS, KE
          rho = dnp(k,i,j)
          u = UF(f,g) * ( 0.5_RP + wave(158,k,i,j) )
          v = UF(f,g) * ( -0.3_RP + wave(159,k,i,j) )
          w = 0.2_RP * UF(f,g) * wave(160,k,i,j)
          if ( k < KE ) mfp(k,i,j,ZDIR) = rho * w
          if ( i < IA .and. ( .not. PRC_TwoD ) ) mfp(k,i,j,XDIR) = rho * u * gs(k,i,j) / mp(i,j,2)
          if ( j < JA ) mfp(k,i,j,YDIR) = rho * v * gs(k,i,j) / mp(i,j,1)
       end do
       end do
       end do
       ! the low-order (upwind) and the high-order (central) fluxes of RHOT
       qlp(:,:,:,:) = 0.0_RP
       qhp(:,:,:,:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
       do k = KS, KE
          if ( k < KE ) then
             qlp(k,i,j,ZDIR) = mfp(k,i,j,ZDIR) * merge( pt(k,i,j), pt(k+1,i,j), mfp(k,i,j,ZDIR) >= 0.0_RP )
             qhp(k,i,j,ZDIR) = mfp(k,i,j,ZDIR) * 0.5_RP * ( pt(k,i,j) + pt(k+1,i,j) )
          end if
          if ( i < IA .and. ( .not. PRC_TwoD ) ) then
             qlp(k,i,j,XDIR) = mfp(k,i,j,XDIR) * merge( pt(k,i,j), pt(k,i+1,j), mfp(k,i,j,XDIR) >= 0.0_RP )
             qhp(k,i,j,XDIR) = mfp(k,i,j,XDIR) * 0.5_RP * ( pt(k,i,j) + pt(k,i+1,j) )
          end if
          if ( j < JA ) then
             qlp(k,i,j,YDIR) = mfp(k,i,j,YDIR) * merge( pt(k,i,j), pt(k,i,j+1), mfp(k,i,j,YDIR) >= 0.0_RP )
             qhp(k,i,j,YDIR) = mfp(k,i,j,YDIR) * 0.5_RP * ( pt(k,i,j) + pt(k,i,j+1) )
          end if
       end do
       end do
       end do

       ! the new form: the fluxes integrated over the faces in the coordinates (CDX CDY, CDZ CDY, CDZ CDX), the
       ! densities of the present form through D = VOL DENS (as FVM-HEVE computes them), s a power of two not
       ! smaller than 1 / min( CDZ CDX CDY )
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          ca(k,i,j,ZDIR) = cdx_(i) * cdy_(j)
          ca(k,i,j,XDIR) = cdz_(k) * cdy_(j)
          ca(k,i,j,YDIR) = cdz_(k) * cdx_(i)
          d0u(k,i,j) = dn0p(k,i,j) * vol(k,i,j)
          du (k,i,j) = dnp (k,i,j) * vol(k,i,j)
          d0n(k,i,j) = d0u(k,i,j) * ( 1.0_RP / vol(k,i,j) )
          dn (k,i,j) = du (k,i,j) * ( 1.0_RP / vol(k,i,j) )
       end do
       end do
       end do
       mfn(:,:,:,:) = mfp(:,:,:,:) * ca(:,:,:,:)
       qhn(:,:,:,:) = qhp(:,:,:,:) * ca(:,:,:,:)
       qln(:,:,:,:) = qlp(:,:,:,:) * ca(:,:,:,:)
       vmin = huge(1.0_RP)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          vmin = min( vmin, cdz_(k) * cdy_(j) * cdx_(i) )
       end do
       end do
       end do
       vmin = real( - gmax( - real( vmin, DP ) ), RP )
       ! a power of two (not the intrinsic scale, which the module scale hides)
       s = 2.0_RP**exponent( 1.0_RP / vmin )
       rdn(:) = s
       mpn(:,:,1) = 1.0_RP / s
       mpn(:,:,2) = 1.0_RP

       do l = 1, 2
          vect = l == 2
          call ATMOS_DYN_fvm_fct( anp, pt, dn0p, dnp, qhp, qlp, mfp, rdz_, rdx_, rdy_, gs, mp, PRC_TwoD, DTG(g), vect )
          call ATMOS_DYN_fvm_fct( ann, pt, d0n, dn, qhn, qln, mfn, rdn, rdn, rdn, vol, mpn, PRC_TwoD, DTG(g), vect )
          ! the control: the call with unit coefficients (GSQRT = MAPF = RD* = 1, the densities D): its thresholds
          ! move with the volume of the cell
          call ATMOS_DYN_fvm_fct( anu, pt, d0u, du, qhn, qln, mfn, one, one, one, one3, mp1, PRC_TwoD, DTG(g), vect )
          nface = 0.0_DP
          nlim = 0.0_DP
          nmis = 0.0_DP
          nmisu = 0.0_DP
          do d = 1, 3
             ! the faces that the limiter returns
             ks_ = KS
             ke_ = KE
             is_ = IS
             ie_ = IE
             js_ = JS
             je_ = JE
             select case ( d )
             case ( ZDIR )
                ke_ = KE - 1
             case ( XDIR )
                if ( PRC_TwoD ) cycle
                is_ = IS - 1
             case ( YDIR )
                js_ = JS - 1
             end select
             ! back to the present form
             ann(ks_:ke_,is_:ie_,js_:je_,d) = ann(ks_:ke_,is_:ie_,js_:je_,d) / ca(ks_:ke_,is_:ie_,js_:je_,d)
             anu(ks_:ke_,is_:ie_,js_:je_,d) = anu(ks_:ke_,is_:ie_,js_:je_,d) / ca(ks_:ke_,is_:ie_,js_:je_,d)
             ! the scale: the flux that changes RHOT by its largest value in one step through the cell (the limiter
             ! works on RHOT, whose rounding is relative to RHOT; the difference of the two forms then is that of
             ! the rejected flux at the rounding of RHOT: a weak flow makes it large relative to hi - lo)
             sc = 0.0_DP
             do j = JS, JE
             do i = IS, IE
             do k = KS, KE
                select case ( d )
                case ( ZDIR )
                   sc = max( sc, real( cdz_(k) * gs(k,i,j) / ( mp(i,j,1) * mp(i,j,2) ), DP ) )
                case ( XDIR )
                   sc = max( sc, real( cdx_(i) * gs(k,i,j) / ( mp(i,j,1) * mp(i,j,2) ), DP ) )
                case ( YDIR )
                   sc = max( sc, real( cdy_(j) * gs(k,i,j) / ( mp(i,j,1) * mp(i,j,2) ), DP ) )
                end select
             end do
             end do
             end do
             sc = gmax( sc ) * gmaxabs( pt(KS:KE,IS:IE,JS:JE) ) * gmaxabs( dnp(KS:KE,IS:IE,JS:JE) ) / real( DTG(g), DP )
             vdiff = gmaxabs( ann(ks_:ke_,is_:ie_,js_:je_,d) - anp(ks_:ke_,is_:ie_,js_:je_,d) ) &
                   / ( sc * real( epsilon(1.0_RP), DP ) )
             hl = gmaxabs( qhp(ks_:ke_,is_:ie_,js_:je_,d) - qlp(ks_:ke_,is_:ie_,js_:je_,d) ) / sc
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,1x,A,L1,A,A,A,ES10.3,A,ES10.3)') &
                  'test_atmos_dyn_hevi_massflux: T17 ', &
                  trim(GNAME(g)), trim(FNAME(f)), 'flag_vect=', vect, ' flux ', DNAME(d), &
                  ': max |new - present| / (eps * scale) = ', vdiff, ', max |hi - lo| / scale = ', hl
             call AssertEqual( 'T17 '//trim(GNAME(g))//' '//trim(FNAME(f))//' flux '//DNAME(d)//' new = present', &
                  .true., vdiff <= real( TOL17, DP ) )
             ! the limited faces: the returned (rejected) flux beyond the rounding of hi - lo
             do j = js_, je_
             do i = is_, ie_
             do k = ks_, ke_
                sc = real( LTOL17 * epsilon(1.0_RP) * abs( qhp(k,i,j,d) - qlp(k,i,j,d) ), DP )
                if ( qhp(k,i,j,d) /= qlp(k,i,j,d) ) nface = nface + 1.0_DP
                if ( abs( anp(k,i,j,d) ) > sc ) nlim = nlim + 1.0_DP
                if ( ( abs( anp(k,i,j,d) ) > sc ) .neqv. ( abs( ann(k,i,j,d) ) > sc ) ) nmis = nmis + 1.0_DP
                if ( ( abs( anp(k,i,j,d) ) > sc ) .neqv. ( abs( anu(k,i,j,d) ) > sc ) ) nmisu = nmisu + 1.0_DP
             end do
             end do
             end do
          end do
          nface = gsum( nface )
          nlim  = gsum( nlim )
          nmis  = gsum( nmis )
          nmisu = gsum( nmisu )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,1x,A,L1,A,4(1x,I0),A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T17 ', &
               trim(GNAME(g)), trim(FNAME(f)), 'flag_vect=', vect, &
               ': faces with hi /= lo, limited, limited differently (new, unit coefficients) =', &
               nint(nface), nint(nlim), nint(nmis), nint(nmisu), ', s = ', s
          call AssertEqual( 'T17 '//trim(GNAME(g))//' '//trim(FNAME(f))//' limited and not limited faces', .true., &
               nlim > 0.0_DP .and. nlim < nface )
          call AssertEqual( 'T17 '//trim(GNAME(g))//' '//trim(FNAME(f))//' the same faces limited', .true., nmis == 0.0_DP )
          ! the control: in single precision on the grid of 1 cm with the weak flow, the call with unit coefficients
          ! rejects every anti-diffusive flux (its threshold of the changes, epsilon, is about 1e-6 times the
          ! present one)
          if ( RP /= DP .and. g == 1 .and. f == 1 ) &
          call AssertEqual( 'T17 control: unit coefficients limit other faces', .true., nmisu >= 0.1_DP * nface )
       end do
    end do
    end do

    deallocate( cdz_, cdx_, cdy_, rdz_, rdx_, rdy_, rdn, one, gs, vol, one3, mp, mpn, mp1 )
    deallocate( dn0p, dnp, d0n, dn, d0u, du, pt, mfp, mfn, qhp, qlp, qhn, qln, anp, ann, anu, ca )
  end subroutine test_t17

  !-----------------------------------------------------------------------------
  !> T20-T23: the FCT of the momenta of FVM-HEVE (direct short steps; IBLOCK = IMAX, JBLOCK = JMAX, so that the mass
  !! fluxes mfX, mfY, mfZ of the module cover all the faces after a step)
  subroutine test_t20
    integer :: l, ib_save, jb_save
    logical :: vect
    ib_save = IBLOCK
    jb_save = JBLOCK
    IBLOCK = IMAX
    JBLOCK = JMAX
    do l = 1, 2
       vect = l == 2
       call t20_diff( vect, .false. )
       call t20_bounds( vect, .false. )
       call t20_bounds( vect, .true. )
    end do
    ! T23 with the FCT of RHOT on both sides
    call t20_diff( .true., .true. )
    call t21
    IBLOCK = ib_save
    JBLOCK = jb_save
    call set_fields
  end subroutine test_t20

  !> the stagger direction, the variable index of the state and the name of the momentum m (1: MOMZ, 2: MOMX, 3: MOMY)
  subroutine t20_mom( m, sd, iv, name )
    integer,          intent(in)  :: m
    integer,          intent(out) :: sd, iv
    character(len=4), intent(out) :: name
    select case ( m )
    case ( 1 )
       sd = ZDIR
       iv = 2
       name = 'MOMZ'
    case ( 2 )
       sd = XDIR
       iv = 3
       name = 'MOMX'
    case default
       sd = YDIR
       iv = 4
       name = 'MOMY'
    end select
  end subroutine t20_mom

  !> the offset of the neighbour in the direction d
  subroutine t20_off( d, oz, ox, oy )
    integer, intent(in)  :: d
    integer, intent(out) :: oz, ox, oy
    oz = 0
    ox = 0
    oy = 0
    if ( d == ZDIR ) oz = 1
    if ( d == XDIR ) ox = 1
    if ( d == YDIR ) oy = 1
  end subroutine t20_off

  !> the cells of the momentum m updated by the short step
  logical function t20_upd( m, k, i, j )
    integer, intent(in) :: m, k, i, j
    t20_upd = i >= IS .and. i <= IE .and. j >= JS .and. j <= JE .and. k >= KS .and. k <= KE
    select case ( m )
    case ( 1 )
       t20_upd = t20_upd .and. k <= KE-1
    case ( 2 )
       if ( .not. PRC_TwoD ) t20_upd = t20_upd .and. i <= min(IE,IEH)
    case ( 3 )
       t20_upd = t20_upd .and. j <= min(JE,JEH)
    end select
  end function t20_upd

  !> the velocity of the momentum m of the new variables a (5 variables; the density a(:,:,:,1)) at the points of the
  !! momentum, as scale_atmos_dyn_fvm_velocity computes it (the mass of the cell is the mean of the two D), with the
  !! halos exchanged and the values at i = IA (j = JA) at the lateral boundaries; MOMZ: the ghost level KE is the
  !! level KE-1
  subroutine t20_vel( m, a, phi )
    use scale_atmos_dyn_fvm_metric_massflux, only: DZW_XYW
    integer,  intent(in)  :: m
    real(RP), intent(in)  :: a(KA,IA,JA,5)
    real(RP), intent(out) :: phi(KA,IA,JA)
    integer :: k, i, j
    phi(:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
       select case ( m )
       case ( 1 )
          do k = KS, KE-1
             phi(k,i,j) = a(k,i,j,2) * DZW_XYW(k,i,j) / ( 0.5_RP * ( a(k,i,j,1) + a(k+1,i,j,1) ) )
          end do
          phi(KE,i,j) = phi(KE-1,i,j)
       case ( 2 )
          do k = KS, KE
             if ( PRC_TwoD ) then
                phi(k,i,j) = ( a(k,i,j,3) * RAREAX_UYZ(k,i,j) ) / ( a(k,i,j,1) * RVOL_XYZ(k,i,j) )
             else if ( i < IA ) then
                phi(k,i,j) = a(k,i,j,3) * ( FDX(i) * ( 1.0_RP / mapf(i,j,1,I_UY) ) ) &
                           / ( 0.5_RP * ( a(k,i,j,1) + a(k,i+1,j,1) ) )
             end if
          end do
       case default
          do k = KS, KE
             if ( j < JA ) then
                phi(k,i,j) = a(k,i,j,4) * ( FDY(j) * ( 1.0_RP / mapf(i,j,2,I_XV) ) ) &
                           / ( 0.5_RP * ( a(k,i,j,1) + a(k,i,j+1,1) ) )
             end if
          end do
       end select
    end do
    end do
    if ( m == 2 .and. .not. PRC_TwoD ) then
       call COMM_vars8( phi, 1 )
       call COMM_wait ( phi, 1, .false. )
       if ( BND_E ) then
          do j = 1, JA
          do k = KS, KE
             phi(k,IA,j) = ( a(k,IA,j,3) * RAREAX_UYZ(k,IA,j) ) / ( a(k,IA,j,1) * RVOL_XYZ(k,IA,j) )
          end do
          end do
       end if
    else if ( m == 3 ) then
       call COMM_vars8( phi, 1 )
       call COMM_wait ( phi, 1, .false. )
       if ( BND_N ) then
          do i = 1, IA
          do k = KS, KE
             phi(k,i,JA) = ( a(k,i,JA,4) * RAREAY_XVZ(k,i,JA) ) / ( a(k,i,JA,1) * RVOL_XYZ(k,i,JA) )
          end do
          end do
       end if
    end if
  end subroutine t20_vel

  !> the oracle of the FCT of the momentum m from the definitions (plain loops): the masses of the cells M0, M (the
  !! means of the two D of d0, dn), the mass fluxes of the faces of the cells mm (the means of those of mf, the mass
  !! fluxes of the continuity equation) and the upwind low-order fluxes ql of phi; then ATMOS_DYN_fvm_fct is called
  !! with the arguments of the code (the high-order fluxes qh given) and the limited correction of the updated cells
  !! is returned (dmom = dts c div(anti)); philo: the low-order values (with the resets of the limiter: the halos at the
  !! lateral boundaries, the held faces and the ghost level keep phi).
  !! ctl: 0 the oracle; the controls (the oracle must be sensitive to them): 2 the densities of the cells at XYZ
  !! instead of the means, 3 the mass flux of the next face (control 1, the velocity of the stage, is given as phi)
  subroutine t20_oracle( m, vect, ctl, phi, d0, dn, mf, qh_in, dmom, philo, sgl, nbnd )
    use scale_atmos_dyn_fvm_fct, only: ATMOS_DYN_fvm_fct
    use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYW, RVOL_UYZ, RVOL_XVZ, RVOL_XYW, MF_CDX
    integer,  intent(in)  :: m, ctl
    logical,  intent(in)  :: vect
    real(RP), intent(in)  :: phi(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA), mf(KA,IA,JA,3), qh_in(KA,IA,JA,3)
    real(RP), intent(out) :: dmom(KA,IA,JA), philo(KA,IA,JA)
    real(RP), intent(out), optional :: sgl ! the factor s
    real(DP), intent(out), optional :: nbnd(3) ! MOMZ: the boundary faces with hi /= lo, partly kept, limited
    real(RP), allocatable :: m0(:,:,:), mn(:,:,:), mm(:,:,:,:), ql(:,:,:,:), qh(:,:,:,:), an(:,:,:,:)
    real(RP), allocatable :: vv(:,:,:), rv(:,:,:), d0r(:,:,:), dnr(:,:,:), rds(:), mps(:,:,:)
    real(RP) :: s, vmin, cf, a, b, dv
    integer  :: sd, iv, k, i, j, d, oz, ox, oy, ez, ex, ey, ke_
    character(len=4) :: name
    logical :: twod_x

    allocate( m0(KA,IA,JA), mn(KA,IA,JA), mm(KA,IA,JA,3), ql(KA,IA,JA,3), qh(KA,IA,JA,3), an(KA,IA,JA,3) )
    allocate( vv(KA,IA,JA), rv(KA,IA,JA), d0r(KA,IA,JA), dnr(KA,IA,JA), rds(max(KA,IA,JA)), mps(IA,JA,2) )
    call t20_mom( m, sd, iv, name )
    call t20_off( sd, ez, ex, ey )
    twod_x = PRC_TwoD .and. sd == XDIR
    if ( twod_x ) ex = 0

    ! the masses of the cells (positive outside the cells, which the limiter does not read)
    m0(:,:,:) = 1.0_RP
    mn(:,:,:) = 1.0_RP
    ke_ = KE
    if ( sd == ZDIR ) ke_ = KE - 1
    do j = 1, JA-ey
    do i = 1, IA-ex
    do k = KS, ke_
       if ( ctl == 2 ) then
          m0(k,i,j) = d0(k,i,j)
          mn(k,i,j) = dn(k,i,j)
       else
          m0(k,i,j) = 0.5_RP * ( d0(k,i,j) + d0(k+ez,i+ex,j+ey) )
          mn(k,i,j) = 0.5_RP * ( dn(k,i,j) + dn(k+ez,i+ex,j+ey) )
       end if
    end do
    end do
    end do
    ! the volumes of the cells, and the ghost level of MOMZ (only positive)
    select case ( sd )
    case ( ZDIR )
       vv(:,:,:) = VOL_XYW(:,:,:)
       rv(:,:,:) = RVOL_XYW(:,:,:)
       m0(KE,:,:) = m0(KE-1,:,:)
       mn(KE,:,:) = m0(KE-1,:,:)
    case ( XDIR )
       vv(:,:,:) = VOL_UYZ(:,:,:)
       rv(:,:,:) = RVOL_UYZ(:,:,:)
    case default
       vv(:,:,:) = VOL_XVZ(:,:,:)
       rv(:,:,:) = RVOL_XVZ(:,:,:)
    end select
    d0r(:,:,:) = m0(:,:,:) * rv(:,:,:)
    dnr(:,:,:) = mn(:,:,:) * rv(:,:,:)

    ! the mass fluxes of the faces of the cells (the face d above the cell): the mean of the two faces of the cells at
    ! XYZ that it spans
    mm(:,:,:,:) = 0.0_RP
    do d = 1, 3
       if ( d == XDIR .and. PRC_TwoD ) cycle
       call t20_off( d, oz, ox, oy )
       if ( d /= sd ) then
          oz = ez
          ox = ex
          oy = ey
       end if
       do j = 1, JA-oy
       do i = 1, IA-ox
       do k = KS-1, KE
          if ( k+oz > KA ) cycle
          if ( twod_x .and. d /= sd ) then
             mm(k,i,j,d) = mf(k,i,j,d)
          else
             mm(k,i,j,d) = 0.5_RP * ( mf(k,i,j,d) + mf(k+oz,i+ox,j+oy,d) )
          end if
       end do
       end do
       end do
       if ( sd == ZDIR .and. d /= ZDIR ) mm(KE,:,:,d) = 0.0_RP
       ! MOMZ with KMAX < 3: no flux through its faces in z (the two half fluxes of its single level cancel in the
       ! mass of the cell)
       if ( sd == ZDIR .and. d == ZDIR .and. KE - KS < 2 ) mm(:,:,:,d) = 0.0_RP
       if ( sd /= ZDIR .and. d == ZDIR ) then
          mm(KS-1,:,:,d) = 0.0_RP
          mm(KE  ,:,:,d) = 0.0_RP
       end if
    end do
    if ( ctl == 3 ) then
       ! the control: the mass flux of the next face
       do d = 1, 3
          call t20_off( d, oz, ox, oy )
          mm(KS-1:KE-oz,1:IA-ox,1:JA-oy,d) = mm(KS-1+oz:KE,1+ox:IA,1+oy:JA,d)
       end do
    end if

    ! the low-order fluxes: upwind by the sign of mm; MOMZ: the own value at the faces KS and KE, none for KMAX < 3
    ql(:,:,:,:) = 0.0_RP
    do d = 1, 3
       if ( d == XDIR .and. PRC_TwoD ) cycle
       call t20_off( d, oz, ox, oy )
       do j = 1, JA-oy
       do i = 1, IA-ox
       do k = KS-1, KE-oz
          if ( sd == ZDIR .and. d == ZDIR ) then
             if ( KE - KS < 2 ) cycle
             if ( k == KS-1 ) then
                ql(k,i,j,d) = mm(k,i,j,d) * phi(KS,i,j)
                cycle
             else if ( k == KE-1 ) then
                ql(k,i,j,d) = mm(k,i,j,d) * phi(KE-1,i,j)
                cycle
             end if
          end if
          if ( k < KS ) cycle
          if ( sd == ZDIR .and. k == KE ) cycle
          if ( mm(k,i,j,d) >= 0.0_RP ) then
             ql(k,i,j,d) = mm(k,i,j,d) * phi(k,i,j)
          else
             ql(k,i,j,d) = mm(k,i,j,d) * phi(k+oz,i+ox,j+oy)
          end if
       end do
       end do
       end do
    end do

    ! the high-order fluxes; MOMZ: the faces KS and KE are limited by the limiter (stagger = ZDIR)
    qh(:,:,:,:) = qh_in(:,:,:,:)

    ! the factor s (as the setup of FVM-HEVE)
    vmin = real( - gmax( - real( minval( CAREAX_ZY(KS:KE,JS:JE) ) * minval( MF_CDX(IS:IE) ), DP ) ), RP )
    s = 2.0_RP**exponent( 1.0_RP / vmin )
    if ( present(sgl) ) sgl = s
    rds(:) = s
    mps(:,:,1) = 1.0_RP / s
    mps(:,:,2) = 1.0_RP

    ! the weights along the stream with FLAG_FCT_ALONG_STREAM (vect)
    call ATMOS_DYN_fvm_fct( an, phi, d0r, dnr, qh, ql, mm, rds, rds, rds, vv, mps, PRC_TwoD, dts, vect, stagger=sd )
    ! MOMZ: the boundary faces KS-1 and KE-1 are limited, not of the low order: the faces with hi /= lo, those of
    ! which a part is kept (the rejected flux smaller than hi - lo beyond 1e-3 of it) and those limited (some part
    ! rejected beyond the rounding)
    if ( sd == ZDIR .and. present(nbnd) ) then
       nbnd(:) = 0.0_DP
       do j = JS, JE
       do i = IS, IE
       do k = KS-1, KE-1, max( KE-KS, 1 )
          a = qh(k,i,j,ZDIR) - ql(k,i,j,ZDIR)
          if ( a == 0.0_RP ) cycle
          nbnd(1) = nbnd(1) + 1.0_DP
          if ( abs( an(k,i,j,ZDIR) ) < ( 1.0_RP - 1.0E-3_RP ) * abs( a ) ) nbnd(2) = nbnd(2) + 1.0_DP
          if ( abs( an(k,i,j,ZDIR) ) > 1.0E3_RP * epsilon(1.0_RP) * abs( a ) ) nbnd(3) = nbnd(3) + 1.0_DP
       end do
       end do
       end do
    end if

    ! the correction of the updated cells
    dmom(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       if ( .not. t20_upd( m, k, i, j ) ) cycle
       select case ( sd )
       case ( ZDIR )
          cf = AREAZJ_XY(i,j) * RVOL_XYW(k,i,j)
       case ( XDIR )
          if ( PRC_TwoD ) then
             cf = AREAX_UYZ(k,i,j) * RVOL_UYZ(k,i,j)
          else
             cf = mapf(i,j,1,I_UY) * RFDX(i)
          end if
       case default
          cf = mapf(i,j,2,I_XV) * RFDY(j)
       end select
       dv = an(k,i,j,ZDIR) - an(k-1,i,j,ZDIR) + an(k,i,j,YDIR) - an(k,i,j-1,YDIR)
       if ( .not. PRC_TwoD ) dv = dv + an(k,i,j,XDIR) - an(k,i-1,j,XDIR)
       dmom(k,i,j) = dts * dv * cf
    end do
    end do
    end do

    ! the low-order values (on the cells whose faces are all computed)
    philo(:,:,:) = phi(:,:,:)
    do j = 2, JA-1
    do i = merge( 1, 2, PRC_TwoD ), merge( 1, IA-1, PRC_TwoD )
    do k = KS, ke_
       a = ql(k,i,j,ZDIR) - ql(k-1,i,j,ZDIR) + ql(k,i,j,YDIR) - ql(k,i,j-1,YDIR)
       if ( .not. PRC_TwoD ) a = a + ql(k,i,j,XDIR) - ql(k,i-1,j,XDIR)
       b = ( phi(k,i,j) * m0(k,i,j) - dts * a ) / mn(k,i,j)
       philo(k,i,j) = b
    end do
    end do
    end do
    ! the resets of the limiter
    if ( BND_W ) philo(:,1:IS-1,:) = phi(:,1:IS-1,:)
    if ( BND_E ) philo(:,IE+1:IA,:) = phi(:,IE+1:IA,:)
    if ( BND_S ) philo(:,:,1:JS-1) = phi(:,:,1:JS-1)
    if ( BND_N ) philo(:,:,JE+1:JA) = phi(:,:,JE+1:JA)
    if ( sd == XDIR .and. BND_E ) philo(:,IE,:) = phi(:,IE,:)
    if ( sd == YDIR .and. BND_N ) philo(:,:,JE) = phi(:,:,JE)

    deallocate( m0, mn, mm, ql, qh, an, vv, rv, d0r, dnr, rds, mps )
  end subroutine t20_oracle

  !> the high-order fluxes of the momentum m of the short step from the public routines, with the mass fluxes mfX, mfY,
  !! mfZ and the velocities vel of the stage (as the step computes them; one block), and num_diff nd in the form of the
  !! scheme
  subroutine t20_qhi( m, vel, mfx_, mfy_, mfz_, nd, qh )
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxMFZ_XYW, ATMOS_DYN_FVM_fluxMFX_XYW, ATMOS_DYN_FVM_fluxMFY_XYW, &
       ATMOS_DYN_FVM_fluxMFZ_UYZ, ATMOS_DYN_FVM_fluxMFX_UYZ, ATMOS_DYN_FVM_fluxMFY_UYZ, &
       ATMOS_DYN_FVM_fluxMFZ_XVZ, ATMOS_DYN_FVM_fluxMFX_XVZ, ATMOS_DYN_FVM_fluxMFY_XVZ
    integer,  intent(in)  :: m
    real(RP), intent(in)  :: vel(KA,IA,JA), mfx_(KA,IA,JA), mfy_(KA,IA,JA), mfz_(KA,IA,JA), nd(KA,IA,JA,5,3)
    real(RP), intent(out) :: qh(KA,IA,JA,3)
    qh(:,:,:,:) = 0.0_RP
    ! the flux routines run their kernels asynchronously and do not wait before the end of their data regions: the
    ! arguments are put on the device here, and the fluxes copied back after the wait
    !$acc data copy(qh) copyin(vel, mfx_, mfy_, mfz_, nd)
    select case ( m )
    case ( 1 )
       call ATMOS_DYN_FVM_fluxMFZ_XYW( qh(:,:,:,ZDIR), mfz_, vel, nd(:,:,:,I_MOMZ,ZDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       if ( .not. PRC_TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYW( qh(:,:,:,XDIR), mfx_, vel, nd(:,:,:,I_MOMZ,XDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_FVM_fluxMFY_XYW( qh(:,:,:,YDIR), mfy_, vel, nd(:,:,:,I_MOMZ,YDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
    case ( 2 )
       call ATMOS_DYN_FVM_fluxMFZ_UYZ( qh(:,:,:,ZDIR), mfz_, vel, nd(:,:,:,I_MOMX,ZDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       if ( .not. PRC_TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_UYZ( qh(:,:,:,XDIR), mfx_, vel, nd(:,:,:,I_MOMX,XDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_FVM_fluxMFY_UYZ( qh(:,:,:,YDIR), mfy_, vel, nd(:,:,:,I_MOMX,YDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
    case default
       call ATMOS_DYN_FVM_fluxMFZ_XVZ( qh(:,:,:,ZDIR), mfz_, vel, nd(:,:,:,I_MOMY,ZDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       if ( .not. PRC_TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XVZ( qh(:,:,:,XDIR), mfx_, vel, nd(:,:,:,I_MOMY,XDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_FVM_fluxMFY_XVZ( qh(:,:,:,YDIR), mfy_, vel, nd(:,:,:,I_MOMY,YDIR), CDZ, PRC_TwoD, IS, IE, JS, JE )
    end select
    !$acc wait
    !$acc end data
  end subroutine t20_qhi

  !> T20(d) the differential oracle (with its controls), T22 the coefficient of the correction (periodic layouts) and
  !! T23 the other variables: the fields of set_fields with the velocities with jumps (set_jumps), full metric, map
  !! factors, num_diff, a direct short step with and without FLAG_FCT_MOMENTUM (state0 /= state: the update is from
  !! the beginning of the step, the fluxes from the stage). fct_t: FLAG_FCT_T in both runs (only T23 then)
  subroutine t20_diff( vect, fct_t )
    use scale_atmos_dyn_fvm_velocity, only: mfX, mfY, mfZ
    logical, intent(in) :: vect, fct_t
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), rkn_n(:,:,:,:), rkn_f(:,:,:,:), mfl_n(:,:,:,:)
    real(RP), allocatable :: mfl_f(:,:,:,:), tfl_n(:,:,:,:), velst(:,:,:,:), mfs(:,:,:,:), s0n(:,:,:,:), nd(:,:,:,:,:)
    real(RP), allocatable :: phi(:,:,:), qh(:,:,:,:), dmom(:,:,:), philo(:,:,:), sn(:,:,:,:), rkn_v(:,:,:,:)
    character(len=4) :: name
    character(len=H_MID) :: label
    real(DP) :: sc, dmax, nbad, ncell, tot(2), totp, nb(3)
    integer  :: m, sd, iv, k, i, j, ctl, nctl
    logical  :: ok

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), rkn_n(KA,IA,JA,5), rkn_f(KA,IA,JA,5) )
    allocate( mfl_n(KA,IA,JA,3), mfl_f(KA,IA,JA,3), tfl_n(KA,IA,JA,3), velst(KA,IA,JA,3), mfs(KA,IA,JA,3) )
    allocate( s0n(KA,IA,JA,5), sn(KA,IA,JA,5), nd(KA,IA,JA,5,3), phi(KA,IA,JA), qh(KA,IA,JA,3), dmom(KA,IA,JA) )
    allocate( philo(KA,IA,JA), rkn_v(KA,IA,JA,5) )
    call set_fields
    call set_jumps
    write(label,'(A,L1,A,L1)') 'flag_vect=', vect, ' FCT_T=', fct_t

    call setup_dyn( 'FVM-HEVE', 'RK4' )
    ! without the flag: the velocities of the stage and the mass fluxes of the module are those of the step
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp_coef, fct_t_=fct_t, fct_m_=.false., vect_=vect, rkn_=rkn_n, mflxn_=mfl_n )
    ! the velocities and the mass fluxes of the module are computed on the device
    !$acc update host(VELX, VELY, VELZ, mfX, mfY, mfZ)
    tfl_n(:,:,:,:) = tflx(:,:,:,:)
    velst(:,:,:,1) = VELZ(:,:,:)
    velst(:,:,:,2) = VELX(:,:,:)
    velst(:,:,:,3) = VELY(:,:,:)
    mfs(:,:,:,ZDIR) = mfZ(:,:,:)
    mfs(:,:,:,XDIR) = mfX(:,:,:)
    mfs(:,:,:,YDIR) = mfY(:,:,:)
    ! with the flag
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp_coef, fct_t_=fct_t, fct_m_=.true., vect_=vect, rkn_=rkn_f, mflxn_=mfl_f )
    if ( vect .and. ( .not. fct_t ) ) then
       ! the FCT of the momenta follows FLAG_FCT_ALONG_STREAM (issue #3889): the result differs without it
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef, fct_m_=.true., vect_=.false., rkn_=rkn_v )
       ! the updated cells of the momenta (the others are not written by the short step, undefined in OpenACC
       ! builds)
       ok = .true.
       do m = 1, 3
          call t20_mom( m, sd, iv, name )
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( t20_upd( m, k, i, j ) ) ok = ok .and. rkn_v(k,i,j,iv) == rkn_f(k,i,j,iv)
          end do
          end do
          end do
       end do
       ok = nint( gmax( merge( 0.0_DP, 1.0_DP, ok ) ) ) == 0
       if ( PRC_myrank == 0 ) write(*,'(1x,A,L1)') &
            'test_atmos_dyn_hevi_massflux: T20(f) the momenta with and without FLAG_FCT_ALONG_STREAM the same: ', ok
       call AssertEqual( 'T20(f) the FCT of the momenta follows FLAG_FCT_ALONG_STREAM', .false., ok )
    end if

    ! T23: the other variables do not depend on the FCT of the momenta
    if ( fct_t ) then
       ! the FCT of RHOT exchanges the mass fluxes and the density in both runs: the whole arrays of the mass
       ! fluxes and the levels KS to KE of the density; RHOT and the fluxes of RHOT on the inner cells and faces
       ! (the others are not written by the short step, undefined in OpenACC builds)
       ok = all( rkn_f(KS:KE,:,:,1) == rkn_n(KS:KE,:,:,1) ) &
            .and. all( rkn_f(KS:KE,IS:IE,JS:JE,5) == rkn_n(KS:KE,IS:IE,JS:JE,5) ) &
            .and. all( mfl_f(:,:,:,:) == mfl_n(:,:,:,:) ) &
            .and. all( tflx(KS:KE,IS:IE,JS:JE,:) == tfl_n(KS:KE,IS:IE,JS:JE,:) )
    else
       ! the inner cells and faces, and the held faces (the halos are exchanged with the flag only)
       ok = all( rkn_f(KS:KE,IS:IE,JS:JE,1) == rkn_n(KS:KE,IS:IE,JS:JE,1) ) &
            .and. all( rkn_f(KS:KE,IS:IE,JS:JE,5) == rkn_n(KS:KE,IS:IE,JS:JE,5) ) &
            .and. all( mfl_f(KS-1:KE,IS:IE,JS:JE,ZDIR) == mfl_n(KS-1:KE,IS:IE,JS:JE,ZDIR) ) &
            .and. all( mfl_f(KS:KE,IS-merge(1,0,BND_W):IE,JS:JE,XDIR) == mfl_n(KS:KE,IS-merge(1,0,BND_W):IE,JS:JE,XDIR) ) &
            .and. all( mfl_f(KS:KE,IS:IE,JS-merge(1,0,BND_S):JE,YDIR) == mfl_n(KS:KE,IS:IE,JS-merge(1,0,BND_S):JE,YDIR) ) &
            .and. all( tflx(KS:KE,IS:IE,JS:JE,:) == tfl_n(KS:KE,IS:IE,JS:JE,:) )
    end if
    ok = nint( gmax( merge( 0.0_DP, 1.0_DP, ok ) ) ) == 0
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,L1)') 'test_atmos_dyn_hevi_massflux: T23 ', trim(label), &
         ': DENS, RHOT, the mass fluxes and the fluxes of RHOT independent of FLAG_FCT_MOMENTUM: ', ok
    call AssertEqual( 'T23 '//trim(label)//' the other variables', .true., ok )
    if ( fct_t ) then
       call ATMOS_DYN_finalize
       deallocate( rk, mflx, tflx, rkn_n, rkn_f, mfl_n, mfl_f, tfl_n, velst, mfs, s0n, sn, nd, phi, qh, dmom, philo, rkn_v )
       call set_fields
       return
    end if

    ! T20(d): the new variables of the beginning of the step and num_diff of the scheme
    call ATMOS_DYN_FVM_massflux_to_nv( s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
         state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), state0(:,:,:,5) )
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    call numdiff_to_area( nd )
    do m = 1, 3
       call t20_mom( m, sd, iv, name )
       call AssertEqual( 'T20(d) '//name//' '//trim(label)//' finite', .true., all_finite( rkn_f(KS:KE,IS:IE,JS:JE,iv) ) )
       call t20_qhi( m, velst(:,:,:,m), mfs(:,:,:,XDIR), mfs(:,:,:,YDIR), mfs(:,:,:,ZDIR), nd, qh )
       sc = gmaxabs( s0n(KS:KE,IS:IE,JS:JE,iv) )
       nctl = 3
       do ctl = 0, nctl
          if ( ctl == 1 ) then
             ! the control: the velocity of the stage as phi
             phi(:,:,:) = velst(:,:,:,m)
             if ( m == 1 ) phi(KE,:,:) = phi(KE-1,:,:)
          else
             call t20_vel( m, s0n, phi )
          end if
          call t20_oracle( m, vect, ctl, phi, s0n(:,:,:,1), rkn_f(:,:,:,1), mfl_f, qh, dmom, philo, nbnd=nb )
          if ( ctl == 0 .and. m == 1 ) then
             ! the boundary faces of MOMZ are limited with the factors of their cells, not of the low order: some
             ! keep a part of the anti-diffusive flux and some are limited (with KMAX < 3 the fluxes of MOMZ in z
             ! are zero)
             nb(1) = gsum( nb(1) )
             nb(2) = gsum( nb(2) )
             nb(3) = gsum( nb(3) )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,3(1x,I0))') 'test_atmos_dyn_hevi_massflux: T20(d) MOMZ ', &
                  trim(label), ': the boundary faces with hi /= lo, partly kept, limited =', nint(nb(:))
             if ( KMAX >= 3 ) &
             call AssertEqual( 'T20(d) MOMZ '//trim(label)//' the boundary faces limited, not of the low order', .true., &
                  nb(2) >= 0.5_DP * nb(1) .and. nb(3) > 0.0_DP .and. nb(1) > 0.0_DP )
          end if
          dmax = 0.0_DP
          nbad = 0.0_DP
          ncell = 0.0_DP
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( .not. t20_upd( m, k, i, j ) ) cycle
             ncell = ncell + 1.0_DP
             tot(1) = abs( real( rkn_f(k,i,j,iv), DP ) - real( rkn_n(k,i,j,iv), DP ) - real( dmom(k,i,j), DP ) ) &
                    / ( sc * real( epsilon(1.0_RP), DP ) )
             if ( .not. ( tot(1) <= huge(1.0_DP) ) ) tot(1) = huge(1.0_DP)
             dmax = max( dmax, tot(1) )
             if ( tot(1) > T20TOL ) nbad = nbad + 1.0_DP
          end do
          end do
          end do
          dmax = gmax( dmax )
          nbad = gsum( nbad )
          ncell = gsum( ncell )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,I0,A,ES10.3,A,F7.4)') 'test_atmos_dyn_hevi_massflux: T20(d) ', &
               name, trim(label), ' control ', ctl, ': max |X(FCT) - X - oracle| / (eps * scale) = ', dmax, &
               ', fraction beyond the tolerance = ', nbad / max( ncell, 1.0_DP )
          if ( ctl == 0 ) then
             call AssertEqual( 'T20(d) '//name//' '//trim(label)//' the oracle', .true., dmax <= real(T20TOL,DP) )
          else
             ! the oracle is sensitive to what it pins (MOMZ and the controls whose quantity it does not read: none
             ! asserted where the measured fraction is zero by construction)
             if ( t20_ctl_applies( m, ctl ) ) &
             call AssertEqual( 'T20(d) control '//name//' '//trim(label), .true., nbad >= T20CF * ncell )
          end if
       end do

       ! T22 (periodic layouts): the totals of the momenta P = X / c with and without the FCT, against the
       ! limited fluxes of the boundary faces of MOMZ in the oracle (MOMZ) and zero otherwise
       if ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) then
          call t20_vel( m, s0n, phi )
          call t20_oracle( m, vect, 0, phi, s0n(:,:,:,1), rkn_f(:,:,:,1), mfl_f, qh, dmom, philo )
          tot(:) = 0.0_DP
          totp = 0.0_DP
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( .not. t20_upd( m, k, i, j ) ) cycle
             tot(1) = tot(1) + ( real( rkn_f(k,i,j,iv), DP ) - real( rkn_n(k,i,j,iv), DP ) ) / t20_coef( m, k, i, j )
             tot(2) = tot(2) + real( dmom(k,i,j), DP ) / t20_coef( m, k, i, j )
             totp = max( totp, abs( real( rkn_f(k,i,j,iv), DP ) / t20_coef( m, k, i, j ) ) )
          end do
          end do
          end do
          tot(1) = gsum( tot(1) )
          tot(2) = gsum( tot(2) )
          totp = gmax( totp )
          ! MOMZ: the oracle carries the limited fluxes of the boundary faces (the only ones that do not cancel in
          ! the column); the others: zero (flux form)
          if ( m /= 1 ) tot(2) = 0.0_DP
          dmax = abs( tot(1) - tot(2) ) / ( totp * real( epsilon(1.0_RP), DP ) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T22 ', name, &
               trim(label), ': |change of the total - expected| / (eps * max|P|) = ', dmax, ', the change of the total ', &
               tot(1)
          call AssertEqual( 'T22 '//name//' '//trim(label), .true., dmax <= 1.0E3_DP )
       end if
    end do

    call ATMOS_DYN_finalize
    deallocate( rk, mflx, tflx, rkn_n, rkn_f, mfl_n, mfl_f, tfl_n, velst, mfs, s0n, sn, nd, phi, qh, dmom, philo, rkn_v )
    call set_fields
  end subroutine t20_diff

  !> the coefficient of the correction of the momentum m (the coefficient of the advection of its update)
  real(DP) function t20_coef( m, k, i, j )
    use scale_atmos_dyn_fvm_metric_massflux, only: RVOL_UYZ, RVOL_XYW
    integer, intent(in) :: m, k, i, j
    select case ( m )
    case ( 1 )
       t20_coef = real( AREAZJ_XY(i,j) * RVOL_XYW(k,i,j), DP )
    case ( 2 )
       if ( PRC_TwoD ) then
          t20_coef = real( AREAX_UYZ(k,i,j) * RVOL_UYZ(k,i,j), DP )
       else
          t20_coef = real( mapf(i,j,1,I_UY) * RFDX(i), DP )
       end if
    case default
       t20_coef = real( mapf(i,j,2,I_XV) * RFDY(j), DP )
    end select
  end function t20_coef

  !> whether the control ctl of T20(d) changes the oracle of the momentum m by construction: not the density of the
  !! cell (2) for MOMX in 2-D, whose cell is that of DENS
  logical function t20_ctl_applies( m, ctl )
    integer, intent(in) :: m, ctl
    t20_ctl_applies = .not. ( ctl == 2 .and. m == 2 .and. PRC_TwoD )
  end function t20_ctl_applies

  !> T20(a)(b)(c), and (e) with dens_t: the bounds of the velocities with the advection only (no pressure gradient,
  !! buoyancy, Coriolis force, metric terms of the map factors (uniform, 1.25 and 0.8), divergence and Rayleigh dampings
  !! or tendencies; the full metric J13G, J23G, num_diff of all the variables), the velocities with jumps, a density
  !! of the beginning of the step that varies by 5 %; dens_t: a tendency of the density of a few 1e-3 of D per step
  subroutine t20_bounds( vect, dens_t )
    logical, intent(in) :: vect, dens_t
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), rkn_n(:,:,:,:), rkn_f(:,:,:,:), rkn_l(:,:,:,:)
    real(RP), allocatable :: mfl_f(:,:,:,:), s0n(:,:,:,:), sn(:,:,:,:), nd(:,:,:,:,:), phi(:,:,:), phis(:,:,:)
    real(RP), allocatable :: qh(:,:,:,:), dmom(:,:,:), philo(:,:,:), philo2(:,:,:), uf(:,:,:), un(:,:,:), ul(:,:,:)
    real(RP), allocatable :: mfz(:,:,:,:), velst(:,:,:,:)
    character(len=4) :: name
    character(len=H_MID) :: label
    real(RP) :: lo, hi, lo0, hi0, tol, u
    real(DP) :: nv(8), ncell
    integer  :: m, sd, iv, k, i, j, k1, k2, i1, i2, j1, j2, ke_, kk, ii, jj, n
    logical  :: inside

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), rkn_n(KA,IA,JA,5), rkn_f(KA,IA,JA,5) )
    allocate( rkn_l(KA,IA,JA,5), mfl_f(KA,IA,JA,3), s0n(KA,IA,JA,5), sn(KA,IA,JA,5), nd(KA,IA,JA,5,3) )
    allocate( phi(KA,IA,JA), phis(KA,IA,JA), qh(KA,IA,JA,3), dmom(KA,IA,JA), philo(KA,IA,JA), philo2(KA,IA,JA) )
    allocate( uf(KA,IA,JA), un(KA,IA,JA), ul(KA,IA,JA), mfz(KA,IA,JA,3), velst(KA,IA,JA,3) )
    write(label,'(A,L1,A,L1)') 'flag_vect=', vect, ' DENS_t=', dens_t

    call t20_bounds_fields( dens_t )
    ! the low-order run: UD1 without the FCT
    call setup_dyn( 'FVM-HEVE', 'RK4', ftype_='UD1' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, 0.0_RP, rkn_=rkn_l )
    call ATMOS_DYN_finalize

    call setup_dyn( 'FVM-HEVE', 'RK4' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, 0.0_RP, fct_m_=.false., vect_=vect, rkn_=rkn_n )
    ! the velocities of the module are computed on the device
    !$acc update host(VELX, VELY, VELZ)
    velst(:,:,:,1) = VELZ(:,:,:)
    velst(:,:,:,2) = VELX(:,:,:)
    velst(:,:,:,3) = VELY(:,:,:)
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, 0.0_RP, fct_m_=.true., vect_=vect, rkn_=rkn_f, mflxn_=mfl_f )
    call ATMOS_DYN_FVM_massflux_to_nv( s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
         state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), state0(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
         state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5) )
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    call numdiff_to_area( nd )
    ! the density of the low-order and the no-FCT runs (DENS_RK does not depend on the flag; with its halos)
    rkn_n(:,:,:,1) = rkn_f(:,:,:,1)
    rkn_l(:,:,:,1) = rkn_f(:,:,:,1)
    qh(:,:,:,:) = 0.0_RP

    do m = 1, 3
       call t20_mom( m, sd, iv, name )
       ke_ = KE
       if ( m == 1 ) ke_ = KE - 1
       call AssertEqual( 'T20(b) '//name//' '//trim(label)//' finite', .true., all_finite( rkn_f(KS:KE,IS:IE,JS:JE,iv) ) )
       call t20_vel( m, s0n, phi )
       call t20_oracle( m, vect, 0, phi, s0n(:,:,:,1), rkn_f(:,:,:,1), mfl_f, qh, dmom, philo )
       ! the velocities of the results (the same expressions with the updated density)
       call t20_vel( m, rkn_f, uf )
       call t20_vel( m, rkn_n, un )
       call t20_vel( m, rkn_l, ul )
       tol = T20TOL * epsilon(1.0_RP) * real( gmaxabs( phi(KS:ke_,IS:IE,JS:JE) ), RP )
       nv(:) = 0.0_DP
       ncell = 0.0_DP
       do j = JS, JE
       do i = IS, IE
       do k = KS, ke_
          if ( .not. t20_upd( m, k, i, j ) ) cycle
          ncell = ncell + 1.0_DP
          ! (a) the low-order value within the range of phi of the cell and its face neighbours
          lo0 = phi(k,i,j)
          hi0 = phi(k,i,j)
          do n = 1, 6
             kk = k
             ii = i
             jj = j
             select case ( n )
             case ( 1 )
                kk = k - 1
             case ( 2 )
                kk = k + 1
             case ( 3 )
                ii = i - 1
             case ( 4 )
                ii = i + 1
             case ( 5 )
                jj = j - 1
             case ( 6 )
                jj = j + 1
             end select
             if ( kk < KS .or. kk > ke_ ) cycle
             if ( PRC_TwoD .and. ii /= i ) cycle
             lo0 = min( lo0, phi(kk,ii,jj) )
             hi0 = max( hi0, phi(kk,ii,jj) )
          end do
          if ( .not. ( lo0 - tol <= philo(k,i,j) .and. philo(k,i,j) <= hi0 + tol ) ) nv(1) = nv(1) + 1.0_DP
          ! (b) the result within the range of phi and the low-order values over the cell and its neighbours
          k1 = max( k-1, KS )
          k2 = min( k+1, ke_ )
          i1 = i - 1
          i2 = i + 1
          if ( PRC_TwoD ) then
             i1 = i
             i2 = i
          end if
          j1 = j - 1
          j2 = j + 1
          lo = min( minval( phi(k1:k2,i1:i2,j1:j2) ), minval( philo(k1:k2,i1:i2,j1:j2) ) )
          hi = max( maxval( phi(k1:k2,i1:i2,j1:j2) ), maxval( philo(k1:k2,i1:i2,j1:j2) ) )
          inside = lo - tol <= uf(k,i,j) .and. uf(k,i,j) <= hi + tol
          if ( .not. inside ) nv(2) = nv(2) + 1.0_DP
          ! (c1) without the FCT
          if ( .not. ( lo - tol <= un(k,i,j) .and. un(k,i,j) <= hi + tol ) ) nv(3) = nv(3) + 1.0_DP
          ! (c3) the limiter is active and does not reject everything
          if ( .not. ( abs( uf(k,i,j) - un(k,i,j) ) <= tol ) ) nv(4) = nv(4) + 1.0_DP
          if ( .not. ( abs( uf(k,i,j) - ul(k,i,j) ) <= tol ) ) nv(5) = nv(5) + 1.0_DP
          ! (e) printed: outside the range of phi alone
          lo0 = minval( phi(k1:k2,i1:i2,j1:j2) )
          hi0 = maxval( phi(k1:k2,i1:i2,j1:j2) )
          if ( .not. ( lo0 - tol <= uf(k,i,j) .and. uf(k,i,j) <= hi0 + tol ) ) nv(6) = nv(6) + 1.0_DP
       end do
       end do
       end do
       ! (c2) the vertical mass flux without the parts of J13G and J23G (Z and num_diff of the density only), and (c4)
       ! the velocity of the stage as phi: the low-order values leave the range of phi
       mfz(:,:,:,:) = mfl_f(:,:,:,:)
       mfz(KS:KE-1,:,:,ZDIR) = sn(KS:KE-1,:,:,2) + nd(KS:KE-1,:,:,I_DENS,ZDIR)
       call t20_oracle( m, vect, 0, phi, s0n(:,:,:,1), rkn_f(:,:,:,1), mfz, qh, dmom, philo2 )
       phis(:,:,:) = velst(:,:,:,m)
       if ( m == 1 ) phis(KE,:,:) = phis(KE-1,:,:)
       call t20_oracle( m, vect, 0, phis, s0n(:,:,:,1), rkn_f(:,:,:,1), mfl_f, qh, dmom, philo )
       do j = JS, JE
       do i = IS, IE
       do k = KS, ke_
          if ( .not. t20_upd( m, k, i, j ) ) cycle
          lo0 = phi(k,i,j)
          hi0 = phi(k,i,j)
          do kk = max( k-1, KS ), min( k+1, ke_ )
             lo0 = min( lo0, phi(kk,i,j) )
             hi0 = max( hi0, phi(kk,i,j) )
          end do
          if ( .not. PRC_TwoD ) then
             lo0 = min( lo0, phi(k,i-1,j), phi(k,i+1,j) )
             hi0 = max( hi0, phi(k,i-1,j), phi(k,i+1,j) )
          end if
          lo0 = min( lo0, phi(k,i,j-1), phi(k,i,j+1) )
          hi0 = max( hi0, phi(k,i,j-1), phi(k,i,j+1) )
          if ( .not. ( lo0 - tol <= philo2(k,i,j) .and. philo2(k,i,j) <= hi0 + tol ) ) nv(7) = nv(7) + 1.0_DP
          if ( .not. ( lo0 - tol <= philo(k,i,j) .and. philo(k,i,j) <= hi0 + tol ) ) nv(8) = nv(8) + 1.0_DP
       end do
       end do
       end do
       do n = 1, 8
          nv(n) = gsum( nv(n) )
       end do
       ncell = gsum( ncell )
       nv(:) = nv(:) / max( ncell, 1.0_DP )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,8F8.4)') 'test_atmos_dyn_hevi_massflux: T20 ', name, trim(label), &
            ': fractions (a) (b) (c1) (c3 no FCT) (c3 UD1) (e: phi only) (c2) (c4) =', nv(:)
       call AssertEqual( 'T20(b) '//name//' '//trim(label)//' bounded', .true., nv(2) == 0.0_DP )
       if ( .not. dens_t ) then
          call AssertEqual( 'T20(a) '//name//' '//trim(label)//' the low-order values bounded', .true., nv(1) == 0.0_DP )
          call AssertEqual( 'T20(c1) '//name//' '//trim(label)//' without the FCT out of the range', .true., &
               nv(3) >= T20C1 )
          call AssertEqual( 'T20(c3) '//name//' '//trim(label)//' differs from no FCT and from UD1', .true., &
               nv(4) >= T20C3 .and. nv(5) >= T20C3 )
          call AssertEqual( 'T20(c4) '//name//' '//trim(label)//' the stage velocity out of the range', .true., &
               nv(8) >= T20C4 )
          ! (c2) asserted for the horizontal momenta with KMAX >= 3 in double precision (measured 0 for MOMZ, with
          ! KMAX = 2 and in single precision: printed)
          if ( m /= 1 .and. KMAX >= 3 .and. RP == DP ) &
          call AssertEqual( 'T20(c2) '//name//' '//trim(label)//' without J13G, J23G out of the range', .true., &
               nv(7) >= T20C2 )
       end if
    end do

    call ATMOS_DYN_finalize
    deallocate( rk, mflx, tflx, rkn_n, rkn_f, rkn_l, mfl_f, s0n, sn, nd, phi, phis, qh, dmom, philo, philo2, uf, un, ul )
    deallocate( mfz, velst )
    call set_fields
  end subroutine t20_bounds

  !> the fields of T20(a)-(c), (e) (see t20_bounds)
  subroutine t20_bounds_fields( dens_t )
    logical, intent(in) :: dens_t
    integer :: k, i, j
    call set_fields
    call set_jumps
    coriolis(:,:) = 0.0_RP
    mapf(:,:,1,:) = 1.25_RP
    mapf(:,:,2,:) = 0.8_RP
    wdamp_coef(:) = 0.0_RP
    dpres0(:,:,:) = 0.0_RP
    tend_s(:,:,:,:) = 0.0_RP
    ! the stage at the reference (no pressure gradient, no buoyancy), the density at the beginning of the step varies
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       state(k,i,j,1) = ref_dens(k,i,j)
       state(k,i,j,5) = ref_rhot(k,i,j)
       state0(k,i,j,1) = ref_dens(k,i,j) * ( 1.0_RP + 0.05_RP * wave(161,k,i,j) )
       state0(k,i,j,5) = state0(k,i,j,1) * ref_pott(k,i,j)
       if ( dens_t ) tend_s(k,i,j,1) = 0.002_RP / dts * ref_dens(k,i,j) * wave(162,k,i,j)
    end do
    end do
    end do
    ! the pressure below (above) the domain, read by the metric terms at KS (KE): the hydrostatic offset of the
    ! short step cancelled, so that the metric terms of the pressure gradient vanish there too
    do j = 1, JA
    do i = 1, IA
       dpres0(KS-1,i,j) = state(KS,i,j,1) * ( phi(KS-1,i,j) - phi(KS+1,i,j) )
       dpres0(KE+1,i,j) = state(KE,i,j,1) * ( phi(KE+1,i,j) - phi(KE-1,i,j) )
    end do
    end do
  end subroutine t20_bounds_fields

  !> T21: a uniform velocity in x (T4: no pressure gradient, flat, Coriolis force off) gives the same result with
  !! and without the FCT of the momenta; with the smooth fields of set_fields the fraction of the cells with the same
  !! results is printed
  subroutine t21
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), rkn_n(:,:,:,:), rkn_f(:,:,:,:)
    real(DP) :: dmax, nsame, ncell, sc
    integer  :: c, m, sd, iv, k, i, j
    character(len=4) :: name
    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), rkn_n(KA,IA,JA,5), rkn_f(KA,IA,JA,5) )
    do c = 1, 2
       call set_fields
       if ( c == 1 ) then
          j13g(:,:,:,:) = 0.0_RP
          j23g(:,:,:,:) = 0.0_RP
          coriolis(:,:) = 0.0_RP
          num_diff(:,:,:,I_MOMZ:I_RHOT,:) = 0.0_RP
          mapf(:,:,1,:) = 1.25_RP
          mapf(:,:,2,:) = 0.8_RP
       end if
       call setup_dyn( 'FVM-HEVE', 'RK4' )
       if ( c == 1 ) then
          state(:,:,:,1) = ref_dens(:,:,:)
          state(:,:,:,5) = ref_rhot(:,:,:)
          state(:,:,:,2:4) = 0.0_RP
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
             if ( PRC_TwoD .or. i == IA ) then
                state(k,i,j,3) = 10.0_RP * state(k,i,j,1)
             else
                state(k,i,j,3) = 10.0_RP * 0.5_RP * ( state(k,i,j,1) * VOL_XYZ(k,i,j) &
                               + state(k,i+1,j,1) * VOL_XYZ(k,i+1,j) ) / VOL_UYZ(k,i,j)
             end if
          end do
          end do
          end do
          state0(:,:,:,:) = state(:,:,:,:)
          dpres0(:,:,:) = 0.0_RP
          tend_s(:,:,:,:) = 0.0_RP
       else
          state(:,:,:,:) = state_init(:,:,:,:)
       end if
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, 0.0_RP, fct_m_=.false., rkn_=rkn_n )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, 0.0_RP, fct_m_=.true., rkn_=rkn_f )
       call ATMOS_DYN_finalize
       do m = 1, 3
          call t20_mom( m, sd, iv, name )
          sc = gmaxabs( rkn_n(KS:KE,IS:IE,JS:JE,iv) )
          dmax = 0.0_DP
          nsame = 0.0_DP
          ncell = 0.0_DP
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( .not. t20_upd( m, k, i, j ) ) cycle
             ncell = ncell + 1.0_DP
             dmax = max( dmax, abs( real( rkn_f(k,i,j,iv) - rkn_n(k,i,j,iv), DP ) ) )
             if ( abs( real( rkn_f(k,i,j,iv) - rkn_n(k,i,j,iv), DP ) ) <= T20TOL * epsilon(1.0_RP) * sc ) &
                  nsame = nsame + 1.0_DP
          end do
          end do
          end do
          ! a momentum that stays zero (uniform U: MOMZ, MOMY) must stay exactly zero: the difference is then not
          ! normalised (any non-zero difference fails the tolerance only if it is not zero)
          dmax = gmax( dmax )
          if ( sc > 0.0_DP ) then
             dmax = dmax / ( sc * real( epsilon(1.0_RP), DP ) )
          else if ( dmax > 0.0_DP ) then
             dmax = huge(1.0_DP)
          end if
          nsame = gsum( nsame ) / max( gsum( ncell ), 1.0_DP )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,F7.4)') 'test_atmos_dyn_hevi_massflux: T21 ', name, &
               merge( ' uniform U', ' smooth   ', c == 1 ), ': max |FCT - no FCT| / (eps * scale) = ', dmax, &
               ', fraction of the cells equal = ', nsame
          ! the smooth fields of set_fields vary with k by a phase of 0.37 per level (many local extrema): the
          ! fraction of the cells that the limiter leaves unchanged is printed only (measured 0 to 0.51)
          if ( c == 1 ) &
          call AssertEqual( 'T21 '//name//' uniform U: the FCT does not change it', .true., dmax <= real(T20TOL,DP) )
       end do
    end do
    call set_fields
    deallocate( rk, mflx, tflx, rkn_n, rkn_f )
  end subroutine t21

  !-----------------------------------------------------------------------------
  !> T25: mirror symmetry of FVM-HEVE with the FCT of the momenta (periodic in x, 3-D): the fields are mirror images
  !! about the centre of the global cell N/2 in x (MOMX antisymmetric about its points), flat, uniform map factors,
  !! no Coriolis force, num_diff or divergence damping, velocities with jumps; one direct short step and one call of
  !! ATMOS_DYN (RK4, the numerical filter): the five variables stay mirror images
  subroutine test_t25
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), res(:,:,:,:), resq(:,:,:,:), res0(:,:,:,:)
    real(DP) :: dmax(5), dctl
    integer  :: c, iv
    character(len=H_MID) :: label

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
    allocate( res0(KA,IA,JA,5) )
    ! the control of case 3: ATMOS_DYN without the FCT of RHOT
    call t25_fields
    call run_dyn( 'FVM-HEVE', 'RK4', res0, resq )
    do c = 1, 3
       call t25_fields
       select case ( c )
       case ( 1 )
          label = 'short step, FCT_MOMENTUM'
          call setup_dyn( 'FVM-HEVE', 'RK4' )
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk, mflx, tflx, 0.0_RP, fct_m_=.true., vect_=.true. )
          call ATMOS_DYN_finalize
          res(:,:,:,:) = rk(:,:,:,:)
       case ( 2 )
          label = 'ATMOS_DYN RK4, FCT_MOMENTUM'
          call run_dyn( 'FVM-HEVE', 'RK4', res, resq, fct_m_=.true. )
       case ( 3 )
          ! the FCT of RHOT with the weights along the stream (issue #3889)
          label = 'ATMOS_DYN RK4, FCT_T along the stream'
          call run_dyn( 'FVM-HEVE', 'RK4', res, resq, fct_t_=.true. )
       end select
       do iv = 1, 5
          call t25_mirror( res(:,:,:,iv), iv == 3, dmax(iv) )
       end do
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,5ES10.3)') 'test_atmos_dyn_hevi_massflux: T25 ', trim(label), &
            ': max |X - mirror| / (eps * max|X|) of DENS, MOMZ, MOMX, MOMY, RHOT =', dmax(:)
       do iv = 1, 5
          call AssertEqual( 'T25 '//trim(label)//' '//VNAME(iv)//' mirror symmetric', .true., &
               dmax(iv) <= real(T25TOL,DP) )
       end do
       if ( c == 3 ) then
          ! the control: the FCT of RHOT changes RHOT beyond 10 T25TOL (the limiter is active; double precision only:
          ! the change, about 3e-5 of RHOT, is 2.4e2 epsilon in single precision)
          dctl = gmax( real( maxval( abs( res(KS:KE,IS:IE,JS:JE,5) - res0(KS:KE,IS:IE,JS:JE,5) ) ), DP ) ) &
               / ( gmax( real( maxval( abs( res0(KS:KE,IS:IE,JS:JE,5) ) ), DP ) ) * real( epsilon(1.0_RP), DP ) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
               'test_atmos_dyn_hevi_massflux: T25 control: max |RHOT with FCT_T - without| / (eps * max|RHOT|) = ', dctl
          if ( RP == DP ) call AssertEqual( 'T25 control: FCT_T changes RHOT', .true., dctl > 10.0_DP * real(T25TOL,DP) )
       end if
    end do
    call set_fields
    deallocate( rk, mflx, tflx, res, resq, res0 )
  end subroutine test_t25

  !> T25: the mirror-symmetric fields (see test_t25)
  subroutine t25_fields
    real(RP) :: xd, xd2, xu, rho, pres, su, ax
    integer  :: k, i, j, n, gy, m
    call set_fields
    n = IMAX * PRC_NUM_X
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    coriolis(:,:) = 0.0_RP
    num_diff(:,:,:,:,:) = 0.0_RP
    tend_s(:,:,:,:) = 0.0_RP
    tend(:,:,:,:) = 0.0_RP
    offset_x(:,:,:) = 0.0_RP
    offset_y(:,:,:) = 0.0_RP
    q_init(:,:,:,:) = 0.0_RP
    q_init(:,:,:,I_QV) = 0.01_RP
    do j = 1, JA
    do i = 1, IA
       gy = gidyp(j)
       ! the centre of the cell and the point of MOMX relative to the mirror (wrapped into the periodic domain)
       xd = real( gidxp(i), RP ) - 0.5_RP * real( n, RP )
       xu = xd + 0.5_RP
       if ( xu > 0.5_RP * real( n, RP ) ) xu = xu - real( n, RP )
       do k = 1, KA
          rho = ref_dens(k,i,j) * ( 1.0_RP + 0.01_RP * t24f( 1, k, abs(xd), gy ) )
          state_init(k,i,j,1) = rho
          state_init(k,i,j,5) = rho * ref_pott(k,i,j) * ( 1.0_RP + 0.003_RP * t24f( 5, k, abs(xd), gy ) )
          state_init(k,i,j,2) = rho * 0.5_RP * jpat( nint( abs(xd) ) + k ) * ( 1.0_RP + 0.3_RP * t24f( 2, k, abs(xd), gy ) )
          state_init(k,i,j,4) = rho * ( -5.0_RP + 4.0_RP * jpat( nint( abs(xd) ) + gy ) )
          mflx_init(k,i,j,ZDIR) = 0.1_RP * t24f( 6, k, abs(xd), gy )
          mflx_init(k,i,j,YDIR) = -6.0_RP + 2.0_RP * t24f( 7, k, abs(xd), gy )
          mflx_init(k,i,j,XDIR) = sign( 1.0_RP, xu ) * ( 6.0_RP + 2.0_RP * t24f( 8, k, abs(xu), gy ) )
          pres = P00 * ( Rdry * state_init(k,i,j,5) / P00 )**( CPdry / CVdry )
          dpres0(k,i,j) = pres - ref_pres(k,i,j)
          rt2p  (k,i,j) = CPdry / CVdry * pres / state_init(k,i,j,5)
          ddiv  (k,i,j) = 0.0_RP
       end do
    end do
    end do
    do j = 1, JA
    do i = 1, IA
       gy = gidyp(j)
       xd = real( gidxp(i), RP ) - 0.5_RP * real( n, RP )
       ! the centre of the next cell (wrapped)
       xd2 = xd + 1.0_RP
       if ( xd2 > 0.5_RP * real( n, RP ) ) xd2 = xd2 - real( n, RP )
       xu = xd + 0.5_RP
       if ( xu > 0.5_RP * real( n, RP ) ) xu = xu - real( n, RP )
       ax = abs( xu )
       do k = 1, KA
          ! the mass of the cell of MOMX (the mean of the two cells, uniform volumes) times an odd velocity with jumps
          rho = 0.5_RP * ( ref_dens(k,i,j) * ( 1.0_RP + 0.01_RP * t24f( 1, k, abs(xd), gy ) ) &
                         + ref_dens(k,i,j) * ( 1.0_RP + 0.01_RP * t24f( 1, k, abs(xd2), gy ) ) )
          su = sign( 1.0_RP, xu ) * ( 10.0_RP + 6.0_RP * jpat( nint( ax + 0.5_RP ) + k ) )
          state_init(k,i,j,3) = rho * su
          do m = 1, 5
             if ( m == 3 ) then
                state0(k,i,j,m) = state_init(k,i,j,m) * ( 1.0_RP + 0.001_RP * t24f( 10+m, k, ax, gy ) )
             else
                state0(k,i,j,m) = state_init(k,i,j,m) * ( 1.0_RP + 0.001_RP * t24f( 10+m, k, abs(xd), gy ) )
             end if
          end do
       end do
    end do
    end do
    state_init(1:KS-1,:,:,2) = 0.0_RP
    state_init(KE:KA ,:,:,2) = 0.0_RP
    state0    (1:KS-1,:,:,2) = 0.0_RP
    state0    (KE:KA ,:,:,2) = 0.0_RP
    state(:,:,:,:) = state_init(:,:,:,:)
    q(:,:,:,:) = q_init(:,:,:,:)
  end subroutine t25_fields

  !> the largest difference of the inner values from their mirror images (in units of epsilon times the largest
  !! value), gathered on the rank 0; odd: MOMX (antisymmetric about its points; the mirror of the point g is N-g-1,
  !! that of the cell g is N-g, modulo N)
  subroutine t25_mirror( a, odd, dmax )
    real(RP), intent(in)  :: a(KA,IA,JA)
    logical,  intent(in)  :: odd
    real(DP), intent(out) :: dmax
    real(RP), allocatable :: buf(:,:,:), recv(:,:,:,:), glob(:,:,:)
    real(DP) :: sc, d
    integer  :: p, px, py, n, g, gm, j, k
    allocate( buf(KMAX,IMAX,JMAX), recv(KMAX,IMAX,JMAX,PRC_NUM_X*PRC_NUM_Y) )
    allocate( glob(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y) )
    buf(:,:,:) = a(KS:KE,IS:IE,JS:JE)
    call COMM_gather( KMAX, IMAX, JMAX, buf, recv )
    dmax = 0.0_DP
    if ( PRC_myrank == 0 ) then
       do p = 0, PRC_NUM_X*PRC_NUM_Y-1
          px = PRC_2Drank(p,1)
          py = PRC_2Drank(p,2)
          glob(:,px*IMAX+1:(px+1)*IMAX,py*JMAX+1:(py+1)*JMAX) = recv(:,:,:,p+1)
       end do
       n = IMAX * PRC_NUM_X
       sc = real( maxval( abs(glob) ), DP )
       do j = 1, JMAX*PRC_NUM_Y
       do g = 1, n
          if ( odd ) then
             gm = modulo( n - g - 1 - 1, n ) + 1
          else
             gm = modulo( n - g - 1, n ) + 1
          end if
          do k = 1, KMAX
             if ( odd ) then
                d = abs( real( glob(k,g,j), DP ) + real( glob(k,gm,j), DP ) )
             else
                d = abs( real( glob(k,g,j), DP ) - real( glob(k,gm,j), DP ) )
             end if
             if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
             dmax = max( dmax, d )
          end do
       end do
       end do
       if ( sc > 0.0_DP ) dmax = dmax / ( sc * real( epsilon(1.0_RP), DP ) )
    end if
    dmax = gmax( dmax )
    deallocate( buf, recv, glob )
  end subroutine t25_mirror

  !-----------------------------------------------------------------------------
  !> T24: the anti-diffusive fluxes a and b equal on the inner faces that ATMOS_DYN_fvm_fct writes (not those in x in
  !! 2-D, which it does not write: undefined in OpenACC builds, where its output is copied out)
  logical function t24_same( a, b )
    real(RP), intent(in) :: a(KA,IA,JA,3), b(KA,IA,JA,3)
    t24_same = all( a(KS:KE,IS:IE,JS:JE,ZDIR) == b(KS:KE,IS:IE,JS:JE,ZDIR) ) &
         .and. all( a(KS:KE,IS:IE,JS:JE,YDIR) == b(KS:KE,IS:IE,JS:JE,YDIR) )
    if ( .not. PRC_TwoD ) &
       t24_same = t24_same .and. all( a(KS:KE,IS:IE,JS:JE,XDIR) == b(KS:KE,IS:IE,JS:JE,XDIR) )
  end function t24_same

  !-----------------------------------------------------------------------------
  !> T24: the argument stagger of ATMOS_DYN_fvm_fct (the held faces and the ghost level of the momenta), direct calls
  !! on one process, non-periodic
  subroutine test_t24
    use scale_atmos_dyn_fvm_fct, only: ATMOS_DYN_fvm_fct
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_zero, ieee_negative_zero
    integer, parameter :: NB = 3
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    real(RP), allocatable :: one(:), gs(:,:,:), mp(:,:,:), ph(:,:,:), d0(:,:,:), dn(:,:,:), dn2(:,:,:)
    real(RP), allocatable :: qh(:,:,:,:), ql(:,:,:,:), mf(:,:,:,:), an(:,:,:,:), an0(:,:,:,:), anr(:,:,:,:)
    real(RP), allocatable :: an2(:,:,:,:), ps(:,:,:)
    character(len=2), parameter :: WNAME(0:2) = [ '  ', '+0', '-0' ]
    real(DP) :: dmax, sc
    real(RP) :: wz(2), ru, rv
    integer :: ibl(NB), jbl(NB), ib_save, jb_save, b, l, dir, nviol, nviol0, iw, nuv, k, i, j
    logical :: vect, ok

    wz(1) = ieee_value( 1.0_RP, ieee_positive_zero )
    wz(2) = ieee_value( 1.0_RP, ieee_negative_zero )
    nuv = 0
    allocate( one(max(KA,IA,JA)), gs(KA,IA,JA), mp(IA,JA,2), ph(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA), dn2(KA,IA,JA) )
    allocate( qh(KA,IA,JA,3), ql(KA,IA,JA,3), mf(KA,IA,JA,3), an(KA,IA,JA,3), an0(KA,IA,JA,3), anr(KA,IA,JA,3) )
    allocate( an2(KA,IA,JA,3), ps(KA,IA,JA) )
    one(:) = 1.0_RP
    gs(:,:,:) = 1.0_RP
    mp(:,:,:) = 1.0_RP
    ib_save = IBLOCK
    jb_save = JBLOCK

    do l = 1, 2
       vect = l == 2

       ! (a) without stagger and with stagger = 0: the same, bitwise
       call t24_fields( 0, .false., ph, d0, dn, dn2, qh, ql, mf )
       call ATMOS_DYN_fvm_fct( an0, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect )
       call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, stagger=0 )
       call AssertEqual( 'T24(a) stagger = 0 is the call without it', .true., t24_same( an, an0 ) )

       ! (b) the low-order value of the held column (row) out of the range: with stagger, the cells IE-1 (JE-1) stay
       !     inside the range of phi_in, for IBLOCK (JBLOCK) = 1, the default and IMAX (JMAX), with the same results
       do dir = XDIR, YDIR
          if ( dir == XDIR .and. PRC_TwoD ) cycle
          ibl(:) = [ ib_save, 1, IMAX ]
          jbl(:) = [ jb_save, 1, JMAX ]
          call t24_fields( dir, .false., ph, d0, dn, dn2, qh, ql, mf )
          do b = 1, NB
             IBLOCK = ibl(b)
             JBLOCK = jbl(b)
             call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, &
                  stagger=dir )
             call t24_result( an, dir, nviol, ph, d0, dn, qh )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,L1,A,I0,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T24(b) stagger ', &
                  DNAME(dir), ' flag_vect=', vect, ' IBLOCK=', IBLOCK, ' JBLOCK=', JBLOCK, ': cells outside the range = ', nviol
             call AssertEqual( 'T24(b) stagger '//DNAME(dir)//' bounded', .true., nviol == 0 )
             if ( b == 1 ) then
                anr(:,:,:,:) = an(:,:,:,:)
             else
                call AssertEqual( 'T24(b) stagger '//DNAME(dir)//' independent of the blocks', .true., &
                     t24_same( an, anr ) )
             end if
          end do
          IBLOCK = ib_save
          JBLOCK = jb_save
          ! the control: without the argument the cells next to the held column (row) leave the range
          call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect )
          call t24_result( an, dir, nviol0, ph, d0, dn, qh )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,L1,A,I0)') 'test_atmos_dyn_hevi_massflux: T24(b) control without stagger ', &
               DNAME(dir), ' flag_vect=', vect, ': cells outside the range = ', nviol0
          call AssertEqual( 'T24(b) control: without stagger '//DNAME(dir)//' out of the range', .true., nviol0 > 0 )
       end do

       ! (c) inputs mirrored in x (y): the limited fluxes of the cells IS to IE-1 (JS to JE-1) and the faces between
       !     them and the held faces are mirror images, with both settings of flag_vect; also with the vertical mass
       !     flux +0 and -0 (iw = 1, 2; the weights along the stream take the side of each term from the signs of
       !     the flow relative to w, issue #3889)
       do dir = XDIR, YDIR
          if ( dir == XDIR .and. PRC_TwoD ) cycle
          do iw = 0, 2
             call t24_fields( dir, .true., ph, d0, dn, dn2, qh, ql, mf )
             if ( iw > 0 ) then
                mf(:,:,:,ZDIR) = wz(iw)
                ! cells with |v| > |u| and u v < 0 (3-D): with w = 0 the old weights put the corner on the side of
                ! -v and the edge in y on the side of +1
                nuv = 0
                if ( .not. PRC_TwoD ) then
                   do j = JS, JE
                   do i = IS, IE
                   do k = KS, KE
                      ru = mf(k,i,j,XDIR) + mf(k,i-1,j,XDIR)
                      rv = mf(k,i,j,YDIR) + mf(k,i,j-1,YDIR)
                      if ( abs(rv) > abs(ru) .and. ru * rv < 0.0_RP ) nuv = nuv + 1
                   end do
                   end do
                   end do
                end if
             end if
             call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, &
                  stagger=dir )
             call t24_mirror( an, dir, dmax, sc )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,L1,A,A,A,ES10.3,A,ES10.3)') &
                  'test_atmos_dyn_hevi_massflux: T24(c) mirror ', DNAME(dir), ' flag_vect=', vect, ' w=', trim(WNAME(iw)), &
                  ': max |difference| / (eps * scale) = ', dmax, ', scale = ', sc
             if ( iw > 0 .and. PRC_myrank == 0 ) write(*,'(1x,A,L1,A,I0)') &
                  'test_atmos_dyn_hevi_massflux: T24(c) sign(1, -0) < 0 (the processor distinguishes -0): ', &
                  sign( 1.0_RP, wz(2) ) < 0.0_RP, ', cells with |v| > |u| and u v < 0: ', nuv
             ! bitwise with gfortran and ifx -fp-model source; to the rounding with compilers that reassociate the
             ! sums of the weights along the stream (-Kfast, -fast)
             call AssertEqual( 'T24(c) mirror '//DNAME(dir)//' w='//trim(WNAME(iw)), .true., &
                  dmax <= merge( T24VTOL, 16.0_DP, vect ) )
             if ( iw > 0 .and. .not. PRC_TwoD ) &
                  call AssertEqual( 'T24(c) w='//trim(WNAME(iw))//': cells with |v| > |u| and u v < 0', .true., nuv > 0 )
             if ( iw > 0 ) cycle
             ! the control: without the argument
             call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect )
             call t24_mirror( an, dir, dmax, sc )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,L1,A,ES10.3)') &
                  'test_atmos_dyn_hevi_massflux: T24(c) control without stagger ', &
                  DNAME(dir), ' flag_vect=', vect, ': max |difference| / (eps * scale) = ', dmax
             call AssertEqual( 'T24(c) control: without stagger '//DNAME(dir)//' not mirrored', .true., &
                  dmax > merge( T24VCTL, 1.0E3_DP, vect ) )
          end do
       end do

       ! (d) stagger = ZDIR: a low-order value of the ghost level KE out of the range (DENS(KE) halved) does not change
       !     the limited fluxes of the levels KS to KE-1 (no anti-diffusive flux through the face KE-1 in these inputs)
       call t24_fields( ZDIR, .false., ph, d0, dn, dn2, qh, ql, mf )
       call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, stagger=ZDIR )
       call ATMOS_DYN_fvm_fct( an2, ph, d0, dn2, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, stagger=ZDIR )
       ok = all( an(KS:KE-2,IS:IE,JS:JE,ZDIR) == an2(KS:KE-2,IS:IE,JS:JE,ZDIR) ) &
            .and. all( an(KS:KE-1,IS:IE,JS-1:JE,YDIR) == an2(KS:KE-1,IS:IE,JS-1:JE,YDIR) )
       if ( .not. PRC_TwoD ) ok = ok .and. all( an(KS:KE-1,IS-1:IE,JS:JE,XDIR) == an2(KS:KE-1,IS-1:IE,JS:JE,XDIR) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,L1,A,L1)') 'test_atmos_dyn_hevi_massflux: T24(d) stagger Z flag_vect=', vect, &
            ': the limited fluxes of KS to KE-1 independent of the ghost level: ', ok
       call AssertEqual( 'T24(d) stagger Z: the ghost level KE', .true., ok )
       ! the control: without the argument the fluxes of KE-1 change
       call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect )
       call ATMOS_DYN_fvm_fct( an2, ph, d0, dn2, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect )
       ok = all( an(KS:KE-1,IS:IE,JS-1:JE,YDIR) == an2(KS:KE-1,IS:IE,JS-1:JE,YDIR) ) &
            .and. all( an(KS:KE-2,IS:IE,JS:JE,ZDIR) == an2(KS:KE-2,IS:IE,JS:JE,ZDIR) )
       call AssertEqual( 'T24(d) control: without stagger the ghost level changes the fluxes', .false., ok )

       ! (e) stagger = ZDIR: the boundary faces KS-1 and KE-1 limited with the factors of their one cell
       call t24_fields( ZDIR, .false., ph, d0, dn, dn2, qh, ql, mf )
       ph(KS,:,:) = 1.5_RP
       qh(KS-1,:,:,ZDIR) = 0.8_RP
       if ( KE - KS >= 2 ) then
          ph(KE-1,:,:) = 0.5_RP
          qh(KE-1,:,:,ZDIR) = 0.8_RP
       end if
       ph(KE,:,:) = ph(KE-1,:,:)
       call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, vect, stagger=ZDIR )
       call t24_zbound( an, qh, ph, d0, dn, nviol )
       ! the control: the boundary faces unlimited (the anti-diffusive fluxes given, none rejected)
       an2(:,:,:,:) = an(:,:,:,:)
       an2(KS-1,:,:,ZDIR) = 0.0_RP
       an2(KE-1,:,:,ZDIR) = 0.0_RP
       call t24_zbound( an2, qh, ph, d0, dn, nviol0 )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,L1,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T24(e) stagger Z flag_vect=', &
            vect, ': cells outside the range = ', nviol, ', with the boundary faces unlimited (control) = ', nviol0
       call AssertEqual( 'T24(e) stagger Z: the boundary faces limited', .true., nviol == 0 )
       call AssertEqual( 'T24(e) control: the boundary faces unlimited leave the range', .true., nviol0 > 0 )
    end do

    deallocate( one, gs, mp, ph, d0, dn, dn2, qh, ql, mf, an, an0, anr, an2, ps )
  end subroutine test_t24

  !-----------------------------------------------------------------------------
  !> T24(e): the updated phi of the cells KS to KE-1 (a variable at the half levels, the ghost level KE) with all the
  !! fluxes, the boundary faces KS-1 and KE-1 included, against the range of phi_in over the cell and its 3x3x3
  !! neighbours on the levels KS to KE-1, within 16 epsilon; nviol: the cells outside (NaN-proof)
  subroutine t24_zbound( an, qh, ph, d0, dn, nviol )
    real(RP), intent(in)  :: an(KA,IA,JA,3), qh(KA,IA,JA,3), ph(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA)
    integer,  intent(out) :: nviol
    real(RP) :: fl(KA,IA,JA,3), u, lo, hi, tol
    integer  :: k, i, j, i1, i2
    fl(:,:,:,:) = qh(:,:,:,:) - an(:,:,:,:)
    tol = 16.0_RP * epsilon(1.0_RP) * maxval( abs( ph(KS:KE-1,:,:) ) )
    nviol = 0
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
       u = fl(k,i,j,ZDIR) - fl(k-1,i,j,ZDIR) + fl(k,i,j,YDIR) - fl(k,i,j-1,YDIR)
       if ( .not. PRC_TwoD ) u = u + fl(k,i,j,XDIR) - fl(k,i-1,j,XDIR)
       u = ( ph(k,i,j) * d0(k,i,j) - u ) / dn(k,i,j)
       i1 = merge( i, i-1, PRC_TwoD )
       i2 = merge( i, i+1, PRC_TwoD )
       lo = minval( ph(max(k-1,KS):min(k+1,KE-1),i1:i2,j-1:j+1) )
       hi = maxval( ph(max(k-1,KS):min(k+1,KE-1),i1:i2,j-1:j+1) )
       if ( .not. ( lo - tol <= u .and. u <= hi + tol ) ) nviol = nviol + 1
    end do
    end do
    end do
  end subroutine t24_zbound

  !-----------------------------------------------------------------------------
  !> T24: the inputs: phi_in about 1 +- 0.3, the densities 1 (dn = d0: phi_lo = phi_in, the low-order fluxes are zero),
  !! anti-diffusive fluxes of about 0.3; dir = XDIR (YDIR): the held column IE (row JE) has phi_in = 1.5 and half the
  !! density (phi_lo = 3), and the flux through the face IE-1 (JE-1) carries 0.8 into the cell IE-1 (JE-1);
  !! mirror: the fields are mirror images in the direction dir (the fluxes in dir antisymmetric), and the held
  !! faces of both sides have half the density; dir = ZDIR: dn2 is dn with half the density at KE, and the
  !! anti-diffusive flux through the face KE-1 is zero
  subroutine t24_fields( dir, mirror, ph, d0, dn, dn2, qh, ql, mf )
    integer,  intent(in)  :: dir
    logical,  intent(in)  :: mirror
    real(RP), intent(out) :: ph(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA), dn2(KA,IA,JA)
    real(RP), intent(out) :: qh(KA,IA,JA,3), ql(KA,IA,JA,3), mf(KA,IA,JA,3)
    real(RP) :: xa, xf, c
    integer  :: k, i, j, d, ia_
    ia_ = 0
    c = 0.0_RP
    if ( dir == XDIR ) c = 0.5_RP * real( IS-1+IE, RP )
    if ( dir == YDIR ) c = 0.5_RP * real( JS-1+JE, RP )
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( mirror ) then
          ! the coordinate of the cell (xa) and of the face at +1/2 (xf) relative to the centre of the mirror
          if ( dir == XDIR ) then
             ia_ = i
          else
             ia_ = j
          end if
          xa = abs( real(ia_,RP) - c )
          xf = real(ia_,RP) + 0.5_RP - c
          ph(k,i,j) = 1.0_RP + 0.3_RP * t24f( 1, k, xa, i+j-ia_ )
          d0(k,i,j) = 1.0_RP + 0.1_RP * t24f( 2, k, xa, i+j-ia_ )
          dn(k,i,j) = d0(k,i,j)
          do d = 1, 3
             if ( d == dir ) then
                qh(k,i,j,d) = 0.3_RP * xf * t24f( 2+d, k, abs(xf), i+j-ia_ )
                mf(k,i,j,d) = 0.5_RP * xf * t24f( 5+d, k, abs(xf), i+j-ia_ )
             else
                qh(k,i,j,d) = 0.3_RP * t24f( 2+d, k, xa, i+j-ia_ )
                mf(k,i,j,d) = 0.5_RP * t24f( 5+d, k, xa, i+j-ia_ )
             end if
          end do
       else
          ph(k,i,j) = 1.0_RP + 0.3_RP * wave(171,k,i,j)
          d0(k,i,j) = 1.0_RP
          dn(k,i,j) = 1.0_RP
          do d = 1, 3
             qh(k,i,j,d) = 0.3_RP * wave(171+d,k,i,j)
             mf(k,i,j,d) = 0.5_RP * wave(174+d,k,i,j)
          end do
       end if
    end do
    end do
    end do
    ql(:,:,:,:) = 0.0_RP
    ! no flux through the bottom and the top boundaries, as the limiter assumes
    qh(1:KS-1,:,:,ZDIR) = 0.0_RP
    qh(KE:KA,:,:,ZDIR) = 0.0_RP
    mf(1:KS-1,:,:,ZDIR) = 0.0_RP
    mf(KE:KA,:,:,ZDIR) = 0.0_RP
    if ( PRC_TwoD ) then
       qh(:,:,:,XDIR) = 0.0_RP
       mf(:,:,:,XDIR) = 0.0_RP
    end if
    select case ( dir )
    case ( XDIR )
       if ( mirror ) then
          dn(:,IS-1,:) = 0.5_RP * d0(:,IS-1,:)
          dn(:,IE  ,:) = 0.5_RP * d0(:,IE  ,:)
       else
          ph(:,IE,:) = 1.5_RP
          dn(:,IE,:) = 0.5_RP
          qh(KS:KE,IE-1,:,XDIR) = -0.8_RP
          ! the flow along x dominates the stream weights (flag_vect), so that the range of IE-1 reads IE
          mf(:,:,:,XDIR) = mf(:,:,:,XDIR) + 2.0_RP
       end if
    case ( YDIR )
       if ( mirror ) then
          dn(:,:,JS-1) = 0.5_RP * d0(:,:,JS-1)
          dn(:,:,JE  ) = 0.5_RP * d0(:,:,JE  )
       else
          ph(:,:,JE) = 1.5_RP
          dn(:,:,JE) = 0.5_RP
          qh(KS:KE,:,JE-1,YDIR) = -0.8_RP
          mf(:,:,:,YDIR) = mf(:,:,:,YDIR) + 2.0_RP
       end if
    case ( ZDIR )
       qh(KE-1,:,:,ZDIR) = 0.0_RP
    end select
    dn2(:,:,:) = dn(:,:,:)
    if ( dir == ZDIR ) dn2(KE,:,:) = 0.5_RP * dn(KE,:,:)
  end subroutine t24_fields

  real(RP) function t24f( s, k, x, j )
    integer,  intent(in) :: s, k, j
    real(RP), intent(in) :: x
    t24f = sin( 0.9_RP * x + 0.37_RP * real(k,RP) + 1.1_RP * real(j,RP) + 1.3_RP * real(s,RP) ) &
         * cos( 0.5_RP * x - 0.2_RP * real(j,RP) + 0.11_RP * real(k*s,RP) )
  end function t24f

  !> the updated phi of the cells that are not held (IS to IE-1 for XDIR, JS to JE-1 for YDIR) against the range
  !! of phi_in over the cell and its neighbours (3x3x3, the levels KS to KE), within tol; nviol: the number of the
  !! cells outside (NaN-proof: a cell counts unless it is inside)
  subroutine t24_result( an, dir, nviol, ph, d0, dn, qh )
    real(RP), intent(in)  :: an(KA,IA,JA,3)
    integer,  intent(in)  :: dir
    integer,  intent(out) :: nviol
    real(RP), intent(in)  :: ph(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA), qh(KA,IA,JA,3)
    real(RP) :: fl(KA,IA,JA,3), u, sc_, lo, hi, tol
    integer  :: k, i, j, ie_, je_
    ! the final fluxes (high order minus the rejected part; the low-order fluxes are zero)
    fl(:,:,:,:) = qh(:,:,:,:) - an(:,:,:,:)
    fl(KS-1,:,:,ZDIR) = 0.0_RP
    fl(KE,:,:,ZDIR) = 0.0_RP
    ie_ = IE
    je_ = JE
    if ( dir == XDIR ) ie_ = IE - 1
    if ( dir == YDIR ) je_ = JE - 1
    sc_ = maxval( abs( ph(KS:KE,:,:) ) )
    tol = 16.0_RP * epsilon(1.0_RP)
    nviol = 0
    do j = JS, je_
    do i = IS, ie_
    do k = KS, KE
       u = fl(k,i,j,ZDIR) - fl(k-1,i,j,ZDIR) + fl(k,i,j,YDIR) - fl(k,i,j-1,YDIR)
       if ( .not. PRC_TwoD ) u = u + fl(k,i,j,XDIR) - fl(k,i-1,j,XDIR)
       u = ( ph(k,i,j) * d0(k,i,j) - u ) / dn(k,i,j)
       if ( PRC_TwoD ) then
          lo = minval( ph(max(k-1,KS):min(k+1,KE),i,j-1:j+1) )
          hi = maxval( ph(max(k-1,KS):min(k+1,KE),i,j-1:j+1) )
       else
          lo = minval( ph(max(k-1,KS):min(k+1,KE),i-1:i+1,j-1:j+1) )
          hi = maxval( ph(max(k-1,KS):min(k+1,KE),i-1:i+1,j-1:j+1) )
       end if
       if ( .not. ( lo - tol * sc_ <= u .and. u <= hi + tol * sc_ ) ) nviol = nviol + 1
    end do
    end do
    end do
  end subroutine t24_result

  !> the largest difference of the limited fluxes from their mirror images (in units of epsilon times the largest
  !! of them), over the cells IS to IE-1 (JS to JE-1) and the faces in dir from IS-1 to IE-1 (JS-1 to JE-1)
  subroutine t24_mirror( an, dir, dmax, sc )
    real(RP), intent(in)  :: an(KA,IA,JA,3)
    integer,  intent(in)  :: dir
    real(DP), intent(out) :: dmax, sc
    real(DP) :: dd
    integer  :: k, i, j, d, im, jm, is_, ie_, js_, je_
    dmax = 0.0_DP
    sc = 0.0_DP
    do d = 1, 3
       if ( d == XDIR .and. PRC_TwoD ) cycle
       is_ = IS
       ie_ = IE
       js_ = JS
       je_ = JE
       if ( dir == XDIR ) ie_ = IE - 1
       if ( dir == YDIR ) je_ = JE - 1
       if ( d == dir .and. dir == XDIR ) is_ = IS - 1
       if ( d == dir .and. dir == YDIR ) js_ = JS - 1
       do j = js_, je_
       do i = is_, ie_
       do k = KS, KE - merge( 1, 0, d == ZDIR )
          im = i
          jm = j
          if ( dir == XDIR ) im = IS - 1 + IE - i - merge( 1, 0, d == dir )
          if ( dir == YDIR ) jm = JS - 1 + JE - j - merge( 1, 0, d == dir )
          if ( d == dir ) then
             dd = abs( real( an(k,i,j,d), DP ) + real( an(k,im,jm,d), DP ) )
          else
             dd = abs( real( an(k,i,j,d), DP ) - real( an(k,im,jm,d), DP ) )
          end if
          if ( .not. ( dd <= huge(1.0_DP) ) ) dd = huge(1.0_DP)
          dmax = max( dmax, dd )
          sc = max( sc, abs( real( an(k,i,j,d), DP ) ) )
       end do
       end do
       end do
    end do
    if ( sc > 0.0_DP ) dmax = dmax / ( sc * real( epsilon(1.0_RP), DP ) )
  end subroutine t24_mirror

  !-----------------------------------------------------------------------------
  !> T40: the bounds along the stream of ATMOS_DYN_fvm_fct (flag_vect) against an oracle (issue #3889), direct calls
  !! on one process, non-periodic: phi linear, P0 + g . x (the coordinates in cells), uniform mass fluxes (one flow
  !! per case), DENS0 = 1, DENS = 1 / (1 + c) uniform, no low-order fluxes (phi_lo = (1 + c) phi), dt and the metrics
  !! 1, generic anti-diffusive fluxes. The values qa, qb along the stream of a linear field are phi + g . D+ and
  !! phi - g . D+, D+ = s (ru, rv, rw) / max(|ru|, |rv|, |rw|), s the sign of rw (at KS without the part in z of qb, at
  !! KE without that of qa: the levels below KS and above KE are clamped); the oracle computes the limited fluxes from
  !! them and compares them on the faces between the cells whose 3x3x3 neighbours are inner cells
  subroutine test_t40
    use scale_atmos_dyn_fvm_fct, only: ATMOS_DYN_fvm_fct
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_zero, ieee_negative_zero
    integer, parameter :: NCMAX = 64
    real(RP), parameter :: CV(3) = [ 0.0_RP, 0.08_RP, -0.08_RP ] ! c of the variants
    real(RP), allocatable :: one(:), gs(:,:,:), mp(:,:,:), ph(:,:,:), d0(:,:,:), dn(:,:,:)
    real(RP), allocatable :: qh(:,:,:,:), ql(:,:,:,:), mf(:,:,:,:), an(:,:,:,:)
    real(DP), allocatable :: anr(:,:,:,:)
    logical,  allocatable :: msk(:,:,:,:)
    real(RP) :: cs(3,NCMAX), g(3), z(2), mag(3,3), sg(3)
    character(len=1), parameter :: DNAME3(3) = [ 'Z', 'X', 'Y' ]
    character(len=40) :: cname(NCMAX)
    character(len=5)  :: ztag(NCMAX)
    real(DP) :: dmax, fbad, fmid, fl(3), fi(3), nfail, nfails, fcs
    integer  :: nc, m, a, b, d, iz, ic, iv, k, i, j, nctl, nnz

    ! the faces compared are those between the cells whose 3x3x3 neighbours are inner cells (the low-order values of
    ! the halos at the lateral boundaries are phi_in)
    if ( JMAX < 4 .or. ( IMAX < 4 .and. .not. PRC_TwoD ) ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T40 is skipped (IMAX or JMAX < 4)'
       return
    end if
    z(1) = ieee_value( 1.0_RP, ieee_positive_zero )
    z(2) = ieee_value( 1.0_RP, ieee_negative_zero )
    allocate( one(max(KA,IA,JA)), gs(KA,IA,JA), mp(IA,JA,2), ph(KA,IA,JA), d0(KA,IA,JA), dn(KA,IA,JA) )
    allocate( qh(KA,IA,JA,3), ql(KA,IA,JA,3), mf(KA,IA,JA,3), an(KA,IA,JA,3), anr(KA,IA,JA,3), msk(KA,IA,JA,3) )
    one(:) = 1.0_RP
    gs(:,:,:) = 1.0_RP
    mp(:,:,:) = 1.0_RP
    d0(:,:,:) = 1.0_RP
    ql(:,:,:,:) = 0.0_RP
    ! the gradient (z, x, y; no part in x in 2-D)
    g(ZDIR) = 0.021_RP
    g(XDIR) = merge( 0.0_RP, 0.013_RP, PRC_TwoD )
    g(YDIR) = 0.029_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       ph(k,i,j) = 0.5_RP + g(ZDIR) * real( k - (KS+KE)/2, RP ) + g(XDIR) * real( i - (IS+IE)/2, RP ) &
                 + g(YDIR) * real( j - (JS+JE)/2, RP )
       do d = 1, 3
          qh(k,i,j,d) = 0.06_RP * wave( 400+d, k, i, j )
       end do
    end do
    end do
    end do
    qh(1:KS-1,:,:,ZDIR) = 0.0_RP
    qh(KE:KA,:,:,ZDIR) = 0.0_RP
    if ( PRC_TwoD ) qh(:,:,:,XDIR) = 0.0_RP

    ! the flows (z, x, y): the magnitudes of the dominant u, v, w (3-D) or v, w (2-D), each with all the signs; with
    ! w = +0 and -0 (u or v dominant) and, in 3-D, the flow in x-z with v = +0 and -0 (u or w dominant). The mass
    ! flux in z at KS and KE-1 is half of rw at the levels KS and KE: exact ties among |ru|, |rv|, |rw| there, where
    ! the oracle is continuous
    mag(:,1) = [ 0.3_RP, 1.0_RP, 0.6_RP ] ! u dominant
    mag(:,2) = [ 0.6_RP, 0.3_RP, 1.0_RP ] ! v dominant
    mag(:,3) = [ 1.0_RP, 0.6_RP, 0.3_RP ] ! w dominant
    nc = 0
    if ( PRC_TwoD ) then
       do m = 2, 3
       do a = -1, 1, 2
       do b = -1, 1, 2
          nc = nc + 1
          cs(:,nc) = [ real(a,RP) * mag(ZDIR,m), 0.0_RP, real(b,RP) * mag(YDIR,m) ]
          ztag(nc) = ''
       end do
       end do
       end do
       do iz = 1, 2
       do b = -1, 1, 2
          nc = nc + 1
          cs(:,nc) = [ z(iz), 0.0_RP, real(b,RP) ]
          ztag(nc) = merge( ' w=+0', ' w=-0', iz == 1 )
       end do
       end do
    else
       do m = 1, 3
       do ic = 0, 7
          sg(:) = [ real( 1 - 2*mod(ic,2), RP ), real( 1 - 2*mod(ic/2,2), RP ), real( 1 - 2*mod(ic/4,2), RP ) ]
          nc = nc + 1
          cs(:,nc) = sg(:) * mag(:,m)
          ztag(nc) = ''
       end do
       end do
       do iz = 1, 2
       do m = 1, 2
       do a = -1, 1, 2
       do b = -1, 1, 2
          nc = nc + 1
          cs(:,nc) = [ z(iz), real(a,RP) * mag(XDIR,m), real(b,RP) * mag(YDIR,m) ]
          ztag(nc) = merge( ' w=+0', ' w=-0', iz == 1 )
       end do
       end do
       end do
       end do
       do iz = 1, 2
       do m = 1, 3, 2
       do a = -1, 1, 2
       do b = -1, 1, 2
          nc = nc + 1
          cs(:,nc) = [ real(b,RP) * mag(ZDIR,m), real(a,RP) * mag(XDIR,m), z(iz) ]
          ztag(nc) = merge( ' v=+0', ' v=-0', iz == 1 )
       end do
       end do
       end do
       end do
    end if
    do ic = 1, nc
       write(cname(ic),'(A,F4.1,A,F4.1,A,F4.1,A,A)') '(w,u,v)=(', cs(ZDIR,ic), ',', cs(XDIR,ic), ',', cs(YDIR,ic), ')', &
            trim(ztag(ic))
    end do

    nfail = 0.0_DP
    nfails = 0.0_DP
    do ic = 1, nc
       fcs = 0.0_DP
       mf(:,:,:,ZDIR) = 0.0_RP
       mf(KS:KE-1,:,:,ZDIR) = cs(ZDIR,ic)
       mf(:,:,:,XDIR) = cs(XDIR,ic)
       mf(:,:,:,YDIR) = cs(YDIR,ic)
       do iv = 1, 3
          dn(:,:,:) = 1.0_RP / ( 1.0_RP + CV(iv) )
          call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, .true. )
          ! the oracle
          fi(:) = 1.0_DP
          call t40_oracle( g, ph, dn, qh, mf, fi, fi, anr, msk, fmid )
          call t40_cmp( an, anr, msk, qh, dmax, fbad )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F6.3,A,ES10.3,A,F6.3)') 'test_atmos_dyn_hevi_massflux: T40 ', &
               trim(cname(ic)), ' c=', CV(iv), ': max |a - oracle| / (eps * max|A|) = ', dmax, &
               ', faces with 0 < C < 1: ', fmid
          if ( .not. ( dmax <= T40TOL ) ) nfail = nfail + 1.0_DP
          call AssertEqual( 'T40 '//trim(cname(ic))//' the oracle', .true., dmax <= T40TOL )
          call AssertEqual( 'T40 '//trim(cname(ic))//' faces limited partly', .true., fmid >= T40NV )
          ! the controls: a nonzero component of D+ flipped (x, y) in the values of phi_in and phi_lo, and with c /= 0
          ! the first nonzero one in those of phi_lo only; with one nonzero component of D+ (a flip of it gives the
          ! same bounds) it is halved
          nctl = 0
          nnz = count( cs(:,ic) /= 0.0_RP .and. g(:) /= 0.0_RP )
          do d = XDIR, YDIR
             if ( cs(d,ic) == 0.0_RP .or. g(d) == 0.0_RP ) cycle
             fl(:) = 1.0_DP
             fl(d) = merge( -1.0_DP, 0.5_DP, nnz > 1 )
             call t40_oracle( g, ph, dn, qh, mf, fl, fl, anr, msk, fmid )
             call t40_cmp( an, anr, msk, qh, dmax, fbad )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F6.3,A,A,A,F5.1,A,F6.3)') 'test_atmos_dyn_hevi_massflux: T40 ', &
                  trim(cname(ic)), ' c=', CV(iv), ' control: D+', DNAME3(d), ' times', fl(d), &
                  ', faces beyond the tolerance ', fbad
             call AssertEqual( 'T40 '//trim(cname(ic))//' control D+'//DNAME3(d), .true., fbad >= T40CF )
             nctl = nctl + 1
             if ( CV(iv) /= 0.0_RP .and. nctl == 1 ) then
                call t40_oracle( g, ph, dn, qh, mf, fi, fl, anr, msk, fmid )
                call t40_cmp( an, anr, msk, qh, dmax, fbad )
                if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F6.3,A,A,A,F5.1,A,F6.3)') 'test_atmos_dyn_hevi_massflux: T40 ', &
                     trim(cname(ic)), ' c=', CV(iv), ' control: D+', DNAME3(d), ' times', fl(d), &
                     ' in phi_lo only, faces beyond the tolerance ', fbad
                call AssertEqual( 'T40 '//trim(cname(ic))//' control phi_lo D+'//DNAME3(d), .true., fbad >= T40CF )
             end if
          end do
          call AssertEqual( 'T40 '//trim(cname(ic))//' a control ran', .true., nctl > 0 )

          ! stagger = ZDIR: the cell KS takes its flow from both its faces; the lower face KS-1 carries the mass flux
          ! of the flow (no anti-diffusive flux). Compared on the faces whose two cells are in KS to KE-2 (the level
          ! KE is a ghost and the face KE-1 is limited by the cell KE-1 alone)
          if ( KMAX < 4 ) cycle
          mf(KS-1,:,:,ZDIR) = cs(ZDIR,ic)
          call ATMOS_DYN_fvm_fct( an, ph, d0, dn, qh, ql, mf, one, one, one, gs, mp, PRC_TwoD, 1.0_RP, .true., &
                                  stagger = ZDIR )
          call t40_oracle( g, ph, dn, qh, mf, fi, fi, anr, msk, fmid, two_ks = .true. )
          msk(KE-2:,:,:,ZDIR) = .false.
          msk(KE-1:,:,:,XDIR:YDIR) = .false.
          call t40_cmp( an, anr, msk, qh, dmax, fbad )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F6.3,A,ES10.3)') &
               'test_atmos_dyn_hevi_massflux: T40 stagger=ZDIR ', &
               trim(cname(ic)), ' c=', CV(iv), ': max |a - oracle| / (eps * max|A|) = ', dmax
          if ( .not. ( dmax <= T40TOL ) ) nfails = nfails + 1.0_DP
          call AssertEqual( 'T40 stagger=ZDIR '//trim(cname(ic))//' the oracle', .true., dmax <= T40TOL )
          ! the control: the oracle with the flow of the cell KS from its upper face only, on the faces of the level
          ! KS (the cell KS and the face above it)
          if ( cs(ZDIR,ic) /= 0.0_RP ) then
             call t40_oracle( g, ph, dn, qh, mf, fi, fi, anr, msk, fmid, two_ks = .false. )
             msk(KS+1:,:,:,:) = .false.
             call t40_cmp( an, anr, msk, qh, dmax, fbad )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F6.3,A,F6.3)') &
                  'test_atmos_dyn_hevi_massflux: T40 stagger=ZDIR ', &
                  trim(cname(ic)), ' c=', CV(iv), ' control: the flow of KS from its upper face, faces beyond the ' &
                  //'tolerance ', fbad
             fcs = max( fcs, fbad )
          end if
          mf(KS-1,:,:,ZDIR) = 0.0_RP
       end do
       if ( KMAX >= 4 .and. cs(ZDIR,ic) /= 0.0_RP ) &
            call AssertEqual( 'T40 stagger=ZDIR '//trim(cname(ic))//' control: one face at KS', .true., fcs >= T40CS )
    end do
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,I0)') 'test_atmos_dyn_hevi_massflux: T40 calls beyond the tolerance: ', &
         nint(nfail), ' of ', 3*nc
    if ( PRC_myrank == 0 .and. KMAX >= 4 ) write(*,'(1x,A,I0,A,I0)') &
         'test_atmos_dyn_hevi_massflux: T40 stagger=ZDIR calls beyond the tolerance: ', nint(nfails), ' of ', 3*nc

    deallocate( one, gs, mp, ph, d0, dn, qh, ql, mf, an, anr, msk )
  end subroutine test_t40

  !> T40: the oracle: the limited anti-diffusive fluxes anr on the faces msk between the cells whose 3x3x3 neighbours
  !! are inner cells; fi (fl): the factors of the components of D+ in the values of phi_in (phi_lo), 1 for the
  !! oracle, -1 for a component flipped (the controls); fmid: the fraction of the faces of msk with 0 < C < 1
  subroutine t40_oracle( g, ph, dn, qh, mf, fi, fl, anr, msk, fmid, two_ks )
    use scale_const, only: EPSILON => CONST_EPS
    real(RP), intent(in)  :: g(3), ph(KA,IA,JA), dn(KA,IA,JA), qh(KA,IA,JA,3), mf(KA,IA,JA,3)
    real(DP), intent(in)  :: fi(3), fl(3)
    real(DP), intent(out) :: anr(KA,IA,JA,3), fmid
    logical,  intent(out) :: msk(KA,IA,JA,3)
    !> the flow of the cell KS from both its faces, mf(KS) + mf(KS-1) (stagger = ZDIR); default: mf(KS) alone
    logical,  intent(in), optional :: two_ks
    logical :: two
    real(DP), allocatable :: rpl(:,:,:), rmn(:,:,:)
    real(RP) :: rw, ru, rv, s
    real(DP) :: dd(3), ea(2), eb(2), p, pl, cl, qmax, qmin, pp, pm, a, c, nf, nm
    integer  :: k, i, j, i1, i2, j1, j2, d, ip, jp, kp
    allocate( rpl(KA,IA,JA), rmn(KA,IA,JA) )
    two = .false.
    if ( present(two_ks) ) two = two_ks
    if ( PRC_TwoD ) then
       i1 = IS
       i2 = IS
    else
       i1 = IS + 1
       i2 = IE - 1
    end if
    j1 = JS + 1
    j2 = JE - 1
    rpl(:,:,:) = 0.0_DP
    rmn(:,:,:) = 0.0_DP
    do j = j1, j2
    do i = i1, i2
    do k = KS, KE
       ! the flow of the cell as the limiter computes it
       if ( k == KS .and. .not. two ) then
          rw = mf(KS,i,j,ZDIR)
       else if ( k == KE ) then
          rw = mf(KE-1,i,j,ZDIR)
       else
          rw = mf(k,i,j,ZDIR) + mf(k-1,i,j,ZDIR)
       end if
       if ( PRC_TwoD ) then
          ru = 0.0_RP
       else
          ru = mf(k,i,j,XDIR) + mf(k,i-1,j,XDIR)
       end if
       rv = mf(k,i,j,YDIR) + mf(k,i,j-1,YDIR)
       s = sign( 1.0_RP, rw )
       dd(ZDIR) = real( s * rw, DP )
       dd(XDIR) = real( s * ru, DP )
       dd(YDIR) = real( s * rv, DP )
       dd(:) = dd(:) / max( abs(real(rw,DP)), abs(real(ru,DP)), abs(real(rv,DP)) )
       ! g . D+ of qa and qb, 1: phi_in, 2: phi_lo (the part in z without at KE for qa, at KS for qb)
       ea(1) = sum( fi(XDIR:YDIR) * real( g(XDIR:YDIR), DP ) * dd(XDIR:YDIR) )
       ea(2) = sum( fl(XDIR:YDIR) * real( g(XDIR:YDIR), DP ) * dd(XDIR:YDIR) )
       eb(:) = - ea(:)
       if ( k < KE ) ea(:) = ea(:) + real( g(ZDIR), DP ) * dd(ZDIR)
       if ( k > KS ) eb(:) = eb(:) - real( g(ZDIR), DP ) * dd(ZDIR)
       p  = real( ph(k,i,j), DP )
       pl = real( ph(k,i,j) / dn(k,i,j), DP )
       cl = 1.0_DP / real( dn(k,i,j), DP )
       qmax = max( p, p + ea(1), p + eb(1), pl, cl * ( p + ea(2) ), cl * ( p + eb(2) ) )
       qmin = min( p, p + ea(1), p + eb(1), pl, cl * ( p + ea(2) ), cl * ( p + eb(2) ) )
       ! the incoming and outgoing anti-diffusive fluxes (no low-order fluxes: A = qh; closed at KS-1 and KE)
       pp = 0.0_DP
       pm = 0.0_DP
       do d = 1, 3
          if ( d == XDIR .and. PRC_TwoD ) cycle
          kp = merge( 1, 0, d == ZDIR )
          ip = merge( 1, 0, d == XDIR )
          jp = merge( 1, 0, d == YDIR )
          pp = pp + max( 0.0_DP, real( qh(k-kp,i-ip,j-jp,d), DP ) ) - min( 0.0_DP, real( qh(k,i,j,d), DP ) )
          pm = pm + max( 0.0_DP, real( qh(k,i,j,d), DP ) ) - min( 0.0_DP, real( qh(k-kp,i-ip,j-jp,d), DP ) )
       end do
       if ( pp > real( EPSILON, DP ) ) rpl(k,i,j) = min( 1.0_DP, ( qmax - pl ) * real( dn(k,i,j), DP ) / pp )
       if ( pm > real( EPSILON, DP ) ) rmn(k,i,j) = min( 1.0_DP, ( pl - qmin ) * real( dn(k,i,j), DP ) / pm )
    end do
    end do
    end do
    ! the faces
    msk(:,:,:,:) = .false.
    anr(:,:,:,:) = 0.0_DP
    nf = 0.0_DP
    nm = 0.0_DP
    do d = 1, 3
       if ( d == XDIR .and. PRC_TwoD ) cycle
       kp = merge( 1, 0, d == ZDIR )
       ip = merge( 1, 0, d == XDIR )
       jp = merge( 1, 0, d == YDIR )
       do j = j1, j2 - jp
       do i = i1, i2 - ip
       do k = KS, KE - kp
          a = real( qh(k,i,j,d), DP )
          if ( a >= 0.0_DP ) then
             c = min( rpl(k+kp,i+ip,j+jp), rmn(k,i,j) )
          else
             c = min( rpl(k,i,j), rmn(k+kp,i+ip,j+jp) )
          end if
          anr(k,i,j,d) = a * ( 1.0_DP - c )
          msk(k,i,j,d) = .true.
          nf = nf + 1.0_DP
          if ( 0.0_DP < c .and. c < 1.0_DP ) nm = nm + 1.0_DP
       end do
       end do
       end do
    end do
    fmid = 0.0_DP
    if ( nf > 0.0_DP ) fmid = nm / nf
    deallocate( rpl, rmn )
  end subroutine t40_oracle

  !> T40: the largest difference of an from anr on the faces msk (in units of epsilon times the largest |qh|) and the
  !! fraction of these faces on which it is beyond T40TOL (NaN-proof)
  subroutine t40_cmp( an, anr, msk, qh, dmax, fbad )
    real(RP), intent(in)  :: an(KA,IA,JA,3), qh(KA,IA,JA,3)
    real(DP), intent(in)  :: anr(KA,IA,JA,3)
    logical,  intent(in)  :: msk(KA,IA,JA,3)
    real(DP), intent(out) :: dmax, fbad
    real(DP) :: sc, dd, nf, nb
    integer  :: k, i, j, d
    sc = real( maxval( abs( qh(KS:KE,IS:IE,JS:JE,:) ) ), DP ) * real( epsilon(1.0_RP), DP )
    dmax = 0.0_DP
    nf = 0.0_DP
    nb = 0.0_DP
    do d = 1, 3
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       if ( .not. msk(k,i,j,d) ) cycle
       dd = abs( real( an(k,i,j,d), DP ) - anr(k,i,j,d) ) / sc
       if ( .not. ( dd <= huge(1.0_DP) ) ) dd = huge(1.0_DP)
       dmax = max( dmax, dd )
       nf = nf + 1.0_DP
       if ( dd > T40TOL ) nb = nb + 1.0_DP
    end do
    end do
    end do
    end do
    fbad = 0.0_DP
    if ( nf > 0.0_DP ) fbad = nb / nf
  end subroutine t40_cmp


  !-----------------------------------------------------------------------------
  !> the rejection test of the FCT of the dynamics with RK7s6o and RK11s8o (argument "reject=<integrator>:<flag>",
  !! <flag> FCT_T or FCT_MOMENTUM; one job each, run-dyn-check): ATMOS_DYN must stop in the integrator with the
  !! diagnostic; returning is a failure. "reject=setup:<integrator>": the setup of the dynamics with the short time
  !! integrator must stop (the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI of the configuration file, issue #4088).
  !! "accept=<integrator>" (mode "accept:<integrator>"): the setup must return (the Makefile checks the warning)
  subroutine test_reject( mode )
    character(len=*), intent(in) :: mode
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:)
    character(len=H_SHORT) :: tinteg, flag
    integer :: c
    real(RP), allocatable :: dev(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:)
    if ( mode == 'se_pott0' ) then
       ! FVM-HEVI-SplitExplicit: the fast step right after a setup, without the slow terms of a first stage, must stop
       ! with the diagnostic of the guard of the potential temperature of the time n
       allocate( dev(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3) )
       call se_fields( 1, .true. )
       call setup_dyn( 'FVM-HEVI-SplitExplicit', 'EULER' )
       dev(:,:,:,:) = se_dev(:,:,:,:)
       mf(:,:,:,:) = 0.0_RP
       if ( PRC_myrank == 0 ) write(*,'(1x,A)') 'test_atmos_dyn_hevi_massflux: reject: the fast step without the slow terms'
       call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts, noslow_=.true. )
       call AssertEqual( 'reject: the fast step without the slow terms must stop', .true., .false. )
       return
    end if
    c = index( mode, ':' )
    call AssertEqual( 'reject: the argument is <integrator>:<flag> ('//trim(mode)//')', .true., c > 1 )
    if ( mode(1:c-1) == 'accept' ) then
       tinteg = mode(c+1:)
       call set_fields
       call setup_dyn( trim(scheme), trim(tinteg) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A)') 'test_atmos_dyn_hevi_massflux: accept: the setup of ', &
            trim(scheme), ' with ', trim(tinteg)
       return
    end if
    if ( mode(1:c-1) == 'setup' ) then
       tinteg = mode(c+1:)
       call set_fields
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A)') 'test_atmos_dyn_hevi_massflux: reject: the setup of ', &
            trim(scheme), ' with ', trim(tinteg)
       call setup_dyn( trim(scheme), trim(tinteg) )
       call AssertEqual( 'reject: the setup of '//trim(scheme)//' with '//trim(tinteg)//' must stop', .true., .false. )
       return
    end if
    tinteg = mode(1:c-1)
    flag = mode(c+1:)
    call AssertEqual( 'reject: the flag is FCT_T or FCT_MOMENTUM ('//trim(flag)//')', .true., &
         flag == 'FCT_T' .or. flag == 'FCT_MOMENTUM' )
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
    call set_fields
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A)') 'test_atmos_dyn_hevi_massflux: reject: ATMOS_DYN with ', trim(tinteg), &
         ' and ', trim(flag)
    call run_dyn( trim(scheme), trim(tinteg), res, resq, fct_t_=flag=='FCT_T', fct_m_=flag=='FCT_MOMENTUM' )
    ! not reached when the integrator rejects the flag
    call AssertEqual( 'reject: '//trim(tinteg)//' with '//trim(flag)//' must stop', .true., .false. )
    deallocate( res, resq )
  end subroutine test_reject

  !-----------------------------------------------------------------------------
  !> T18: the held mass fluxes of the neighbour process in the halo toward it (X(IS-1|IE, JE+1), Y(IE+1, JS-1|JE))
  !! after two steps of the short time integrators RK4, RK7s6o and RK11s8o equal those of
  !! the neighbour bitwise
  subroutine test_t18
    integer, parameter :: NT = 3
    character(len=8), parameter :: TINT(NT) = [ 'RK4    ', 'RK7s6o ', 'RK11s8o' ]
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), ex(:,:,:,:)
    real(DP) :: npts, ndiff, nchg
    integer :: t, k, p, np, pts(3,4)

    if ( PRC_TwoD ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T18 is skipped (2-D)'
       return
    end if
    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), ex(KA,IA,JA,3) )
    do t = 1, NT
       call set_fields
       state(:,:,:,:) = state_init(:,:,:,:)
       call setup_dyn( 'FVM-HEVE', trim(TINT(t)) )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef, ninteg=2 )
       call ATMOS_DYN_finalize
       ! the values of the neighbours
       ex(:,:,:,:) = mflx(:,:,:,:)
       call COMM_vars8( ex(:,:,:,XDIR), 1 )
       call COMM_vars8( ex(:,:,:,YDIR), 2 )
       call COMM_wait( ex(:,:,:,XDIR), 1, .false. )
       call COMM_wait( ex(:,:,:,YDIR), 2, .false. )
       npts = 0.0_DP
       ndiff = 0.0_DP
       nchg = 0.0_DP
       ! the points (i, j, direction) of the held faces of the neighbour in the halo
       np = 0
       if ( BND_E .and. PRC_HAS_N ) then
          np = np + 1
          pts(:,np) = [ IE, JE+1, XDIR ]
       end if
       if ( BND_W .and. PRC_HAS_N ) then
          np = np + 1
          pts(:,np) = [ IS-1, JE+1, XDIR ]
       end if
       if ( BND_N .and. PRC_HAS_E ) then
          np = np + 1
          pts(:,np) = [ IE+1, JE, YDIR ]
       end if
       if ( BND_S .and. PRC_HAS_E ) then
          np = np + 1
          pts(:,np) = [ IE+1, JS-1, YDIR ]
       end if
       do p = 1, np
       do k = KS, KE
          npts = npts + 1.0_DP
          if ( mflx(k,pts(1,p),pts(2,p),pts(3,p)) /= ex(k,pts(1,p),pts(2,p),pts(3,p)) ) ndiff = ndiff + 1.0_DP
          if ( mflx(k,pts(1,p),pts(2,p),pts(3,p)) /= mflx_init(k,pts(1,p),pts(2,p),pts(3,p)) ) nchg = nchg + 1.0_DP
       end do
       end do
       npts = gsum( npts )
       ndiff = gsum( ndiff )
       nchg = gsum( nchg )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,3(1x,I0))') 'test_atmos_dyn_hevi_massflux: T18 ', trim(TINT(t)), &
            ': held faces of the neighbour in the halo: checked, differing from the neighbour, changed by the steps =', &
            nint(npts), nint(ndiff), nint(nchg)
       call AssertEqual( 'T18 '//trim(TINT(t))//' held faces of the neighbour in the halo bitwise', .true., ndiff == 0.0_DP )
       if ( ( .not. PRC_PERIODIC_X ) .and. ( .not. PRC_PERIODIC_Y ) .and. PRC_NUM_X > 1 .and. PRC_NUM_Y > 1 ) &
       call AssertEqual( 'T18 '//trim(TINT(t))//' points checked', .true., npts > 0.0_DP )
    end do
    deallocate( rk, mflx, tflx, ex )
    call set_fields
  end subroutine test_t18

  !-----------------------------------------------------------------------------
  !> T39: the FCT of FVM-HEVE (FLAG_FCT_T and FLAG_FCT_MOMENTUM) scales the copies of the mass fluxes in the halos at
  !! the lateral boundaries by the ratios of the areas of the faces (ATMOS_DYN_FVM_massflux_scale_halo, HALO_FACX
  !! and HALO_FACY), and the state does not depend on them: with the velocities with jumps (set_jumps), once with the
  !! ratios exactly 1 and once with arbitrary ones (t39_set_fac),
  !! (a) one direct short step: the state bitwise identical, and the mass fluxes returned in the halos at the
  !!     lateral boundaries equal the ratio times the value they are copied from (exact);
  !! (b) two calls of ATMOS_DYN_Tinteg_short with RK3WS2002 and RK4: the state bitwise identical;
  !! (c) one ATMOS_DYN of RK4 short steps with the numerical filter and the FCT of the tracers: the state and the
  !!     tracers bitwise identical.
  !! Controls: the FCT changes the cells next to the lateral boundaries (c1); the mass fluxes of (a) with the
  !! arbitrary ratios differ from the unscaled copies (c2); the ratios of the grid are set again by the next setup (c3)
  subroutine test_t39
    integer, parameter :: NT = 2
    character(len=9), parameter :: TINT(NT) = [ 'RK3WS2002', 'RK4      ' ]
    real(RP), allocatable :: rk(:,:,:,:,:), rkn(:,:,:,:,:), mfn(:,:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:)
    real(RP), allocatable :: res(:,:,:,:,:), resq(:,:,:,:,:), fx0(:), fy0(:)
    real(DP) :: nst, nh(2), nunsc, npts, nctl, anybnd, nq
    integer  :: f, t, k, i, j

    anybnd = gmax( merge( 1.0_DP, 0.0_DP, BND_W .or. BND_E .or. BND_S .or. BND_N ) )
    if ( anybnd == 0.0_DP ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T39 is skipped (no lateral boundary)'
       return
    end if
    allocate( rk(KA,IA,JA,5,2), rkn(KA,IA,JA,5,2), mfn(KA,IA,JA,3,2), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
    allocate( res(KA,IA,JA,5,0:2), resq(KA,IA,JA,QA,0:2), fx0(IA), fy0(JA) )

    ! (a) one direct short step
    do f = 1, 2
       call set_fields
       call set_jumps
       state(:,:,:,:) = state_init(:,:,:,:)
       call setup_dyn( 'FVM-HEVE', 'RK3WS2002' )
       if ( f == 1 ) then
          fx0(:) = HALO_FACX(:)
          fy0(:) = HALO_FACY(:)
       end if
       call t39_set_fac( f )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk(:,:,:,:,f), mflx, tflx, divdmp_coef, fct_t_=.true., fct_m_=.true., &
                        rkn_=rkn(:,:,:,:,f), mflxn_=mfn(:,:,:,:,f) )
       call ATMOS_DYN_finalize
    end do
    call t39_unwritten( rkn )
    nst = t39_ndiff( rkn(:,:,:,:,1), rkn(:,:,:,:,2), 5, .true. )
    call t39_halo( mfn(:,:,:,:,1), 1, nh(1), nunsc, npts )
    call t39_halo( mfn(:,:,:,:,2), 2, nh(2), nunsc, npts )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,5(1x,I0))') 'test_atmos_dyn_hevi_massflux: T39 (a) one short step: ', &
         'points of the state that differ, halo points of the mass flux not the ratio times the copy (ratios 1, '// &
         'arbitrary), points checked, control: points that differ from the unscaled copy =', &
         nint(nst), nint(nh(1)), nint(nh(2)), nint(npts), nint(nunsc)
    call AssertEqual( 'T39 (a) the state of one short step does not depend on the ratios of the halos', .true., nst == 0.0_DP )
    call AssertEqual( 'T39 (a) the mass flux in the halos: the copy, ratios 1', .true., nh(1) == 0.0_DP )
    call AssertEqual( 'T39 (a) the mass flux in the halos: the ratio times the copy', .true., nh(2) == 0.0_DP )
    call AssertEqual( 'T39 (a) points checked', .true., npts > 0.0_DP )
    call AssertEqual( 'T39 (a) control (c2): the unscaled copy differs', .true., nunsc > 0.0_DP )

    ! (b) ATMOS_DYN_Tinteg_short, two calls
    do t = 1, NT
       do f = 1, 2
          call set_fields
          call set_jumps
          state(:,:,:,:) = state_init(:,:,:,:)
          call setup_dyn( 'FVM-HEVE', trim(TINT(t)) )
          call t39_set_fac( f )
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk(:,:,:,:,f), mflx, tflx, divdmp_coef, fct_t_=.true., fct_m_=.true., ninteg=2, &
                           rkn_=rkn(:,:,:,:,f) )
          call ATMOS_DYN_finalize
       end do
       call t39_unwritten( rkn )
       nst = t39_ndiff( rkn(:,:,:,:,1), rkn(:,:,:,:,2), 5, .true. )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,I0)') 'test_atmos_dyn_hevi_massflux: T39 (b) ', trim(TINT(t)), &
            ', two calls of the short time integrator: points of the state that differ = ', nint(nst)
       call AssertEqual( 'T39 (b) '//trim(TINT(t))//' the state does not depend on the ratios of the halos', .true., &
                         nst == 0.0_DP )
    end do

    ! (c) ATMOS_DYN: the ratios exactly 1 and arbitrary, and the control (c1) without the FCT of the dynamics
    call set_fields
    call set_jumps
    do f = 0, 2
       t39_fac = max( f, 1 )
       call run_dyn( 'FVM-HEVE', 'RK4', res(:,:,:,:,f), resq(:,:,:,:,f), fct_t_=( f > 0 ), fct_m_=( f > 0 ) )
    end do
    t39_fac = 0
    nst = t39_ndiff( res(:,:,:,:,1), res(:,:,:,:,2), 5, .false. )
    nq  = t39_ndiff( resq(:,:,:,:,1), resq(:,:,:,:,2), QA, .false. )
    ! (c1) the cells next to the lateral boundaries changed by the FCT
    nctl = 0.0_DP
    do j = JS, JE
    do i = IS, IE
       if ( ( BND_W .and. i == IS ) .or. ( BND_E .and. i == IE ) .or. ( BND_S .and. j == JS ) .or. ( BND_N .and. j == JE ) ) then
          do k = KS, KE
             if ( any( res(k,i,j,:,0) /= res(k,i,j,:,1) ) ) nctl = nctl + 1.0_DP
          end do
       end if
    end do
    end do
    nctl = gsum( nctl )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,3(1x,I0))') 'test_atmos_dyn_hevi_massflux: T39 (c) ATMOS_DYN: points of ', &
         'the state and of the tracers that differ, control (c1): points next to the lateral boundaries changed by '// &
         'the FCT =', nint(nst), nint(nq), nint(nctl)
    call AssertEqual( 'T39 (c) the state of ATMOS_DYN does not depend on the ratios of the halos', .true., nst == 0.0_DP )
    call AssertEqual( 'T39 (c) the tracers of ATMOS_DYN do not depend on the ratios of the halos', .true., nq == 0.0_DP )
    call AssertEqual( 'T39 control (c1): the FCT changes the cells next to the lateral boundaries', .true., nctl > 0.0_DP )

    ! (c3) the ratios of the grid are set again by the setup
    call setup_dyn( 'FVM-HEVE', 'RK4' )
    call AssertEqual( 'T39 control (c3): the ratios of the grid set again by the setup', .true., &
                      all( HALO_FACX(:) == fx0(:) ) .and. all( HALO_FACY(:) == fy0(:) ) )
    call ATMOS_DYN_finalize

    deallocate( rk, rkn, mfn, mflx, tflx, res, resq, fx0, fy0 )
    call set_fields
  end subroutine test_t39

  !> T39: the ratios of the areas of the halos at the lateral boundaries after the setup: 1 exactly (f = 1), or
  !! arbitrary (f = 2: 0.5 + i/8 at the west and the south, 1.5 + i/8 at the east and the north, i the distance of
  !! the halo cell from the boundary in cells, from 0); also on the device
  subroutine t39_set_fac( f )
    integer, intent(in) :: f
    integer :: i, j
    do i = 1, IA
       if ( f == 2 .and. i < IS ) then
          HALO_FACX(i) = 0.5_RP + 0.125_RP * real( IS-1-i, RP )
       else if ( f == 2 .and. i > IE ) then
          HALO_FACX(i) = 1.5_RP + 0.125_RP * real( i-IE-1, RP )
       else
          HALO_FACX(i) = 1.0_RP
       end if
    end do
    do j = 1, JA
       if ( f == 2 .and. j < JS ) then
          HALO_FACY(j) = 0.5_RP + 0.125_RP * real( JS-1-j, RP )
       else if ( f == 2 .and. j > JE ) then
          HALO_FACY(j) = 1.5_RP + 0.125_RP * real( j-JE-1, RP )
       else
          HALO_FACY(j) = 1.0_RP
       end if
    end do
    !$acc update device(HALO_FACX, HALO_FACY)
  end subroutine t39_set_fac

  !> T39 (a), (b): exclude from the comparison of the raw outputs of the short step (rkn_) the faces held at the
  !! lateral boundaries, MOMX(IE) (not in 2-D) and MOMY(JE), which the short step does not write (in OpenACC builds
  !! they come back from the device undefined; see define_unwritten): set them to 0 in both runs
  subroutine t39_unwritten( a )
    real(RP), intent(inout) :: a(KA,IA,JA,5,2)
    if ( BND_E .and. .not. PRC_TwoD ) a(:,IE,:,3,:) = 0.0_RP
    if ( BND_N ) a(:,:,JE,4,:) = 0.0_RP
  end subroutine t39_unwritten

  !> T39: the number of the points (over the processes) that differ on k = KS to KE, on the inner columns (inner) or
  !! on all the columns
  real(DP) function t39_ndiff( a, b, nv, inner )
    integer,  intent(in) :: nv
    real(RP), intent(in) :: a(KA,IA,JA,nv), b(KA,IA,JA,nv)
    logical,  intent(in) :: inner
    integer :: i0, i1, j0, j1
    i0 = 1
    i1 = IA
    j0 = 1
    j1 = JA
    if ( inner ) then
       i0 = IS
       i1 = IE
       j0 = JS
       j1 = JE
    end if
    t39_ndiff = gsum( real( count( a(KS:KE,i0:i1,j0:j1,:) /= b(KS:KE,i0:i1,j0:j1,:) ), DP ) )
  end function t39_ndiff

  !> T39 (a): the mass fluxes mf returned by the short step in the halos at the lateral boundaries (k = KS to KE) against
  !! the copies scaled by the ratios f of t39_set_fac (ATMOS_DYN_fill_mass_flux_halo, ATMOS_DYN_FVM_massflux_scale_halo):
  !! the flux in x at j < JS (> JE) the ratio of j times that at JS (JE); the flux in y at i < IS (> IE) the ratio of i
  !! times that at IS (IE); the vertical flux at j < JS (> JE) the ratio of j times that at JS (JE), else at i < IS
  !! (> IE) the ratio of i times that at IS (IE); on the columns that are inner or in the halos at the lateral
  !! boundaries in each direction. nbad: the points that differ; nunsc: the points that differ from the unscaled copy;
  !! npts: the points checked (sums over the processes)
  subroutine t39_halo( mf, f, nbad, nunsc, npts )
    real(RP), intent(in)  :: mf(KA,IA,JA,3)
    integer,  intent(in)  :: f
    real(DP), intent(out) :: nbad, nunsc, npts
    integer  :: k, i, j, ic, jc
    logical  :: oki, okj, outi, outj
    real(RP) :: fac, cp
    nbad = 0.0_DP
    nunsc = 0.0_DP
    npts = 0.0_DP
    do j = 1, JA
    do i = 1, IA
       outi = ( i < IS .and. BND_W ) .or. ( i > IE .and. BND_E )
       outj = ( j < JS .and. BND_S ) .or. ( j > JE .and. BND_N )
       oki = ( IS <= i .and. i <= IE ) .or. outi
       okj = ( JS <= j .and. j <= JE ) .or. outj
       if ( .not. ( oki .and. okj .and. ( outi .or. outj ) ) ) cycle
       ic = min( max( i, IS ), IE )
       jc = min( max( j, JS ), JE )
       do k = KS, KE
          ! x
          if ( outj .and. .not. PRC_TwoD ) then
             cp = mf(k,i,jc,XDIR)
             call t39_count( mf(k,i,j,XDIR), cp, t39_fac_of( f, j, .false. ), nbad, nunsc, npts )
          end if
          ! y
          if ( outi ) then
             cp = mf(k,ic,j,YDIR)
             call t39_count( mf(k,i,j,YDIR), cp, t39_fac_of( f, i, .true. ), nbad, nunsc, npts )
          end if
          ! z
          if ( outj ) then
             cp = mf(k,i,jc,ZDIR)
             fac = t39_fac_of( f, j, .false. )
          else
             cp = mf(k,ic,j,ZDIR)
             fac = t39_fac_of( f, i, .true. )
          end if
          call t39_count( mf(k,i,j,ZDIR), cp, fac, nbad, nunsc, npts )
       end do
    end do
    end do
    nbad = gsum( nbad )
    nunsc = gsum( nunsc )
    npts = gsum( npts )
  end subroutine t39_halo

  !> T39 (a): count a point v of the halo against the copy c and the ratio fc
  subroutine t39_count( v, c, fc, nbad, nunsc, npts )
    real(RP), intent(in)    :: v, c, fc
    real(DP), intent(inout) :: nbad, nunsc, npts
    npts = npts + 1.0_DP
    if ( v /= c * fc ) nbad = nbad + 1.0_DP
    if ( v /= c ) nunsc = nunsc + 1.0_DP
  end subroutine t39_count

  !> T39: the ratio of t39_set_fac (f) of the halo cell n in x (inx) or in y
  real(RP) function t39_fac_of( f, n, inx )
    integer, intent(in) :: f, n
    logical, intent(in) :: inx
    integer :: n0, n1
    t39_fac_of = 1.0_RP
    if ( f /= 2 ) return
    n0 = merge( IS, JS, inx )
    n1 = merge( IE, JE, inx )
    if ( n < n0 ) then
       t39_fac_of = 0.5_RP + 0.125_RP * real( n0-1-n, RP )
    else if ( n > n1 ) then
       t39_fac_of = 1.5_RP + 0.125_RP * real( n-n1-1, RP )
    end if
  end function t39_fac_of

  !-----------------------------------------------------------------------------
  !> T19 (one-off, argument "hevi2heve"; not in make run): FVM-HEVE against FVM-HEVI of a library built with
  !! -DDEBUG_HEVI2HEVE (the vertical terms of FVM-HEVI made explicit, with its own kernels), with CD2 and CD4: one
  !! direct short step (the five variables, the three mass fluxes and the fluxes of RHOT) and ATMOS_DYN (RK4; the
  !! five variables and QV). Fails without the macro (the differences are O(dt^2))
  subroutine test_t19
    character(len=3), parameter :: FT(2) = [ 'CD2', 'CD4' ]
    character(len=8), parameter :: SCH(2) = [ 'FVM-HEVI', 'FVM-HEVE' ]
    character(len=4), parameter :: VNAME(6) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT', 'QV  ' ]
    character(len=1), parameter :: DNAME(3) = [ 'Z', 'X', 'Y' ]
    real(RP), allocatable :: rk(:,:,:,:,:), mf(:,:,:,:,:), tf(:,:,:,:,:), mflx(:,:,:,:), resq(:,:,:,:,:)
    real(DP) :: dmax
    integer :: n, s, iv, l, ke_, iee_

    allocate( rk(KA,IA,JA,5,2), mf(KA,IA,JA,3,2), tf(KA,IA,JA,3,2), mflx(KA,IA,JA,3), resq(KA,IA,JA,QA,2) )
    iee_ = IE
    if ( PRC_TwoD ) iee_ = IS
    dmax = 0.0_DP
    do n = 1, 2
       do s = 1, 2
          call set_fields
          state(:,:,:,:) = state_init(:,:,:,:)
          call setup_dyn( SCH(s), 'RK4', ftype_=FT(n) )
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( rk(:,:,:,:,s), mflx, tf(:,:,:,:,s), divdmp_coef )
          mf(:,:,:,:,s) = mflx(:,:,:,:)
          call ATMOS_DYN_finalize
       end do
       do iv = 1, 5
          ke_ = KE
          if ( iv == 2 ) ke_ = KE - 1
          call t19_check( FT(n)//' short step '//VNAME(iv), rk(KS:ke_,IS:iee_,JS:JE,iv,1), rk(KS:ke_,IS:iee_,JS:JE,iv,2), dmax )
       end do
       do l = 1, 3
          if ( l == XDIR .and. PRC_TwoD ) cycle
          ke_ = KE
          if ( l == ZDIR ) ke_ = KE - 1
          call t19_check( FT(n)//' mass flux '//DNAME(l), mf(KS:ke_,IS:IE,JS:JE,l,1), mf(KS:ke_,IS:IE,JS:JE,l,2), dmax )
          call t19_check( FT(n)//' RHOT flux '//DNAME(l), tf(KS:ke_,IS:IE,JS:JE,l,1), tf(KS:ke_,IS:IE,JS:JE,l,2), dmax )
       end do
       call set_fields
       do s = 1, 2
          call run_dyn( SCH(s), 'RK4', rk(:,:,:,:,s), resq(:,:,:,:,s), ftype_=FT(n) )
       end do
       do iv = 1, 6
          if ( iv <= 5 ) then
             call t19_check( FT(n)//' ATMOS_DYN '//VNAME(iv), rk(KS:KE,IS:IE,JS:JE,iv,1), rk(KS:KE,IS:IE,JS:JE,iv,2), dmax )
          else
             call t19_check( FT(n)//' ATMOS_DYN '//VNAME(iv), resq(KS:KE,IS:IE,JS:JE,I_QV,1), &
                  resq(KS:KE,IS:IE,JS:JE,I_QV,2), dmax )
          end if
       end do
    end do
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
         'test_atmos_dyn_hevi_massflux: T19 the largest difference / (eps * scale) = ', dmax
    deallocate( rk, mf, tf, mflx, resq )
    call set_fields
  end subroutine test_t19

  !> T19: check b against a (check_scaled with TOL19; the scale is the largest |a|) and keep the largest difference
  subroutine t19_check( label, a, b, dmax )
    character(len=*), intent(in)    :: label
    real(RP),         intent(in)    :: a(:,:,:), b(:,:,:)
    real(DP),         intent(inout) :: dmax
    real(DP) :: scale, diff
    scale = gmaxabs( a )
    diff = gmax( real( maxval( abs( b - a ) ), DP ) ) / ( scale * real( epsilon(1.0_RP), DP ) )
    dmax = max( dmax, diff )
    call check_scaled( 'T19', label//' FVM-HEVE vs FVM-HEVI (DEBUG_HEVI2HEVE)', a, b, scale, TOL19 )
  end subroutine t19_check

  !> the sum over all the processes
  real(DP) function gsum( val )
    real(DP), intent(in) :: val
    real(DP) :: sbuf(1), rbuf(1)
    integer :: ierr
    sbuf(1) = val
    call MPI_Allreduce(sbuf, rbuf, 1, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    gsum = rbuf(1)
  end function gsum

  !> exchange the five 3-D arrays with the neighbour processes (FILL_BND = .false.), as the state in the large step
  subroutine exchange5( a )
    real(RP), intent(inout) :: a(:,:,:,:)
    integer :: iv
    do iv = 1, 5
       call COMM_vars8( a(:,:,:,iv), iv )
    end do
    do iv = 1, 5
       call COMM_wait( a(:,:,:,iv), iv, .false. )
    end do
  end subroutine exchange5

  !-----------------------------------------------------------------------------
  !> SE: one direct call of the slow terms of the split-explicit short step with the fields of the module: state is the
  !! state of the stage and state0 that at the time n (the beginning of the large step); mflx: the mass flux given (the
  !! held faces at the lateral boundaries)
  !! and, at the first stage, returned; tflx: the fluxes of RHOT (first stage); tse: the slow tendencies of DENS, MOMZ,
  !! MOMX, MOMY and RHOT (those of DENS and RHOT only at the first stage); momflx_: if given, the momentum fluxes of
  !! the slow terms (hist_momflx; T36). The slow terms have no divergence damping (issue #3986)
  subroutine se_slow( first, mflx, tflx, tse, momflx_, last_ )
    logical,  intent(in)    :: first
    real(RP), intent(inout) :: mflx(KA,IA,JA,3)
    real(RP), intent(out)   :: tflx(KA,IA,JA,3)
    real(RP), intent(inout) :: tse(KA,IA,JA,5)
    real(RP), intent(out), optional :: momflx_(KA,IA,JA,3,3)
    ! last_: the argument last of the slow terms (the last stage of the large step; .false. if not given; T37)
    logical,  intent(in),  optional :: last_
    real(RP), allocatable :: momflx(:,:,:,:,:), sn(:,:,:,:), tn(:,:,:,:), nd(:,:,:,:,:)
    integer :: d
    logical :: last
    last = .false.
    if ( present(last_) ) last = last_
    ! the mass flux of the first stage is computed from the state at the time n: the stage must be that state
    if ( first ) call AssertEqual( 'se_slow: the stage is the state at the time n at the first stage', .true., &
         all( state(:,:,:,:) == state0(:,:,:,:) ) )
    allocate( momflx(KA,IA,JA,3,3) )
    tflx(:,:,:,:) = 0.0_RP
    ! the stage, the tendencies, num_diff and the mass flux in the form of the new variables (on all the
    ! points); DENS0, MOMZ0, RHOT0, DPRES0 and REF_dens in the present form
    allocate( sn(KA,IA,JA,5), tn(KA,IA,JA,5), nd(KA,IA,JA,5,3) )
    call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
         state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
         tse(:,:,:,1), tse(:,:,:,2), tse(:,:,:,3), tse(:,:,:,4), tse(:,:,:,5) )
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    if ( .not. num_diff_area ) call numdiff_to_area( nd )
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    call ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms( &
         tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
         mflx, tflx, momflx, &
         sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
         state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,5), &
         dpres0, coriolis, nd, wdamp_coef, &
         CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         phi, gsqrt, j13g, j23g, J33G, mapf, ref_dens, &
         BND_W, BND_E, BND_S, BND_N, PRC_TwoD, first, last, present(momflx_) )
    if ( present(momflx_) ) momflx_(:,:,:,:,:) = momflx(:,:,:,:,:)
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_present( mflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
       call ATMOS_DYN_FVM_massflux_flux_to_present( tflx(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    if ( PRC_TwoD ) tflx(:,:,:,XDIR) = 0.0_RP
    ! back to the present form on the inner cells (division by the coefficients)
    call se_to_present( tn, tse, 1 )
    deallocate( sn, tn, nd )
    deallocate( momflx )
  end subroutine se_slow

  !> SE: one direct call of the fast step of the split-explicit short step: dev, the deviations of DENS, MOMZ, MOMX, MOMY
  !! and RHOT from the time n (updated), mflx_se and tflx_se the fluxes of the deviations (mflx_se inout: its values that
  !! the step does not write are kept, zero as the large step gives them), dens0 and rhot0 the state at the time n, tse
  !! the slow tendencies, tphys the physics tendencies and dt the short time step. The exchanges of DMOMX, DMOMY, DDENS
  !! and DRHOT are those of the direct calls (the IDs set to 3, 4, 1 and 5 before each call: the large step of a setup
  !! sets those of its registration). In the present form (FVM-HEVI-SplitExplicit of develop). The deviations are
  !! returned on the inner cells only (se_to_present): the callers exchange them. cd_: the coefficient of the
  !! divergence damping (divdmp_coef if not given; issue #3986: the change of dTheta over the step, applied after it).
  !! stage_last_: the argument stage_last of the fast step (the last short step of the stage; .false. if not given:
  !! with it and cd_ = 0 the step does not exchange the halos of DDENS and DRHOT, which se_to_present drops anyway)
  subroutine se_fast( dev, mflx_se, tflx_se, dens0, rhot0, tse, tphys, dt, noslow_, last_, cd_, stage_last_ )
    real(RP), intent(inout) :: dev(KA,IA,JA,5)
    real(RP), intent(inout) :: mflx_se(KA,IA,JA,3)
    real(RP), intent(out)   :: tflx_se(KA,IA,JA,3)
    real(RP), intent(in)    :: dens0(KA,IA,JA), rhot0(KA,IA,JA)
    real(RP), intent(in)    :: tse(KA,IA,JA,5), tphys(KA,IA,JA,5)
    real(RP), intent(in)    :: dt
    logical,  intent(in), optional :: noslow_
    ! last_: the argument last of the fast step (the last short step of the last stage; .false. if not given; T37)
    logical,  intent(in), optional :: last_
    real(RP), intent(in), optional :: cd_
    logical,  intent(in), optional :: stage_last_
    real(RP), allocatable :: dn(:,:,:,:), tsn(:,:,:,:), tpn(:,:,:,:), nd(:,:,:,:,:), rt2pn(:,:,:)
    real(RP), allocatable :: sn(:,:,:,:), tsl(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), momflx(:,:,:,:,:)
    real(RP) :: cd
    logical :: noslow, last, stage_last
    integer :: d
    last = .false.
    if ( present(last_) ) last = last_
    stage_last = .false.
    if ( present(stage_last_) ) stage_last = stage_last_
    cd = divdmp_coef
    if ( present(cd_) ) cd = cd_
    noslow = .false.
    if ( present(noslow_) ) noslow = noslow_
    ! the exchanges of DMOMX, DMOMY, DDENS and DRHOT of a direct call are not those registered by the large step
    call ATMOS_DYN_Tstep_short_split_explicit_set_vid( 3, 4, 1, 5 )
    tflx_se(:,:,:,:) = 0.0_RP
    allocate( dn(KA,IA,JA,5), tsn(KA,IA,JA,5), tpn(KA,IA,JA,5), nd(KA,IA,JA,5,3), rt2pn(KA,IA,JA) )
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    call numdiff_to_area( nd )
    rt2pn(:,:,:) = rt2p(:,:,:) * RVOL_XYZ(:,:,:)
    if ( .not. noslow ) then
       ! the slow terms of the first stage on dens0 and rhot0 (the potential temperature of the time n of the fast
       ! step, a module array of the scheme); their outputs are discarded
       allocate( sn(KA,IA,JA,5), tsl(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), momflx(KA,IA,JA,3,3) )
       call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
            dens0, state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), rhot0 )
       tsl(:,:,:,:) = 0.0_RP
       mf(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms( &
            tsl(:,:,:,1), tsl(:,:,:,2), tsl(:,:,:,3), tsl(:,:,:,4), tsl(:,:,:,5), &
            mf, tf, momflx, &
            sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
            dens0, state0(:,:,:,2), rhot0, &
            dpres0, coriolis, nd, wdamp_coef, &
            CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
            phi, gsqrt, j13g, j23g, J33G, mapf, ref_dens, &
            BND_W, BND_E, BND_S, BND_N, PRC_TwoD, .true., .false., .false. )
       deallocate( sn, tsl, mf, tf, momflx )
    end if
    call ATMOS_DYN_FVM_massflux_to_nv( dn(:,:,:,1), dn(:,:,:,2), dn(:,:,:,3), dn(:,:,:,4), dn(:,:,:,5), &
         dev(:,:,:,1), dev(:,:,:,2), dev(:,:,:,3), dev(:,:,:,4), dev(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( tsn(:,:,:,1), tsn(:,:,:,2), tsn(:,:,:,3), tsn(:,:,:,4), tsn(:,:,:,5), &
         tse(:,:,:,1), tse(:,:,:,2), tse(:,:,:,3), tse(:,:,:,4), tse(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( tpn(:,:,:,1), tpn(:,:,:,2), tpn(:,:,:,3), tpn(:,:,:,4), tpn(:,:,:,5), &
         tphys(:,:,:,1), tphys(:,:,:,2), tphys(:,:,:,3), tphys(:,:,:,4), tphys(:,:,:,5) )
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx_se(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    call ATMOS_DYN_Tstep_short_split_explicit( &
         dn(:,:,:,1), dn(:,:,:,2), dn(:,:,:,3), dn(:,:,:,4), dn(:,:,:,5), &
         mflx_se, tflx_se, &
         tpn(:,:,:,1), tpn(:,:,:,2), tpn(:,:,:,3), tpn(:,:,:,4), tpn(:,:,:,5), &
         tsn(:,:,:,1), tsn(:,:,:,2), tsn(:,:,:,3), tsn(:,:,:,4), tsn(:,:,:,5), &
         rt2pn, wdamp_coef, cd, &
         CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         phi, gsqrt, j13g, j23g, J33G, mapf, &
         BND_W, BND_E, BND_S, BND_N, PRC_TwoD, dt, last, stage_last )
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_present( mflx_se(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
       call ATMOS_DYN_FVM_massflux_flux_to_present( tflx_se(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    if ( PRC_TwoD ) tflx_se(:,:,:,XDIR) = 0.0_RP
    ! the deviations back to the present form on the inner cells (MOMZ also at KS-1 and KE)
    call se_to_present( dn, dev, 0 )
    deallocate( dn, tsn, tpn, nd, rt2pn )
  end subroutine se_fast

  !> SE: the fields an of the new variables (D, Z, X, Y, Theta, or their tendencies) back to the present form a, on
  !! the inner cells (a division by the coefficient of the forward conversion): k = KS to KE, MOMZ KS-1 to KE (kz = 0)
  !! or KS to KE-1 (kz = 1); MOMX not at the held face IE (BND_E), MOMY not at JE (BND_N); the other points of a are
  !! not changed
  subroutine se_to_present( an, a, kz )
    real(RP), intent(in)    :: an(KA,IA,JA,5)
    real(RP), intent(inout) :: a(KA,IA,JA,5)
    integer,  intent(in)    :: kz
    integer :: k, i, j
    do j = JS, JE
    do i = IS, IE
       do k = KS, KE
          a(k,i,j,1) = an(k,i,j,1) / VOL_XYZ(k,i,j)
          if ( .not. ( BND_E .and. i == IE ) ) a(k,i,j,3) = an(k,i,j,3) / AREAX_UYZ(k,i,j)
          if ( .not. ( BND_N .and. j == JE ) ) a(k,i,j,4) = an(k,i,j,4) / AREAY_XVZ(k,i,j)
          a(k,i,j,5) = an(k,i,j,5) / VOL_XYZ(k,i,j)
       end do
       do k = KS-1+kz, KE-kz
          a(k,i,j,2) = an(k,i,j,2) / AREAZJ_XY(i,j)
       end do
    end do
    end do
  end subroutine se_to_present

  !> SE: the inputs of the case r (set_fields_t12, exactly representable), and the deviations from the time n (se_dev)
  !! and the slow tendencies (se_tse) given to the fast step: multiples of powers of two of the hash, zero in the halos
  !! at the lateral boundaries of the domain, at the held faces MOMX(IE) and MOMY(JE) there, outside KS to KE and for
  !! MOMZ outside KS to KE-1, as the large step gives them.
  !! r = 1 (F1): one fast substep: the full fields of R4 (the full metric, map factors, num_diff, RT2P varying in k,
  !!             the divergence damping, the Rayleigh damping, the physics tendencies of the short step), se_dev, se_tse.
  !! r = 2 (F2a): the slow terms at the first stage: the stage is the state at the time n with flow (R4), num_diff of
  !!             all the variables, the held mass fluxes with offsets.
  !! r = 3 (F2b): the slow terms at a later stage with the momenta of the stage zero: MOMZ0, DDIV, num_diff of the
  !!             momenta, DENS0 - REF_dens and DPRES0 with the offsets at KS-1 and KE+1 (R4) remain.
  !! r = 4 (F3): ATMOS_DYN at rest at the time n (R2) with the physics tendencies of all the variables.
  !! r = 7 (F3z): the inputs of F3 (run without the divergence damping).
  subroutine se_fields( r, live_ )
    integer, intent(in) :: r
    logical, intent(in), optional :: live_ ! the fields of set_fields (T26) in place of those of set_fields_t12
    real(RP), parameter :: E3 = 0.125_RP, E5 = 0.03125_RP, E6 = 0.015625_RP, E10 = 0.0009765625_RP
    real(RP), parameter :: E13 = 0.0001220703125_RP, E16 = 0.0000152587890625_RP
    real(RP), parameter :: CD(5) = [ E10, E6, E5, E5, E3 ]     ! the deviations
    real(RP), parameter :: CS(5) = [ E16, E10, E10, E10, E13 ] ! the slow tendencies
    integer :: k, i, j, n
    logical :: live
    live = .false.
    if ( present(live_) ) live = live_
    se_live = live
    select case ( r )
    case ( 1, 2, 3, 5 )
       if ( live ) then
          call set_fields
       else
          call set_fields_t12( 4 )
       end if
       state(:,:,:,:) = state0(:,:,:,:)
       if ( r == 3 ) state(:,:,:,2:4) = 0.0_RP
       ! F4: ATMOS_DYN from the initial state with flow
       if ( r == 5 ) state(:,:,:,:) = state_init(:,:,:,:)
    case ( 4, 6, 7 )
       if ( live ) then
          call set_fields
          state_init(:,:,:,2:4) = 0.0_RP
          state(:,:,:,:) = state_init(:,:,:,:)
       else
          call set_fields_t12( 2 )
       end if
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          tend(k,i,j,1) = E16 * se_h(111,k,i,j)
          tend(k,i,j,2) = E13 * se_h(112,k,i,j)
          tend(k,i,j,4) = E10 * se_h(113,k,i,j)
       end do
       end do
       end do
    end select
    se_dev(:,:,:,:) = 0.0_RP
    se_tse(:,:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
       if ( ( BND_W .and. i < IS ) .or. ( BND_E .and. i > IE ) .or. ( BND_S .and. j < JS ) .or. ( BND_N .and. j > JE ) ) &
            cycle
       do k = KS, KE
          do n = 1, 5
             se_dev(k,i,j,n) = CD(n) * se_h(100+n,k,i,j)
             se_tse(k,i,j,n) = CS(n) * se_h(105+n,k,i,j)
          end do
       end do
       se_dev(KE,i,j,2) = 0.0_RP
       if ( BND_E .and. i == IE ) se_dev(:,i,j,3) = 0.0_RP
       if ( BND_N .and. j == JE ) se_dev(:,i,j,4) = 0.0_RP
    end do
    end do
  end subroutine se_fields

  !> SE: the field s of the inputs of se_fields: wave (the fields of set_fields, se_live) or hw (exactly representable)
  real(RP) function se_h( s, k, i, j )
    integer, intent(in) :: s, k, i, j
    if ( se_live ) then
       se_h = wave( s, k, i, j )
    else
       se_h = hw( s, k, i, j )
    end if
  end function se_h

  !> SE: the code of the field f of the case r (0 if none): 1-5 DENS, MOMZ, MOMX, MOMY, RHOT (F1: the deviations after
  !! the substep; F3: the increments from the initial state), 6 QV (increment), 7-9 the mass fluxes (z, x, y), 10-12
  !! the fluxes of RHOT (z, x, y), 13-17 the slow tendencies of DENS, MOMZ, MOMX, MOMY, RHOT; no fluxes in x in 2-D
  integer function se_code( r, f )
    integer, intent(in) :: r, f
    integer, parameter :: C1(11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ], C1TWOD(9) = [ 1, 2, 3, 4, 5, 7, 9, 10, 12 ]
    integer, parameter :: C2(8) = [ 13, 17, 7, 8, 9, 10, 11, 12 ], C2TWOD(6) = [ 13, 17, 7, 9, 10, 12 ]
    integer, parameter :: C3(3) = [ 14, 15, 16 ], C4(6) = [ 1, 2, 3, 4, 5, 6 ]
    integer, parameter :: C6(10) = [ 1, 2, 3, 4, 5, 18, 19, 20, 21, 22 ]
    se_code = 0
    select case ( r )
    case ( 1 )
       if ( PRC_TwoD ) then
          if ( f <= size(C1TWOD) ) se_code = C1TWOD(f)
       else
          if ( f <= size(C1) ) se_code = C1(f)
       end if
    case ( 2 )
       if ( PRC_TwoD ) then
          if ( f <= size(C2TWOD) ) se_code = C2TWOD(f)
       else
          if ( f <= size(C2) ) se_code = C2(f)
       end if
    case ( 3 )
       if ( f <= size(C3) ) se_code = C3(f)
    case ( 4, 5, 7 )
       if ( f <= size(C4) ) se_code = C4(f)
    case ( 6 )
       if ( f <= size(C6) ) se_code = C6(f)
    end select
  end function se_code

  !> SE: the number of the fields of the case r
  integer function se_nf( r )
    integer, intent(in) :: r
    integer :: f
    se_nf = 0
    do f = 1, SENF
       if ( se_code(r,f) > 0 ) se_nf = f
    end do
  end function se_nf

  !> SE: the name of the case r
  character(len=3) function se_cname( r )
    integer, intent(in) :: r
    character(len=3), parameter :: CN(7) = [ 'F1 ', 'F2a', 'F2b', 'F3 ', 'F4 ', 'F5 ', 'F3z' ]
    se_cname = CN(r)
  end function se_cname

  !> SE: the name of the field of the code c
  character(len=8) function se_fname( c )
    integer, intent(in) :: c
    character(len=8), parameter :: VN(22) = [ 'DENS   ', 'MOMZ   ', 'MOMX   ', 'MOMY   ', 'RHOT   ', 'QV     ', &
                                              'MFLXZ  ', 'MFLXX  ', 'MFLXY  ', 'TFLXZ  ', 'TFLXX  ', 'TFLXY  ', &
                                              'DENS_T ', 'MOMZ_T ', 'MOMX_T ', 'MOMY_T ', 'RHOT_T ', &
                                              'DENS_AV', 'MOMZ_AV', 'MOMX_AV', 'MOMY_AV', 'RHOT_AV' ]
    se_fname = VN(c)
  end function se_fname

  !> SE: the points of the field of the code c of the case r that are compared (written by the scheme of develop and
  !! meaningful): k0, k1, i0, i1, j0, j1. The cells KS to KE (MOMZ and its tendency KS to KE-1, in F1 KS-1 to KE with the
  !! zeros at KS-1 and KE), MOMX to min(IE,IEH), MOMY to min(JE,JEH); the mass fluxes on KS to KE (KS to KE-1 in z): x
  !! from IS-1 (IS at the western boundary) to min(IE,IEH), y likewise, z on the inner columns (develop also writes the
  !! column IS-1 at the first stage, which the large step replaces by the exchange); the fluxes of RHOT on KS to KE
  !! (KS to KE-1 in z), x from IS-1 to IE, y from JS-1 to JE
  subroutine se_range( r, c, rng )
    integer, intent(in)  :: r, c
    integer, intent(out) :: rng(6)
    rng(:) = [ KS, KE, IS, IE, JS, JE ]
    select case ( c )
    case ( 2 )
       if ( r == 1 ) then
          rng(1) = KS - 1
       else
          rng(2) = KE - 1
       end if
    case ( 3, 15, 20 )
       rng(4) = min( IE, IEH )
    case ( 4, 16, 21 )
       rng(6) = min( JE, JEH )
    case ( 7, 10, 14, 19 )
       rng(2) = KE - 1
    case ( 8 )
       rng(3) = IS - merge( 0, 1, BND_W )
       rng(4) = min( IE, IEH )
    case ( 9 )
       rng(5) = JS - merge( 0, 1, BND_S )
       rng(6) = min( JE, JEH )
    case ( 11 )
       rng(3) = IS - 1
    case ( 12 )
       rng(5) = JS - 1
    end select
  end subroutine se_range

  !> SE: the fixed scales of the fields of the case r from its inputs: max|DENS|, max|RHOT|, max|QV| of the state at
  !! the time n (the initial state in F3), 10 m/s times them for the momenta, the mass fluxes and the fluxes of RHOT,
  !! and those times 10 m/s / 500 m for the slow tendencies (the scale of the advection over a cell)
  subroutine se_scales( r, scl )
    integer,  intent(in)  :: r
    real(DP), intent(out) :: scl(:)
    real(DP), parameter :: RATE = 10.0_DP / 500.0_DP
    real(DP) :: sd, sr, sq
    integer  :: f
    if ( r >= 4 ) then
       sd = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,1) )
       sr = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,5) )
    else
       sd = gmaxabs( state0(KS:KE,IS:IE,JS:JE,1) )
       sr = gmaxabs( state0(KS:KE,IS:IE,JS:JE,5) )
    end if
    sq = gmaxabs( q_init(KS:KE,IS:IE,JS:JE,I_QV) )
    scl(:) = 1.0_DP
    do f = 1, se_nf(r)
       select case ( se_code(r,f) )
       case ( 1, 18 )
          scl(f) = sd
       case ( 2:4, 7:9, 19:21 )
          scl(f) = 10.0_DP * sd
       case ( 5, 22 )
          scl(f) = sr
       case ( 6 )
          scl(f) = sq
       case ( 10:12 )
          scl(f) = 10.0_DP * sr
       case ( 13 )
          scl(f) = RATE * sd
       case ( 14:16 )
          scl(f) = RATE * 10.0_DP * sd
       case ( 17 )
          scl(f) = RATE * sr
       end select
    end do
  end subroutine se_scales

  !> SE: the checksums of the inputs of the case set by se_fields (those of T12 and se_dev, se_tse)
  subroutine se_checksums( cx, cp )
    use iso_fortran_env, only: int64
    integer(int64), intent(out) :: cx(SENIN), cp(SENIN)
    call t12_checksums( cx(1:T12NIN), cp(1:T12NIN) )
    call t12_csum( se_dev, size(se_dev), cx(T12NIN+1), cp(T12NIN+1) )
    call t12_csum( se_tse, size(se_tse), cx(T12NIN+2), cp(T12NIN+2) )
  end subroutine se_checksums

  !> SE: the name of the input m
  character(len=10) function se_inname( m )
    integer, intent(in) :: m
    if ( m <= T12NIN ) then
       se_inname = T12IN(m)
    else if ( m == T12NIN + 1 ) then
       se_inname = 'se_dev'
    else
       se_inname = 'se_tse'
    end if
  end function se_inname

  !> SE: run the case r with the dynamics dtype and the control ctl (0: none; otherwise an input times 1 + 2^-20, se_ctl);
  !! out: the fields of the case (se_code) on all the points
  subroutine se_run( r, ctl, dtype, out, live_ )
    integer,          intent(in)  :: r, ctl
    character(len=*), intent(in)  :: dtype
    real(RP),         intent(out) :: out(KA,IA,JA,SENF)
    logical,          intent(in), optional :: live_ ! the fields of set_fields (se_fields)
    real(RP), allocatable :: dev(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), tse(:,:,:,:), res(:,:,:,:), resq(:,:,:,:)
    real(RP), allocatable :: tp(:,:,:,:)
    real(RP) :: fac, f2, nd6
    integer  :: f, c
    out(:,:,:,:) = 0.0_RP
    nd6 = 1.0E-3_RP
    ! the factor of the controls: 1 + 2^-20 in double precision; in single precision (T26 only) 1 + 2^-1, as 2^-20 is a
    ! few units of epsilon there and the changes are far below the tolerance in units of epsilon times the scale
    f2 = 1.0_RP + merge( 2.0_RP**(-20), 2.0_RP**(-1), RP == DP )
    fac = 1.0_RP
    call se_fields( r, live_ )
    select case ( r * 100 + ctl )
    case ( 101, 307, 401, 501, 701 )
       fac = f2
    case ( 102 )
       rt2p(:,:,:) = rt2p(:,:,:) * f2
    case ( 103, 302 )
       phi(KS-1,:,:) = phi(KS-1,:,:) * f2
       phi(KE+1,:,:) = phi(KE+1,:,:) * f2
    case ( 104, 304 )
       wdamp_coef(:) = wdamp_coef(:) * f2
    case ( 105, 306 )
       ddiv(:,:,:) = ddiv(:,:,:) * f2
    case ( 106 )
       se_tse(:,:,:,:) = se_tse(:,:,:,:) * f2
    case ( 107 )
       tend_s(:,:,:,:) = tend_s(:,:,:,:) * f2
    case ( 201 )
       num_diff(:,:,:,I_DENS,:) = num_diff(:,:,:,I_DENS,:) * f2
    case ( 202 )
       mflx_init(:,:,:,:) = mflx_init(:,:,:,:) * f2
    case ( 203 )
       num_diff(:,:,:,I_RHOT,:) = num_diff(:,:,:,I_RHOT,:) * f2
    case ( 301 )
       dpres0(:,:,:) = dpres0(:,:,:) * f2
    case ( 303 )
       ref_dens(:,:,:) = ref_dens(:,:,:) * f2
    case ( 305 )
       state0(:,:,:,2) = state0(:,:,:,2) * f2
    case ( 308 )
       num_diff(:,:,:,I_MOMZ:I_MOMY,:) = num_diff(:,:,:,I_MOMZ:I_MOMY,:) * f2
    case ( 402, 702 )
       wdamp_tau = wdamp_tau / f2
    case ( 403, 703 )
       tend(:,:,:,5) = tend(:,:,:,5) * f2
    case ( 601 )
       nd6 = nd6 * f2
    end select
    select case ( r )
    case ( 1 )
       allocate( dev(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), tp(KA,IA,JA,5) )
       call setup_dyn( dtype, 'EULER', ftype_='CD4' )
       dev(:,:,:,:) = se_dev(:,:,:,:)
       mf(:,:,:,:) = 0.0_RP
       if ( se_live ) then
          call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts * fac )
       else
          ! the frozen reference of develop has the divergence damping of develop: the scheme runs without the
          ! damping, which is given from its definition as a physics tendency (se_old_ddiv)
          tp(:,:,:,:) = tend_s(:,:,:,:)
          call se_old_ddiv( ddiv, dts * fac, tp )
          call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tp, dts * fac, cd_ = 0.0_RP )
       end if
       call ATMOS_DYN_finalize
       do f = 1, se_nf(r)
          c = se_code(r,f)
          select case ( c )
          case ( 1:5 )
             out(:,:,:,f) = dev(:,:,:,c)
          case ( 7:9 )
             out(:,:,:,f) = mf(:,:,:,c-6)
          case ( 10:12 )
             out(:,:,:,f) = tf(:,:,:,c-9)
          end select
       end do
       deallocate( dev, mf, tf, tp )
    case ( 2, 3 )
       allocate( mf(KA,IA,JA,3), tf(KA,IA,JA,3), tse(KA,IA,JA,5) )
       call setup_dyn( dtype, 'EULER', ftype_='CD4' )
       mf(:,:,:,:) = mflx_init(:,:,:,:)
       tse(:,:,:,:) = 0.0_RP
       if ( r == 3 ) then
          ! F2b: the slow terms without the divergence damping, and the damping of develop from its definition
          call se_slow( .false., mf, tf, tse )
          call se_old_ddiv( ddiv, dtl * fac, tse )
       else
          call se_slow( .true., mf, tf, tse )
       end if
       call ATMOS_DYN_finalize
       do f = 1, se_nf(r)
          c = se_code(r,f)
          select case ( c )
          case ( 7:9 )
             out(:,:,:,f) = mf(:,:,:,c-6)
          case ( 10:12 )
             out(:,:,:,f) = tf(:,:,:,c-9)
          case ( 13:17 )
             out(:,:,:,f) = tse(:,:,:,c-12)
          end select
       end do
       deallocate( mf, tf, tse )
    case ( 4, 7 )
       allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
       ! the large EULER with four short steps (F3z: without the divergence damping)
       ! (the records of develop: without the pressure change by the tendencies of the tracers, issue #4111)
       call run_dyn( dtype, 'EULER', res, resq, dtl_ = 4.0_RP * dts * fac, dts_ = dts * fac, ftype_='CD4', &
            cd_ = merge( 0.0_RP, divdmp_coef, r == 7 ), comp_=.true. )
       do f = 1, 5
          out(:,:,:,f) = res(:,:,:,f) - state_init(:,:,:,f)
       end do
       out(:,:,:,6) = resq(:,:,:,I_QV) - q_init(:,:,:,I_QV)
       deallocate( res, resq )
    case ( 5 )
       allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
       ! the large RK2 with three short steps per stage, with flow
       call run_dyn( dtype, 'EULER', res, resq, dtl_ = dtl * fac, dts_ = dts * fac, ftype_='CD4', &
            tlarge_='RK2' )
       do f = 1, 5
          out(:,:,:,f) = res(:,:,:,f) - state_init(:,:,:,f)
       end do
       out(:,:,:,6) = resq(:,:,:,I_QV) - q_init(:,:,:,I_QV)
       deallocate( res, resq )
    case ( 6 )
       allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
       ! the large EULER with four short steps, USE_AVERAGE and EVAL_TYPE_NUMFILTER = 'FILTER' (the control 9: without
       ! the filter, TENDENCY)
       call run_dyn( dtype, 'EULER', res, resq, dtl_ = 4.0_RP * dts, dts_ = dts, ftype_='CD4', &
            use_av_=.true., nd_=nd6, filter_=( ctl /= 9 ) )
       do f = 1, 5
          out(:,:,:,f) = res(:,:,:,f) - state_init(:,:,:,f)
          out(:,:,:,5+f) = state_av(:,:,:,f) - state_init(:,:,:,f)
       end do
       deallocate( res, resq )
    end select
    wdamp_tau = 10.0_RP
  end subroutine se_run

  !> SE: add to the tendencies t (in the present form) the divergence damping of develop from its definition (the
  !! form of develop in the new variables, divdmp_coef / dt * VOL * (the difference of dd), divided by the coefficient
  !! of the conversion of the momentum): MOMZ on KS to KE-1, MOMX (not in 2-D, not at the held face IE) and MOMY (not
  !! at the held face JE) on the inner cells. dt: the time step of the call (the fast step or the slow terms). The
  !! frozen references of develop F1 and F2b were written with this damping in the library (issue #3986)
  subroutine se_old_ddiv( dd, dt, t )
    real(RP), intent(in)    :: dd(KA,IA,JA)
    real(RP), intent(in)    :: dt
    real(RP), intent(inout) :: t(KA,IA,JA,5)
    integer :: k, i, j
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       if ( k < KE ) t(k,i,j,2) = t(k,i,j,2) &
            + divdmp_coef / dt * VOL_XYW(k,i,j) * ( dd(k+1,i,j) - dd(k,i,j) ) / AREAZJ_XY(i,j)
       if ( .not. PRC_TwoD .and. .not. ( BND_E .and. i == IE ) ) t(k,i,j,3) = t(k,i,j,3) &
            + divdmp_coef / dt * VOL_UYZ(k,i,j) * ( dd(k,i+1,j) - dd(k,i,j) ) / AREAX_UYZ(k,i,j)
       if ( .not. ( BND_N .and. j == JE ) ) t(k,i,j,4) = t(k,i,j,4) &
            + divdmp_coef / dt * VOL_XVZ(k,i,j) * ( dd(k,i,j+1) - dd(k,i,j) ) / AREAY_XVZ(k,i,j)
    end do
    end do
    end do
  end subroutine se_old_ddiv

  !> SE: the fields of the case r that the control ctl must move beyond the tolerance (codes; 0 for none);
  !! nctl: the number of the controls of the case
  subroutine se_ctl( r, ctl, label, codes, nctl )
    integer,          intent(in)  :: r, ctl
    character(len=*), intent(out) :: label
    integer,          intent(out) :: codes(17)
    integer,          intent(out) :: nctl
    integer :: c, c2
    codes(:) = 0
    label = ''
    select case ( r )
    case ( 1 )
       nctl = 7
       select case ( ctl )
       case ( 1 )
          label = 'dt'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 2 )
          label = 'RT2P'
          codes(1:5) = [ 1, 2, 3, 4, 5 ]
       case ( 3 )
          label = 'PHI(KS-1,KE+1)'
          codes(1:2) = [ 3, 4 ]
       case ( 4 )
          label = 'wdamp_coef'
          codes(1) = 2
       case ( 5 )
          label = 'DDIV'
          codes(1:3) = [ 2, 3, 4 ]
       case ( 6 )
          label = 'slow tendencies'
          codes(1:5) = [ 1, 2, 3, 4, 5 ]
       case ( 7 )
          label = 'physics tendencies'
          codes(1:5) = [ 1, 2, 3, 4, 5 ]
       end select
       ! in 2-D the fast MOMX has no pressure gradient and no divergence damping
       if ( PRC_TwoD .and. ctl >= 2 .and. ctl <= 5 ) where ( codes == 3 ) codes = 0
    case ( 2 )
       nctl = 3
       select case ( ctl )
       case ( 1 )
          label = 'num_diff(DENS)'
          codes(1:4) = [ 7, 8, 9, 13 ]
       case ( 2 )
          label = 'held mass fluxes'
          codes(1:2) = [ 13, 17 ]
       case ( 3 )
          label = 'num_diff(RHOT)'
          codes(1:4) = [ 10, 11, 12, 17 ]
       end select
    case ( 3 )
       nctl = 8
       select case ( ctl )
       case ( 1 )
          label = 'DPRES0'
          codes(1:3) = [ 14, 15, 16 ]
       case ( 2 )
          label = 'PHI(KS-1,KE+1)'
          codes(1:2) = [ 15, 16 ]
       case ( 3 )
          label = 'REF_dens'
          codes(1) = 14
       case ( 4 )
          label = 'wdamp_coef'
          codes(1) = 14
       case ( 5 )
          label = 'MOMZ0'
          codes(1) = 14
       case ( 6 )
          label = 'DDIV'
          codes(1:3) = [ 14, 15, 16 ]
       case ( 7 )
          label = 'dt'
          codes(1:3) = [ 14, 15, 16 ]
       case ( 8 )
          label = 'num_diff(MOM)'
          codes(1:3) = [ 14, 15, 16 ]
       end select
       ! in 2-D the slow MOMX has no pressure gradient and no divergence damping
       if ( PRC_TwoD .and. ( ctl == 1 .or. ctl == 2 .or. ctl == 6 .or. ctl == 7 ) ) where ( codes == 15 ) codes = 0
    case ( 4, 7 )
       nctl = 3
       select case ( ctl )
       case ( 1 )
          label = 'dt'
          codes(1:6) = [ 1, 2, 3, 4, 5, 6 ]
       case ( 2 )
          label = 'wdamp_coef'
          codes(1) = 2
       case ( 3 )
          label = 'heating'
          codes(1:2) = [ 1, 5 ]
       end select
    case ( 5 )
       nctl = 1
       label = 'dt'
       codes(1:6) = [ 1, 2, 3, 4, 5, 6 ]
    case ( 6 )
       nctl = 1
       label = 'ND_COEF'
       codes(1:10) = [ 1, 2, 3, 4, 5, 18, 19, 20, 21, 22 ]
       ! in 2-D the filter moves MOMX by 2.7 and its average by 0.7 times the tolerance only
       if ( PRC_TwoD ) where ( codes == 3 .or. codes == 20 ) codes = 0
    case default
       nctl = 0
    end select
    ! the fields that the case does not have (the fluxes in x in 2-D)
    do c = 1, 17
       if ( codes(c) > 0 ) then
          if ( .not. any( [ ( se_code(r,c2), c2 = 1, SENF ) ] == codes(c) ) ) codes(c) = 0
       end if
    end do
  end subroutine se_ctl

  !> SE: write the cases rs to the file fname (status 'new', which refuses an existing file, or 'replace'): for each
  !! field the points compared (se_range) and the values on them (k fastest), Z16.16 of transfer(x, 0_int64)
  subroutine se_write( fname, status, hdr, commit, rs, cx, cp, outs )
    use iso_fortran_env, only: int64, compiler_version
    character(len=*), intent(in) :: fname, status, hdr(:), commit
    integer,          intent(in) :: rs(:)
    integer(int64),   intent(in) :: cx(:,:), cp(:,:)
    real(RP),         intent(in) :: outs(:,:,:,:,:)
    integer :: fid, ios, r, f, m, l, n, c, k, i, j, rng(6)
    open( newunit=fid, file=trim(fname), form='formatted', status=status, action='write', iostat=ios )
    call t12_require( ios == 0, 'cannot write '//trim(fname)//' (status '//trim(status)//')' )
    do l = 1, size(hdr)
       write(fid,'(A,A)') '# ', trim(hdr(l))
    end do
    write(fid,'(A,A)') 'magic ', SE_MAGIC
    write(fid,'(A,I0)') 'precision ', storage_size(1.0_RP)
    write(fid,'(A,3(1x,I0))') 'grid', KMAX, IMAX, JMAX
    write(fid,'(A,A)') 'commit ', trim(commit)
    write(fid,'(A,A)') 'compiler ', compiler_version()
    do n = 1, size(rs)
       r = rs(n)
       write(fid,'(A,I0,A,I0,A,I0)') 'case ', r, ' nfield ', se_nf(r), ' ninput ', SENIN
       do m = 1, SENIN
          write(fid,'(A,A,1x,Z16.16,1x,I0)') 'input ', trim(se_inname(m)), cx(m,r), cp(m,r)
       end do
       do f = 1, se_nf(r)
          c = se_code(r,f)
          call se_range( r, c, rng )
          write(fid,'(A,A,7(1x,I0))') 'field ', trim(se_fname(c)), rng(:), &
               ( rng(2) - rng(1) + 1 ) * ( rng(4) - rng(3) + 1 ) * ( rng(6) - rng(5) + 1 )
          do j = rng(5), rng(6)
          do i = rng(3), rng(4)
          do k = rng(1), rng(2)
             write(fid,'(Z16.16)') transfer( real( outs(k,i,j,f,r), DP ), 0_int64 )
          end do
          end do
          end do
       end do
    end do
    write(fid,'(A)') 'end'
    close( fid )
    write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: SE references written: ', trim(fname)
  end subroutine se_write

  !> SE: read the cases rs of the file fname: the header must match the precision, the grid, the cases, their fields
  !! and the checksums of the inputs; refs gets the values and rngs the points of each field as stored (all of them are
  !! compared, whatever the scheme under test writes)
  subroutine se_read( fname, rs, cx, cp, refs, rngs )
    use iso_fortran_env, only: int64
    character(len=*), intent(in)    :: fname
    integer,          intent(in)    :: rs(:)
    integer(int64),   intent(in)    :: cx(:,:), cp(:,:)
    real(DP),         intent(inout) :: refs(:,:,:,:,:)
    integer,          intent(inout) :: rngs(:,:,:)
    character(len=1024) :: line
    character(len=H_SHORT) :: key, name, s1, s2
    integer(int64) :: x, p
    integer :: fid, ios, r, f, m, n, v(3), rng(6), np, k, i, j
    logical :: ok
    open( newunit=fid, file=trim(fname), form='formatted', status='old', action='read', iostat=ios )
    call t12_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'magic '//SE_MAGIC, trim(fname)//': not a reference file of SE (magic)' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1)
    call t12_require( ios == 0 .and. key == 'precision' .and. v(1) == storage_size(1.0_RP), &
         trim(fname)//': the precision differs' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1:3)
    call t12_require( ios == 0 .and. key == 'grid' .and. all( v(1:3) == [ KMAX, IMAX, JMAX ] ), &
         trim(fname)//': the grid differs' )
    call t12_line( fid, fname, line )
    call t12_require( line(1:7) == 'commit ', trim(fname)//': no commit' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'SE ', trim(fname), ': ', trim(line)
    call t12_line( fid, fname, line )
    call t12_require( line(1:9) == 'compiler ', trim(fname)//': no compiler' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'SE ', trim(fname), ': ', trim(line)
    do n = 1, size(rs)
       r = rs(n)
       call t12_line( fid, fname, line )
       read(line,*,iostat=ios) key, v(1), s1, v(2), s2, v(3)
       call t12_require( ios == 0 .and. key == 'case' .and. v(1) == r .and. s1 == 'nfield' .and. v(2) == se_nf(r) &
            .and. s2 == 'ninput' .and. v(3) == SENIN, trim(fname)//': the cases or the fields differ' )
       ok = .true.
       do m = 1, SENIN
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, s1, p
          if ( ios == 0 ) read(s1,'(Z16)',iostat=ios) x
          call t12_require( ios == 0 .and. key == 'input' .and. name == se_inname(m), &
               trim(fname)//': the list of the inputs differs' )
          if ( x /= cx(m,r) .or. p /= cp(m,r) ) then
             ok = .false.
             write(*,'(1x,A,A,A,A)') 'test_atmos_dyn_hevi_massflux: SE the input differs from that of the reference: ', &
                  trim(se_cname(r)), ' ', trim(name)
          end if
       end do
       call t12_require( ok, trim(fname)//': the inputs differ from those of the reference (checksums)' )
       do f = 1, se_nf(r)
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, rng(:), np
          call t12_require( ios == 0 .and. key == 'field' .and. name == se_fname(se_code(r,f)) .and. &
               np == ( rng(2) - rng(1) + 1 ) * ( rng(4) - rng(3) + 1 ) * ( rng(6) - rng(5) + 1 ) .and. &
               rng(1) >= 1 .and. rng(2) <= KA .and. rng(3) >= 1 .and. rng(4) <= IA .and. rng(5) >= 1 .and. &
               rng(6) <= JA, trim(fname)//': the fields differ' )
          rngs(:,f,r) = rng(:)
          do j = rng(5), rng(6)
          do i = rng(3), rng(4)
          do k = rng(1), rng(2)
             call t12_line( fid, fname, line )
             read(line,'(Z16)',iostat=ios) x
             call t12_require( ios == 0, trim(fname)//': a value cannot be read' )
             refs(k,i,j,f,r) = transfer( x, 1.0_DP )
          end do
          end do
          end do
       end do
    end do
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'end', trim(fname)//': no end' )
    close( fid )
  end subroutine se_read

  !> SE: the largest difference of the field f of the case r from the reference on the stored points, in units of
  !! epsilon times the scale (NaN-proof: a non-finite value gives huge)
  real(DP) function se_diff( r, f, out, ref, rngs, scl )
    integer,  intent(in) :: r, f
    real(RP), intent(in) :: out(:,:,:,:)
    real(DP), intent(in) :: ref(:,:,:,:,:)
    integer,  intent(in) :: rngs(:,:,:)
    real(DP), intent(in) :: scl(:)
    real(DP) :: d
    integer :: k, i, j
    se_diff = 0.0_DP
    do j = rngs(5,f,r), rngs(6,f,r)
    do i = rngs(3,f,r), rngs(4,f,r)
    do k = rngs(1,f,r), rngs(2,f,r)
       d = abs( real( out(k,i,j,f), DP ) - ref(k,i,j,f,r) )
       if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
       se_diff = max( se_diff, d )
    end do
    end do
    end do
    se_diff = se_diff / ( scl(f) * real( epsilon(1.0_RP), DP ) )
  end function se_diff

  !> SE: compare the run out of the case r with the references: every field within the tolerance (codes absent), or
  !! the fields of codes beyond it (a control; the others are printed). QV of F3 and F4 (ATMOS_DYN) is not compared
  !! (ref_fct_skip)
  subroutine se_compare( r, label, out, ref, rngs, scl, codes )
    integer,          intent(in) :: r
    character(len=*), intent(in) :: label
    real(RP),         intent(in) :: out(:,:,:,:)
    real(DP),         intent(in) :: ref(:,:,:,:,:)
    integer,          intent(in) :: rngs(:,:,:)
    real(DP),         intent(in) :: scl(:)
    integer,          intent(in), optional :: codes(:)
    real(DP) :: d
    integer  :: f, c
    character(len=H_MID) :: lab
    do f = 1, se_nf(r)
       c = se_code(r,f)
       write(lab,'(A,A,1x,A,1x,A)') 'SE ', trim(se_cname(r)), trim(label), trim(se_fname(c))
       ! the limiter of the FCT along the stream was changed by issue #3889 after the references were frozen; it is
       ! checked by T24(c), T40 and T25 (F3z was frozen after it)
       if ( ref_fct_skip( c, r >= 4 .and. r /= 7, .false. ) ) then
          call ref_fct_skip_note( lab )
          cycle
       end if
       d = se_diff( r, f, out, ref, rngs, scl )
       write(*,'(1x,A,A,A,ES10.3,A,ES12.5,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': max |diff from the reference| / (eps * scale) = ', d, ', scale = ', scl(f), ', tolerance = ', SETOL(r), &
            ', / tolerance = ', d / SETOL(r)
       if ( present(codes) ) then
          if ( any( codes(:) == c ) ) &
             call AssertEqual( trim(lab)//' differs beyond the tolerance', .true., d > SETOL(r) )
       else
          call AssertEqual( trim(lab)//' within the tolerance', .true., d <= SETOL(r) )
       end if
    end do
  end subroutine se_compare

  !> SE: the frozen references of FVM-HEVI-SplitExplicit of develop SE_DEVELOP (F1-F3; one process, 3-D
  !! run_dyn_hevi_ref_1x1.conf and 2-D run_dyn_hevi_massflux_2d_1.conf, double precision only), in
  !! test_atmos_dyn_se_ref_{3d,2d}_dp.txt, written once by the library of develop SE_DEVELOP (its mode "freeze" was
  !! removed with the present form). Mode "freeze_r4=<commit>": F4 and F5, the self-references, are written again;
  !! "ref": read fail-closed and compared with the scheme (within SETOL), and the controls: each input of se_ctl times
  !! 1 + 2^-20 moves the fields named there beyond the tolerance
  subroutine test_se_ref( mode, commit )
    use iso_fortran_env, only: int64
    character(len=*), intent(in) :: mode, commit
    character(len=H_LONG) :: fname, fname4, fname3z
    character(len=H_LONG) :: hdr4(9), hdr3z(7)
    character(len=H_MID)  :: label
    real(RP), allocatable :: outs(:,:,:,:,:), out(:,:,:,:)
    real(DP), allocatable :: refs(:,:,:,:,:)
    integer(int64) :: cx(SENIN,SENC), cp(SENIN,SENC)
    real(DP) :: scl(SENF,SENC), d, dmax
    integer  :: rngs(6,SENF,SENC), codes(17)
    integer  :: r, ctl, nctl, f, rng(6)
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'

    call t12_require( PRC_NUM_X * PRC_NUM_Y == 1, 'the SE references run on one process' )
    fname = 'test_atmos_dyn_se_ref_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
    fname4 = 'test_atmos_dyn_se_ref4_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
    fname3z = 'test_atmos_dyn_se_ref3z_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'

    do r = 1, SENC
       call se_fields( r )
       call se_checksums( cx(:,r), cp(:,r) )
       call se_scales( r, scl(:,r) )
    end do
    allocate( outs(KA,IA,JA,SENF,SENC), out(KA,IA,JA,SENF), refs(KA,IA,JA,SENF,SENC) )
    refs(:,:,:,:,:) = 0.0_DP
    rngs(:,:,:) = 1

    hdr4(1) = 'Self-reference F4 of the SE references of test_atmos_dyn_hevi_massflux.f90 (issue #3869), double precision.'
    hdr4(2) = 'The results of FVM-HEVI-SplitExplicit (the new variables), ATMOS_DYN with the large RK2, at the commit below,'
    hdr4(3) = 'written with "scheme=FVM-HEVI-SplitExplicit freeze_r4=<commit>" on one process, the DEBUG build of the'
    hdr4(4) = 'unit tests with gfortran (Linux64-gnu-ompi).'
    hdr4(5) = 'Regenerate it only for a reviewed change of the results ([results change]), with the commit given.'
    hdr4(6) = 'field: the name, the points k0 k1 i0 i1 j0 j1 and their number; values Z16.16 of transfer(x, 0_int64).'
    hdr4(7) = 'The inputs are checked by their checksums (input: name, xor of the bits, polynomial hash).'
    hdr4(8) = 'F5: ATMOS_DYN at rest (the inputs of F3), the large EULER with four short steps, USE_AVERAGE and the'
    hdr4(9) = 'numerical filter (EVAL_TYPE_NUMFILTER = "FILTER"): the increments of the states and of the averages (_AV).'

    hdr3z(1) = 'Reference F3z of the SE references of test_atmos_dyn_hevi_massflux.f90 (issue #3986), double precision.'
    hdr3z(2) = 'F3 (ATMOS_DYN at rest with the physics tendencies, the large EULER with four short steps) without the'
    hdr3z(3) = 'divergence damping (DIVDMP_COEF = 0), written by the library of develop at the commit below with'
    hdr3z(4) = '"scheme=FVM-HEVI-SplitExplicit freeze_f3z=<commit>" on one process, the DEBUG build of the unit tests with'
    hdr3z(5) = 'gfortran (Linux64-gnu-ompi). It does not depend on the form of the divergence damping.'
    hdr3z(6) = 'field: the name, the points k0 k1 i0 i1 j0 j1 and their number; values Z16.16 of transfer(x, 0_int64).'
    hdr3z(7) = 'The inputs are checked by their checksums (input: name, xor of the bits, polynomial hash).'

    select case ( mode )
    case ( 'freeze_r4' )
       call t12_require( commit /= '', 'freeze_r4 needs the commit (freeze_r4=<commit>)' )
       call t12_require( KMAX >= 3, 'F5 needs KMAX >= 3 (the numerical filter)' )
       call se_run( 5, 0, SE, outs(:,:,:,:,5) )
       ! (F5 was compared with the present form in the same binary when it was written first, f62fd5cb8)
       call se_run( 6, 0, SE, outs(:,:,:,:,6) )
       call se_write( fname4, 'replace', hdr4, commit, [ 5, 6 ], cx, cp, outs )
    case ( 'freeze_f3z' )
       call t12_require( commit /= '', 'freeze_f3z needs the commit (freeze_f3z=<commit>)' )
       call se_run( 7, 0, SE, outs(:,:,:,:,7) )
       call se_write( fname3z, 'new', hdr3z, commit, [ 7 ], cx, cp, outs )
    case ( 'ref' )
       call se_read( fname, [ 1, 2, 3, 4 ], cx, cp, refs, rngs )
       call se_read( fname4, [ 5, 6 ], cx, cp, refs, rngs )
       call se_read( fname3z, [ 7 ], cx, cp, refs, rngs )
       do r = 1, SENC
          ! F3 (ATMOS_DYN with the divergence damping of develop) is read (its inputs checked) but no longer compared:
          ! the form of the damping changed (issue #3986); F3z (without the damping) and T30h (the first short step of
          ! the damping with the physics tendencies) cover it
          if ( r == 4 ) then
             write(*,'(1x,A)') 'test_atmos_dyn_hevi_massflux: SE F3 not compared (the divergence damping of develop, '// &
                  'issue #3986; F3z and T30h cover it)'
             cycle
          end if
          ! the scheme (the new variables) against the references of develop (F1, F2a, F2b, F3z) and the
          ! self-reference (F4, F5)
          call se_run( r, 0, SE, out )
          call se_compare( r, SE, out, refs, rngs, scl(:,r) )
          ! the controls
          call se_ctl( r, 1, label, codes, nctl )
          do ctl = 1, nctl
             call se_ctl( r, ctl, label, codes, nctl )
             call se_run( r, ctl, SE, out )
             call se_compare( r, 'control '//trim(label), out, refs, rngs, scl(:,r), codes )
          end do
       end do
       ! F5: the averages are not the states returned, and the run without the filter differs from the record (by
       ! more than 1E3 times the tolerance in the largest field), so that the record tests the filter
       call se_run( 6, 0, SE, out )
       dmax = 0.0_DP
       do f = 1, 5
          call se_range( 6, f, rng )
          d = se_gdiff( out(:,:,:,f), out(:,:,:,5+f), rng ) / ( scl(f,6) * real( epsilon(1.0_RP), DP ) )
          write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: SE F5 ', trim(se_fname(f)), &
               ': max |average - state| / (eps * scale) = ', d
          dmax = max( dmax, d )
       end do
       call AssertEqual( 'SE F5 the averages differ from the states', .true., dmax > 1.0E3_DP * SETOL(6) )
       call se_run( 6, 9, SE, out )
       dmax = 0.0_DP
       do f = 1, se_nf(6)
          d = se_diff( 6, f, out, refs, rngs, scl(:,6) )
          write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: SE F5 control without the filter ', &
               trim(se_fname(se_code(6,f))), ': max |diff from the reference| / (eps * scale) = ', d
          dmax = max( dmax, d )
       end do
       call AssertEqual( 'SE F5 control without the filter differs beyond 1E3 times the tolerance', .true., &
            dmax > 1.0E3_DP * SETOL(6) )
    case default
       call t12_require( .false., 'unknown mode '//trim(mode)//' of the SE references' )
    end select

    deallocate( outs, out, refs )
    call set_fields
  end subroutine test_se_ref


  !-----------------------------------------------------------------------------
  !> SE: the largest difference of a and b on the points rng over all the processes, NaN-proof (huge)
  real(DP) function se_gdiff( a, b, rng )
    real(RP), intent(in) :: a(KA,IA,JA), b(KA,IA,JA)
    integer,  intent(in) :: rng(6)
    real(DP) :: d, dm
    integer  :: k, i, j
    dm = 0.0_DP
    do j = rng(5), rng(6)
    do i = rng(3), rng(4)
    do k = rng(1), rng(2)
       d = abs( real( a(k,i,j), DP ) - real( b(k,i,j), DP ) )
       if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
       dm = max( dm, d )
    end do
    end do
    end do
    se_gdiff = gmax( dm )
  end function se_gdiff

  !-----------------------------------------------------------------------------
  !> T26: the averages of FVM-HEVI-SplitExplicit and the potential temperature of the time n, on the fields of set_fields
  !! (all the layouts). The potential temperature of the time n is a module array of the scheme set by the slow terms:
  !! the fast step after a slow call on another DENS0 differs beyond 1e3 times the tolerance. The averages of
  !! USE_AVERAGE (large EULER, four short steps, from the state of F3) differ from the state returned beyond 1e3 times
  !! the tolerance; with one short step they equal the state returned within 4 epsilon of the scale (the averages are
  !! divided by the coefficients, which a compiler may evaluate as a reciprocal). (The new form was compared with the
  !! present form here until the present form was removed; the averages with the numerical filter are frozen in F5)
  subroutine test_t26
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(DP), parameter :: T26TOL(4) = [ 30.0_DP, 30.0_DP, 30.0_DP, 100.0_DP ]
    ! the averages of one short step against the state (in epsilon times the scale)
    real(DP), parameter :: T26AV = 4.0_DP
    real(RP), allocatable :: outn(:,:,:,:)
    real(RP), allocatable :: dev(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), d0(:,:,:)
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), avn(:,:,:,:)
    real(DP) :: scl(SENF), tol, d, dmax
    integer  :: rng(6), iv

    allocate( outn(KA,IA,JA,SENF) )

    ! the potential temperature of the time n is that of the slow terms called before the fast step
    call se_run( 1, 0, SE, outn, live_=.true. )
    call se_fields( 1, .true. )
    call se_scales( 1, scl )
    allocate( dev(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), d0(KA,IA,JA) )
    call setup_dyn( SE, 'EULER', ftype_='CD4' )
    dev(:,:,:,:) = se_dev(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    ! (in single precision twice DENS0, so that the change is many units of epsilon of the scale)
    d0(:,:,:) = state0(:,:,:,1) * merge( 1.01_RP, 2.0_RP, RP == DP )
    call se_fast( dev, mf, tf, d0, state0(:,:,:,5), se_tse, tend_s, dts )
    call ATMOS_DYN_finalize
    call se_range( 1, 5, rng )
    d = se_gdiff( dev(:,:,:,5), outn(:,:,:,5), rng ) / ( scl(5) * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
         'test_atmos_dyn_hevi_massflux: T26 F1 RHOT with POTT0 of another DENS0 / (eps * scale) = ', d
    call AssertEqual( 'T26 F1 the potential temperature of the time n of the slow terms', .true., &
         d > chg_min( 1.0E3_DP * SETOL(1), T26TOL(1) ) )
    deallocate( dev, mf, tf, d0 )

    ! the averages (USE_AVERAGE), from the state of F3
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), avn(KA,IA,JA,5) )
    tol = SETOL(4)
    if ( RP /= DP ) tol = T26TOL(4)
    call se_fields( 4, .true. )
    call se_scales( 4, scl )
    call run_dyn( SE, 'EULER', res, resq, dtl_ = 4.0_RP * dts, dts_ = dts, use_av_ = .true. )
    avn(:,:,:,:) = state_av(:,:,:,:)
    dmax = 0.0_DP
    do iv = 1, 5
       call se_range( 4, iv, rng )
       d = se_gdiff( avn(:,:,:,iv), res(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T26 averages ', &
            trim(se_fname(iv)), ': max |average - state| / (eps * scale) = ', d
       dmax = max( dmax, d )
    end do
    ! the control: the averages are not the state returned (the largest difference of the five variables)
    call AssertEqual( 'T26 averages differ from the state', .true., dmax > chg_min( 1.0E3_DP * tol, tol ) )
    ! one short step: the averages are the state within T26AV epsilon of the scale, not bitwise: the averages are
    ! divided by the coefficients (VOL_XYZ, AREAZJ_XY, AREAX_UYZ, AREAY_XVZ) and the views of the state are not,
    ! and a compiler may evaluate the division as a multiplication by the reciprocal (Fujitsu -Keval), which
    ! differs by up to about 1 ulp; a missing division or a wrong weight is many orders larger
    call se_fields( 4, .true. )
    call se_scales( 4, scl )
    call run_dyn( SE, 'EULER', res, resq, dtl_ = dts, dts_ = dts, use_av_ = .true. )
    do iv = 1, 5
       call se_range( 4, iv, rng )
       d = se_gdiff( state_av(:,:,:,iv), res(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T26 averages of ', &
            'one short step '//trim(se_fname(iv)), ': max |average - state| / (eps * scale) = ', d, &
            ', tolerance = ', T26AV
       call AssertEqual( 'T26 averages of one short step '//trim(se_fname(iv))//' the state within the rounding', &
            .true., d <= T26AV )
    end do
    deallocate( res, resq, avn, outn )
    call set_fields
  end subroutine test_t26

  !-----------------------------------------------------------------------------
  !> T9 of FVM-HEVI-SplitExplicit: one fast substep (F1) and the slow terms (F2a, F2b) on the fields of set_fields do
  !! not depend on IBLOCK and JBLOCK (also IBLOCK = JBLOCK = 1), within 4 epsilon times the scale on the points of
  !! se_range; likewise the fluxes and the tendency of RHOT of the slow terms of a later stage on the stage of T44
  !! (t44_run, pass 1; issue #3894), on the points of T44
  subroutine test_se_t9
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    integer, parameter :: NC = 7
    integer, parameter :: IBL(NC) = [ 5, 10, 1, 2, 1, 1, 0 ] ! 0: IMAX
    integer, parameter :: JBL(NC) = [ 1,  2, 1, 2, 2, 0, 0 ] ! 0: JMAX
    real(RP), allocatable :: out(:,:,:,:,:), ref(:,:,:,:,:)
    real(RP), allocatable :: stg(:,:,:,:), tf(:,:,:,:), tse(:,:,:,:), dens_t(:,:,:), mfg(:,:,:,:)
    real(RP), allocatable :: tfr(:,:,:,:), rtr(:,:,:)
    real(DP) :: scl(SENF), d, sr, scl44(2), d44(4), ds44(4)
    integer  :: ib, jb, ib_save, jb_save, c, r, f, rng(6), dir
    logical  :: first
    allocate( out(KA,IA,JA,SENF,3), ref(KA,IA,JA,SENF,3) )
    allocate( stg(KA,IA,JA,5), tf(KA,IA,JA,3), tse(KA,IA,JA,5), dens_t(KA,IA,JA), mfg(KA,IA,JA,3) )
    allocate( tfr(KA,IA,JA,3), rtr(KA,IA,JA) )
    ib_save = IBLOCK
    jb_save = JBLOCK
    first = .true.
    do c = 1, NC
       ib = IBL(c)
       jb = JBL(c)
       if ( ib == 0 ) ib = IMAX
       if ( jb == 0 ) jb = JMAX
       if ( mod(IMAX,ib) /= 0 .or. mod(JMAX,jb) /= 0 ) cycle
       IBLOCK = ib
       JBLOCK = jb
       do r = 1, 3
          call se_run( r, 0, SE, out(:,:,:,:,r), live_=.true. )
       end do
       ! the slow terms of a later stage (T44)
       call set_fields
       call t44_stage( stg )
       call t44_run( default_ftype, 1, stg, tf, tse, dens_t, mfg )
       call AssertEqual( 'T9 SE later stage the fluxes and the tendency of RHOT finite', .true., &
            t44_finite( tf, tse(:,:,:,5) ) )
       sr = gmaxabs( state0(KS:KE,IS:IE,JS:JE,5) )
       scl44(:) = [ 10.0_DP * sr, 10.0_DP / 500.0_DP * sr ]
       if ( first ) then
          ref(:,:,:,:,:) = out(:,:,:,:,:)
          tfr(:,:,:,:) = tf(:,:,:,:)
          rtr(:,:,:) = tse(:,:,:,5)
          first = .false.
          cycle
       end if
       call t44_cmp( tf, tse(:,:,:,5), tfr, rtr, scl44, d44, ds44 )
       do dir = 1, 4
          if ( dir == 2 .and. PRC_TwoD ) cycle
          call AssertEqual( 'T9 SE later stage '//trim(t44_name(dir))//' independent of the blocks', .true., &
               d44(dir) <= 4.0_DP )
       end do
       do r = 1, 3
          call se_fields( r, .true. )
          call se_scales( r, scl )
          do f = 1, se_nf(r)
             call se_range( r, se_code(r,f), rng )
             d = se_gdiff( out(:,:,:,f,r), ref(:,:,:,f,r), rng ) / ( scl(f) * real( epsilon(1.0_RP), DP ) )
             call AssertEqual( 'T9 SE '//trim(se_cname(r))//' '//trim(se_fname(se_code(r,f)))//' independent of the blocks', &
                  .true., d <= 4.0_DP )
          end do
       end do
    end do
    IBLOCK = ib_save
    JBLOCK = jb_save
    deallocate( out, ref, stg, tf, tse, dens_t, mfg, tfr, rtr )
    call set_fields
  end subroutine test_se_t9

  !-----------------------------------------------------------------------------
  !> T7 of FVM-HEVI-SplitExplicit: the setup again (ATMOS_DYN_finalize and ATMOS_DYN_setup): FVM-HEVI-SplitExplicit, a
  !! direct call of its fast step (with its own setup), FVM-HEVI and FVM-HEVI-SplitExplicit again, one call of
  !! ATMOS_DYN (large RK2) each: the selection of the new variables at each setup, the same results bitwise, the same
  !! number of the persistent variables of the grid at each setup of the scheme
  subroutine test_se_t7
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    integer, parameter :: NSEQ = 3
    character(len=H_SHORT), parameter :: SEQ(NSEQ) = [ character(len=H_SHORT) :: SE, 'FVM-HEVI', SE ]
    real(RP), allocatable :: res(:,:,:,:,:), resq(:,:,:,:,:), out(:,:,:,:)
    integer :: npc(NSEQ), n, iv
    real(DP) :: ndiff
    allocate( res(KA,IA,JA,5,NSEQ), resq(KA,IA,JA,QA,NSEQ), out(KA,IA,JA,SENF) )
    do n = 1, NSEQ
       call set_fields
       if ( SEQ(n) == SE ) then
          call run_dyn( trim(SEQ(n)), 'EULER', res(:,:,:,:,n), resq(:,:,:,:,n), npc(n), tlarge_='RK2' )
       else
          call run_dyn( trim(SEQ(n)), 'RK4', res(:,:,:,:,n), resq(:,:,:,:,n), npc(n) )
       end if
       ! a direct call of the fast step after the first setup
       if ( n == 1 ) call se_run( 1, 0, SE, out, live_=.true. )
    end do
    do iv = 1, 5
       ndiff = gmax( real( count( res(:,:,:,iv,3) /= res(:,:,:,iv,1) ), DP ) )
       call AssertEqual( 'T7 SE set up again '//trim(se_fname(iv))//' bitwise', .true., ndiff == 0.0_DP )
    end do
    ndiff = gmax( real( count( resq(:,:,:,:,3) /= resq(:,:,:,:,1) ), DP ) )
    call AssertEqual( 'T7 SE tracers set up again bitwise', .true., ndiff == 0.0_DP )
    call AssertEqual( 'T7 SE FVM-HEVI differs', .true., &
         gmaxabs( res(KS:KE,IS:IE,JS:JE,3,2) - res(KS:KE,IS:IE,JS:JE,3,1) ) > 0.0_DP )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,3(1x,I0))') &
         'test_atmos_dyn_hevi_massflux: T7 SE persistent variables of the grid at the setups (SE, FVM-HEVI, SE):', npc(:)
    if ( npc(1) >= 0 ) then
       call AssertEqual( 'T7 SE persistent variables set up again', npc(1), npc(3) )
    end if
    deallocate( res, resq, out )
    call set_fields
  end subroutine test_se_t7


  !-----------------------------------------------------------------------------
  !> T30: the large step of FVM-HEVI-SplitExplicit replayed by the test with se_slow and se_fast, against ATMOS_DYN
  !! (the large EULER, RK2 and RK3WS2002; dtl with three short steps): per stage of the time step dtn (dtl, dtl/2 and dtl
  !! with RK2, dtl/3, dtl/2 and dtl with RK3WS2002) the slow terms from the state of the stage (the first stage: the time n,
  !! returning the mass flux of the time n, given back at the later stages), then ATMOS_DYN_nstep(dtn, dts) fast
  !! substeps (each damped by its own change of dTheta, issue #3986), the deviations exchanged after each, and the
  !! state of the end of the stage = time n + the deviations.
  !! The averages of USE_AVERAGE are the means of the states after the substeps of the last stage. With the
  !! divergence damping, the Rayleigh damping and the Coriolis force; no numerical filter or offsets of the lateral
  !! mass flux (the held mass fluxes are then the momenta times the areas). T30: no physics tendencies; T30h: a
  !! physics tendency of RHOT varying in the horizontal (1E-3 K kg/m3/s times a wave; issue #3986: it enters the
  !! divergence damping through the change of dTheta over the step), with EULER, RK2 and RK3WS2002 as T30. The five
  !! variables (the points of se_range of F3) and the averages within TOL30 (100) times epsilon times the scale.
  !! Controls (each must differ beyond 1e3 TOL30, in single precision TOL30, in at least one variable: the control of
  !! the stage 2 is 9 TOL30 there): (1) the slow terms of the stage 2 given the state of the time n; (2) the last
  !! substep of each stage without the divergence damping (the damping of the previous substep only, the form before
  !! the post form); (3) the mean mass flux of the previous stage in place of that of the time n; (4) the averages
  !! over all the stages; (5) the potential temperature of the time n in place of that of the stage in the slow terms
  !! and the fast step of the later stages (issue #3894); T30h only: (6) the physics tendency of RHOT omitted from the
  !! fast step. The control (5) is printed only in single precision (see below)
  subroutine test_t30
    use scale_atmos_dyn_common, only: ATMOS_DYN_nstep, ATMOS_DYN_wdamp_setup
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    character(len=9), parameter :: TL(3) = [ 'EULER    ', 'RK2      ', 'RK3WS2002' ]
    character(len=28), parameter :: CNAME(0:6) = [ character(len=28) :: 'replay', 'stage 2 from time n', &
         'last substep undamped', 'mean flux of the stage', 'averages of all stages', 'theta of the time n', &
         'physics omitted' ]
    character(len=4), parameter :: TN(0:1) = [ 'T30 ', 'T30h' ]
    real(DP), parameter :: TOL30 = 100.0_DP
    ! the uniform tracer: in units of epsilon times its mixing ratio
    real(DP), parameter :: T30Q = 100.0_DP
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), avm(:,:,:,:), out(:,:,:,:), avo(:,:,:,:)
    real(DP) :: scl(SENF), d, ds_, da, dmax
    integer  :: t, ctl, iv, rng(6), h
    character(len=H_MID) :: lab

    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), avm(KA,IA,JA,5), out(KA,IA,JA,5), avo(KA,IA,JA,5) )
    do h = 0, 1
    do t = 1, 3
       call t30h_fields( h )
       call run_dyn( SE, 'EULER', res, resq, nd_ = 0.0_RP, use_av_ = .true., tlarge_ = trim(TL(t)) )
       avm(:,:,:,:) = state_av(:,:,:,:)
       call t30h_fields( h )
       call se_scales( 4, scl )
       do ctl = 0, 6
          if ( t == 1 .and. ( ctl == 1 .or. ctl == 3 .or. ctl == 4 .or. ctl == 5 ) ) cycle ! one stage
          if ( ctl == 6 .and. h == 0 ) cycle ! no physics tendencies
          call t30h_fields( h )
          call t30_replay( t, ctl, out, avo )
          ! se_gdiff counts a NaN as huge: the controls (5) and (6) would pass with it
          if ( ctl >= 5 ) call AssertEqual( TN(h)//' '//trim(TL(t))//' control '//trim(CNAME(ctl))//' finite', &
               .true., all_finite4( out(KS:KE,IS:IE,JS:JE,:) ) .and. all_finite4( avo(KS:KE,IS:IE,JS:JE,:) ) )
          dmax = 0.0_DP
          do iv = 1, 5
             call se_range( 4, iv, rng )
             ds_ = se_gdiff( out(:,:,:,iv), res(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
             da  = se_gdiff( avo(:,:,:,iv), avm(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
             d = max( ds_, da )
             dmax = max( dmax, d )
             write(lab,'(A,1x,A,1x,A,1x,A)') trim(TN(h)), trim(TL(t)), trim(CNAME(ctl)), trim(se_fname(iv))
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: ', &
                  trim(lab), ': state / (eps * scale) = ', ds_, ', averages = ', da, ', tolerance = ', TOL30
             if ( ctl == 0 ) then
                call AssertEqual( trim(lab)//' state within the tolerance', .true., ds_ <= TOL30 )
                call AssertEqual( trim(lab)//' averages within the tolerance', .true., da <= TOL30 )
             end if
          end do
          if ( ctl > 0 ) then
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,1x,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', &
                  trim(TN(h)), trim(TL(t)), trim(CNAME(ctl)), ': control margin (largest / tolerance) = ', dmax / TOL30
             ! the controls (3) and (5) see the flux of Theta of the later stages (issue #3894: the mass flux given
             ! back, read on all the faces, times the potential temperature of the stage); in single precision the
             ! fields of t30_fields leave the control (5) below TOL30 (measured 0.39; (3) 6E3): printed only there,
             ! T44 and T26-b check the potential temperature of the stage in single precision
             if ( RP == DP .or. ctl /= 5 ) then
                call AssertEqual( trim(TN(h))//' '//trim(TL(t))//' control '//trim(CNAME(ctl))//' differs', .true., &
                     dmax > merge( 1.0E3_DP * TOL30, TOL30, RP == DP ) )
             else if ( PRC_myrank == 0 ) then
                write(*,'(1x,A,A,1x,A,1x,A)') 'test_atmos_dyn_hevi_massflux: ', trim(TN(h)), trim(TL(t)), &
                     trim(CNAME(ctl))//': not asserted in single precision'
             end if
          end if
       end do
    end do
    end do
    ! the mean mass flux of the large step (that of the tracers, the history and the monitor) with RK2 and RK3WS2002: at the
    ! later stages it is the mass flux of the slow terms of the time n (mflx_sl) plus the mean of the fast deviations,
    ! whose divergence is the change of the density; a tracer of uniform mixing ratio stays uniform within T30Q
    ! times epsilon (no physics, no numerical diffusion of the tracers)
    do t = 2, 3
       call t30_fields
       q_init(:,:,:,:) = 0.0_RP
       q_init(:,:,:,I_QV) = 0.01_RP
       call run_dyn( SE, 'EULER', res, resq, nd_ = 0.0_RP, tlarge_ = trim(TL(t)) )
       d = gmaxabs( resq(KS:KE,IS:IE,JS:JE,I_QV) - 0.01_RP ) / ( 0.01_DP * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T30 ', trim(TL(t)), &
            ' uniform tracer: max |QV - QV0| / (eps * QV0) = ', d, ', tolerance = ', T30Q
       call AssertEqual( 'T30 '//trim(TL(t))//' a uniform tracer stays uniform', .true., d <= T30Q )
    end do
    deallocate( res, resq, avm, out, avo )
    call set_fields
  end subroutine test_t30

  !> T30: the fields of set_fields with flow, without physics tendencies, numerical diffusion or offsets of the
  !! lateral mass flux; state0 is the time n
  subroutine t30_fields
    call set_fields
    tend(:,:,:,:) = 0.0_RP
    num_diff(:,:,:,:,:) = 0.0_RP
    offset_x(:,:,:) = 0.0_RP
    offset_y(:,:,:) = 0.0_RP
    state0(:,:,:,:) = state_init(:,:,:,:)
    state(:,:,:,:) = state_init(:,:,:,:)
  end subroutine t30_fields

  !> T30 (h = 0) and T30h (h = 1): the fields of t30_fields; T30h with a physics tendency of RHOT of 1E-3 K kg/m3/s
  !! times a wave varying in the horizontal (issue #3986)
  subroutine t30h_fields( h )
    integer, intent(in) :: h
    integer :: k, i, j
    call t30_fields
    if ( h == 0 ) return
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       tend(k,i,j,5) = 1.0E-3_RP * wave(121,k,i,j)
    end do
    end do
    end do
  end subroutine t30h_fields

  !> T30: the replay of the large step with the large time integrator t (1 EULER, 2 RK2, 3 RK3WS2002) and the control ctl
  !! (see test_t30)
  !! tf1_, tfl_: the fluxes of RHOT of the slow terms of the first and of the last stage in [K kg/s] (T45)
  !! ndc_, nddt_: if given (T46), the numerical diffusion of the slow terms of all the stages: the fluxes of the
  !! numerical filter of the state of the time n with the coefficient ndc_ and the time increment nddt_, in the form
  !! of the large step of FVM-HEVI-SplitExplicit (ATMOS_DYN_fvm_numfilter_flux with the new variables, NV_DENS and
  !! GSQRT: integrated over the faces, with the velocities of FVM-HEVI, which differ from those of the present form
  !! on the stretched grid) and the parameters of run_dyn (order 2, the surface factor 1 and ND_USE_RS); the metric
  !! of the mass-flux form and the filter are set up on arrays of the test before setup_dyn (as T10 and
  !! check_numfilter_area; after setup_dyn the exchanges of the filter are bound to the num_diff of scale_atmos_dyn)
  !! and released; without them num_diff of the module (0 after t30_fields)
  subroutine t30_replay( t, ctl, out, avo, tf1_, tfl_, ndc_, nddt_ )
    use scale_atmos_dyn_common, only: ATMOS_DYN_nstep, ATMOS_DYN_wdamp_setup, &
         ATMOS_DYN_prep_pres_linearization
    integer,  intent(in)  :: t, ctl
    real(RP), intent(out) :: out(KA,IA,JA,5), avo(KA,IA,JA,5)
    real(RP), intent(out), optional :: tf1_(KA,IA,JA,3), tfl_(KA,IA,JA,3)
    real(RP), intent(in),  optional :: ndc_, nddt_
    real(RP), allocatable :: st(:,:,:,:), dev(:,:,:,:), tse(:,:,:,:), tz(:,:,:,:), mf(:,:,:,:), mflx_sl(:,:,:,:)
    real(RP), allocatable :: mfs(:,:,:,:), tf(:,:,:,:), tfs(:,:,:,:), mav(:,:,:,:)
    real(RP), allocatable :: one3(:,:,:), nvs(:,:,:,:), rt1(:,:,:)
    real(RP), allocatable, target :: ndf(:,:,:,:,:), ndfq(:,:,:,:)
    real(RP), allocatable :: nd_save(:,:,:,:,:)
    real(RP) :: dtn, dtsn, cdn
    integer  :: ns, n, nstep, s, d
    allocate( st(KA,IA,JA,5), dev(KA,IA,JA,5), tse(KA,IA,JA,5), tz(KA,IA,JA,5), mf(KA,IA,JA,3), mflx_sl(KA,IA,JA,3) )
    allocate( mfs(KA,IA,JA,3), tf(KA,IA,JA,3), tfs(KA,IA,JA,3), mav(KA,IA,JA,3) )
    ns = t
    allocate( rt1(KA,IA,JA) )
    if ( present(ndc_) .and. present(nddt_) ) then
       allocate( nd_save(KA,IA,JA,5,3), ndf(KA,IA,JA,5,3), ndfq(KA,IA,JA,3), nvs(KA,IA,JA,5) )
       nd_save(:,:,:,:,:) = num_diff(:,:,:,:,:)
       call ATMOS_DYN_FVM_metric_setup( coriolis, mapf, gsqrt, CDZ, RCDX, RCDY, RFDX, RFDY )
       call ATMOS_DYN_FVM_metric_massflux_setup( gsqrt, mapf, CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, &
                                                 J33G = J33G, J13G = j13g, J23G = j23g )
       call ATMOS_DYN_FVM_massflux_to_nv( nvs(:,:,:,1), nvs(:,:,:,2), nvs(:,:,:,3), nvs(:,:,:,4), nvs(:,:,:,5), &
            state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), state0(:,:,:,5) )
       ndf(:,:,:,:,:) = 0.0_RP
       ndfq(:,:,:,:) = 0.0_RP
       !$acc enter data copyin(ndf, ndfq)
       call ATMOS_DYN_fvm_numfilter_set_vid( 1, 1 )
       call ATMOS_DYN_fvm_numfilter_setup( ndf, ndfq, CDZ, CDX, CDY, FDZ, FDX, FDY, CZ, FZ )
       !$acc data copyin(gsqrt)
       call ATMOS_DYN_fvm_numfilter_flux( ndf, &
            state0(:,:,:,1), nvs(:,:,:,2), nvs(:,:,:,3), nvs(:,:,:,4), nvs(:,:,:,5), &
            CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, nddt_, ref_dens, ref_pott, &
            ndc_, 2, 1.0_RP, .true., NV_DENS = nvs(:,:,:,1), GSQRT = gsqrt )
       !$acc update host(ndf)
       !$acc end data
       call COMM_vars_finalize( gid = gid )
       call ATMOS_DYN_fvm_numfilter_finalize
       call ATMOS_DYN_FVM_metric_massflux_finalize
       call ATMOS_DYN_FVM_metric_finalize
       !$acc exit data delete(ndf, ndfq)
       num_diff(:,:,:,:,:) = ndf(:,:,:,:,:)
       num_diff_area = .true.
       deallocate( ndf, ndfq, nvs )
    end if
    call setup_dyn( 'FVM-HEVI-SplitExplicit', 'EULER' )
    ! the Rayleigh damping of ATMOS_DYN_setup
    call ATMOS_DYN_wdamp_setup( wdamp_coef, wdamp_tau, FZ(max(KE-3,KS)), FZ )
    ! the pressure of the time n and its factor, as the large step prepares them (with the tracers), in the present
    ! form (the volumes 1; se_slow and se_fast convert them)
    allocate( one3(KA,IA,JA) )
    one3(:,:,:) = 1.0_RP
    call ATMOS_DYN_prep_pres_linearization( dpres0, rt2p, ref_rhot, state0(:,:,:,5), q_init, ref_pres, &
         aq_r, aq_cv, aq_cp, aq_mass, one3, one3 )
    !$acc wait
    deallocate( one3 )
    ! the physics tendencies (zero after t30_fields; those of RHOT in T30h); control (6): that of RHOT omitted
    tz(:,:,:,:) = tend(:,:,:,1:5)
    if ( ctl == 6 ) tz(:,:,:,5) = 0.0_RP
    tse(:,:,:,:) = 0.0_RP
    mfs(:,:,:,:) = 0.0_RP
    avo(:,:,:,:) = 0.0_RP
    st(:,:,:,:) = state0(:,:,:,:)
    ! the mass fluxes held at the lateral boundaries (in the present form): the momenta of the time n times the areas
    mflx_sl(:,:,:,:) = 0.0_RP
    mflx_sl(:,:,:,XDIR) = state0(:,:,:,3) * gsqrt(:,:,:,I_UYZ) / spread( mapf(:,:,2,I_UY), 1, KA )
    mflx_sl(:,:,:,YDIR) = state0(:,:,:,4) * gsqrt(:,:,:,I_XVZ) / spread( mapf(:,:,1,I_XV), 1, KA )
    do n = 1, ns
       dtn = dtl / real( ns + 1 - n, RP )
       nstep = ATMOS_DYN_nstep( dtn, dts )
       dtsn = dtn / nstep
       ! the slow terms from the state of the stage
       state(:,:,:,:) = st(:,:,:,:)
       if ( ctl == 1 .and. n == 2 ) state(:,:,:,:) = state0(:,:,:,:)
       if ( n == 1 .or. ctl /= 3 ) then
          mf(:,:,:,:) = mflx_sl(:,:,:,:)
       else
          mf(:,:,:,:) = mav(:,:,:,:)
       end if
       call se_slow( n == 1, mf, tf, tse )
       if ( n == 1 ) mflx_sl(:,:,:,:) = mf(:,:,:,:)
       ! control (5): the scheme before issue #3894, the tendency of RHOT of the first stage at every stage
       if ( n == 1 ) rt1(:,:,:) = tse(:,:,:,5)
       if ( ctl == 5 ) tse(:,:,:,5) = rt1(:,:,:)
       if ( n == 1 .and. present(tf1_) ) then
          tf1_(:,:,:,:) = tf(:,:,:,:)
          do d = 1, 3
             call ATMOS_DYN_FVM_massflux_flux_to_kgs( tf1_(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
          end do
       end if
       if ( n == ns .and. present(tfl_) ) then
          tfl_(:,:,:,:) = tf(:,:,:,:)
          do d = 1, 3
             call ATMOS_DYN_FVM_massflux_flux_to_kgs( tfl_(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
          end do
       end if
       ! the fast substeps
       dev(:,:,:,:) = 0.0_RP
       mav(:,:,:,:) = 0.0_RP
       if ( ctl /= 4 ) avo(:,:,:,:) = 0.0_RP
       do s = 1, nstep
          ! the divergence damping of each substep: the change of dTheta over the substep, applied after it (issue
          ! #3986); control (2): the last substep of the stage without it
          cdn = divdmp_coef
          if ( ctl == 2 .and. s == nstep ) cdn = 0.0_RP
          ! the potential temperature of the fast step: that of the stage given to the slow terms (issue #3894), set
          ! by the slow terms of a first stage on it (se_fast), independent of the later-stage branch under test;
          ! control (5): that of the time n
          ! the last substep is the last of the stage, as in ATMOS_DYN (without the damping it does not exchange the
          ! halos of dD and dTheta; exchange5 below does)
          if ( ctl == 5 ) then
             call se_fast( dev, mfs, tfs, state0(:,:,:,1), state0(:,:,:,5), tse, tz, dtsn, cd_ = cdn, &
                           stage_last_ = ( s == nstep ) )
          else
             call se_fast( dev, mfs, tfs, state(:,:,:,1), state(:,:,:,5), tse, tz, dtsn, cd_ = cdn, &
                           stage_last_ = ( s == nstep ) )
          end if
          call exchange5( dev )
          mav(:,:,:,:) = mav(:,:,:,:) + ( mf(:,:,:,:) + mfs(:,:,:,:) ) / nstep
          if ( ctl == 4 ) then
             avo(:,:,:,:) = avo(:,:,:,:) + ( state0(:,:,:,:) + dev(:,:,:,:) ) / real( nstep * ns, RP )
          else
             avo(:,:,:,:) = avo(:,:,:,:) + ( state0(:,:,:,:) + dev(:,:,:,:) ) / real( nstep, RP )
          end if
       end do
       st(:,:,:,:) = state0(:,:,:,:) + dev(:,:,:,:)
    end do
    out(:,:,:,:) = st(:,:,:,:)
    call ATMOS_DYN_finalize
    if ( allocated(nd_save) ) then
       num_diff(:,:,:,:,:) = nd_save(:,:,:,:,:)
       num_diff_area = .false.
       deallocate( nd_save )
    end if
    deallocate( st, dev, tse, tz, mf, mflx_sl, mfs, tf, tfs, mav, rt1 )
  end subroutine t30_replay

  !> SE (issue #3986): the quantity of the divergence damping of the fast step from its definition, in double
  !! precision: q = ( d5 - lag ) / theta on k = KS to KE (d5 and lag: dTheta at the end and at the beginning of the
  !! step in the present form; theta: the potential temperature of the stage) on all the columns, with the levels
  !! below and above the domain q(KS-1) = q(KS+1) and q(KE+1) = q(KE-1) (read only by the control with the gradient
  !! at constant z, se_gq: the gradient of the scheme along the coordinate surface reads k = KS to KE only)
  subroutine se_qdmp_def( q, d5, lag, theta )
    real(DP), intent(out) :: q(KA,IA,JA)
    real(RP), intent(in)  :: d5(KA,IA,JA), lag(KA,IA,JA), theta(KA,IA,JA)
    integer :: i, j
    q(:,:,:) = 0.0_DP
    q(KS:KE,:,:) = ( real( d5(KS:KE,:,:), DP ) - real( lag(KS:KE,:,:), DP ) ) / real( theta(KS:KE,:,:), DP )
    do j = 1, JA
    do i = 1, IA
       q(KS-1,i,j) = q(KS+1,i,j)
       q(KE+1,i,j) = q(KE-1,i,j)
    end do
    end do
  end subroutine se_qdmp_def

  !> SE (issue #3986): the gradient of q (k = KS-1 to KE+1) at constant z in the form of the pressure gradient of the
  !! fast step (the new variables), in double precision, at the face m (XDIR: (k,i+1/2,j), YDIR: (k,i,j+1/2)) with the
  !! metric of the module (gsqrt, j13g, j23g, mapf; F2H of the setup): the pressure gradient, and the gradient of the
  !! divergence damping before the choice of the form along the coordinate surface (a control)
  real(DP) function se_gq( q, m, k, i, j )
    use scale_atmos_dyn_fvm_metric, only: F2H_UYZ, F2H_XVZ
    real(DP), intent(in) :: q(KA,IA,JA)
    integer,  intent(in) :: m, k, i, j
    real(DP) :: q0(-1:1), q1(-1:1), g0, g1, f1, f1m, jp, jm
    integer  :: i1, j1, n
    i1 = i
    j1 = j
    if ( m == XDIR ) then
       i1 = i + 1
    else
       j1 = j + 1
    end if
    do n = -1, 1
       q0(n) = q(k+n,i,j)
       q1(n) = q(k+n,i1,j1)
    end do
    g0 = real( gsqrt(k,i ,j ,I_XYZ), DP )
    g1 = real( gsqrt(k,i1,j1,I_XYZ), DP )
    if ( m == XDIR ) then
       jp = real( j13g(k  ,i,j,I_UYW), DP )
       jm = real( j13g(k-1,i,j,I_UYW), DP )
       f1  = real( F2H_UYZ(k  ,i,j), DP )
       f1m = real( F2H_UYZ(k-1,i,j), DP )
    else
       jp = real( j23g(k  ,i,j,I_XVW), DP )
       jm = real( j23g(k-1,i,j,I_XVW), DP )
       f1  = real( F2H_XVZ(k  ,i,j), DP )
       f1m = real( F2H_XVZ(k-1,i,j), DP )
    end if
    se_gq = ( jp * ( f1  * 0.5_DP * ( q1( 1) + q0( 1) ) + ( 1.0_DP - f1  ) * 0.5_DP * ( q1(0) + q0(0) ) ) &
            - jm * ( f1m * 0.5_DP * ( q1( 0) + q0( 0) ) + ( 1.0_DP - f1m ) * 0.5_DP * ( q1(-1) + q0(-1) ) ) ) &
          / real( CDZ(k), DP )
    if ( m == XDIR ) then
       se_gq = ( ( g1 * q1(0) - g0 * q0(0) ) / real( FDX(i), DP ) + se_gq ) &
             * real( mapf(i,j,1,I_UY), DP ) * real( CDZ(k), DP ) * real( CDY(j), DP ) / real( mapf(i,j,2,I_UY), DP )
    else
       se_gq = ( ( g1 * q1(0) - g0 * q0(0) ) / real( FDY(j), DP ) + se_gq ) &
             * real( mapf(i,j,2,I_XV), DP ) * real( CDZ(k), DP ) * real( CDX(i), DP ) / real( mapf(i,j,1,I_XV), DP )
    end if
  end function se_gq

  !> SE (issue #3986): the gradient of q along the coordinate surface of the divergence damping (the new variables),
  !! in double precision, at the face m: GSQRT at the face (I_UYZ, I_XVZ) times the difference of q at the same level
  !! k, divided by FDX (FDY), times the map and area factors of se_gq; no metric terms, no level below KS or above KE
  !! read. var = 0: the form of the scheme; var = 2: q times ( CDX / m1 )**2 (CDY / m2 in y) of the cells (the factor
  !! of the damping inside the gradient; the caller then omits it); var = 3: the difference of GSQRT(I_XYZ) q of the
  !! cells (GSQRT of the cells inside the difference)
  real(DP) function se_gqc( q, m, k, i, j, var )
    real(DP), intent(in) :: q(KA,IA,JA)
    integer,  intent(in) :: m, k, i, j, var
    real(DP) :: q0, q1, g
    integer  :: i1, j1
    i1 = i
    j1 = j
    if ( m == XDIR ) then
       i1 = i + 1
       g = real( gsqrt(k,i,j,I_UYZ), DP )
    else
       j1 = j + 1
       g = real( gsqrt(k,i,j,I_XVZ), DP )
    end if
    q0 = q(k,i,j)
    q1 = q(k,i1,j1)
    if ( var == 2 ) then
       if ( m == XDIR ) then
          q0 = q0 * ( real( CDX(i ), DP ) / real( mapf(i ,j ,1,I_XY), DP ) )**2
          q1 = q1 * ( real( CDX(i1), DP ) / real( mapf(i1,j1,1,I_XY), DP ) )**2
       else
          q0 = q0 * ( real( CDY(j ), DP ) / real( mapf(i ,j ,2,I_XY), DP ) )**2
          q1 = q1 * ( real( CDY(j1), DP ) / real( mapf(i1,j1,2,I_XY), DP ) )**2
       end if
    end if
    if ( var == 3 ) then
       se_gqc = real( gsqrt(k,i1,j1,I_XYZ), DP ) * q1 - real( gsqrt(k,i,j,I_XYZ), DP ) * q0
    else
       se_gqc = g * ( q1 - q0 )
    end if
    if ( m == XDIR ) then
       se_gqc = se_gqc / real( FDX(i), DP ) &
              * real( mapf(i,j,1,I_UY), DP ) * real( CDZ(k), DP ) * real( CDY(j), DP ) / real( mapf(i,j,2,I_UY), DP )
    else
       se_gqc = se_gqc / real( FDY(j), DP ) &
              * real( mapf(i,j,2,I_XV), DP ) * real( CDZ(k), DP ) * real( CDX(i), DP ) / real( mapf(i,j,1,I_XV), DP )
    end if
  end function se_gqc

  !> SE (issue #3986): the divergence damping of the fast step at the face m from its definition (the new variables,
  !! double precision): - cd ( FDX / m1 / dt )**2 se_gqc (FDY / m2 in y), the gradient along the coordinate surface
  !! (var = 0); controls: var = 1, the gradient at constant z with the metric terms (se_gq); var = 2, the factor
  !! inside the gradient (se_gqc var = 2, no factor outside); var = 3, GSQRT of the cells inside the difference
  real(DP) function se_dmp( q, m, k, i, j, cd, dt, var )
    real(DP), intent(in) :: q(KA,IA,JA)
    integer,  intent(in) :: m, k, i, j, var
    real(RP), intent(in) :: cd, dt
    real(DP) :: f
    if ( var == 2 ) then
       f = 1.0_DP / real( dt, DP )**2
    else if ( m == XDIR ) then
       f = ( real( FDX(i), DP ) / real( mapf(i,j,1,I_UY), DP ) / real( dt, DP ) )**2
    else
       f = ( real( FDY(j), DP ) / real( mapf(i,j,2,I_XV), DP ) / real( dt, DP ) )**2
    end if
    if ( var == 1 ) then
       se_dmp = - real( cd, DP ) * f * se_gq( q, m, k, i, j )
    else
       se_dmp = - real( cd, DP ) * f * se_gqc( q, m, k, i, j, var )
    end if
  end function se_dmp

  !-----------------------------------------------------------------------------
  !> T46 (issue #3986): the numerical diffusion of FVM-HEVI-SplitExplicit (EVAL_TYPE_NUMFILTER = 'TENDENCY') is
  !! computed at the first stage of the large step from the state of the time n with the whole large time step as
  !! the time increment of its coefficient and fixed in all the stages, so that its strength per large step does not
  !! depend on the large integrator. On the fields of T30 (t30_fields) with the coefficient T46ND (3E-2; three times
  !! it, the behaviour before the fix with RK3WS2002, is below the bound 1/3 of the filter):
  !! (a) the replay of T30 (t30_replay) with the fluxes of the filter of the state of the time n with the time
  !!     increment dtl against ATMOS_DYN with the large EULER, RK2 and RK3WS2002: the five variables and the averages
  !!     within TOL30 (100) times epsilon times the scale; control (RK2, RK3WS2002): the time increment of the first stage
  !!     (dtl/2, dtl/3: the scheme before the fix) differs beyond 1E3 TOL30 (in single precision TOL30) in at least
  !!     one variable, in both precisions;
  !! (b) without the replay: the increment of the large step by the filter, ATMOS_DYN with T46ND minus ATMOS_DYN
  !!     without it, has the same largest norm with RK2 and RK3WS2002 as with EULER within 1 +- T46R (before the fix: about
  !!     2 and 3). A variable whose increment with EULER is below 10 TOL30 epsilon times the scale is printed, not
  !!     asserted; the momenta must be above it in both precisions, DENS and RHOT in double precision
  subroutine test_t46
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    character(len=9), parameter :: TL(3) = [ 'EULER    ', 'RK2      ', 'RK3WS2002' ]
    real(DP), parameter :: TOL30 = 100.0_DP
    real(RP), parameter :: T46ND = 3.0E-2_RP
    real(DP), parameter :: T46R = 0.25_DP
    real(RP), allocatable :: res(:,:,:,:), res0(:,:,:,:), resq(:,:,:,:), avm(:,:,:,:), out(:,:,:,:), avo(:,:,:,:)
    real(DP) :: scl(SENF), d, ds_, da, dmax, dn(5,3), guard, ratio
    integer  :: t, ctl, iv, rng(6)
    logical  :: mandatory
    character(len=H_MID) :: lab

    if ( KE - KS + 1 < 3 ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T46 skipped (KMAX < 3)'
       return
    end if
    allocate( res(KA,IA,JA,5), res0(KA,IA,JA,5), resq(KA,IA,JA,QA), avm(KA,IA,JA,5), out(KA,IA,JA,5), &
         avo(KA,IA,JA,5) )

    ! (a) the replay with the numerical filter
    do t = 1, 3
       call t30_fields
       call run_dyn( SE, 'EULER', res, resq, nd_ = T46ND, use_av_ = .true., tlarge_ = trim(TL(t)) )
       avm(:,:,:,:) = state_av(:,:,:,:)
       call t30_fields
       call se_scales( 4, scl )
       do ctl = 0, 1
          if ( t == 1 .and. ctl == 1 ) cycle ! one stage
          call t30_fields
          if ( ctl == 0 ) then
             call t30_replay( t, 0, out, avo, ndc_ = T46ND, nddt_ = dtl )
          else
             call t30_replay( t, 0, out, avo, ndc_ = T46ND, nddt_ = dtl / real( t, RP ) )
          end if
          dmax = 0.0_DP
          do iv = 1, 5
             call se_range( 4, iv, rng )
             ds_ = se_gdiff( out(:,:,:,iv), res(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
             da  = se_gdiff( avo(:,:,:,iv), avm(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
             d = max( ds_, da )
             dmax = max( dmax, d )
             if ( ctl == 0 ) then
                write(lab,'(A,A,1x,A)') 'T46-a ', trim(TL(t)), trim(se_fname(iv))
             else
                write(lab,'(A,A,1x,A,1x,A)') 'T46-a ', trim(TL(t)), 'control dt of the first stage', trim(se_fname(iv))
             end if
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: ', &
                  trim(lab), ': state / (eps * scale) = ', ds_, ', averages = ', da, ', tolerance = ', TOL30
             if ( ctl == 0 ) then
                call AssertEqual( trim(lab)//' state within the tolerance', .true., ds_ <= TOL30 )
                call AssertEqual( trim(lab)//' averages within the tolerance', .true., da <= TOL30 )
             end if
          end do
          if ( ctl == 1 ) then
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T46-a ', trim(TL(t)), &
                  ' control dt of the first stage: margin (largest / threshold) = ', &
                  dmax / merge( 1.0E3_DP * TOL30, TOL30, RP == DP )
             call AssertEqual( 'T46-a '//trim(TL(t))//' control dt of the first stage differs', .true., &
                  dmax > merge( 1.0E3_DP * TOL30, TOL30, RP == DP ) )
          end if
       end do
    end do

    ! (b) the increment by the filter does not depend on the large integrator
    call t30_fields
    call se_scales( 4, scl )
    do t = 1, 3
       call t30_fields
       call run_dyn( SE, 'EULER', res, resq, nd_ = T46ND, tlarge_ = trim(TL(t)) )
       call t30_fields
       call run_dyn( SE, 'EULER', res0, resq, nd_ = 0.0_RP, tlarge_ = trim(TL(t)) )
       do iv = 1, 5
          call se_range( 4, iv, rng )
          dn(iv,t) = se_gdiff( res(:,:,:,iv), res0(:,:,:,iv), rng )
       end do
    end do
    do iv = 1, 5
       guard = 10.0_DP * TOL30 * real( epsilon(1.0_RP), DP ) * scl(iv)
       mandatory = ( iv >= 2 .and. iv <= 4 ) .or. RP == DP
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T46-b ', &
            trim(se_fname(iv)), ': increment with EULER / (eps * scale) = ', &
            dn(iv,1) / ( scl(iv) * real( epsilon(1.0_RP), DP ) ), ', guard = ', 10.0_DP * TOL30
       if ( mandatory ) then
          call AssertEqual( 'T46-b '//trim(se_fname(iv))//' increment with EULER above the guard', .true., dn(iv,1) > guard )
       end if
       do t = 2, 3
          if ( dn(iv,1) > guard ) then
             ratio = dn(iv,t) / dn(iv,1)
          else
             ratio = -1.0_DP
          end if
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3,A,F5.2)') 'test_atmos_dyn_hevi_massflux: T46-b ', &
               trim(TL(t)), trim(se_fname(iv)), ': increment / that of EULER = ', ratio, ', tolerance 1 +-', T46R
          if ( dn(iv,1) > guard ) then
             call AssertEqual( 'T46-b '//trim(TL(t))//' '//trim(se_fname(iv))//' increment as with EULER', .true., &
                  abs( ratio - 1.0_DP ) <= T46R )
          else if ( PRC_myrank == 0 ) then
             write(*,'(1x,A,A,1x,A,A)') 'test_atmos_dyn_hevi_massflux: T46-b ', trim(TL(t)), trim(se_fname(iv)), &
                  ': below the guard, not asserted'
          end if
       end do
    end do
    deallocate( res, res0, resq, avm, out, avo )
    call set_fields
  end subroutine test_t46

  !-----------------------------------------------------------------------------
  !> T47 (issue #3986): the divergence damping of one fast step of FVM-HEVI-SplitExplicit against its definition
  !! (se_qdmp_def, se_gqc, se_dmp in double precision: the gradient along the coordinate surface, GSQRT at the face
  !! times the difference of q at the same level), on the fields of set_fields (terrain, map factors), within
  !! TOL47 times epsilon times the largest term: dX (not in 2-D) and dY after one fast step of dts with zero slow
  !! tendencies and zero mass fluxes given, on the faces of the inner cells (not the held faces). The quantity of the
  !! damping is the change of dTheta over the step itself (the post form): the test exchanges the dTheta returned
  !! (se_fast returns the inner cells) and takes q from it and from dTheta at the beginning of the step:
  !! 1. the damping alone: zero deviations, zero physics tendencies of the momenta and a physics tendency of RHOT of
  !!    1E-3 RHOT0 times a wave / dts: dX and dY are dts times the damping;
  !! 2. the pressure gradient: dTheta of 1E-3 RHOT0 times a wave at the beginning of the step; without the damping
  !!    (the gradient of the test, se_gq, reproduces that of the scheme from RT2P dTheta), then with it (the gradient
  !!    of the pressure of the beginning of the step plus the damping);
  !! controls (each beyond 1E3 TOL47, in single precision 10 TOL47): in 1, q of the opposite sign, the oracle with the
  !! gradient at constant z with the metric terms (the form before the choice; se_gq), with the factor ( dx / m )**2
  !! of the cells inside the gradient, with GSQRT of the cells inside the difference, with q from the frozen tendency
  !! dts ( the slow + the physics tendencies of RHOT ) / theta (the form of the first short step before the post
  !! form), and, where a face reads a halo toward a neighbour (not in a one-process job without periodic directions),
  !! with the halo of dTheta not exchanged (that of the beginning of the step); in 2, the difference of the opposite
  !! sign.
  !! Bitwise: in 2, the damping changes only dX and dY: dD, dZ, dTheta, the mass fluxes and the fluxes of Theta of the
  !! step equal those without it; on a flat grid with uniform map factors and a state of the time n, RT2P, deviations
  !! (dX = dY = 0) and a physics tendency of RHOT uniform in the horizontal but varying in z, the quantity of the
  !! damping is uniform in the horizontal and the step (all the deviations and the fluxes) equals that without the
  !! damping: no vertical term
  subroutine test_t47
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(DP), parameter :: TOL47 = 100.0_DP
    real(RP), allocatable :: dev(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), z5(:,:,:,:), tp(:,:,:,:), th(:,:,:), zero3(:,:,:)
    real(RP), allocatable :: d5(:,:,:), d5n(:,:,:), d5h(:,:,:), devb(:,:,:,:), dent(:,:,:,:), mfb(:,:,:,:), tfb(:,:,:,:)
    real(DP), allocatable :: q(:,:,:), p(:,:,:), o(:,:,:,:), oc(:,:,:,:)
    real(DP) :: sc
    integer  :: k, i, j, c, ndiff, nseam
    character(len=64) :: lab

    allocate( dev(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), z5(KA,IA,JA,5), tp(KA,IA,JA,5), th(KA,IA,JA) )
    allocate( zero3(KA,IA,JA), d5(KA,IA,JA), d5n(KA,IA,JA), d5h(KA,IA,JA), devb(KA,IA,JA,5), dent(KA,IA,JA,5) )
    allocate( mfb(KA,IA,JA,3), tfb(KA,IA,JA,3), q(KA,IA,JA), p(KA,IA,JA), o(KA,IA,JA,2), oc(KA,IA,JA,2) )
    call set_fields
    state(:,:,:,:) = state0(:,:,:,:)
    z5(:,:,:,:) = 0.0_RP
    zero3(:,:,:) = 0.0_RP
    th(:,:,:) = state0(:,:,:,I_RHOT) / state0(:,:,:,I_DENS)
    tp(:,:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       tp(k,i,j,I_RHOT) = 1.0E-3_RP * state0(k,i,j,I_RHOT) * wave(123,k,i,j) / dts
       d5(k,i,j) = 1.0E-3_RP * state0(k,i,j,I_RHOT) * wave(124,k,i,j)
    end do
    end do
    end do
    ! a face reads a halo of dTheta toward a neighbour process (or a periodic halo) on some process
    nseam = 0
    if ( .not. BND_N ) nseam = 1
    if ( .not. PRC_TwoD .and. .not. BND_E ) nseam = 1
    nseam = nint( gmax( real( nseam, DP ) ) )
    call setup_dyn( SE, 'EULER' )

    !--- 1. the damping alone: the change of dTheta by the physics tendency of RHOT (and the vertical solver)
    dev(:,:,:,:) = 0.0_RP
    mf(:,:,:,:) = 0.0_RP
    call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, tp, dts )
    call t47_d5n( dev, d5n )
    call se_qdmp_def( q, d5n, zero3, th )
    call t47_oracle( o, q, 0, divdmp_coef, 0 )
    call t47_check( 'T47 damping alone', dev, o, TOL47, .true., sc )
    do c = 1, 6
       select case ( c )
       case ( 1 )
          lab = 'T47 control: q of the opposite sign'
          call se_qdmp_def( q, zero3, d5n, th )
          call t47_oracle( oc, q, 0, divdmp_coef, 0 )
       case ( 2 )
          lab = 'T47 control: the gradient at constant z'
          call se_qdmp_def( q, d5n, zero3, th )
          call t47_oracle( oc, q, 0, divdmp_coef, 1 )
       case ( 3 )
          lab = 'T47 control: (dx/m)**2 inside the gradient'
          call t47_oracle( oc, q, 0, divdmp_coef, 2 )
       case ( 4 )
          lab = 'T47 control: GSQRT of the cells in the difference'
          call t47_oracle( oc, q, 0, divdmp_coef, 3 )
       case ( 5 )
          lab = 'T47 control: q from the frozen tendency'
          d5h(:,:,:) = dts * tp(:,:,:,I_RHOT)
          call se_qdmp_def( q, d5h, zero3, th )
          call t47_oracle( oc, q, 0, divdmp_coef, 0 )
       case ( 6 )
          lab = 'T47 control: the halo of dTheta not exchanged'
          ! dTheta of the beginning of the step (zero) outside the inner cells
          d5h(:,:,:) = 0.0_RP
          d5h(:,IS:IE,JS:JE) = d5n(:,IS:IE,JS:JE)
          call se_qdmp_def( q, d5h, zero3, th )
          call t47_oracle( oc, q, 0, divdmp_coef, 0 )
       end select
       if ( c == 6 .and. nseam == 0 ) then
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: ', trim(lab)// &
               ': no face reads a halo toward a neighbour, skipped'
          cycle
       end if
       call t47_check( trim(lab), dev, oc, TOL47, .false., sc )
    end do

    !--- 2. the pressure gradient, without and with the damping
    p(:,:,:) = 0.0_DP
    do j = 1, JA
    do i = 1, IA
       do k = KS, KE
          p(k,i,j) = real( rt2p(k,i,j), DP ) * real( d5(k,i,j), DP )
       end do
       p(KS-1,i,j) = p(KS+1,i,j)
       p(KE+1,i,j) = p(KE-1,i,j)
    end do
    end do
    devb(:,:,:,:) = 0.0_RP
    devb(:,:,:,I_RHOT) = d5(:,:,:)
    mfb(:,:,:,:) = 0.0_RP
    call se_fast( devb, mfb, tfb, state0(:,:,:,1), state0(:,:,:,5), z5, z5, dts, cd_ = 0.0_RP )
    call t47_oracle( o, p, 1, 0.0_RP, 0 )
    call t47_check( 'T47 pressure gradient', devb, o, TOL47, .true., sc )
    ! with the damping
    dev(:,:,:,:) = 0.0_RP
    dev(:,:,:,I_RHOT) = d5(:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, z5, dts )
    call t47_d5n( dev, d5n )
    call se_qdmp_def( q, d5n, d5, th )
    call t47_oracle( o, p, 1, 0.0_RP, 0 )
    call t47_oracle( oc, q, 0, divdmp_coef, 0 )
    o(:,:,:,:) = o(:,:,:,:) + oc(:,:,:,:)
    call t47_check( 'T47 pressure gradient and damping', dev, o, TOL47, .true., sc )
    ! control: the difference of the opposite sign
    call se_qdmp_def( q, d5, d5n, th )
    call t47_oracle( oc, q, 0, divdmp_coef, 0 )
    call t47_oracle( o, p, 1, 0.0_RP, 0 )
    o(:,:,:,:) = o(:,:,:,:) + oc(:,:,:,:)
    call t47_check( 'T47 control: the difference of the opposite sign', dev, o, TOL47, .false., sc )
    ! the damping is applied after the update of dTheta: the other deviations and the fluxes equal those without it
    ! (tflx_hi is copyout in the short step: compare the faces it writes only)
    ndiff = nint( gmax( real( count( devb(:,:,:,I_DENS) /= dev(:,:,:,I_DENS) ) &
                            + count( devb(:,:,:,I_MOMZ) /= dev(:,:,:,I_MOMZ) ) &
                            + count( devb(:,:,:,I_RHOT) /= dev(:,:,:,I_RHOT) ) + count( mfb /= mf ) &
                            + count( tfb(KS:KE,IS:IE,JS:JE,:) /= tf(KS:KE,IS:IE,JS:JE,:) ), DP ) ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') 'test_atmos_dyn_hevi_massflux: T47 with the damping, dD, dZ, '// &
         'dTheta and the fluxes: the points that differ from the step without it: ', ndiff
    call AssertEqual( 'T47 the damping changes only dX and dY', 0, ndiff )
    ! control: the damping changes dX or dY
    call AssertEqual( 'T47 the damping changes dX or dY', .true., &
         gmaxabs( dev(KS:KE,IS:IE,JS:JE,I_MOMY) - devb(KS:KE,IS:IE,JS:JE,I_MOMY) ) > 0.0_DP )
    call ATMOS_DYN_finalize

    !--- a flat grid: no vertical term of the damping
    call set_fields
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    state0(:,:,:,I_DENS) = ref_dens(:,:,:)
    state0(:,:,:,I_RHOT) = ref_rhot(:,:,:)
    rt2p(:,:,:) = CPdry / CVdry * ref_pres(:,:,:) / ref_rhot(:,:,:)
    state(:,:,:,:) = state0(:,:,:,:)
    call setup_dyn( SE, 'EULER' )
    tp(:,:,:,:) = 0.0_RP
    dent(:,:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       dent(k,i,j,I_DENS) = 1.0E-3_RP * ref_dens(k,i,j) * cos( 0.23_RP * real( k, RP ) )
       dent(k,i,j,I_MOMZ) = 1.0E-2_RP * sin( 0.31_RP * real( k, RP ) )
       dent(k,i,j,I_RHOT) = 1.0E-3_RP * ref_rhot(k,i,j) * sin( 0.37_RP * real( k, RP ) )
       tp(k,i,j,I_RHOT) = 1.0E-3_RP * ref_rhot(k,i,j) * cos( 0.29_RP * real( k, RP ) ) / dts
    end do
    end do
    end do
    dent(1:KS-1,:,:,I_MOMZ) = 0.0_RP
    dent(KE:KA ,:,:,I_MOMZ) = 0.0_RP
    dev(:,:,:,:) = dent(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, tp, dts )
    devb(:,:,:,:) = dent(:,:,:,:)
    mfb(:,:,:,:) = 0.0_RP
    call se_fast( devb, mfb, tfb, state0(:,:,:,1), state0(:,:,:,5), z5, tp, dts, cd_ = 0.0_RP )
    ! tflx_hi is copyout in the short step: compare the faces it writes only (on the device the others are not defined)
    ndiff = nint( gmax( real( count( devb /= dev ) + count( mfb /= mf ) &
                            + count( tfb(KS:KE,IS:IE,JS:JE,:) /= tf(KS:KE,IS:IE,JS:JE,:) ), DP ) ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') 'test_atmos_dyn_hevi_massflux: T47 flat grid, the quantity of the '// &
         'damping uniform in the horizontal: the points that differ from the step without the damping: ', ndiff
    call AssertEqual( 'T47 flat grid: no vertical term of the damping', 0, ndiff )
    ! control: the quantity of the damping (the change of dTheta) is not zero
    call AssertEqual( 'T47 flat grid: the change of dTheta not zero', .true., &
         gmaxabs( dev(KS:KE,IS:IE,JS:JE,I_RHOT) - dent(KS:KE,IS:IE,JS:JE,I_RHOT) ) > 0.0_DP )
    call ATMOS_DYN_finalize
    call set_fields
    deallocate( dev, mf, tf, z5, tp, th, zero3, d5, d5n, d5h, devb, dent, mfb, tfb, q, p, o, oc )
  end subroutine test_t47

  !> T47, T37-b: dTheta d5n (present form) after a fast step with its halo toward the neighbours: dTheta of dev
  !! (se_fast returns the inner cells) exchanged by the test (the halos at the lateral boundaries are those of dev)
  subroutine t47_d5n( dev, d5n )
    real(RP), intent(in)  :: dev(KA,IA,JA,5)
    real(RP), intent(out) :: d5n(KA,IA,JA)
    real(RP), allocatable :: w(:,:,:,:)
    allocate( w(KA,IA,JA,5) )
    w(:,:,:,:) = dev(:,:,:,:)
    call exchange5( w )
    d5n(:,:,:) = w(:,:,:,I_RHOT)
    deallocate( w )
  end subroutine t47_d5n

  !> T47, T49: the change of dX (o(:,:,:,1)) and dY (o(:,:,:,2)) over one fast step of dt (dts if dt_ is not given)
  !! in the present form from the definition: dt times the damping se_dmp of q with the coefficient cd and the variant
  !! var (pg = 0), or minus dt times the pressure gradient se_gq of q (pg = 1), divided by the areas of the faces
  subroutine t47_oracle( o, q, pg, cd, var, dt_ )
    real(DP), intent(out) :: o(KA,IA,JA,2)
    real(DP), intent(in)  :: q(KA,IA,JA)
    integer,  intent(in)  :: pg, var
    real(RP), intent(in)  :: cd
    real(RP), intent(in), optional :: dt_
    real(RP) :: dt
    integer :: k, i, j, m
    dt = dts
    if ( present(dt_) ) dt = dt_
    o(:,:,:,:) = 0.0_DP
    do m = 1, 2
       if ( m == 1 .and. PRC_TwoD ) cycle
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( m == 1 .and. BND_E .and. i == IE ) cycle
          if ( m == 2 .and. BND_N .and. j == JE ) cycle
          if ( pg == 1 ) then
             o(k,i,j,m) = - real( dt, DP ) * se_gq( q, merge( XDIR, YDIR, m == 1 ), k, i, j )
          else
             o(k,i,j,m) = real( dt, DP ) * se_dmp( q, merge( XDIR, YDIR, m == 1 ), k, i, j, cd, dt, var )
          end if
          if ( m == 1 ) then
             o(k,i,j,m) = o(k,i,j,m) / real( AREAX_UYZ(k,i,j), DP )
          else
             o(k,i,j,m) = o(k,i,j,m) / real( AREAY_XVZ(k,i,j), DP )
          end if
       end do
       end do
       end do
    end do
  end subroutine t47_oracle

  !> T47: dX and dY of dev against o: max |diff| / (eps * the largest |o|) within tol (pass = .true.; sc returns the
  !! largest |o|) or beyond chg_min( 1E3 tol, tol ) (pass = .false., a control; the scale sc given)
  subroutine t47_check( label, dev, o, tol, pass, sc )
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    character(len=*), intent(in)    :: label
    real(RP),         intent(in)    :: dev(KA,IA,JA,5)
    real(DP),         intent(in)    :: o(KA,IA,JA,2)
    real(DP),         intent(in)    :: tol
    logical,          intent(in)    :: pass
    real(DP),         intent(inout) :: sc
    real(DP) :: d, s
    integer  :: k, i, j, m, nbad
    d = 0.0_DP
    s = 0.0_DP
    nbad = 0
    do m = 1, 2
       if ( m == 1 .and. PRC_TwoD ) cycle
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( m == 1 .and. BND_E .and. i == IE ) cycle
          if ( m == 2 .and. BND_N .and. j == JE ) cycle
          ! max() may drop NaN: the non-finite values are counted and asserted apart
          if ( .not. ieee_is_finite( dev(k,i,j,m+2) ) ) nbad = nbad + 1
          d = max( d, abs( real( dev(k,i,j,m+2), DP ) - o(k,i,j,m) ) )
          s = max( s, abs( o(k,i,j,m) ) )
       end do
       end do
       end do
    end do
    nbad = nint( gmax( real( nbad, DP ) ) )
    call AssertEqual( label//': dX and dY finite', 0, nbad )
    d = gmax( d )
    if ( pass ) sc = gmax( s )
    d = d / ( sc * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: ', label, &
         ': max |diff| / (eps * scale) = ', d, ', scale ', sc, ', tolerance ', tol
    if ( pass ) then
       call AssertEqual( label//' against the definition', .true., d <= tol )
       call AssertEqual( label//' not zero', .true., sc > 0.0_DP )
    else
       call AssertEqual( label//' differs', .true., d > chg_min( 1.0E3_DP * tol, tol ) )
    end if
  end subroutine t47_check

  !-----------------------------------------------------------------------------
  !> T48 (issue #3986): the growth of the checkerboard modes under the fast step of FVM-HEVI-SplitExplicit with the
  !! divergence damping, on a flat grid with uniform map factors, a uniform potential temperature (THB) and RT2P
  !! (RT2PB), with gravity, zero slow and physics tendencies, no Rayleigh damping and no Coriolis force; the time step
  !! from s = ( c dts )**2 ( 1 / dx**2 + 1 / dy**2 ) (2-D: ( c dts / dy )**2), c**2 = RT2PB THB; repeated fast steps
  !! (each damped by its own change of dTheta, applied after its update: the damping of a step enters the fluxes of
  !! the next one, so that the first step is not damped); periodic
  !! jobs with an even number of cells in each periodic direction only.
  !! B1: the mode (-1)**(i+j) uniform in z (2-D: (-1)**j) in dTheta, zero momenta: its amplitude a_n, the sum over the
  !!     inner cells of (-1)**(i+j) VOL_XYZ dTheta (the vertical fluxes cancel in the sum), follows
  !!     a(n+1) = ( 2 - 4 s - 8 Cd ) a(n) - ( 1 - 8 Cd ) a(n-1) (2-D: 4 Cd for 8 Cd), a(-1) = a(0), within TOLB times
  !!     epsilon times the largest |a| so far, at each of NB steps; then (s, Cd) = (0.76, 0.05) decays (|a(NB)/a(0)|
  !!     at most 1E-2), (0.76, 0.1) and (0.1, 0.25) grow (beyond 1E3 and 10); 2-D: (0.85, 0.05) at most 0.5, (0.85,
  !!     0.1) beyond 1E3.
  !! B2 (3-D): the mode (-1)**(i+j+k) on a grid of dz = 10 c dts: with (0.76, 0.05) |a(NB)/a(0)| at most 1E-2;
  !!     control (0.76, 0.1): beyond 1E3
  subroutine test_t48
    real(DP), parameter :: TOLB = 1000.0_DP
    integer,  parameter :: NB = 30
    real(RP), parameter :: S3(3) = [ 0.76_RP, 0.76_RP, 0.1_RP ], C3(3) = [ 0.05_RP, 0.1_RP, 0.25_RP ]
    real(DP), parameter :: B3(3) = [ 1.0E-2_DP, 1.0E3_DP, 10.0_DP ]
    real(RP), parameter :: S2(2) = [ 0.85_RP, 0.85_RP ], C2(2) = [ 0.05_RP, 0.1_RP ]
    real(DP), parameter :: B2(2) = [ 0.5_DP, 1.0E3_DP ]
    real(DP) :: a(-1:NB), ratio, e, emax, c8
    real(RP) :: s, cd, dzb
    integer  :: n, ic, nc
    logical  :: grow
    character(len=64) :: lab

    if ( .not. ( ( PRC_PERIODIC_X .or. PRC_TwoD ) .and. PRC_PERIODIC_Y ) .or. mod( JMAX*PRC_NUM_Y, 2 ) /= 0 .or. &
         ( .not. PRC_TwoD .and. mod( IMAX*PRC_NUM_X, 2 ) /= 0 ) ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T48 skipped (not periodic, or an odd number of cells)'
       return
    end if
    nc = merge( 2, 3, PRC_TwoD )
    c8 = merge( 4.0_DP, 8.0_DP, PRC_TwoD )
    !--- B1
    do ic = 1, nc
       if ( PRC_TwoD ) then
          s = S2(ic)
          cd = C2(ic)
       else
          s = S3(ic)
          cd = C3(ic)
       end if
       call t48_run( s, cd, 0, a(0:NB) )
       a(-1) = a(0)
       emax = 0.0_DP
       do n = 1, NB
          e = abs( a(n) - ( ( 2.0_DP - 4.0_DP * real( s, DP ) - c8 * real( cd, DP ) ) * a(n-1) &
                          - ( 1.0_DP - c8 * real( cd, DP ) ) * a(n-2) ) ) &
            / ( maxval( abs( a(0:n) ) ) * real( epsilon(1.0_RP), DP ) )
          emax = max( emax, e )
       end do
       ratio = abs( a(NB) / a(0) )
       write(lab,'(A,F4.2,A,F4.2)') 'T48 B1 s = ', s, ', Cd = ', cd
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': recurrence max |diff| / (eps * max |a|) = ', emax, ', tolerance ', TOLB, ', |a(NB)/a(0)| = ', ratio
       call AssertEqual( trim(lab)//' recurrence', .true., emax <= TOLB )
       if ( PRC_TwoD ) then
          grow = ( ic == 2 )
          if ( grow ) then
             call AssertEqual( trim(lab)//' grows', .true., ratio > B2(ic) )
          else
             call AssertEqual( trim(lab)//' bounded', .true., ratio <= B2(ic) )
          end if
       else
          grow = ( ic >= 2 )
          if ( grow ) then
             call AssertEqual( trim(lab)//' grows', .true., ratio > B3(ic) )
          else
             call AssertEqual( trim(lab)//' decays', .true., ratio <= B3(ic) )
          end if
       end if
    end do
    !--- B2
    if ( .not. PRC_TwoD ) then
       dzb = 10.0_RP * sqrt( 0.76_RP / ( 1.0_RP / FDX(IS)**2 + 1.0_RP / FDY(JS)**2 ) )
       call ATMOS_GRID_CARTESC_generate( DZ=dzb, DX=500.0_RP, DY=500.0_RP )
       do ic = 1, 2
          cd = C3(ic)
          call t48_run( 0.76_RP, cd, 1, a(0:NB) )
          ratio = abs( a(NB) / a(0) )
          write(lab,'(A,F4.2,A,F6.0,A)') 'T48 B2 s = 0.76, Cd = ', cd, ', dz = ', dzb, ' m'
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ': |a(NB)/a(0)| = ', ratio, ', max |a/a(0)| = ', maxval( abs( a(0:NB) ) ) / abs( a(0) )
          if ( ic == 1 ) then
             call AssertEqual( trim(lab)//' decays', .true., ratio <= 1.0E-2_DP )
          else
             call AssertEqual( trim(lab)//' control grows', .true., ratio > 1.0E3_DP )
          end if
       end do
       call ATMOS_GRID_CARTESC_generate( DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP )
    end if
    call set_fields
  end subroutine test_t48

  !> T48: NB fast steps of the mode (kmode = 0: (-1)**(i+j), 1: (-1)**(i+j+k); 2-D without i) with s and cd (see
  !! test_t48); a: the amplitudes after each step (a(0): the initial)
  subroutine t48_run( s, cd, kmode, a )
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(RP), parameter :: RT2PB = 400.0_RP, THB = 300.0_RP
    integer,  parameter :: NB = 30
    real(RP), intent(in)  :: s, cd
    integer,  intent(in)  :: kmode
    real(DP), intent(out) :: a(0:NB)
    real(RP), allocatable :: dev(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), z5(:,:,:,:)
    real(RP), allocatable :: sg(:,:,:)
    real(RP) :: c, dtb
    integer  :: k, i, j, n, p
    allocate( dev(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), z5(KA,IA,JA,5) )
    allocate( sg(KA,IA,JA) )
    call set_fields
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    coriolis(:,:) = 0.0_RP
    wdamp_coef(:) = 0.0_RP
    rt2p(:,:,:) = RT2PB
    state0(:,:,:,I_MOMZ:I_MOMY) = 0.0_RP
    state0(:,:,:,I_RHOT) = THB * state0(:,:,:,I_DENS)
    state(:,:,:,:) = state0(:,:,:,:)
    c = sqrt( RT2PB * THB )
    if ( PRC_TwoD ) then
       dtb = FDY(JS) * sqrt( s ) / c
    else
       dtb = sqrt( s / ( 1.0_RP / FDX(IS)**2 + 1.0_RP / FDY(JS)**2 ) ) / c
    end if
    call setup_dyn( SE, 'EULER', dtl_ = dtb, dts_ = dtb )
    ! the sign of the mode (global indices: the halos of the periodic directions agree with the neighbours)
    sg(:,:,:) = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       p = gidy(j)
       if ( .not. PRC_TwoD ) p = p + gidx(i)
       if ( kmode == 1 ) p = p + k
       sg(k,i,j) = real( 1 - 2 * modulo( p, 2 ), RP )
    end do
    end do
    end do
    z5(:,:,:,:) = 0.0_RP
    dev(:,:,:,:) = 0.0_RP
    dev(:,:,:,I_RHOT) = 1.0E-6_RP * state0(:,:,:,I_RHOT) * sg(:,:,:)
    mf(:,:,:,:) = 0.0_RP
    a(0) = t48_amp( dev(:,:,:,I_RHOT), sg )
    do n = 1, NB
       call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, z5, dtb, noslow_ = ( n > 1 ), cd_ = cd )
       call exchange5( dev )
       a(n) = t48_amp( dev(:,:,:,I_RHOT), sg )
    end do
    call ATMOS_DYN_finalize
    deallocate( dev, mf, tf, z5, sg )
  end subroutine t48_run

  !> T48: the amplitude of the mode of sign sg in dTheta d5 (present form): the sum of sg VOL_XYZ d5 over the inner
  !! cells of all the processes
  real(DP) function t48_amp( d5, sg )
    real(RP), intent(in) :: d5(KA,IA,JA), sg(KA,IA,JA)
    real(DP) :: sm
    integer  :: k, i, j
    sm = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       sm = sm + real( sg(k,i,j), DP ) * real( VOL_XYZ(k,i,j), DP ) * real( d5(k,i,j), DP )
    end do
    end do
    end do
    t48_amp = gsum( sm )
  end function t48_amp

  !-----------------------------------------------------------------------------
  !> T49 (issues #3986 and #4021, one-process jobs with KMAX >= 4): the divergence damping of FVM-HEVI-SplitExplicit
  !! over a steep slope with thin layers. The grid of dz = 20 m and dx = dy = 1 km (generated again, as in T48 B2) with the
  !! terrain-following coordinate z = zeta + h of a ridge h = s L / (2 pi) sin(2 pi x / L) (2-D: y; L the domain,
  !! so that the slope -J13G (-J23G) = s cos(2 pi x / L) varies from column to column, largest s = T49S = 0.3; GSQRT
  !! = 1, uniform map factors), X = Cd ( s dx / dz )**2 = 22.5 for Cd = T49CD = 0.1. The state of the time n is the
  !! reference (the pressure gradient and the buoyancy of the time n zero, also with the levels below and above the
  !! domain) with a uniform flow of T49V = 10 m/s along the ridge direction, w = 0, no Coriolis force, no Rayleigh
  !! damping, no numerical diffusion, no physics tendencies.
  !! (a) the kick of a cold start: the slow terms of the first stage from the library (the convergence of the flow
  !!     across the coordinate surfaces at KS and KE), one fast step from zero deviations with and without the
  !!     damping at dt = dt1, dt1/2 and dt1/3 (the steps of the stages of RK3WS2002 with one short step), c dt1 / dx =
  !!     0.5: the damping-induced change of the momentum along the ridge, divided by the density, on all the inner
  !!     faces below T49K X V (1E-2 X V = 2.25 m/s; measured with gfortran in double precision: 3-D, L = 20 km,
  !!     0.033, 0.13, 0.27 m/s at dt1, dt1/2, dt1/3; 2-D, L = 8 km, 0.076, 0.29, 0.61 m/s; the kick grows as dt
  !!     falls, as q tends to the frozen tendency); controls: the damping with q from the frozen tendency dt ( the
  !!     slow tendency of RHOT ) / theta (the form of the first short step before the post form) exceeds T49K X V
  !!     at each dt, with the gradient of the scheme (measured 4.6 m/s in 3-D, 11 in 2-D) and with the gradient at
  !!     constant z (96 to 110 m/s);
  !! (b) repeated fast steps: NR49 = 80 steps of c dt / dx = 0.075 from a perturbation of dTheta of 1E-6 RHOT0
  !!     times a wave with zero slow tendencies: the largest |dTheta| after the last step at most T49G (1) times
  !!     the initial (measured 5.4E-3 in 3-D, 8.1E-3 in 2-D); control: the same steps with the gradient at constant
  !!     z with the metric terms (the library without the damping plus the damping of se_dmp var = 1 from the change
  !!     of dTheta of each step, exchanged by the test) grow beyond 1E3 (measured 8E12 in 3-D, 1.4E5 in 2-D; the
  !!     instability for c dt / dx below about 1.5 s sqrt(Cd)).
  subroutine test_t49
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(RP), parameter :: T49S = 0.3_RP, T49CD = 0.1_RP, T49V = 10.0_RP, T49DZ = 20.0_RP, T49DX = 1000.0_RP
    real(DP), parameter :: T49K = 1.0E-2_DP, T49G = 1.0_DP
    integer,  parameter :: NR49 = 80
    real(RP), allocatable :: dev(:,:,:,:), dev0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), z5(:,:,:,:), tse(:,:,:,:)
    real(RP), allocatable :: th(:,:,:), zero3(:,:,:), d5e(:,:,:), d5n(:,:,:), w5(:,:,:,:)
    real(DP), allocatable :: q(:,:,:), o(:,:,:,:)
    real(RP) :: c, dt1, dt, xv
    real(DP) :: dv, dva, dvz, a0, an(0:1)
    integer  :: md, mi, it, form, n, k, i, j
    character(len=80) :: lab

    if ( PRC_NUM_X * PRC_NUM_Y /= 1 .or. KMAX < 4 ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T49 skipped (one-process jobs with KMAX >= 4 only)'
       return
    end if
    allocate( dev(KA,IA,JA,5), dev0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), z5(KA,IA,JA,5), tse(KA,IA,JA,5) )
    allocate( th(KA,IA,JA), zero3(KA,IA,JA), d5e(KA,IA,JA), d5n(KA,IA,JA), w5(KA,IA,JA,5), q(KA,IA,JA), o(KA,IA,JA,2) )
    ! the direction of the ridge and of the flow: x in 3-D, y in 2-D; mi: the index of its momentum in dev and o
    if ( PRC_TwoD ) then
       md = YDIR
       mi = 2
    else
       md = XDIR
       mi = 1
    end if
    xv = T49CD * ( T49S * T49DX / T49DZ )**2 * T49V
    call ATMOS_GRID_CARTESC_generate( DZ=T49DZ, DX=T49DX, DY=T49DX )
    call t49_fields( md, T49S, T49DX, T49V )
    c = sqrt( rt2p(KS,IS,JS) * state0(KS,IS,JS,I_RHOT) / state0(KS,IS,JS,I_DENS) )
    th(:,:,:) = state0(:,:,:,I_RHOT) / state0(:,:,:,I_DENS)
    z5(:,:,:,:) = 0.0_RP
    zero3(:,:,:) = 0.0_RP

    !--- (a) the kick of a cold start
    dt1 = 0.5_RP * T49DX / c
    do it = 1, 3
       dt = dt1 / real( it, RP )
       state(:,:,:,:) = state0(:,:,:,:)
       call setup_dyn( SE, 'EULER', dtl_ = dt, dts_ = dt )
       ! the slow terms of the first stage (the mass fluxes held at the lateral boundaries: the momenta times the areas)
       mf(:,:,:,:) = 0.0_RP
       mf(:,:,:,XDIR) = state0(:,:,:,3) * gsqrt(:,:,:,I_UYZ) / spread( mapf(:,:,2,I_UY), 1, KA )
       mf(:,:,:,YDIR) = state0(:,:,:,4) * gsqrt(:,:,:,I_XVZ) / spread( mapf(:,:,1,I_XV), 1, KA )
       tse(:,:,:,:) = 0.0_RP
       call se_slow( .true., mf, tf, tse )
       call exchange5( tse )
       ! one fast step with and without the damping
       dev(:,:,:,:) = 0.0_RP
       mf(:,:,:,:) = 0.0_RP
       call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), tse, z5, dt, cd_ = T49CD )
       dev0(:,:,:,:) = 0.0_RP
       mf(:,:,:,:) = 0.0_RP
       call se_fast( dev0, mf, tf, state0(:,:,:,1), state0(:,:,:,5), tse, z5, dt, cd_ = 0.0_RP )
       w5(:,:,:,:) = 0.0_RP
       w5(:,:,:,1) = dev(:,:,:,mi+2) - dev0(:,:,:,mi+2)
       dv = t49_vmax( w5(:,:,:,1), md )
       ! control: the damping with q from the frozen tendency (the form of the first short step before the post form)
       d5e(:,:,:) = dt * tse(:,:,:,I_RHOT)
       call se_qdmp_def( q, d5e, zero3, th )
       call t47_oracle( o, q, 0, T49CD, 0, dt_ = dt )
       w5(:,:,:,1) = real( o(:,:,:,mi), RP )
       dva = t49_vmax( w5(:,:,:,1), md )
       call t47_oracle( o, q, 0, T49CD, 1, dt_ = dt )
       w5(:,:,:,1) = real( o(:,:,:,mi), RP )
       dvz = t49_vmax( w5(:,:,:,1), md )
       write(lab,'(A,I0)') 'T49-a dt = dt1 / ', it
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A)') &
            'test_atmos_dyn_hevi_massflux: ', trim(lab), ': the damping-induced change of the velocity ', dv, &
            ' m/s, threshold ', T49K * xv, ' (X V = ', xv, '); control, q from the frozen tendency: ', dva, &
            ' (at constant z: ', dvz, ')'
       call AssertEqual( trim(lab)//' the change of the velocity by the damping finite', .true., dv < huge( dv ) )
       call AssertEqual( trim(lab)//' the change of the velocity by the damping small', .true., dv <= T49K * xv )
       call AssertEqual( trim(lab)//' control: q from the frozen tendency exceeds the threshold', .true., &
            dva > T49K * xv )
       call AssertEqual( trim(lab)//' control: q from the frozen tendency at constant z exceeds the threshold', &
            .true., dvz > T49K * xv )
       call ATMOS_DYN_finalize
    end do

    !--- (b) repeated fast steps at a small time step
    dt = 0.075_RP * T49DX / c
    do form = 0, 1
       state(:,:,:,:) = state0(:,:,:,:)
       call setup_dyn( SE, 'EULER', dtl_ = dt, dts_ = dt )
       dev(:,:,:,:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
       do k = KS, KE
          dev(k,i,j,I_RHOT) = 1.0E-6_RP * state0(k,i,j,I_RHOT) * wave(125,k,i,j)
       end do
       end do
       end do
       mf(:,:,:,:) = 0.0_RP
       a0 = gmaxabs( dev(KS:KE,IS:IE,JS:JE,I_RHOT) )
       do n = 1, NR49
          if ( form == 0 ) then
             call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, z5, dt, noslow_ = ( n > 1 ), &
                  cd_ = T49CD )
          else
             ! the gradient at constant z: the step without the damping, then the damping by the change of dTheta
             d5e(:,:,:) = dev(:,:,:,I_RHOT)
             call se_fast( dev, mf, tf, state0(:,:,:,1), state0(:,:,:,5), z5, z5, dt, noslow_ = ( n > 1 ), &
                  cd_ = 0.0_RP )
             call t47_d5n( dev, d5n )
             call se_qdmp_def( q, d5n, d5e, th )
             call t47_oracle( o, q, 0, T49CD, 1, dt_ = dt )
             dev(:,:,:,3) = dev(:,:,:,3) + real( o(:,:,:,1), RP )
             dev(:,:,:,4) = dev(:,:,:,4) + real( o(:,:,:,2), RP )
          end if
          call exchange5( dev )
       end do
       ! gmaxabs may drop NaN: the state of the scheme must be finite on the inner cells
       if ( form == 0 ) call AssertEqual( 'T49-b repeated steps finite', .true., &
                                          all_finite4( dev(KS:KE,IS:IE,JS:JE,:) ) )
       an(form) = gmaxabs( dev(KS:KE,IS:IE,JS:JE,I_RHOT) ) / a0
       call ATMOS_DYN_finalize
    end do
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,ES10.3,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T49-b ', NR49, &
         ' steps of c dt / dx = 0.075: max |dTheta| / initial = ', an(0), ', bound ', T49G, &
         '; control, the gradient at constant z: ', an(1)
    call AssertEqual( 'T49-b repeated steps bounded', .true., an(0) <= T49G )
    call AssertEqual( 'T49-b control: the gradient at constant z grows', .true., an(1) > 1.0E3_DP )

    call ATMOS_GRID_CARTESC_generate( DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP )
    call set_fields
    deallocate( dev, dev0, mf, tf, z5, tse, th, zero3, d5e, d5n, w5, q, o )
  end subroutine test_t49

  !> T49: the fields over the ridge in the direction md of the largest slope s, with the uniform flow v along md (see
  !! test_t49); the cell size dx
  subroutine t49_fields( md, s, dx, v )
    integer,  intent(in) :: md
    real(RP), intent(in) :: s, dx, v
    real(RP) :: sc, sf, el
    integer  :: k, i, j, g
    call set_fields
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    coriolis(:,:) = 0.0_RP
    wdamp_coef(:) = 0.0_RP
    num_diff(:,:,:,:,:) = 0.0_RP
    tend(:,:,:,:) = 0.0_RP
    if ( md == XDIR ) then
       el = dx * real( IMAX*PRC_NUM_X, RP )
    else
       el = dx * real( JMAX*PRC_NUM_Y, RP )
    end if
    do j = 1, JA
    do i = 1, IA
       if ( md == XDIR ) then
          g = gidx(i)
       else
          g = gidy(j)
       end if
       ! the slope at the centre and at the face (the upper side) of the cell
       sc = s * cos( 2.0_RP * PI * ( real( g, RP ) - 0.5_RP ) * dx / el )
       sf = s * cos( 2.0_RP * PI * real( g, RP ) * dx / el )
       do k = 1, KA
          if ( md == XDIR ) then
             j13g(k,i,j,I_XYZ) = - sc
             j13g(k,i,j,I_XYW) = - sc
             j13g(k,i,j,I_XVZ) = - sc
             j13g(k,i,j,I_XVW) = - sc
             j13g(k,i,j,I_UYZ) = - sf
             j13g(k,i,j,I_UYW) = - sf
             j13g(k,i,j,I_UVZ) = - sf
          else
             j23g(k,i,j,I_XYZ) = - sc
             j23g(k,i,j,I_XYW) = - sc
             j23g(k,i,j,I_UYZ) = - sc
             j23g(k,i,j,I_UYW) = - sc
             j23g(k,i,j,I_XVZ) = - sf
             j23g(k,i,j,I_XVW) = - sf
             j23g(k,i,j,I_UVZ) = - sf
          end if
          ! the state of the time n: the reference with the uniform flow
          state0(k,i,j,I_DENS) = ref_dens(k,i,j)
          state0(k,i,j,I_MOMZ) = 0.0_RP
          state0(k,i,j,I_MOMX) = 0.0_RP
          state0(k,i,j,I_MOMY) = 0.0_RP
          if ( md == XDIR ) then
             state0(k,i,j,I_MOMX) = ref_dens(k,i,j) * v
          else
             state0(k,i,j,I_MOMY) = ref_dens(k,i,j) * v
          end if
          state0(k,i,j,I_RHOT) = ref_rhot(k,i,j)
          rt2p(k,i,j) = CPdry / CVdry * ref_pres(k,i,j) / ref_rhot(k,i,j)
          dpres0(k,i,j) = 0.0_RP
       end do
       ! the levels below and above the domain: the pressure of the time n of the slow terms equal to that at KS+1
       ! and KE-1 (zero; se_dpres0 subtracts the hydrostatic offset)
       dpres0(KS-1,i,j) = state0(KS,i,j,I_DENS) * ( phi(KS-1,i,j) - phi(KS+1,i,j) )
       dpres0(KE+1,i,j) = state0(KE,i,j,I_DENS) * ( phi(KE+1,i,j) - phi(KE-1,i,j) )
    end do
    end do
    state(:,:,:,:) = state0(:,:,:,:)
  end subroutine t49_fields

  !> T49: the largest |a| / the density on the inner faces of the direction md (not the held faces), over all the
  !! processes [m/s]; huge if a value is not finite (max() may drop NaN)
  real(DP) function t49_vmax( a, md )
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(RP), intent(in) :: a(KA,IA,JA)
    integer,  intent(in) :: md
    real(DP) :: v
    integer  :: k, i, j
    v = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       if ( md == XDIR .and. BND_E .and. i == IE ) cycle
       if ( md == YDIR .and. BND_N .and. j == JE ) cycle
       if ( ieee_is_finite( a(k,i,j) ) ) then
          v = max( v, abs( real( a(k,i,j), DP ) ) / real( state0(k,i,j,I_DENS), DP ) )
       else
          v = huge( v )
       end if
    end do
    end do
    end do
    t49_vmax = gmax( v )
  end function t49_vmax

  !-----------------------------------------------------------------------------
  !> T44 (issue #3894): the slow term of Theta of a later stage of FVM-HEVI-SplitExplicit against its definition. The
  !! stage (t44_stage) has the potential temperature of the time n times 1 + 1E-3 (2 + a wave) (1E-2 in single
  !! precision; asserted: at least 1E-3 relative on every inner cell); the slow terms of the first stage on the time n, then those of a later stage
  !! on the stage (t44_run), with the mass flux of the time n given (pass 1, with num_diff) and with mflx_init, another
  !! state (pass 2, num_diff zero). The fluxes of RHOT (z at KS-1 to KE, x at IS-1 to IE, y at JS-1 to JE; no x in 2-D)
  !! and the tendency of RHOT equal the oracle (t44_oracle): the mass flux given times the face value of the potential
  !! temperature of the stage computed by the test, Theta / D, plus num_diff of RHOT, and minus its divergence divided
  !! by the volume; the face values with CD2 and UD1 from their definition written in the test, with the flux type of
  !! the job by the public ATMOS_DYN_FVM_fluxMF[ZXY]_XYZ. Within T44TOL epsilon times the scale (10 max|RHOT| for the
  !! fluxes, 10 / 500 max|RHOT| for the tendency) on all the inner cells of every process (the cells within IHALO
  !! (JHALO) of a process seam or of a lateral boundary are printed separately); the tendency of DENS of the first
  !! stage is not changed (bitwise). Controls (beyond chg_min(1E3 T44TOL)): (c1) the oracle with the potential
  !! temperature of the time n, for each direction and the tendency; (c2) the oracle with the mass flux of the momenta
  !! of the stage in place of the mass flux given (the flux given is read on all the faces). Both precisions.
  subroutine test_t44
    real(DP), parameter :: T44TOL = 16.0_DP
    character(len=H_SHORT) :: ftypes(3)
    real(RP), allocatable :: stg(:,:,:,:), tf(:,:,:,:), tse(:,:,:,:), dens_t(:,:,:), mfg(:,:,:,:), mfs(:,:,:,:)
    real(RP), allocatable :: th(:,:,:), th0(:,:,:), tfo(:,:,:,:), rto(:,:,:), nd_save(:,:,:,:,:)
    real(DP) :: sr, scl(2), d(4), ds(4), dc(4), contrast, ndiff
    integer  :: n, nft, pass, dir, k, i, j

    allocate( stg(KA,IA,JA,5), tf(KA,IA,JA,3), tse(KA,IA,JA,5), dens_t(KA,IA,JA), mfg(KA,IA,JA,3), mfs(KA,IA,JA,3) )
    allocate( th(KA,IA,JA), th0(KA,IA,JA), tfo(KA,IA,JA,3), rto(KA,IA,JA), nd_save(KA,IA,JA,5,3) )
    call set_fields
    call t44_stage( stg )
    th (:,:,:) = stg   (:,:,:,5) / stg   (:,:,:,1)
    th0(:,:,:) = state0(:,:,:,5) / state0(:,:,:,1)
    contrast = huge(1.0_DP)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       contrast = min( contrast, abs( real( th(k,i,j), DP ) / real( th0(k,i,j), DP ) - 1.0_DP ) )
    end do
    end do
    end do
    contrast = - gmax( - contrast )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') &
         'test_atmos_dyn_hevi_massflux: T44 min |theta of the stage / theta of the time n - 1| = ', contrast
    call AssertEqual( 'T44 the potential temperature of the stage differs from that of the time n', .true., &
         contrast >= 1.0E-3_DP )
    sr = gmaxabs( state0(KS:KE,IS:IE,JS:JE,5) )
    scl(1) = 10.0_DP * sr
    scl(2) = 10.0_DP / 500.0_DP * sr
    nd_save(:,:,:,:,:) = num_diff(:,:,:,:,:)

    nft = 3
    ftypes(:) = [ character(len=H_SHORT) :: 'CD2', 'UD1', default_ftype ]
    if ( default_ftype == 'CD2' .or. default_ftype == 'UD1' ) nft = 2
    do n = 1, nft
    do pass = 1, 2
       num_diff(:,:,:,:,:) = nd_save(:,:,:,:,:)
       if ( pass == 2 ) num_diff(:,:,:,:,:) = 0.0_RP
       call t44_run( trim(ftypes(n)), pass, stg, tf, tse, dens_t, mfg, mfs_=mfs )
       call AssertEqual( 'T44 '//trim(ftypes(n))//' the fluxes and the tendency of RHOT finite', .true., &
            t44_finite( tf, tse(:,:,:,5) ) )
       ! the tendency of DENS of the first stage is kept by the later stage
       ndiff = gmax( real( count( tse(KS:KE,IS:IE,JS:JE,1) /= dens_t(KS:KE,IS:IE,JS:JE) ), DP ) )
       call AssertEqual( 'T44 '//trim(ftypes(n))//' the tendency of DENS of the first stage kept', .true., ndiff == 0.0_DP )
       ! the oracle
       call t44_oracle( trim(ftypes(n)), th, mfg, tfo, rto )
       call AssertEqual( 'T44 '//trim(ftypes(n))//' the oracle finite', .true., t44_finite( tfo, rto ) )
       call t44_cmp( tf, tse(:,:,:,5), tfo, rto, scl, d, ds )
       do dir = 1, 4
          if ( dir == 2 .and. PRC_TwoD ) cycle
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,I0,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T44 ', &
               trim(ftypes(n))//' pass ', pass, ' ', trim(t44_name(dir)), ': max |diff| / (eps * scale) = ', d(dir), &
               ' (next to the seams and the boundaries ', ds(dir), '), tolerance = ', T44TOL
          call AssertEqual( 'T44 '//trim(ftypes(n))//' '//trim(t44_name(dir))//' of a later stage against the oracle', &
               .true., d(dir) <= T44TOL )
       end do
       ! (c1) the potential temperature of the time n
       call t44_oracle( trim(ftypes(n)), th0, mfg, tfo, rto )
       call AssertEqual( 'T44 '//trim(ftypes(n))//' control (c1) the oracle finite', .true., t44_finite( tfo, rto ) )
       call t44_cmp( tf, tse(:,:,:,5), tfo, rto, scl, dc, ds )
       do dir = 1, 4
          if ( dir == 2 .and. PRC_TwoD ) cycle
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,I0,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T44 ', &
               trim(ftypes(n))//' pass ', pass, ' control (c1) theta of the time n ', trim(t44_name(dir)), &
               ': margin (diff / tolerance) = ', dc(dir) / T44TOL
          call AssertEqual( 'T44 '//trim(ftypes(n))//' control (c1) '//trim(t44_name(dir))//' differs', .true., &
               dc(dir) > chg_min( 1.0E3_DP * T44TOL, T44TOL ) )
       end do
       ! (c2) the mass flux of the momenta of the stage
       call t44_oracle( trim(ftypes(n)), th, mfs, tfo, rto )
       call AssertEqual( 'T44 '//trim(ftypes(n))//' control (c2) the oracle finite', .true., t44_finite( tfo, rto ) )
       call t44_cmp( tf, tse(:,:,:,5), tfo, rto, scl, dc, ds )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,I0,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T44 ', &
            trim(ftypes(n))//' pass ', pass, ' control (c2) the mass flux of the stage: margin (diff / tolerance) = ', &
            maxval(dc) / T44TOL
       call AssertEqual( 'T44 '//trim(ftypes(n))//' control (c2) differs', .true., &
            maxval(dc) > chg_min( 1.0E3_DP * T44TOL, T44TOL ) )
    end do
    end do
    num_diff(:,:,:,:,:) = nd_save(:,:,:,:,:)
    deallocate( stg, tf, tse, dens_t, mfg, mfs, th, th0, tfo, rto, nd_save )
    call set_fields
  end subroutine test_t44

  !> T44: the name of the field dir (1-3: the fluxes of RHOT in z, x, y; 4: the tendency of RHOT)
  character(len=8) function t44_name( dir )
    integer, intent(in) :: dir
    character(len=8), parameter :: NM(4) = [ 'TFLXZ   ', 'TFLXX   ', 'TFLXY   ', 'RHOT_T  ' ]
    t44_name = NM(dir)
  end function t44_name

  !> T44: the stage: the time n (state0) with the density and the momenta of state_init and the potential temperature
  !! of the time n times 1 + a (2 + wave) (on all the points, a function of the global index); a = 1E-3, 1E-2 in single
  !! precision (the control (c1) of the vertical flux with mflx_init is 10 times its tolerance with 1E-3 there)
  subroutine t44_stage( stg )
    real(RP), intent(out) :: stg(KA,IA,JA,5)
    real(RP), parameter :: A = merge( 1.0E-3_RP, 1.0E-2_RP, RP == DP )
    integer :: k, i, j
    stg(:,:,:,:) = state0(:,:,:,:)
    stg(:,:,:,1:4) = state_init(:,:,:,1:4)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       stg(k,i,j,5) = stg(k,i,j,1) * ( state0(k,i,j,5) / state0(k,i,j,1) ) &
                    * ( 1.0_RP + A * ( 2.0_RP + wave(125,k,i,j) ) )
    end do
    end do
    end do
  end subroutine t44_stage

  !> T44: the slow terms of the first stage on the time n (state0, the mass flux returned), then of a later stage on
  !! stg with the mass flux mfg given: pass 1 the mass flux of the time n, pass 2 mflx_init; the dynamics is set up
  !! with the flux type ftype and released. tf, tse: the fluxes and the slow tendencies of the later stage (the present
  !! form); dens_t: the tendency of DENS of the first stage; mfs_: the mass flux of the momenta of the stage (the
  !! slow terms of a first stage on stg as the time n)
  subroutine t44_run( ftype, pass, stg, tf, tse, dens_t, mfg, mfs_ )
    character(len=*), intent(in)  :: ftype
    integer,          intent(in)  :: pass
    real(RP),         intent(in)  :: stg(KA,IA,JA,5)
    real(RP),         intent(out) :: tf(KA,IA,JA,3), tse(KA,IA,JA,5), dens_t(KA,IA,JA), mfg(KA,IA,JA,3)
    real(RP),         intent(out), optional :: mfs_(KA,IA,JA,3)
    real(RP), allocatable :: s0(:,:,:,:), mf(:,:,:,:), tfw(:,:,:,:), tw(:,:,:,:)
    allocate( s0(KA,IA,JA,5), mf(KA,IA,JA,3), tfw(KA,IA,JA,3), tw(KA,IA,JA,5) )
    call setup_dyn( 'FVM-HEVI-SplitExplicit', 'EULER', ftype_=ftype )
    if ( present(mfs_) ) then
       s0(:,:,:,:) = state0(:,:,:,:)
       state0(:,:,:,:) = stg(:,:,:,:)
       state(:,:,:,:) = stg(:,:,:,:)
       mf(:,:,:,:) = mflx_init(:,:,:,:)
       tw(:,:,:,:) = 0.0_RP
       call se_slow( .true., mf, tfw, tw )
       mfs_(:,:,:,:) = mf(:,:,:,:)
       state0(:,:,:,:) = s0(:,:,:,:)
    end if
    state(:,:,:,:) = state0(:,:,:,:)
    mf(:,:,:,:) = mflx_init(:,:,:,:)
    tse(:,:,:,:) = 0.0_RP
    call se_slow( .true., mf, tfw, tse )
    dens_t(:,:,:) = tse(:,:,:,1)
    if ( pass == 1 ) then
       mfg(:,:,:,:) = mf(:,:,:,:)
    else
       mfg(:,:,:,:) = mflx_init(:,:,:,:)
    end if
    state(:,:,:,:) = stg(:,:,:,:)
    mf(:,:,:,:) = mfg(:,:,:,:)
    call se_slow( .false., mf, tf, tse )
    call ATMOS_DYN_finalize
    state(:,:,:,:) = state0(:,:,:,:)
    deallocate( s0, mf, tfw, tw )
  end subroutine t44_run

  !> T44: the oracle of the slow term of Theta: the fluxes tfo (the present form) = the mass flux mfp (the present form)
  !! times the face value of th, plus num_diff of RHOT, in [K kg/s] and converted back; rto = minus their divergence
  !! [K kg/s] divided by VOL_XYZ (the present form). The face value: CD2 the mean, UD1 the upwind value by the sign of
  !! the mass flux (without num_diff, like the UD1 fluxes), written here; another type by the public flux routines (set up by the setup of the dynamics).
  !! The dynamics must be set up
  subroutine t44_oracle( ftype, th, mfp, tfo, rto )
    use scale_atmos_dyn_fvm_flux, only: ATMOS_DYN_FVM_fluxMFZ_XYZ, ATMOS_DYN_FVM_fluxMFX_XYZ, ATMOS_DYN_FVM_fluxMFY_XYZ
    character(len=*), intent(in)  :: ftype
    real(RP),         intent(in)  :: th(KA,IA,JA), mfp(KA,IA,JA,3)
    real(RP),         intent(out) :: tfo(KA,IA,JA,3), rto(KA,IA,JA)
    real(RP), allocatable :: mk(:,:,:,:), nd(:,:,:,:,:)
    real(RP) :: h
    integer  :: k, i, j, d
    allocate( mk(KA,IA,JA,3), nd(KA,IA,JA,5,3) )
    call setup_dyn( 'FVM-HEVI-SplitExplicit', 'EULER', ftype_=ftype )
    mk(:,:,:,:) = mfp(:,:,:,:)
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( mk(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
    call numdiff_to_area( nd )
    ! the first-order upwind fluxes have no numerical diffusion (ATMOS_DYN_FVM_fluxMF*_XYZ_ud1)
    if ( ftype == 'UD1' ) nd(:,:,:,:,:) = 0.0_RP
    tfo(:,:,:,:) = 0.0_RP
    if ( ftype == 'CD2' .or. ftype == 'UD1' ) then
       do j = JS-1, JE
       do i = IS-1, IE
       do k = KS, KE
          if ( i >= IS .and. j >= JS .and. k <= KE-1 ) &
               tfo(k,i,j,ZDIR) = mk(k,i,j,ZDIR) * t44_face( ftype, mk(k,i,j,ZDIR), th(k,i,j), th(k+1,i,j) ) &
                               + nd(k,i,j,I_RHOT,ZDIR)
          if ( j >= JS .and. .not. PRC_TwoD ) &
               tfo(k,i,j,XDIR) = mk(k,i,j,XDIR) * t44_face( ftype, mk(k,i,j,XDIR), th(k,i,j), th(k,i+1,j) ) &
                               + nd(k,i,j,I_RHOT,XDIR)
          if ( i >= IS ) &
               tfo(k,i,j,YDIR) = mk(k,i,j,YDIR) * t44_face( ftype, mk(k,i,j,YDIR), th(k,i,j), th(k,i,j+1) ) &
                               + nd(k,i,j,I_RHOT,YDIR)
       end do
       end do
       end do
    else
       ! the flux routines run their kernels asynchronously: the arguments are put on the device here, and the
       ! fluxes copied back after the wait
       !$acc data copy(tfo) copyin(mk, th, nd)
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( tfo(:,:,:,ZDIR), mk(:,:,:,ZDIR), th, nd(:,:,:,I_RHOT,ZDIR), CDZ, IS, IE, JS, JE, &
                                       .true. )
       if ( .not. PRC_TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ( tfo(:,:,:,XDIR), mk(:,:,:,XDIR), th, nd(:,:,:,I_RHOT,XDIR), CDZ, IS, IE, JS, JE, &
                                       .true. )
       call ATMOS_DYN_FVM_fluxMFY_XYZ( tfo(:,:,:,YDIR), mk(:,:,:,YDIR), th, nd(:,:,:,I_RHOT,YDIR), CDZ, IS, IE, JS, JE, &
                                       .true. )
       !$acc wait
       !$acc end data
    end if
    rto(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       h = tfo(k,i,j,YDIR) - tfo(k,i,j-1,YDIR)
       if ( .not. PRC_TwoD ) h = h + ( tfo(k,i,j,XDIR) - tfo(k,i-1,j,XDIR) )
       rto(k,i,j) = - ( ( tfo(k,i,j,ZDIR) - tfo(k-1,i,j,ZDIR) ) + h ) / VOL_XYZ(k,i,j)
    end do
    end do
    end do
    do d = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_present( tfo(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
    end do
    call ATMOS_DYN_finalize
    deallocate( mk, nd )
  end subroutine t44_oracle

  !> T44: the face value of a (lower or western or southern cell) and b (the next one): CD2 the mean, UD1 the upwind
  real(RP) function t44_face( ftype, mf, a, b )
    character(len=*), intent(in) :: ftype
    real(RP),         intent(in) :: mf, a, b
    if ( ftype == 'CD2' ) then
       t44_face = 0.5_RP * ( a + b )
    else if ( mf >= 0.0_RP ) then
       t44_face = a
    else
       t44_face = b
    end if
  end function t44_face

  !> T44: the fluxes tf and the tendency rt finite on the points of t44_cmp, over all the processes
  logical function t44_finite( tf, rt )
    real(RP), intent(in) :: tf(KA,IA,JA,3), rt(KA,IA,JA)
    logical :: fx
    t44_finite = all_finite( tf(KS-1:KE,IS:IE,JS:JE,ZDIR) )
    t44_finite = all_finite( tf(KS:KE,IS:IE,JS-1:JE,YDIR) ) .and. t44_finite
    t44_finite = all_finite( rt(KS:KE,IS:IE,JS:JE) ) .and. t44_finite
    if ( .not. PRC_TwoD ) then
       fx = all_finite( tf(KS:KE,IS-1:IE,JS:JE,XDIR) )
       t44_finite = t44_finite .and. fx
    end if
  end function t44_finite

  !> T44: the largest difference of the fluxes tf (z at KS-1 to KE, x at IS-1 to IE, y at JS-1 to JE, the inner
  !! columns) and of the tendency rt (the inner cells) from tfo and rto, in epsilon times the scales scl (fluxes,
  !! tendency), over all the processes: d over all the points, ds over the cells within IHALO (JHALO) of a process
  !! seam or a lateral boundary
  subroutine t44_cmp( tf, rt, tfo, rto, scl, d, ds )
    real(RP), intent(in)  :: tf(KA,IA,JA,3), rt(KA,IA,JA), tfo(KA,IA,JA,3), rto(KA,IA,JA)
    real(DP), intent(in)  :: scl(2)
    real(DP), intent(out) :: d(4), ds(4)
    real(DP) :: e
    integer  :: k, i, j, dir, k0, i0, j0
    logical  :: seam
    d(:) = 0.0_DP
    ds(:) = 0.0_DP
    do dir = 1, 4
       k0 = KS
       i0 = IS
       j0 = JS
       if ( dir == ZDIR ) k0 = KS - 1
       if ( dir == XDIR ) i0 = IS - 1
       if ( dir == YDIR ) j0 = JS - 1
       if ( dir == XDIR .and. PRC_TwoD ) cycle
       do j = j0, JE
       do i = i0, IE
          seam = j < JS + JHALO .or. j > JE - JHALO
          if ( .not. PRC_TwoD ) seam = seam .or. i < IS + IHALO .or. i > IE - IHALO
          do k = k0, KE
             if ( dir == 4 ) then
                if ( k < KS ) cycle
                e = abs( real( rt(k,i,j), DP ) - real( rto(k,i,j), DP ) ) / ( scl(2) * real( epsilon(1.0_RP), DP ) )
             else
                e = abs( real( tf(k,i,j,dir), DP ) - real( tfo(k,i,j,dir), DP ) ) &
                  / ( scl(1) * real( epsilon(1.0_RP), DP ) )
             end if
             if ( .not. ( e <= huge(1.0_DP) ) ) e = huge(1.0_DP)
             d(dir) = max( d(dir), e )
             if ( seam ) ds(dir) = max( ds(dir), e )
          end do
       end do
       end do
       d(dir) = gmax( d(dir) )
       ds(dir) = gmax( ds(dir) )
    end do
  end subroutine t44_cmp

  !-----------------------------------------------------------------------------
  !> T26-b (issue #3894): the fast step after the slow terms of a later stage uses the potential temperature of that
  !! stage. The slow terms of the first stage on the time n, then of a later stage on S (the time n with DENS times
  !! 1.01, 2 in single precision), then one fast step without its own slow call (se_fast with noslow_): it equals,
  !! within T26TOL(1) epsilon times the scale, the fast step after the slow terms of a first stage on S given as the
  !! time n (the route of se_fast, which does not go through the later-stage branch). Controls (beyond
  !! chg_min(1E3 T26TOL(1))): the reference differs from the fast step with the potential temperature of the time n,
  !! and the path under test with another stage S' (DENS times 1.02, 4 in single precision) differs from that with S.
  !! All the layouts, both precisions
  subroutine test_t26b
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(DP), parameter :: TOL = 30.0_DP
    real(RP), allocatable :: s1(:,:,:,:), s2(:,:,:,:), devr(:,:,:,:), devn(:,:,:,:), devt(:,:,:,:), devt2(:,:,:,:)
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:)
    real(DP) :: scl(SENF), d, dmax, dn, dp_
    integer  :: iv, rng(6)

    allocate( s1(KA,IA,JA,5), s2(KA,IA,JA,5), devr(KA,IA,JA,5), devn(KA,IA,JA,5), devt(KA,IA,JA,5), devt2(KA,IA,JA,5) )
    allocate( mf(KA,IA,JA,3), tf(KA,IA,JA,3) )
    call se_fields( 1, .true. )
    call se_scales( 1, scl )
    s1(:,:,:,:) = state0(:,:,:,:)
    s1(:,:,:,1) = state0(:,:,:,1) * merge( 1.01_RP, 2.0_RP, RP == DP )
    s2(:,:,:,:) = state0(:,:,:,:)
    s2(:,:,:,1) = state0(:,:,:,1) * merge( 1.02_RP, 4.0_RP, RP == DP )
    call setup_dyn( SE, 'EULER', ftype_='CD4' )
    ! the reference: the slow terms of a first stage on S as the time n (se_fast)
    devr(:,:,:,:) = se_dev(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( devr, mf, tf, s1(:,:,:,1), s1(:,:,:,5), se_tse, tend_s, dts )
    ! the control: the potential temperature of the time n
    devn(:,:,:,:) = se_dev(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( devn, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts )
    ! the path under test, with S and with S'
    call t26b_path( s1, devt )
    call t26b_path( s2, devt2 )
    call ATMOS_DYN_finalize
    ! se_gdiff counts a NaN as huge: the controls would pass with it
    call AssertEqual( 'T26-b the fast step after a later stage finite', .true., all_finite4( devt(KS:KE,IS:IE,JS:JE,:) ) )
    call AssertEqual( 'T26-b control theta of the time n finite', .true., all_finite4( devn(KS:KE,IS:IE,JS:JE,:) ) )
    call AssertEqual( 'T26-b control another stage finite', .true., all_finite4( devt2(KS:KE,IS:IE,JS:JE,:) ) )
    dmax = 0.0_DP
    dn = 0.0_DP
    dp_ = 0.0_DP
    do iv = 1, 5
       call se_range( 1, iv, rng )
       d = se_gdiff( devt(:,:,:,iv), devr(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) )
       dmax = max( dmax, d )
       dn = max( dn, se_gdiff( devn(:,:,:,iv), devr(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) ) )
       dp_ = max( dp_, se_gdiff( devt2(:,:,:,iv), devt(:,:,:,iv), rng ) / ( scl(iv) * real( epsilon(1.0_RP), DP ) ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T26-b ', &
            trim(se_fname(iv)), ': the fast step after a later stage against the reference / (eps * scale) = ', d, &
            ', tolerance = ', TOL
       call AssertEqual( 'T26-b '//trim(se_fname(iv))//' the fast step uses the potential temperature of the stage', &
            .true., d <= TOL )
    end do
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T26-b controls: '// &
         'theta of the time n, margin = ', dn / TOL, '; another stage on the path, margin = ', dp_ / TOL
    call AssertEqual( 'T26-b control: the reference differs with the potential temperature of the time n', .true., &
         dn > chg_min( 1.0E3_DP * TOL, TOL ) )
    call AssertEqual( 'T26-b control: the path with another stage differs', .true., dp_ > chg_min( 1.0E3_DP * TOL, TOL ) )
    deallocate( s1, s2, devr, devn, devt, devt2, mf, tf )
    call set_fields
  end subroutine test_t26b

  !> T26-b: the path under test: the slow terms of the first stage on the time n, of a later stage on stg, then one
  !! fast step from se_dev without its own slow call; dev: the deviations after it. The dynamics must be set up
  subroutine t26b_path( stg, dev )
    real(RP), intent(in)  :: stg(KA,IA,JA,5)
    real(RP), intent(out) :: dev(KA,IA,JA,5)
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:), tw(:,:,:,:), mfs(:,:,:,:)
    allocate( mf(KA,IA,JA,3), tf(KA,IA,JA,3), tw(KA,IA,JA,5), mfs(KA,IA,JA,3) )
    state(:,:,:,:) = state0(:,:,:,:)
    mf(:,:,:,:) = mflx_init(:,:,:,:)
    tw(:,:,:,:) = 0.0_RP
    call se_slow( .true., mf, tf, tw )
    state(:,:,:,:) = stg(:,:,:,:)
    call se_slow( .false., mf, tf, tw )
    state(:,:,:,:) = state0(:,:,:,:)
    dev(:,:,:,:) = se_dev(:,:,:,:)
    mfs(:,:,:,:) = 0.0_RP
    call se_fast( dev, mfs, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts, noslow_=.true. )
    deallocate( mf, tf, tw, mfs )
  end subroutine t26b_path


  !-----------------------------------------------------------------------------
  !> T42 (issue #3894): a uniform potential temperature stays uniform with the divergent flow of F4 (set_fields with
  !! RHOT = theta0 DENS, no physics tendencies, numerical diffusion or offsets): after ATMOS_DYN with the large RK2
  !! and RK3WS2002, RHOT / DENS = theta0 within T42TOL epsilon on the inner cells. Control: the replay of T30 with its
  !! control 3 (the mean flux of the previous stage given to the later stage in place of that of the time n) breaks
  !! the uniformity beyond chg_min(1E3 T42TOL): the flux of Theta of a later stage must use the mass flux of the
  !! continuity
  subroutine test_t42
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    character(len=9), parameter :: TL(3) = [ 'EULER    ', 'RK2      ', 'RK3WS2002' ]
    real(DP), parameter :: T42TOL = 16.0_DP
    real(RP), parameter :: TH0 = 300.0_RP
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), avo(:,:,:,:)
    real(DP) :: d, dc
    integer  :: t
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), avo(KA,IA,JA,5) )
    do t = 2, 3
       call t42_fields( TH0 )
       call run_dyn( SE, 'EULER', res, resq, nd_ = 0.0_RP, tlarge_ = trim(TL(t)) )
       call AssertEqual( 'T42 '//trim(TL(t))//' DENS and RHOT finite', .true., all_finite4( res(KS:KE,IS:IE,JS:JE,:) ) )
       d = gmaxabs( res(KS:KE,IS:IE,JS:JE,5) / res(KS:KE,IS:IE,JS:JE,1) - TH0 ) / ( TH0 * real( epsilon(1.0_RP), DP ) )
       call t42_fields( TH0 )
       call t30_replay( t, 3, res, avo )
       call AssertEqual( 'T42 '//trim(TL(t))//' control finite', .true., all_finite4( res(KS:KE,IS:IE,JS:JE,:) ) )
       dc = gmaxabs( res(KS:KE,IS:IE,JS:JE,5) / res(KS:KE,IS:IE,JS:JE,1) - TH0 ) / ( TH0 * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES9.2,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T42 ', &
            trim(TL(t)), ': max |RHOT / DENS - theta0| / (eps * theta0) = ', d, ', tolerance = ', T42TOL, &
            '; control (the mean flux of the previous stage): ', dc
       call AssertEqual( 'T42 '//trim(TL(t))//' a uniform potential temperature stays uniform', .true., d <= T42TOL )
       call AssertEqual( 'T42 '//trim(TL(t))//' control: the mean flux of the previous stage breaks it', .true., &
            dc > chg_min( 1.0E3_DP * T42TOL, T42TOL ) )
    end do
    deallocate( res, resq, avo )
    call set_fields
  end subroutine test_t42

  !> T42: the fields of T30 (t30_fields) with RHOT = th0 DENS on all the points
  subroutine t42_fields( th0 )
    real(RP), intent(in) :: th0
    call t30_fields
    state_init(:,:,:,5) = th0 * state_init(:,:,:,1)
    state0(:,:,:,:) = state_init(:,:,:,:)
    state(:,:,:,:) = state_init(:,:,:,:)
  end subroutine t42_fields

  !-----------------------------------------------------------------------------
  !> T45 (issue #3894): the flux of rho*theta of the history of the large step ([ZXY]FLX_RHOT) closes the change of
  !! RHOT: VOL_XYZ ( RHOT - RHOT0 ) = - dtl times the divergence of the history fluxes converted back to [K kg/s]
  !! (times AREAZ_XY, AREAX_UYZ, AREAY_XVZ, the inverse of the conversion for the output) on the inner cells, within
  !! T45TOL epsilon times VOL_XYZ max|RHOT|, with the large EULER, RK2 and RK3WS2002, without and with the numerical filter
  !! (EVAL_TYPE_NUMFILTER = 'TENDENCY', ND_COEF = 1E-3; not with KMAX < 3), on the fields of T30. The history is set up with the core API
  !! of scale_file_history (the three items requested in a copy of the configuration file) and the items are read at
  !! their put by the truncate procedure test_truncate_3D_capture; no file is written. One-process jobs only: the faces
  !! IS-1 and JS-1 without a lateral boundary are not put (accumulate_tflx of the large step); in a periodic direction
  !! of one process they are taken from the periodic image (IE, JE); with several processes T45 is skipped. Control
  !! (RK2, RK3WS2002, without the filter): the history flux less the slow flux of the last stage plus that of the first
  !! stage (both from the replay of T30) breaks the closure beyond 1E3 T45TOL; printed only in single precision
  subroutine test_t45
    use scale_file_history, only: FILE_HISTORY_Setup, FILE_HISTORY_Set_Dim, FILE_HISTORY_Set_NowDate, &
         FILE_HISTORY_truncate_3D, FILE_HISTORY_Set_Disable, FILE_HISTORY_Finalize
    use test_file_history_truncate, only: test_truncate_3D_capture, test_truncate_3D_captured, &
         test_truncate_3D_ncaptured
    use scale_io, only: IO_get_available_fid
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    character(len=9), parameter :: TL(3) = [ 'EULER    ', 'RK2      ', 'RK3WS2002' ]
    character(len=5), parameter :: DIMS(7) = [ 'ZXY  ', 'ZHXY ', 'ZXHY ', 'ZXYH ', 'ZHXHY', 'ZHXYH', 'ZXHYH' ]
    real(DP), parameter :: T45TOL = 16.0_DP
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), avo(:,:,:,:), hf(:,:,:,:), tf1(:,:,:,:), tfl(:,:,:,:)
    real(RP), allocatable :: vol(:,:,:), ax(:,:,:), ay(:,:,:), az(:,:)
    real(DP) :: d, dc, sr
    integer  :: t, pass, fid, saved, ios, step, n, date(6)
    character(len=H_LONG) :: line, tmp
    character(len=H_SHORT) :: dn(3,1)
    logical  :: finite

    if ( PRC_NUM_X * PRC_NUM_Y /= 1 ) then
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T45 skipped (one-process jobs only)'
       return
    end if
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA), avo(KA,IA,JA,5), hf(KA,IA,JA,3), tf1(KA,IA,JA,3), tfl(KA,IA,JA,3) )
    allocate( vol(KA,IA,JA), ax(KA,IA,JA), ay(KA,IA,JA), az(IA,JA) )

    ! the history: the three items requested (a copy of the configuration file with HISTORY_ITEM, read by the setup)
    write(tmp,'(A,I0,A)') 'test_t45_history_', PRC_myrank, '.conf'
    ! a positive unit: FILE_HISTORY_Setup rewinds the configuration file only if its unit is positive
    fid = IO_get_available_fid()
    open( unit=fid, file=trim(tmp), status='replace', form='formatted', action='readwrite' )
    rewind( IO_FID_CONF )
    do
       read(IO_FID_CONF,'(A)',iostat=ios) line
       if ( ios /= 0 ) exit
       write(fid,'(A)') trim(line)
    end do
    rewind( IO_FID_CONF )
    write(fid,'(A)') '&HISTORY_ITEM name="ZFLX_RHOT" /'
    write(fid,'(A)') '&HISTORY_ITEM name="XFLX_RHOT" /'
    write(fid,'(A)') '&HISTORY_ITEM name="YFLX_RHOT" /'
    saved = IO_FID_CONF
    IO_FID_CONF = fid
    call FILE_HISTORY_Setup( 'T45', 'SCALE', 'RIKEN', 0.0_DP, 1.0_DP, default_basename = 'test_t45_history', &
                             default_zcoord = 'model', default_tinterval = 1.0_DP, default_tunit = 'SEC', &
                             default_datatype = merge( 'REAL8', 'REAL4', RP == DP ), myrank = PRC_myrank )
    IO_FID_CONF = saved
    close( fid, status='delete' )
    dn(:,1) = [ character(len=H_SHORT) :: 'z', 'x', 'y' ]
    do n = 1, 7
       call FILE_HISTORY_Set_Dim( trim(DIMS(n)), 3, 1, dn, [ character(len=H_SHORT) :: 'model' ], &
                                  reshape( [1,1,1], [3,1] ), reshape( [1,1,1], [3,1] ) )
    end do
    FILE_HISTORY_truncate_3D => test_truncate_3D_capture

    ! the coefficients of the setup (released by ATMOS_DYN_finalize)
    call setup_dyn( SE, 'EULER' )
    vol(:,:,:) = VOL_XYZ(:,:,:)
    ax(:,:,:) = AREAX_UYZ(:,:,:)
    ay(:,:,:) = AREAY_XVZ(:,:,:)
    az(:,:) = AREAZ_XY(:,:)
    call ATMOS_DYN_finalize

    ! the items are put from the step 2 on (the first output is at the step 1 + its interval without
    ! FILE_HISTORY_OUTPUT_STEP0) and never written (no FILE_HISTORY_write): the setup of each run puts zeros at a new
    ! step, the large step its fluxes at the next (hist_step_ of run_dyn)
    date(:) = [ 2000, 1, 1, 0, 0, 0 ]
    step = 0
    do t = 1, 3
    do pass = 1, 2
       ! the numerical filter reads KS+2 and KE-2 (run_dyn)
       if ( pass == 2 .and. KMAX < 3 ) cycle
       call t30_fields
       sr = gmaxabs( state_init(KS:KE,IS:IE,JS:JE,5) )
       step = step + 2
       call FILE_HISTORY_Set_NowDate( date, 0.0_DP, step )
       test_truncate_3D_ncaptured(:) = 0
       call run_dyn( SE, 'EULER', res, resq, nd_ = merge( 0.0_RP, 1.0E-3_RP, pass == 1 ), tlarge_ = trim(TL(t)), &
                     hist_step_ = step + 1 )
       ! the zeros of the setup, then the fluxes of the large step (the last kept)
       call AssertEqual( 'T45 '//trim(TL(t))//' the three items put by the setup and by the large step', [ 2, 2, 2 ], &
            test_truncate_3D_ncaptured(1:3) )
       hf(:,:,:,:) = test_truncate_3D_captured(:,:,:,1:3)
       call t45_to_kgs( hf, ax, ay, az )
       call AssertEqual( 'T45 '//trim(TL(t))//' RHOT finite', .true., all_finite( res(KS:KE,IS:IE,JS:JE,5) ) )
       finite = all_finite( hf(KS-1:KE,IS:IE,JS:JE,ZDIR) ) .and. all_finite( hf(KS:KE,IS:IE,JS-1:JE,YDIR) )
       if ( .not. PRC_TwoD ) finite = finite .and. all_finite( hf(KS:KE,IS-1:IE,JS:JE,XDIR) )
       call AssertEqual( 'T45 '//trim(TL(t))//' the history fluxes finite', .true., finite )
       call AssertEqual( 'T45 '//trim(TL(t))//' the history fluxes not zero', .true., &
            gmaxabs( hf(KS:KE-1,IS:IE,JS:JE,ZDIR) ) > 0.0_DP .and. gmaxabs( hf(KS:KE,IS:IE,JS:JE,YDIR) ) > 0.0_DP &
            .and. ( PRC_TwoD .or. gmaxabs( hf(KS:KE,IS:IE,JS:JE,XDIR) ) > 0.0_DP ) )
       d = t45_closure( res(:,:,:,5), state_init(:,:,:,5), hf, vol, sr )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,I0,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T45 ', trim(TL(t)), &
            ' pass ', pass, ': closure of RHOT by the history fluxes / (eps * VOL * scale) = ', d, ', tolerance = ', T45TOL
       call AssertEqual( 'T45 '//trim(TL(t))//' the history flux of rho*theta closes the change of RHOT', .true., &
            d <= T45TOL )
       if ( t > 1 .and. pass == 1 ) then
          ! the control: the slow flux of the first stage in place of that of the last stage
          call t30_fields
          ! the replay sets up the dynamics, whose setup puts the items: the history is off for it
          call FILE_HISTORY_Set_Disable( .true. )
          call t30_replay( t, 0, res, avo, tf1_=tf1, tfl_=tfl )
          call FILE_HISTORY_Set_Disable( .false. )
          hf(:,:,:,:) = hf(:,:,:,:) - tfl(:,:,:,:) + tf1(:,:,:,:)
          call t30_fields
          step = step + 2
          call FILE_HISTORY_Set_NowDate( date, 0.0_DP, step )
          call run_dyn( SE, 'EULER', res, resq, nd_ = 0.0_RP, tlarge_ = trim(TL(t)), hist_step_ = step + 1 )
          ! t45_closure counts a NaN as huge: the control would pass with it
          finite = all_finite( res(KS:KE,IS:IE,JS:JE,5) ) .and. all_finite( hf(KS-1:KE,IS:IE,JS:JE,ZDIR) ) &
               .and. all_finite( hf(KS:KE,IS:IE,JS-1:JE,YDIR) )
          if ( .not. PRC_TwoD ) finite = finite .and. all_finite( hf(KS:KE,IS-1:IE,JS:JE,XDIR) )
          call AssertEqual( 'T45 '//trim(TL(t))//' control finite', .true., finite )
          dc = t45_closure( res(:,:,:,5), state_init(:,:,:,5), hf, vol, sr )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T45 ', trim(TL(t)), &
               ' control (the slow flux of the first stage): margin (closure / tolerance) = ', dc / T45TOL
          ! in single precision the margin is 0.15 to 1.8: the control is printed only (T44 and T26-b check the
          ! potential temperature of the stage there)
          if ( RP == DP ) then
             call AssertEqual( 'T45 '//trim(TL(t))//' control: the slow flux of the first stage breaks the closure', &
                  .true., dc > 1.0E3_DP * T45TOL )
          else if ( PRC_myrank == 0 ) then
             write(*,*) 'test_atmos_dyn_hevi_massflux: T45 control not asserted in single precision'
          end if
       end if
    end do
    end do
    ! the history is not used by the other tests: released (no request: the items registered by later setups are not
    ! put; the large step turns FILE_HISTORY_Set_Disable back off at each call)
    call FILE_HISTORY_Finalize
    deallocate( res, resq, avo, hf, tf1, tfl, vol, ax, ay, az )
    call set_fields
  end subroutine test_t45

  !> T45: the fluxes of the history (per unit physical area of the face) back to [K kg/s] (times AREAZ_XY, AREAX_UYZ,
  !! AREAY_XVZ of the setup), with the faces IS-1 (JS-1) of a periodic direction from the periodic image IE (JE)
  subroutine t45_to_kgs( hf, ax, ay, az )
    real(RP), intent(inout) :: hf(KA,IA,JA,3)
    real(RP), intent(in)    :: ax(KA,IA,JA), ay(KA,IA,JA), az(IA,JA)
    integer :: k, i, j, i0
    i0 = IS - 1
    if ( PRC_TwoD ) i0 = IS ! no x faces in 2-D
    do j = JS-1, JE
    do i = i0, IE
       do k = KS-1, KE
          if ( i >= IS .and. j >= JS ) hf(k,i,j,ZDIR) = hf(k,i,j,ZDIR) * az(i,j)
       end do
       do k = KS, KE
          if ( j >= JS ) hf(k,i,j,XDIR) = hf(k,i,j,XDIR) * ax(k,i,j)
          if ( i >= IS ) hf(k,i,j,YDIR) = hf(k,i,j,YDIR) * ay(k,i,j)
       end do
    end do
    end do
    if ( .not. BND_W .and. .not. PRC_TwoD ) hf(:,IS-1,:,XDIR) = hf(:,IE,:,XDIR)
    if ( .not. BND_S ) hf(:,:,JS-1,YDIR) = hf(:,:,JE,YDIR)
  end subroutine t45_to_kgs

  !> T45: the largest residual of VOL ( RHOT - RHOT0 ) + dtl div( hf ) on the inner cells, in epsilon times VOL sr
  real(DP) function t45_closure( rhot, rhot0, hf, vol, sr )
    real(RP), intent(in) :: rhot(KA,IA,JA), rhot0(KA,IA,JA), hf(KA,IA,JA,3), vol(KA,IA,JA)
    real(DP), intent(in) :: sr
    real(DP) :: r, dv, e
    integer  :: k, i, j
    e = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       dv = ( real( hf(k,i,j,ZDIR), DP ) - real( hf(k-1,i,j,ZDIR), DP ) ) &
          + ( real( hf(k,i,j,YDIR), DP ) - real( hf(k,i,j-1,YDIR), DP ) )
       if ( .not. PRC_TwoD ) dv = dv + ( real( hf(k,i,j,XDIR), DP ) - real( hf(k,i-1,j,XDIR), DP ) )
       r = real( vol(k,i,j), DP ) * ( real( rhot(k,i,j), DP ) - real( rhot0(k,i,j), DP ) ) + real( dtl, DP ) * dv
       r = abs( r ) / ( real( vol(k,i,j), DP ) * sr * real( epsilon(1.0_RP), DP ) )
       if ( .not. ( r <= huge(1.0_DP) ) ) r = huge(1.0_DP)
       e = max( e, r )
    end do
    end do
    end do
    t45_closure = gmax( e )
  end function t45_closure


  !-----------------------------------------------------------------------------
  !> T27 (issue #3514): the pressure of the deviations below (above) the domain in the fast step of
  !! FVM-HEVI-SplitExplicit, RT2P' dTheta(KS+1) - dD(KS) RVOL (PHI(KS-1) - PHI(KS+1)) (KE likewise), read only by the
  !! metric terms. One fast substep A on the fields of F1 (set_fields) with dTheta = 0 at KS and KE (the pressure of
  !! the deviations is then zero there), and B with J13G and J23G zero at the faces KS-1 and KE (set up again: the
  !! coefficients of the new variables are made at the setup): the difference A - B of dX (dY) at KS (KE) is the
  !! term of the ghost pressure of the definition, dt J13G(KS-1) (1 - F2H(KS-1)) Pg RCDZ(KS) m1 / GSQRT(I_UYZ) with Pg
  !! the mean of the ghost pressures of the two cells (at KE: - dt J13G(KE) F2H(KE) Pg RCDZ(KE) ...), within TOL27
  !! times epsilon times the scale (10 max|DENS|); the levels KS+1 to KE-1 are equal bitwise; control: the term is
  !! larger than 1e3 TOL27. In 2-D only dY (dX has no pressure gradient)
  subroutine test_t27
    use scale_atmos_dyn_fvm_metric, only: F2H_UYZ, F2H_XVZ
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(DP), parameter :: TOL27 = merge( 1.0E3_DP, 300.0_DP, RP == DP )
    real(RP), allocatable :: da(:,:,:,:), db(:,:,:,:), ex(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), pg(:,:,:)
    real(DP) :: scl, d, term, ndiff
    integer  :: k, i, j, iv, kk, ieh_, jeh_
    allocate( da(KA,IA,JA,5), db(KA,IA,JA,5), ex(KA,IA,JA,2), mf(KA,IA,JA,3), tf(KA,IA,JA,3), pg(2,IA,JA) )
    call se_fields( 1, .true. )
    se_dev(KS,:,:,5) = 0.0_RP
    se_dev(KE,:,:,5) = 0.0_RP
    ! the deviations that make the ghost pressure 256 times larger, so that the term is many units of epsilon of the
    ! scale also in single precision
    se_dev(KS  ,:,:,1) = 256.0_RP * se_dev(KS  ,:,:,1)
    se_dev(KE  ,:,:,1) = 256.0_RP * se_dev(KE  ,:,:,1)
    se_dev(KS+1,:,:,5) = 256.0_RP * se_dev(KS+1,:,:,5)
    se_dev(KE-1,:,:,5) = 256.0_RP * se_dev(KE-1,:,:,5)
    ! A
    call setup_dyn( SE, 'EULER', ftype_='CD4' )
    da(:,:,:,:) = se_dev(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( da, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts, cd_ = 0.0_RP )
    ! the ghost pressures and the expected differences (F2H of this setup)
    do j = 1, JA
    do i = 1, IA
       pg(1,i,j) = rt2p(KS+1,i,j) * se_dev(KS+1,i,j,5) - se_dev(KS,i,j,1) * ( phi(KS-1,i,j) - phi(KS+1,i,j) )
       pg(2,i,j) = rt2p(KE-1,i,j) * se_dev(KE-1,i,j,5) - se_dev(KE,i,j,1) * ( phi(KE+1,i,j) - phi(KE-1,i,j) )
    end do
    end do
    ex(:,:,:,:) = 0.0_RP
    ieh_ = min(IE,IEH)
    jeh_ = min(JE,JEH)
    do j = JS, JE
    do i = IS, ieh_
       if ( PRC_TwoD ) exit
       ex(KS,i,j,1) = dts * j13g(KS-1,i,j,I_UYW) * ( 1.0_RP - F2H_UYZ(KS-1,i,j) ) * 0.5_RP * ( pg(1,i+1,j) + pg(1,i,j) ) &
                    * RCDZ(KS) * mapf(i,j,1,I_UY) / gsqrt(KS,i,j,I_UYZ)
       ex(KE,i,j,1) = - dts * j13g(KE,i,j,I_UYW) * F2H_UYZ(KE,i,j) * 0.5_RP * ( pg(2,i+1,j) + pg(2,i,j) ) &
                    * RCDZ(KE) * mapf(i,j,1,I_UY) / gsqrt(KE,i,j,I_UYZ)
    end do
    end do
    do j = JS, jeh_
    do i = IS, IE
       ex(KS,i,j,2) = dts * j23g(KS-1,i,j,I_XVW) * ( 1.0_RP - F2H_XVZ(KS-1,i,j) ) * 0.5_RP * ( pg(1,i,j+1) + pg(1,i,j) ) &
                    * RCDZ(KS) * mapf(i,j,2,I_XV) / gsqrt(KS,i,j,I_XVZ)
       ex(KE,i,j,2) = - dts * j23g(KE,i,j,I_XVW) * F2H_XVZ(KE,i,j) * 0.5_RP * ( pg(2,i,j+1) + pg(2,i,j) ) &
                    * RCDZ(KE) * mapf(i,j,2,I_XV) / gsqrt(KE,i,j,I_XVZ)
    end do
    end do
    call ATMOS_DYN_finalize
    ! B: J13G and J23G zero at the faces KS-1 and KE
    j13g(KS-1,:,:,:) = 0.0_RP
    j13g(KE  ,:,:,:) = 0.0_RP
    j23g(KS-1,:,:,:) = 0.0_RP
    j23g(KE  ,:,:,:) = 0.0_RP
    call setup_dyn( SE, 'EULER', ftype_='CD4' )
    db(:,:,:,:) = se_dev(:,:,:,:)
    mf(:,:,:,:) = 0.0_RP
    call se_fast( db, mf, tf, state0(:,:,:,1), state0(:,:,:,5), se_tse, tend_s, dts, cd_ = 0.0_RP )
    call ATMOS_DYN_finalize
    scl = 10.0_DP * gmaxabs( state0(KS:KE,IS:IE,JS:JE,1) )
    do iv = 3, 4
       if ( iv == 3 .and. PRC_TwoD ) cycle
       d = 0.0_DP
       term = 0.0_DP
       do kk = 1, 2
          k = merge( KS, KE, kk == 1 )
          if ( iv == 3 ) then
             d = max( d, maxval( abs( real( da(k,IS:ieh_,JS:JE,iv) - db(k,IS:ieh_,JS:JE,iv) - ex(k,IS:ieh_,JS:JE,1), DP ) ) ) )
             term = max( term, maxval( abs( real( ex(k,IS:ieh_,JS:JE,1), DP ) ) ) )
          else
             d = max( d, maxval( abs( real( da(k,IS:IE,JS:jeh_,iv) - db(k,IS:IE,JS:jeh_,iv) - ex(k,IS:IE,JS:jeh_,2), DP ) ) ) )
             term = max( term, maxval( abs( real( ex(k,IS:IE,JS:jeh_,2), DP ) ) ) )
          end if
       end do
       d = gmax( d ) / ( scl * real( epsilon(1.0_RP), DP ) )
       term = gmax( term ) / ( scl * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T27 ', &
            trim(se_fname(iv)), ': the difference at KS and KE less the term / (eps * scale) = ', d, &
            ', the term = ', term, ', tolerance = ', TOL27
       call AssertEqual( 'T27 '//trim(se_fname(iv))//' the ghost pressure at KS and KE', .true., d <= TOL27 )
       call AssertEqual( 'T27 '//trim(se_fname(iv))//' the term of the ghost pressure is large', .true., &
            term > chg_min( 1.0E3_DP * TOL27, TOL27 ) )
       if ( iv == 3 ) then
          ndiff = gmax( real( count( da(KS+1:KE-1,IS:ieh_,JS:JE,iv) /= db(KS+1:KE-1,IS:ieh_,JS:JE,iv) ), DP ) )
       else
          ndiff = gmax( real( count( da(KS+1:KE-1,IS:IE,JS:jeh_,iv) /= db(KS+1:KE-1,IS:IE,JS:jeh_,iv) ), DP ) )
       end if
       call AssertEqual( 'T27 '//trim(se_fname(iv))//' the inner levels bitwise', .true., ndiff == 0.0_DP )
    end do
    deallocate( da, db, ex, mf, tf, pg )
    call set_fields
  end subroutine test_t27

  !-----------------------------------------------------------------------------
  !> T28 (issue #3805, 2-D jobs): the metric terms of the slow terms of FVM-HEVI-SplitExplicit in 2-D against their
  !! definition. Flat (GSQRT = 1, J13G = J23G = 0), m2 = 1, m1 varying in y (0.8 to 1.6), no Coriolis force, no
  !! numerical diffusion, DPRES0 = 0, DDIV = 0, the density of the stage uniform in y, no vertical momentum:
  !! (a) MOMX = rho U0, MOMY = 0: the slow tendency of MOMY is + m1 m2 rho u u d(1/m1)/dy (COEF_CF_V(2), (4));
  !! (b) MOMX = rho U0 and Y = AREAY_XVZ MOMY uniform (Y0, so that the advection of X by Y vanishes): the slow
  !! tendency of MOMX is - m1 m2 (rho v) u d(1/m1)/dy with rho v = Y0 m1 / ( CDZ CDX ) at the point of MOMX;
  !! within TOL28 times epsilon times the largest term. Checked by a change of the code: the sign of the metric terms
  !! reversed fails
  subroutine test_t28
    use scale_atmos_dyn_fvm_metric, only: COEF_CF_U, COEF_CF_V
    character(len=*), parameter :: SE = 'FVM-HEVI-SplitExplicit'
    real(DP), parameter :: TOL28 = merge( 1.0E3_DP, 300.0_DP, RP == DP )
    real(RP), parameter :: U0 = 10.0_RP, Y0 = 3.0E6_RP
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:), tse(:,:,:,:), ex(:,:,:)
    real(DP) :: d, scl
    integer  :: k, j, m, c, jeh_
    allocate( mf(KA,IA,JA,3), tf(KA,IA,JA,3), tse(KA,IA,JA,5), ex(KA,IA,JA) )
    jeh_ = min(JE,JEH)
    do c = 1, 2
       call set_fields
       gsqrt(:,:,:,:) = 1.0_RP
       j13g(:,:,:,:) = 0.0_RP
       j23g(:,:,:,:) = 0.0_RP
       coriolis(:,:) = 0.0_RP
       num_diff(:,:,:,:,:) = 0.0_RP
       dpres0(:,:,:) = 0.0_RP
       ddiv(:,:,:) = 0.0_RP
       do j = 1, JA
       do m = 1, I_XY_MAX
          mapf(:,j,1,m) = 1.2_RP + 0.4_RP * wave( 120+m, KS, IS, j )
          mapf(:,j,2,m) = 1.0_RP
       end do
       do k = 1, KA
          state0(k,:,j,1) = ref_dens(k,IS,JS)
       end do
       end do
       state0(:,:,:,2) = 0.0_RP
       state0(:,:,:,3) = state0(:,:,:,1) * U0
       state0(:,:,:,4) = 0.0_RP
       call setup_dyn( SE, 'EULER', ftype_='CD4' )
       mf(:,:,:,:) = 0.0_RP
       if ( c == 2 ) then
          do j = 1, JA
          do k = KS, KE
             state0(k,:,j,4) = Y0 / AREAY_XVZ(k,IS,j)
             mf(k,:,j,YDIR) = Y0 / ( CDZ(k) * CDX(IS) )
          end do
          end do
       end if
       state(:,:,:,:) = state0(:,:,:,:)
       tse(:,:,:,:) = 0.0_RP
       ex(:,:,:) = 0.0_RP
       if ( c == 1 ) then
          do j = JS, jeh_
          do k = KS, KE
             ex(k,IS,j) = COEF_CF_V(2,IS,j) * state0(k,IS,j,1) * U0 * U0 * COEF_CF_V(4,IS,j)
          end do
          end do
       else
          do j = JS, JE
          do k = KS, KE
             ex(k,IS,j) = - COEF_CF_U(2,IS,j) * ( Y0 * mapf(IS,j,1,I_UY) / ( CDZ(k) * CDX(IS) ) ) * U0 * COEF_CF_U(4,IS,j)
          end do
          end do
       end if
       call se_slow( .false., mf, tf, tse )
       call ATMOS_DYN_finalize
       if ( c == 1 ) then
          d = gmaxabs( tse(KS:KE,IS:IS,JS:jeh_,4) - ex(KS:KE,IS:IS,JS:jeh_) )
          scl = gmaxabs( ex(KS:KE,IS:IS,JS:jeh_) )
       else
          d = gmaxabs( tse(KS:KE,IS:IS,JS:JE,3) - ex(KS:KE,IS:IS,JS:JE) )
          scl = gmaxabs( ex(KS:KE,IS:IS,JS:JE) )
       end if
       call AssertEqual( 'T28 the metric term is not zero', .true., scl > 0.0_DP )
       d = d / ( scl * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES12.5,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T28 ', &
            trim(merge('MOMY_T','MOMX_T',c==1)), ': max |slow tendency - definition| / (eps * scale) = ', d, &
            ', scale = ', scl, ', tolerance = ', TOL28
       call AssertEqual( 'T28 '//trim(merge('MOMY_T','MOMX_T',c==1))//' the metric term of the definition', .true., &
            d <= TOL28 )
    end do
    deallocate( mf, tf, tse, ex )
    call set_fields
  end subroutine test_t28


  !-----------------------------------------------------------------------------
  !> T36-0: the store of the momentum fluxes and their conversion for the history, on synthetic spacings stretched in
  !! z, x and y (CD* /= FD*), a hashed flux, and GSQRT and map factors that differ at each position:
  !! (a) ATMOS_DYN_store_momflx_nv stores coef times the flux integrated over the faces [N] on the ranges of the
  !!     routine (z: KS-1 to KEZ, x: IS-1 to IE, y: JS-1 to JE; the other points keep their value), in 3-D and 2-D (x
  !!     not written): exactly with coef = 1 and with coef = 0.5, within T36TOLA0 epsilon with add (m0 - q, which may
  !!     be contracted to an FMA);
  !! (b) ATMOS_DYN_momflx_to_output against the nine components (MOMZ, MOMX, MOMY in z, x, y; x not in 2-D) written
  !!     from the definition: the flux at the index shifted by -1 in the direction of the momentum, divided by the
  !!     computational area of the face (t36_area, from the widths of the cell of the momentum) divided by m1 m2 (z),
  !!     times GSQRT / m2 (x) or GSQRT / m1 (y), the metric at the point of the history (w, u, v); within T36TOL0
  !!     epsilon on the range of the routine, zero elsewhere. Controls (mutations of the oracle, each fails by O(1)):
  !!     GSQRT at I_UYZ in place of I_UYW for MOMZ in x, the map factor at I_UV in place of I_UY for MOMX in z, no
  !!     index shift for MOMZ in z, CDX in place of FDX in the area of the face z of MOMX (3-D)
  subroutine test_t36_0
    use scale_atmos_dyn_common, only: ATMOS_DYN_store_momflx_nv, ATMOS_DYN_momflx_to_output
    real(DP), parameter :: T36TOL0 = 4.0_DP, T36TOLA0 = 2.0_DP
    integer,  parameter :: NMUT = 4
    real(RP), allocatable :: q(:,:,:,:), mf(:,:,:,:), m0(:,:,:,:), out(:,:,:), gs(:,:,:,:), mp(:,:,:,:)
    real(RP) :: cdz_(KA), fdz_(KA-1), cdx_(IA), fdx_(IA-1), cdy_(JA), fdy_(JA-1)
    real(DP) :: d, dctl(NMUT), ref, got, coef, orc
    integer  :: k, i, j, mom, dir, kez, ctl, td, i0, i1, j0, j1, k0, k1, n, mut
    integer  :: ko, io, jo, ixy, ixyz, ksta, ista, jsta
    logical  :: twod, inr, applies(NMUT)
    character(len=4), parameter :: MN(3) = [ 'MOMZ', 'MOMX', 'MOMY' ]
    character(len=1), parameter :: DN(3) = [ 'Z', 'X', 'Y' ]
    allocate( q(KA,IA,JA,3), mf(KA,IA,JA,3), m0(KA,IA,JA,3), out(KA,IA,JA) )
    allocate( gs(KA,IA,JA,I_XYZ_MAX), mp(IA,JA,2,I_XY_MAX) )
    do k = 1, KA
       cdz_(k) = 100.0_RP + 7.0_RP * real(k,RP)
    end do
    do k = 1, KA-1
       fdz_(k) = 0.5_RP * ( cdz_(k) + cdz_(k+1) )
    end do
    do i = 1, IA
       cdx_(i) = 400.0_RP + 13.0_RP * real(i,RP)
    end do
    do i = 1, IA-1
       fdx_(i) = 0.5_RP * ( cdx_(i) + cdx_(i+1) )
    end do
    do j = 1, JA
       cdy_(j) = 300.0_RP + 11.0_RP * real(j,RP)
    end do
    do j = 1, JA-1
       fdy_(j) = 0.5_RP * ( cdy_(j) + cdy_(j+1) )
    end do
    do dir = 1, 3
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       q(k,i,j,dir)  = 1.0E6_RP * wave( 140+dir, k, i, j )
       m0(k,i,j,dir) = 1.0E2_RP * wave( 143+dir, k, i, j )
    end do
    end do
    end do
    end do
    ! a metric that differs at each position (index n)
    do n = 1, I_XYZ_MAX
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       gs(k,i,j,n) = 1.0_RP + 0.03_RP * real( n, RP ) + 0.02_RP * wave( 150+n, k, i, j )
    end do
    end do
    end do
    end do
    do n = 1, I_XY_MAX
    do j = 1, JA
    do i = 1, IA
       mp(i,j,1,n) = 1.0_RP + 0.04_RP * real( n, RP ) + 0.02_RP * wave( 160+n, KS, i, j )
       mp(i,j,2,n) = 0.9_RP - 0.03_RP * real( n, RP ) + 0.02_RP * wave( 170+n, KS, i, j )
    end do
    end do
    end do

    !--- (a) the store
    do td = 0, 1
       twod = ( td == 1 )
       ! a 2-D grid has no x neighbour: only the 2-D variant
       if ( PRC_TwoD .and. ( .not. twod ) ) cycle
       do mom = 1, 3
          kez = merge( KE-1, KE, mom == ZDIR )
          do ctl = 0, 2
             ! ctl 0: coef 1, not added; ctl 1: coef -1, added to m0; ctl 2: coef 0.5, not added
             coef = 1.0_DP
             if ( ctl == 1 ) coef = -1.0_DP
             if ( ctl == 2 ) coef = 0.5_DP
             mf(:,:,:,:) = m0(:,:,:,:)
             !$acc data copy(mf) copyin(q)
             if ( twod ) then
                call ATMOS_DYN_store_momflx_nv( mf, q, mom, real( coef, RP ), ctl == 1, kez, .true., IS, IS, JS, JE )
             else
                call ATMOS_DYN_store_momflx_nv( mf, q, mom, real( coef, RP ), ctl == 1, kez, .false., IS, IE, JS, JE )
             end if
             !$acc end data
             d = 0.0_DP
             do dir = 1, 3
                i1 = merge( IS, IE, twod )
                select case ( dir )
                case ( ZDIR )
                   k0 = KS-1; k1 = kez; i0 = IS; j0 = JS
                case ( XDIR )
                   k0 = KS; k1 = KE; i0 = IS-1; j0 = JS
                case default
                   k0 = KS; k1 = KE; i0 = IS; j0 = JS-1
                end select
                j1 = JE
                do j = 1, JA
                do i = 1, IA
                do k = 1, KA
                   inr = k >= k0 .and. k <= k1 .and. i >= i0 .and. i <= i1 .and. j >= j0 .and. j <= j1
                   if ( twod .and. dir == XDIR ) inr = .false.
                   if ( .not. inr ) then
                      ! not written
                      if ( mf(k,i,j,dir) /= m0(k,i,j,dir) ) d = huge(1.0_DP)
                      cycle
                   end if
                   got = real( mf(k,i,j,dir), DP )
                   if ( ctl == 1 ) then
                      ! m0 - q, relative to the larger of the two terms
                      ref = real( m0(k,i,j,dir), DP ) - real( q(k,i,j,dir), DP )
                      d = max( d, abs( got - ref ) / ( max( abs( real( m0(k,i,j,dir), DP ) ), &
                           abs( real( q(k,i,j,dir), DP ) ) ) * real( epsilon(1.0_RP), DP ) ) )
                   else
                      ! exact
                      if ( mf(k,i,j,dir) /= real( coef, RP ) * q(k,i,j,dir) ) d = huge(1.0_DP)
                   end if
                end do
                end do
                end do
             end do
             if ( PRC_myrank == 0 ) write(*,'(1x,A,L1,1x,A,A,I0,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T36-0 (a) 2-D ', &
                  twod, MN(mom), ' case ', ctl, ': max |momflx - (m0 +) coef q| / (eps scale) = ', d
             call AssertEqual( 'T36-0 (a) '//MN(mom)//' the store of the flux integrated over the faces', .true., &
                               d <= merge( T36TOLA0, 0.0_DP, ctl == 1 ) )
          end do
       end do
    end do

    !--- (b) the conversion for the history
    twod = PRC_TwoD
    do mom = 1, 3
    do dir = 1, 3
       if ( twod .and. dir == XDIR ) cycle
       ko = 0; io = 0; jo = 0
       if ( dir == mom ) then
          if ( dir == ZDIR ) ko = 1
          if ( dir == XDIR ) io = 1
          if ( dir == YDIR ) jo = 1
       end if
       ! the position of the flux: the face of the cell of the momentum normal to dir
       ixyz = I_XYZ
       select case ( dir )
       case ( ZDIR )
          ixy = merge( I_XY, merge( I_UY, I_XV, mom == XDIR ), mom == ZDIR )
       case ( XDIR )
          ixy = merge( I_UY, merge( I_XY, I_UV, mom == XDIR ), mom == ZDIR )
          ixyz = merge( I_UYW, merge( I_XYZ, I_UVZ, mom == XDIR ), mom == ZDIR )
       case default
          ixy = merge( I_XV, merge( I_UV, I_XY, mom == XDIR ), mom == ZDIR )
          ixyz = merge( I_XVW, merge( I_UVZ, I_XYZ, mom == XDIR ), mom == ZDIR )
       end select
       ksta = merge( KS-1+ko, KS, dir == ZDIR )
       ista = max( IS-1, 1+io )
       jsta = max( JS-1, 1+jo )
       out(:,:,:) = -1.0_RP
       !$acc data copyout(out) copyin(q, gs, mp)
       call ATMOS_DYN_momflx_to_output( out, q(:,:,:,dir), dir, mom, cdz_, fdz_, cdx_, fdx_, cdy_, fdy_, gs, mp, twod )
       !$acc end data
       applies(1) = ( dir == XDIR .and. mom == ZDIR )
       applies(2) = ( dir == ZDIR .and. mom == XDIR )
       applies(3) = ( dir == ZDIR .and. mom == ZDIR )
       applies(4) = ( dir == ZDIR .and. mom == XDIR .and. .not. twod )
       d = 0.0_DP
       dctl(:) = 0.0_DP
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          inr = k >= ksta .and. k <= KE .and. i >= ista .and. i <= IE .and. j >= jsta .and. j <= JE
          if ( .not. inr ) then
             if ( out(k,i,j) /= 0.0_RP ) d = huge(1.0_DP)
             cycle
          end if
          do mut = 0, NMUT
             if ( mut > 0 ) then
                if ( .not. applies(mut) ) cycle
             end if
             orc = t36_out_oracle( mut, k, i, j, dir, mom, ko, io, jo, ixy, ixyz, twod, q(:,:,:,dir), gs, mp, &
                                   cdz_, fdz_, cdx_, fdx_, cdy_, fdy_ )
             if ( mut == 0 ) then
                ! NaN must fail: max() may drop it
                if ( .not. ( abs( out(k,i,j) ) <= huge(1.0_RP) ) ) d = huge(1.0_DP)
                d = max( d, abs( real( out(k,i,j), DP ) - orc ) / ( abs( orc ) * real( epsilon(1.0_RP), DP ) ) )
             else
                dctl(mut) = max( dctl(mut), abs( real( out(k,i,j), DP ) - orc ) / ( abs( orc ) * real( epsilon(1.0_RP), DP ) ) )
             end if
          end do
       end do
       end do
       end do
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,4ES10.3)') 'test_atmos_dyn_hevi_massflux: T36-0 (b) ', &
            DN(dir), 'FLX_', MN(mom)//': max |out - oracle| / (eps |oracle|) = ', d, ', the mutated oracles ', dctl(:)
       call AssertEqual( 'T36-0 (b) '//DN(dir)//'FLX_'//MN(mom)//' the conversion for the history', .true., d <= T36TOL0 )
       do mut = 1, NMUT
          if ( applies(mut) ) call AssertEqual( 'T36-0 (b) '//DN(dir)//'FLX_'//MN(mom)//' control: the mutated oracle fails', &
               .true., dctl(mut) > chg_min( 1.0E3_DP * T36TOL0, T36TOL0 ) )
       end do
    end do
    end do
    deallocate( q, mf, m0, out, gs, mp )
  end subroutine test_t36_0

  !> T36-0 (b): the oracle of ATMOS_DYN_momflx_to_output at (k,i,j) for the flux qd of the momentum mom in the
  !! direction dir (index shift ko, io, jo; positions ixy, ixyz) on the grid given; mut: 0 the definition, 1 GSQRT at
  !! I_UYZ in place of ixyz, 2 the map factor at I_UV in place of ixy, 3 no index shift, 4 the mutated area of
  !! t36_area
  real(DP) function t36_out_oracle( mut, k, i, j, dir, mom, ko, io, jo, ixy, ixyz, twod, qd, gs, mp, &
                                    cdz_, fdz_, cdx_, fdx_, cdy_, fdy_ )
    integer,  intent(in) :: mut, k, i, j, dir, mom, ko, io, jo, ixy, ixyz
    logical,  intent(in) :: twod
    real(RP), intent(in) :: qd(KA,IA,JA), gs(KA,IA,JA,I_XYZ_MAX), mp(IA,JA,2,I_XY_MAX)
    real(RP), intent(in) :: cdz_(KA), fdz_(KA-1), cdx_(IA), fdx_(IA-1), cdy_(JA), fdy_(JA-1)
    integer  :: ks_, is_, js_, nxy, nxyz
    real(DP) :: a
    ks_ = k - ko
    is_ = i - io
    js_ = j - jo
    if ( mut == 3 ) then
       ks_ = k
       is_ = i
       js_ = j
    end if
    nxy = ixy
    nxyz = ixyz
    if ( mut == 1 ) nxyz = I_UYZ
    if ( mut == 2 ) nxy = I_UV
    ! the computational area at the index of the flux
    a = t36_area( mom, dir, ks_, is_, js_, twod, merge( 1, 0, mut == 4 ), cdz_, fdz_, cdx_, fdx_, cdy_, fdy_ )
    select case ( dir )
    case ( ZDIR )
       a = a / ( real( mp(i,j,1,nxy), DP ) * real( mp(i,j,2,nxy), DP ) )
    case ( XDIR )
       a = a * real( gs(k,i,j,nxyz), DP ) / real( mp(i,j,2,nxy), DP )
    case default
       a = a * real( gs(k,i,j,nxyz), DP ) / real( mp(i,j,1,nxy), DP )
    end select
    t36_out_oracle = real( qd(ks_,is_,js_), DP ) / a
  end function t36_out_oracle
  !> T36-0: the computational area of the face normal to dir of the cell of the momentum mom on the grid given; mut:
  !! 1 the mutations of the controls
  real(DP) function t36_area( mom, dir, k, i, j, twod, mut, cdz_, fdz_, cdx_, fdx_, cdy_, fdy_ )
      integer, intent(in) :: mom, dir, k, i, j, mut
      logical, intent(in) :: twod
      real(RP), intent(in) :: cdz_(KA), fdz_(KA-1), cdx_(IA), fdx_(IA-1), cdy_(JA), fdy_(JA-1)
      real(DP) :: wk, wi, wj
      ! the widths of the cell of the momentum in z, x and y
      if ( mom == ZDIR ) then
         wk = real( fdz_(min(k,KA-1)), DP )
         if ( mut == 1 ) wk = real( cdz_(k), DP )
      else
         wk = real( cdz_(k), DP )
      end if
      if ( mom == XDIR ) then
         if ( twod ) then
            wi = real( cdx_(IS), DP )
         else
            wi = real( fdx_(min(i,IA-1)), DP )
            if ( mut == 1 ) wi = real( cdx_(i), DP )
         end if
      else
         wi = real( cdx_(i), DP )
      end if
      if ( mom == YDIR ) then
         wj = real( fdy_(min(j,JA-1)), DP )
      else
         wj = real( cdy_(j), DP )
      end if
      select case ( dir )
      case ( ZDIR )
         t36_area = wi * wj
      case ( XDIR )
         t36_area = wk * wj
      case default
         t36_area = wk * wi
      end select
  end function t36_area

  !-----------------------------------------------------------------------------
  !> T36: the momentum fluxes of the history ([ZXY]FLX_MOM[ZXY]) of the scheme under test.
  !! (b) the physical values: uniform DENS rho0 and velocities u0, v0, w0 on a flat grid with uniform map factors
  !!     m1 = 1.25, m2 = 0.8 (stretched in z with KMAX >= 6: the grid of H1b), CD2, no numerical diffusion, the stage
  !!     at the time n: the stored fluxes [N] divided by the computational areas of the faces (t36_ac) and converted
  !!     as by put_momflx (z times m1 m2, x times m2 / GSQRT, y times m1 / GSQRT) are rho0 u_i u_j on the inner faces (the faces z of MOMZ at KS and KE-1 and the faces x and y
  !!     of MOMZ at KS and KE-1 excluded) within T36TOLB epsilon (x not in 2-D). Control: a map factor in the area
  !!     (the components times m1 again) fails.
  !! (c4) the state, the mass fluxes and the fluxes of RHOT of a step with the momentum fluxes are those without them
  !!     (bitwise; FVM-HEVE also with the FCT of the momenta and of RHOT); (c5) all the stored values are finite.
  !! (c3) FVM-HEVE with the FCT of the momenta on the velocities with jumps: the difference of the momenta with and
  !!     without the FCT is - dt times the convergence of the difference of the stored fluxes [N], divided
  !!     by the volume of the cell (the correction is in the stored flux); the control: without the correction in
  !!     the fluxes the identity fails by more than 1E3 times the tolerance (the limiter is active)
  !! (a) see test_t36_a (periodic layouts) and test_t36_hivi
  subroutine test_t36
    real(DP), parameter :: T36TOLB = merge( 64.0_DP, 16.0_DP, RP == DP )
    real(DP), parameter :: T36TOLC = 16.0_DP
    real(RP), parameter :: M1 = 1.25_RP, M2 = 0.8_RP
    real(RP), parameter :: U0 = 12.0_RP, V0 = -7.0_RP, W0 = 0.5_RP, R0 = 1.1_RP
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), mf(:,:,:,:,:)
    real(RP), allocatable :: rk2(:,:,:,:), mflx2(:,:,:,:), tflx2(:,:,:,:), mf2(:,:,:,:,:), tse(:,:,:,:)
    real(DP) :: d, dmut, ex, fac, scl, ndiff
    integer  :: k, i, j, mom, dir, k0, k1, pass, npass
    logical  :: se, fct
    character(len=4), parameter :: MN(3) = [ 'MOMZ', 'MOMX', 'MOMY' ]
    character(len=1), parameter :: DN(3) = [ 'Z', 'X', 'Y' ]
    real(DP) :: vel(3), dd(3), dc(3), sc(3)
    integer  :: m

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), mf(KA,IA,JA,3,3) )
    allocate( rk2(KA,IA,JA,5), mflx2(KA,IA,JA,3), tflx2(KA,IA,JA,3), mf2(KA,IA,JA,3,3), tse(KA,IA,JA,5) )
    se = is_se( scheme )

    !--- (b) the physical values
    if ( KMAX >= 6 ) call hv_grid( 2 )
    call set_fields
    gsqrt(:,:,:,:) = 1.0_RP
    j13g(:,:,:,:) = 0.0_RP
    j23g(:,:,:,:) = 0.0_RP
    coriolis(:,:) = 0.0_RP
    mapf(:,:,1,:) = M1
    mapf(:,:,2,:) = M2
    num_diff(:,:,:,:,:) = 0.0_RP
    tend_s(:,:,:,:) = 0.0_RP
    state(:,:,:,1) = R0
    state(:,:,:,2) = R0 * W0
    state(:,:,:,3) = R0 * U0
    state(:,:,:,4) = R0 * V0
    if ( PRC_TwoD ) state(:,:,:,3) = 0.0_RP
    state(1:KS-1,:,:,2) = 0.0_RP
    state(KE:KA ,:,:,2) = 0.0_RP
    state0(:,:,:,:) = state(:,:,:,:)
    ! the held mass fluxes at the lateral boundaries in the present form (rho v GSQRT / m)
    mflx_init(:,:,:,ZDIR) = 0.0_RP
    mflx_init(:,:,:,XDIR) = state(:,:,:,3) / M2
    mflx_init(:,:,:,YDIR) = state(:,:,:,4) / M1
    call setup_dyn( trim(scheme), 'RK4', ftype_='CD2' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    if ( se ) then
       tse(:,:,:,:) = 0.0_RP
       call se_slow( .false., mflx, tflx, tse, momflx_=mf )
    else
       call short_step( rk, mflx, tflx, 0.0_RP, momflx_=mf )
    end if
    call ATMOS_DYN_finalize
    scl = real( R0, DP ) * real( max( abs(U0), abs(V0) ), DP )**2
    vel(:) = [ real( W0, DP ), real( U0, DP ), real( V0, DP ) ]
    if ( PRC_TwoD ) vel(XDIR) = 0.0_DP
    do mom = 1, 3
    do dir = 1, 3
       if ( PRC_TwoD .and. ( dir == XDIR .or. mom == XDIR ) ) cycle
       ! the inner faces: z of MOMZ KS to KE-2 (the faces between KS and KE-1), x and y of MOMZ KS+1 to KE-2,
       ! the others KS+1 to KE-1 (the faces z) or KS to KE
       select case ( dir )
       case ( ZDIR )
          k0 = KS; k1 = merge( KE-2, KE-1, mom == ZDIR )
       case default
          k0 = merge( KS+1, KS, mom == ZDIR ); k1 = merge( KE-2, KE, mom == ZDIR )
       end select
       ! no inner face (KMAX < 4 for MOMZ)
       if ( k1 < k0 ) cycle
       ex = real( R0, DP ) * vel(mom) * vel(dir)
       d = 0.0_DP
       dmut = 0.0_DP
       do j = JS, JE
       do i = IS, IE
       do k = k0, k1
          select case ( dir )
          case ( ZDIR )
             fac = real( M1, DP ) * real( M2, DP )
          case ( XDIR )
             fac = real( M2, DP )
          case default
             fac = real( M1, DP )
          end select
          fac = fac / t36_ac( mom, dir, k, i, j )
          d    = max( d,    abs( real( mf(k,i,j,dir,mom), DP ) * fac - ex ) )
          dmut = max( dmut, abs( real( mf(k,i,j,dir,mom), DP ) * fac * real( M1, DP ) - ex ) )
       end do
       end do
       end do
       d = gmax( d ) / ( scl * real( epsilon(1.0_RP), DP ) )
       dmut = gmax( dmut ) / ( scl * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,A,ES10.3,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T36-b ', &
            DN(dir), 'FLX_', MN(mom), ': rho u_i u_j = ', ex, ', max |diff| / (eps * scale) = ', d, &
            ', with a map factor in the area ', dmut
       call AssertEqual( 'T36-b '//DN(dir)//'FLX_'//MN(mom)//' rho u_i u_j', .true., d <= T36TOLB )
       if ( abs(ex) > 0.0_DP ) call AssertEqual( 'T36-b '//DN(dir)//'FLX_'//MN(mom)//' control: a map factor in the area', &
            .true., dmut > chg_min( 1.0E3_DP * T36TOLB, T36TOLB ) )
    end do
    end do
    if ( KMAX >= 6 ) call hv_grid( 0 )

    !--- (c4, c5) the state with and without the momentum fluxes; all finite
    npass = 1
    if ( scheme == 'FVM-HEVE' ) npass = 2
    do pass = 1, npass
       fct = ( pass == 2 )
       call set_fields
       if ( fct ) call set_jumps
       call setup_dyn( trim(scheme), 'RK4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       mflx2(:,:,:,:) = mflx_init(:,:,:,:)
       if ( se ) then
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx, tflx, tse, momflx_=mf )
          rk(:,:,:,:) = tse(:,:,:,:)
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx2, tflx2, tse )
          rk2(:,:,:,:) = tse(:,:,:,:)
          ! the slow terms compute the fluxes of RHOT at every stage (issue #3894): compared too
       else
          call short_step( rk, mflx, tflx, divdmp_coef, fct_t_=fct, fct_m_=fct, momflx_=mf )
          call short_step( rk2, mflx2, tflx2, divdmp_coef, fct_t_=fct, fct_m_=fct )
       end if
       call ATMOS_DYN_finalize
       ! the cells of the domain only: with OpenACC the points that no kernel writes (the halos, k < KS) come back
       ! from the device undefined and differ between the two calls
       ndiff = gmax( real( count( rk(KS:KE,IS:IE,JS:JE,:) /= rk2(KS:KE,IS:IE,JS:JE,:) ) &
                         + count( mflx(KS:KE,IS:IE,JS:JE,:) /= mflx2(KS:KE,IS:IE,JS:JE,:) ) &
                         + count( tflx(KS:KE,IS:IE,JS:JE,:) /= tflx2(KS:KE,IS:IE,JS:JE,:) ), DP ) )
       call AssertEqual( 'T36-c4 the state and the fluxes with the momentum fluxes bitwise'//trim(merge(' FCT', '    ', fct)), &
            .true., ndiff == 0.0_DP )
       ndiff = gmax( real( count( .not. ( abs(mf) <= huge(1.0_RP) ) ), DP ) )
       call AssertEqual( 'T36-c5 the momentum fluxes finite'//trim(merge(' FCT', '    ', fct)), .true., ndiff == 0.0_DP )
    end do

    !--- (c3) FVM-HEVE: the limited correction of the FCT of the momenta is in the stored fluxes
    if ( scheme == 'FVM-HEVE' ) then
       call set_fields
       call set_jumps
       call setup_dyn( 'FVM-HEVE', 'RK4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef, fct_m_=.true., momflx_=mf )
       mflx2(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk2, mflx2, tflx2, divdmp_coef, fct_m_=.false., momflx_=mf2 )
       ! the change of each momentum by the FCT against - dts times the convergence of the change of the stored fluxes
       ! (the volumes of the metric of the setup)
       call t36_conv( rk, rk2, mf, mf2, dd, dc, sc )
       call ATMOS_DYN_finalize
       do m = 1, 3
          if ( PRC_TwoD .and. m == XDIR ) cycle
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T36-c3 ', &
               MN(m), ': the change by the FCT less the convergence of the change of the stored fluxes / (eps * scale) = ', &
               dd(m), ', the change / (eps * scale) = ', dc(m), ', tolerance = ', T36TOLC
          call AssertEqual( 'T36-c3 '//MN(m)//' the correction of the FCT in the stored fluxes', .true., dd(m) <= T36TOLC )
          call AssertEqual( 'T36-c3 '//MN(m)//' control: the FCT changes the momentum (limiter active)', .true., &
               dc(m) > chg_min( 1.0E3_DP * T36TOLC, T36TOLC ) )
       end do
    end if
    call set_fields
    deallocate( rk, mflx, tflx, mf, rk2, mflx2, tflx2, mf2, tse )
  end subroutine test_t36
  !-----------------------------------------------------------------------------
  !> T36-a (the wiring of the stored fluxes in the scheme): the configuration of T13 (flat, no Coriolis force, uniform
  !! map factors, no numerical diffusion and no Rayleigh damping, the stage with flow); the short step (FVM-HEVI-SplitExplicit: dts times the
  !! slow tendencies) with and without the momenta of the stage: the difference of each momentum is - dts times the
  !! convergence of the stored fluxes (integrated over the faces), divided by the volume of its cell (the fluxes
  !! without the momenta are zero), within T36TOLA epsilon times the largest momentum (MOMZ not for FVM-HEVI and
  !! FVM-HIVI, whose vertical momentum is implicit). This checks that the right flux is stored at the right place,
  !! T36-0 and T36-b the areas of the conversion for the history. FVM-HIVI: the
  !! stored fluxes of one direct short step on the fields of set_fields (the stage not the time n) equal those of
  !! FVM-HEVI within T36TOLH epsilon of the largest (the same flux kernels on the mass fluxes of the stage); control:
  !! FVM-HEVI with the momenta of the time n as the stage differs by more than 1E3 times the tolerance
  subroutine test_t36_a
    real(DP), parameter :: T36TOLA = 16.0_DP, T36TOLH = 4.0_DP
    real(RP), parameter :: M1 = 1.25_RP, M2 = 0.8_RP
    real(RP), allocatable :: rk(:,:,:,:), rk0(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), mf(:,:,:,:,:), mf0(:,:,:,:,:)
    real(RP), allocatable :: tse(:,:,:,:), mom(:,:,:,:)
    real(DP) :: dd(3), dc(3), sc(3), d, dctl, s
    integer  :: k, i, j, m, mmin
    logical  :: se
    character(len=4), parameter :: MN(3) = [ 'MOMZ', 'MOMX', 'MOMY' ]
    allocate( rk(KA,IA,JA,5), rk0(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), mf(KA,IA,JA,3,3), mf0(KA,IA,JA,3,3) )
    allocate( tse(KA,IA,JA,5), mom(KA,IA,JA,3) )
    se = is_se( scheme )
    if ( scheme /= 'FVM-HIVI' ) then
       call set_fields
       j13g(:,:,:,:) = 0.0_RP
       j23g(:,:,:,:) = 0.0_RP
       coriolis(:,:) = 0.0_RP
       mapf(:,:,1,:) = M1
       mapf(:,:,2,:) = M2
       num_diff(:,:,:,:,:) = 0.0_RP
       ! no Rayleigh damping (that of MOMZ of the stage, issue #4112), as T13
       wdamp_coef(:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          state(k,i,j,1) = ref_dens(k,i,j) * ( 1.0_RP + 0.2_RP * wave(130,k,i,j) )
          state(k,i,j,2) = ref_dens(k,i,j) * 0.5_RP * wave(131,k,i,j)
          state(k,i,j,3) = ref_dens(k,i,j) * ( 1.0_RP + 3.0_RP * wave(132,k,i,j) )
          state(k,i,j,4) = ref_dens(k,i,j) * ( -0.5_RP + 3.0_RP * wave(133,k,i,j) )
          state(k,i,j,5) = state(k,i,j,1) * ref_pott(k,i,j)
       end do
       end do
       end do
       state(1:KS-1,:,:,2) = 0.0_RP
       state(KE:KA ,:,:,2) = 0.0_RP
       mom(:,:,:,:) = state(:,:,:,2:4)
       call setup_dyn( trim(scheme), 'RK4', ftype_='CD4' )
       if ( se ) state0(:,:,:,:) = state(:,:,:,:)
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       if ( se ) then
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx, tflx, tse, momflx_=mf )
          rk(:,:,:,:) = dts * tse(:,:,:,:)
       else
          call short_step( rk, mflx, tflx, 0.0_RP, momflx_=mf )
       end if
       state(:,:,:,2:4) = 0.0_RP
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       if ( se ) then
          tse(:,:,:,:) = 0.0_RP
          call se_slow( .false., mflx, tflx, tse, momflx_=mf0 )
          rk0(:,:,:,:) = dts * tse(:,:,:,:)
       else
          call short_step( rk0, mflx, tflx, 0.0_RP, momflx_=mf0 )
       end if
       call t36_conv( rk, rk0, mf, mf0, dd, dc, sc )
       call ATMOS_DYN_finalize
       mmin = merge( 2, 1, scheme == 'FVM-HEVI' .or. KMAX < 4 )
       ! FVM-HEVI with IMPLICIT_SCHEME = CENTERED: skipped as T13 (issue #4088); the stored fluxes are computed by the
       ! same kernels as with BACKWARD, which the runs with BACKWARD check
       if ( scheme == 'FVM-HEVI' .and. hevi_centered ) then
          mmin = 4
          if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T36-a is skipped (IMPLICIT_SCHEME = CENTERED)'
       end if
       do m = mmin, 3
          if ( PRC_TwoD .and. m == XDIR ) cycle
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T36-a ', &
               MN(m), ': the advection less the convergence of the stored fluxes / (eps * scale) = ', dd(m), &
               ', the advection / (eps * scale) = ', dc(m), ', tolerance = ', T36TOLA
          call AssertEqual( 'T36-a '//MN(m)//' the stored fluxes of the advection', .true., dd(m) <= T36TOLA )
          ! (in single precision 4 times the tolerance: the slow advection of MOMZ of FVM-HEVI-SplitExplicit over dts is
          ! 124 units of epsilon of the largest MOMZ, measured)
          call AssertEqual( 'T36-a '//MN(m)//' the advection is not zero', .true., &
               dc(m) > merge( 1.0E3_DP * T36TOLA, 4.0_DP * T36TOLA, RP == DP ) )
       end do
    else
       ! FVM-HIVI against FVM-HEVI
       call set_fields
       call setup_dyn( 'FVM-HIVI', 'RK4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk, mflx, tflx, divdmp_coef, momflx_=mf )
       call ATMOS_DYN_finalize
       call setup_dyn( 'FVM-HEVI', 'RK4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk0, mflx, tflx, divdmp_coef, momflx_=mf0 )
       call ATMOS_DYN_finalize
       s = gmax( real( maxval( abs( mf0 ) ), DP ) )
       d = gmax( real( maxval( abs( mf - mf0 ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
       ! the control: the momenta of the time n as the stage
       state(:,:,:,2:4) = state0(:,:,:,2:4)
       call setup_dyn( 'FVM-HEVI', 'RK4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( rk0, mflx, tflx, divdmp_coef, momflx_=mf0 )
       call ATMOS_DYN_finalize
       dctl = gmax( real( maxval( abs( mf - mf0 ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T36-a HIVI: '// &
            'max |momflx of FVM-HIVI - of FVM-HEVI| / (eps * scale) = ', d, ', the control (the time-n momenta) ', dctl, &
            ', tolerance = ', T36TOLH
       call AssertEqual( 'T36-a HIVI the momentum fluxes of FVM-HEVI', .true., d <= T36TOLH )
       call AssertEqual( 'T36-a HIVI control: the momenta of the time n', .true., dctl > chg_min( 1.0E3_DP * T36TOLH, T36TOLH ) )
    end if
    deallocate( rk, rk0, mflx, tflx, mf, mf0, tse, mom )
    call set_fields
  end subroutine test_t36_a

  !-----------------------------------------------------------------------------
  !> T36-d (the weights of the integrators): ATMOS_DYN_Tinteg_short (short_step with ninteg = 1) with the momentum
  !! fluxes, from the fields of set_fields (the time n is the initial state), against the stages replayed with direct
  !! short steps (t32_replay) combined with the weights of the integrator: RK4 (1, 2, 2, 1) / 6, RK3 (Heun:
  !! ( RK1 + 3 RK3 ) / 4), RK3WS2002 (the last stage), and for FVM-HEVE RK7s6o and RK11s8o (sum b_i F_i of the stages
  !! of their Butcher tables, t36_replay_rkn), within T36TOLD epsilon of the largest value (also FVM-HIVI, double
  !! precision only as T32: the fluxes of the stages are explicit). Control: the weight of the stage 2 of RK4 halved
  !! (the stage 1 of RK3 for Heun) differs by more than 1E3 times the tolerance
  subroutine test_t36_d
    ! about 4 times the largest measured (14.6, FVM-HIVI RK3WS2002 2-D; the others 13; gfortran DEBUG)
    real(DP), parameter :: T36TOLD = 64.0_DP
    character(len=9), parameter :: TINTS(3) = [ 'RK4      ', 'RK3      ', 'RK3WS2002' ]
    real(RP), allocatable :: s0(:,:,:,:), ri(:,:,:,:), mi(:,:,:,:), ti(:,:,:,:), rr(:,:,:,:), mr(:,:,:,:), tr(:,:,:,:)
    real(RP), allocatable :: mfi(:,:,:,:,:), mfr(:,:,:,:,:)
    real(DP) :: d, dctl, s, tol
    real(RP) :: sumb
    integer  :: t, nt
    allocate( s0(KA,IA,JA,5), ri(KA,IA,JA,5), mi(KA,IA,JA,3), ti(KA,IA,JA,3), rr(KA,IA,JA,5), mr(KA,IA,JA,3), &
              tr(KA,IA,JA,3), mfi(KA,IA,JA,3,3), mfr(KA,IA,JA,3,3) )
    tol = T36TOLD
    nt = 3
    do t = 1, nt
       call set_fields
       state(:,:,:,:) = state_init(:,:,:,:)
       state0(:,:,:,:) = state(:,:,:,:)
       s0(:,:,:,:) = state(:,:,:,:)
       call setup_dyn( trim(scheme), trim(TINTS(t)) )
       mi(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( ri, mi, ti, divdmp_coef, ninteg=1, momflx_=mfi )
       call ATMOS_DYN_finalize
       call t32_replay( trim(TINTS(t)), 0, s0, rr, mr, tr, dtype_=trim(scheme), momflx_=mfr )
       s = gmax( real( maxval( abs( mfi ) ), DP ) )
       d = gmax( real( maxval( abs( mfi - mfr ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
       if ( TINTS(t) == 'RK4' ) then
          call t32_replay( trim(TINTS(t)), 0, s0, rr, mr, tr, dtype_=trim(scheme), momflx_=mfr, &
                           wfac_=[ 1.0_RP, 0.5_RP, 1.0_RP, 1.0_RP ] )
       else if ( TINTS(t) == 'RK3' ) then
          call t32_replay( trim(TINTS(t)), 0, s0, rr, mr, tr, dtype_=trim(scheme), momflx_=mfr, &
                           wfac_=[ 0.5_RP, 1.0_RP, 1.0_RP, 1.0_RP ] )
       else
          call t32_replay( trim(TINTS(t)), 0, s0, rr, mr, tr, dtype_=trim(scheme), momflx_=mfr, &
                           wfac_=[ 1.0_RP, 1.0_RP, 0.5_RP, 1.0_RP ] )
       end if
       dctl = gmax( real( maxval( abs( mfi - mfr ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T36-d ', &
            TINTS(t), ': max |momflx of the integrator - of the replay| / (eps * scale) = ', d, &
            ', the control (a weight halved) ', dctl, ', tolerance = ', tol
       call AssertEqual( 'T36-d '//trim(TINTS(t))//' the momentum fluxes of the integrator', .true., d <= tol )
       call AssertEqual( 'T36-d '//trim(TINTS(t))//' control: a weight halved', .true., dctl > chg_min( 1.0E3_DP * tol, tol ) )
    end do
    ! FVM-HEVE: RK7s6o and RK11s8o, the stages Y_i = s0 + dts sum_j a_ij K_j replayed
    if ( scheme == 'FVM-HEVE' ) then
       do t = 1, 2
          call set_fields
          state(:,:,:,:) = state_init(:,:,:,:)
          state0(:,:,:,:) = state(:,:,:,:)
          s0(:,:,:,:) = state(:,:,:,:)
          call setup_dyn( 'FVM-HEVE', trim(merge('RK7s6o ', 'RK11s8o', t == 1)) )
          mi(:,:,:,:) = mflx_init(:,:,:,:)
          call short_step( ri, mi, ti, divdmp_coef, ninteg=1, momflx_=mfi )
          call ATMOS_DYN_finalize
          call t36_replay_rkn( t, s0, 1.0_RP, mfr, sumb )
          ! the rounding of the stages is amplified by sum |b_i| (10.5 for RK7s6o of Lawson 1967, 1 for RK11s8o; T18)
          tol = T36TOLD * max( 1.0_DP, real( sumb, DP ) )
          s = gmax( real( maxval( abs( mfi ) ), DP ) )
          d = gmax( real( maxval( abs( mfi - mfr ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
          call t36_replay_rkn( t, s0, 0.5_RP, mfr, sumb )
          dctl = gmax( real( maxval( abs( mfi - mfr ) ), DP ) ) / ( s * real( epsilon(1.0_RP), DP ) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T36-d ', &
               trim(merge('RK7s6o ', 'RK11s8o', t == 1)), ': max |momflx of the integrator - of the replay| / (eps * scale) = ', &
               d, ', the control (the weight of the stage 1 halved) ', dctl, ', tolerance = ', tol
          call AssertEqual( 'T36-d '//trim(merge('RK7s6o ', 'RK11s8o', t == 1))//' the momentum fluxes of the integrator', &
               .true., d <= tol )
          call AssertEqual( 'T36-d '//trim(merge('RK7s6o ', 'RK11s8o', t == 1))//' control: a weight halved', .true., &
               dctl > chg_min( 1.0E3_DP * tol, tol ) )
       end do
    end if
    deallocate( s0, ri, mi, ti, rr, mr, tr, mfi, mfr )
    call set_fields
  end subroutine test_t36_d

  !> T36-d: the replay of RK7s6o (it = 1, Lawson 1967) or RK11s8o (it = 2, Cooper and Verner 1972) of FVM-HEVE with
  !! direct short steps: the stage i from Y_i = s0 + dts sum_{j<i} a_ij K_j (K_j: the result of a short step of unit
  !! time step from Y_j less s0, with the coefficient of the divergence damping over dts as the integrator, issue #3999;
  !! the halos exchanged, the lateral boundaries, the held faces and the levels outside from s0, as t32_replay), the
  !! momentum fluxes sum_i b_i F_i (b_1 times wfac1, the control)
  subroutine t36_replay_rkn( it, s0, wfac1, mf, sumb )
    use scale_atmos_dyn_tinteg_short_rk7s6o, only: RKCoef_a_7s6o_Lawson1967, RKCoef_b_7s6o_Lawson1967
    use scale_atmos_dyn_tinteg_short_rk11s8o, only: RKCoef_a_11s8o_CooperVerner1972, RKCoef_b_11s8o_CooperVerner1972
    integer,  intent(in)  :: it
    real(RP), intent(in)  :: s0(KA,IA,JA,5)
    real(RP), intent(in)  :: wfac1
    real(RP), intent(out) :: mf(KA,IA,JA,3,3)
    real(RP), intent(out) :: sumb ! sum |b_i|
    real(RP), allocatable :: kk(:,:,:,:,:), stg(:,:,:,:), rk(:,:,:,:), mk(:,:,:,:), tk(:,:,:,:), mfk(:,:,:,:,:)
    real(RP) :: a(11,11), b(11)
    integer  :: ns, n, l, k, i, j
    logical  :: out_dom
    if ( it == 1 ) then
       ns = 7
       a(1:7,1:7) = RKCoef_a_7s6o_Lawson1967
       b(1:7) = RKCoef_b_7s6o_Lawson1967
    else
       ns = 11
       a(:,:) = RKCoef_a_11s8o_CooperVerner1972
       b(:) = RKCoef_b_11s8o_CooperVerner1972
    end if
    sumb = sum( abs( b(1:ns) ) )
    b(1) = b(1) * wfac1
    allocate( kk(KA,IA,JA,5,ns), stg(KA,IA,JA,5), rk(KA,IA,JA,5), mk(KA,IA,JA,3), tk(KA,IA,JA,3), mfk(KA,IA,JA,3,3) )
    call setup_dyn( 'FVM-HEVE', merge('RK7s6o ', 'RK11s8o', it == 1) )
    mf(:,:,:,:,:) = 0.0_RP
    stg(:,:,:,:) = s0(:,:,:,:)
    do n = 1, ns
       state0(:,:,:,:) = s0(:,:,:,:)
       state(:,:,:,:) = stg(:,:,:,:)
       mk(:,:,:,:) = mflx_init(:,:,:,:)
       ! the stages of unit time step are given the coefficient of the damping over the short time step (issue #3999)
       call short_step( rk, mk, tk, divdmp_coef / dts, dt_=1.0_RP, momflx_=mfk )
       kk(:,:,:,:,n) = rk(:,:,:,:) - s0(:,:,:,:)
       mf(:,:,:,:,:) = mf(:,:,:,:,:) + mfk(:,:,:,:,:) * b(n)
       if ( n == ns ) exit
       stg(:,:,:,:) = s0(:,:,:,:)
       do l = 1, n
          stg(:,:,:,:) = stg(:,:,:,:) + ( dts * a(n+1,l) ) * kk(:,:,:,:,l)
       end do
       call exchange5( stg )
       do j = 1, JA
       do i = 1, IA
          out_dom = ( BND_W .and. i < IS ) .or. ( BND_E .and. i > IE ) .or. ( BND_S .and. j < JS ) .or. ( BND_N .and. j > JE )
          if ( out_dom ) then
             stg(:,i,j,:) = s0(:,i,j,:)
             cycle
          end if
          do k = 1, KA
             if ( k < KS .or. k > KE ) then
                stg(k,i,j,1) = s0(k,i,j,1)
                stg(k,i,j,3:5) = s0(k,i,j,3:5)
             end if
             if ( k < KS-1 .or. k > KE ) stg(k,i,j,2) = s0(k,i,j,2)
          end do
          if ( BND_E .and. i == IE .and. ( .not. PRC_TwoD ) ) stg(:,i,j,3) = s0(:,i,j,3)
          if ( BND_N .and. j == JE ) stg(:,i,j,4) = s0(:,i,j,4)
       end do
       end do
    end do
    call ATMOS_DYN_finalize
    state0(:,:,:,:) = s0(:,:,:,:)
    deallocate( kk, stg, rk, mk, tk, mfk )
  end subroutine t36_replay_rkn

  !> T36-c3: dd: the largest |(a - b) - ( - dts conv(fa - fb) / vol )| of each momentum on the inner points (the
  !! held faces excluded), dc: the largest |a - b|, both / (eps * scale), sc: the scale, the largest |a| of the momentum
  subroutine t36_conv( a, b, fa, fb, dd, dc, sc )
    real(RP), intent(in)  :: a(KA,IA,JA,5), b(KA,IA,JA,5), fa(KA,IA,JA,3,3), fb(KA,IA,JA,3,3)
    real(DP), intent(out) :: dd(3), dc(3), sc(3)
    real(DP) :: cv, e, ff(3,2)
    integer  :: m, iv, ke1, ie1, je1, k, i, j
    dd(:) = 0.0_DP
    dc(:) = 0.0_DP
    sc(:) = 0.0_DP
    do m = 1, 3
       iv = m + 1
       ke1 = merge( KE-1, KE, m == ZDIR )
       ie1 = IE
       if ( m == XDIR .and. BND_E ) ie1 = IE - 1
       je1 = JE
       if ( m == YDIR .and. BND_N ) je1 = JE - 1
       do j = JS, je1
       do i = IS, ie1
       do k = KS, ke1
          ! the fluxes integrated over the faces at the two faces in each direction
          ff(:,:) = 0.0_DP
          ff(ZDIR,1) = t36_q( fa, fb, m, ZDIR, k  , i, j )
          ff(ZDIR,2) = t36_q( fa, fb, m, ZDIR, k-1, i, j )
          if ( .not. PRC_TwoD ) then
             ff(XDIR,1) = t36_q( fa, fb, m, XDIR, k, i  , j )
             ff(XDIR,2) = t36_q( fa, fb, m, XDIR, k, i-1, j )
          end if
          ff(YDIR,1) = t36_q( fa, fb, m, YDIR, k, i, j   )
          ff(YDIR,2) = t36_q( fa, fb, m, YDIR, k, i, j-1 )
          cv = - real( dts, DP ) * sum( ff(:,1) - ff(:,2) ) * t36_c( m, k, i, j )
          e = real( a(k,i,j,iv), DP ) - real( b(k,i,j,iv), DP )
          dd(m) = max( dd(m), abs( e - cv ) )
          dc(m) = max( dc(m), abs( e ) )
          sc(m) = max( sc(m), abs( real( a(k,i,j,iv), DP ) ) )
       end do
       end do
       end do
       sc(m) = gmax( sc(m) )
       dd(m) = gmax( dd(m) ) / ( sc(m) * real( epsilon(1.0_RP), DP ) )
       dc(m) = gmax( dc(m) ) / ( sc(m) * real( epsilon(1.0_RP), DP ) )
    end do
  end subroutine t36_conv

  !> T36: the difference of the stored fluxes (integrated over the faces), of the momentum m in the direction dir at
  !! (k,i,j)
  real(DP) function t36_q( fa, fb, m, dir, k, i, j )
    real(RP), intent(in) :: fa(KA,IA,JA,3,3), fb(KA,IA,JA,3,3)
    integer,  intent(in) :: m, dir, k, i, j
    t36_q = real( fa(k,i,j,dir,m), DP ) - real( fb(k,i,j,dir,m), DP )
  end function t36_q

  !> T36: the computational area of the face normal to dir of the cell of the momentum m at (k,i,j) (the grid of the
  !! module; DXU = CDX(IS) in 2-D)
  real(DP) function t36_ac( m, dir, k, i, j )
    integer, intent(in) :: m, dir, k, i, j
    real(DP) :: wk, wi, wj
    wk = real( CDZ(k), DP )
    if ( m == ZDIR ) wk = real( FDZ(min(k,KA-1)), DP )
    wi = real( CDX(i), DP )
    if ( m == XDIR ) then
       if ( PRC_TwoD ) then
          wi = real( CDX(IS), DP )
       else
          wi = real( FDX(min(i,IA-1)), DP )
       end if
    end if
    wj = real( CDY(j), DP )
    if ( m == YDIR ) wj = real( FDY(min(j,JA-1)), DP )
    select case ( dir )
    case ( ZDIR )
       t36_ac = wi * wj
    case ( XDIR )
       t36_ac = wk * wj
    case default
       t36_ac = wk * wi
    end select
  end function t36_ac

  !> T36: the coefficient of the convergence of the fluxes integrated over the faces in the equation of the momentum m
  !! in the present form: 1 / the volume of its cell (RVOL_XYW, RVOL_UYZ, RVOL_XVZ; in 2-D the cell of MOMX is that
  !! of DENS)
  real(DP) function t36_c( m, k, i, j )
    integer, intent(in) :: m, k, i, j
    select case ( m )
    case ( ZDIR )
       t36_c = real( RVOL_XYW(k,i,j), DP )
    case ( XDIR )
       t36_c = real( RVOL_UYZ(k,i,j), DP )
    case default
       t36_c = real( RVOL_XVZ(k,i,j), DP )
    end select
  end function t36_c

  !-----------------------------------------------------------------------------
  !> T37-a (every build): the routines of the tendency history of the FVM dynamical cores (HIST_TEND) on synthetic
  !! inputs (random fluxes, volumes and coefficients, independent of the grid): ATMOS_DYN_hist_tend_flux against the
  !! differences of the fluxes times RVOL computed in double precision, on the range given only (the other points not
  !! written), with coef and add, x not used in 2-D; ATMOS_DYN_hist_tend_scale against the products;
  !! ATMOS_DYN_hist_tend_put: the copy of the test entry returns the items bitwise in the documented order, one put
  !! for each suffix, nothing without a request. Within T37TOLA epsilon of the scale of the terms. Control: the oracle
  !! with another RVOL fails by O(1)
  subroutine test_t37_a
    real(DP), parameter :: T37TOLA = 4.0_DP
    real(RP), parameter :: SENT = 7.0_RP ! the value of the points that must not be written
    real(RP), allocatable :: flx(:,:,:,:), rv(:,:,:), rv2(:,:,:), av(:,:,:), ah(:,:,:)
    real(RP), allocatable :: a5(:,:,:,:), h5(:,:,:,:), pg(:,:,:,:), wd(:,:,:), dv(:,:,:,:), cf(:,:,:,:)
    real(RP), allocatable :: pg0(:,:,:,:), wd0(:,:,:), dv0(:,:,:,:), cf0(:,:,:,:), rz(:,:), rx(:,:,:), ry(:,:,:)
    real(RP), allocatable :: terms(:,:,:,:,:)
    real(DP) :: ev, eh, dmax, dctl, sc, ov, oh, ov2, oh2, cf_
    integer  :: k, i, j, k0, k1, i0, i1, j0, j1, pass, nput(2), nbad, n
    logical  :: twod, add, inr

    allocate( flx(KA,IA,JA,3), rv(KA,IA,JA), rv2(KA,IA,JA), av(KA,IA,JA), ah(KA,IA,JA) )
    call random_number( flx )
    flx(:,:,:,:) = 2.0_RP * flx(:,:,:,:) - 1.0_RP
    call random_number( rv )
    rv(:,:,:) = 0.5_RP + rv(:,:,:)
    call random_number( rv2 )
    rv2(:,:,:) = 0.5_RP + rv2(:,:,:)
    ! a range smaller than the inner domain in every direction where it can be
    k0 = KS; k1 = max( KS, KE-1 )
    i0 = IS; i1 = IE
    if ( IE > IS ) i0 = IS + 1
    j0 = JS; j1 = JE
    if ( JE > JS ) j1 = JE - 1
    do pass = 1, 3
       ! in the 2-D jobs (IS = 1) all the passes are 2-D
       twod = ( pass == 3 ) .or. PRC_TwoD
       add  = ( pass == 2 )
       cf_  = merge( -1.0_DP, 1.0_DP, add )
       if ( add ) then
          call random_number( av )
          call random_number( ah )
       else
          av(:,:,:) = SENT
          ah(:,:,:) = SENT
       end if
       ! the values before the call (not by reshape( [ av, ah ], ... ), with which nvfortran 26.3 writes beyond the
       ! temporary array and breaks the heap)
       allocate( a5(KA,IA,JA,2) )
       a5(:,:,:,1) = av(:,:,:)
       a5(:,:,:,2) = ah(:,:,:)
       ! in 2-D the fluxes in x must not be read
       if ( twod ) flx(:,:,:,XDIR) = 1.0E30_RP
       ! Exercise both library calls with host arrays and calls inside an existing data region.
       !$acc data copy(av, ah) copyin(flx, rv) if(pass == 1)
       call ATMOS_DYN_hist_tend_flux( av, ah, flx, rv, real( cf_, RP ), add, k0, k1, twod, i0, i1, j0, j1 )
       !$acc end data
       dmax = 0.0_DP
       dctl = 0.0_DP
       nbad = 0
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          inr = k >= k0 .and. k <= k1 .and. i >= i0 .and. i <= i1 .and. j >= j0 .and. j <= j1
          if ( .not. inr ) then
             if ( av(k,i,j) /= a5(k,i,j,1) .or. ah(k,i,j) /= a5(k,i,j,2) ) nbad = nbad + 1
             cycle
          end if
          ev = real( flx(k,i,j,ZDIR), DP ) - real( flx(k-1,i,j,ZDIR), DP )
          eh = real( flx(k,i,j,YDIR), DP ) - real( flx(k,i,j-1,YDIR), DP )
          if ( .not. twod ) eh = eh + real( flx(k,i,j,XDIR), DP ) - real( flx(k,i-1,j,XDIR), DP )
          sc = 3.0_DP * real( rv(k,i,j), DP ) ! the largest difference of the fluxes in (-1, 1) is 2 (6 for advch)
          ov  = - cf_ * ev * real( rv (k,i,j), DP )
          oh  = - cf_ * eh * real( rv (k,i,j), DP )
          ov2 = - cf_ * ev * real( rv2(k,i,j), DP )
          oh2 = - cf_ * eh * real( rv2(k,i,j), DP )
          if ( add ) then
             ov  = ov  + real( a5(k,i,j,1), DP ); oh  = oh  + real( a5(k,i,j,2), DP )
             ov2 = ov2 + real( a5(k,i,j,1), DP ); oh2 = oh2 + real( a5(k,i,j,2), DP )
             sc = sc + 1.0_DP
          end if
          dmax = max( dmax, abs( real( av(k,i,j), DP ) - ov  ) / sc, abs( real( ah(k,i,j), DP ) - oh  ) / sc )
          dctl = max( dctl, abs( real( av(k,i,j), DP ) - ov2 ) / sc, abs( real( ah(k,i,j), DP ) - oh2 ) / sc )
       end do
       end do
       end do
       dmax = gmax( dmax ) / real( epsilon(1.0_RP), DP )
       dctl = gmax( dctl ) / real( epsilon(1.0_RP), DP )
       nbad = nint( gmax( real( nbad, DP ) ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,I0,A,ES10.3,A,ES10.3,A,F4.1)') &
            'test_atmos_dyn_hevi_massflux: T37-a flux pass ', pass, ': max |diff| / (eps * scale) = ', dmax, &
            ', control (another RVOL) ', dctl, ', tolerance ', T37TOLA
       call AssertEqual( 'T37-a ATMOS_DYN_hist_tend_flux', .true., dmax <= T37TOLA )
       call AssertEqual( 'T37-a ATMOS_DYN_hist_tend_flux: the points outside the range not written', 0, nbad )
       call AssertEqual( 'T37-a control: another RVOL', .true., dctl > 1.0E3_DP * T37TOLA )
       deallocate( a5 )
    end do
    deallocate( flx, rv, rv2, av, ah )

    !--- the scale of the terms of the momenta
    allocate( pg(KA,IA,JA,3), wd(KA,IA,JA), dv(KA,IA,JA,3), cf(KA,IA,JA,2), rz(IA,JA), rx(KA,IA,JA), ry(KA,IA,JA) )
    call random_number( pg ); call random_number( wd ); call random_number( dv ); call random_number( cf )
    call random_number( rz ); call random_number( rx ); call random_number( ry )
    pg0 = pg; wd0 = wd; dv0 = dv; cf0 = cf
    call ATMOS_DYN_hist_tend_scale( pg, wd, dv, cf, rz, rx, ry )
    dmax = 0.0_DP
    nbad = 0
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( k < KS .or. k > KE .or. i < IS .or. i > IE .or. j < JS .or. j > JE ) then
          if ( any( pg(k,i,j,:) /= pg0(k,i,j,:) ) .or. wd(k,i,j) /= wd0(k,i,j) .or. any( dv(k,i,j,:) /= dv0(k,i,j,:) ) &
               .or. any( cf(k,i,j,:) /= cf0(k,i,j,:) ) ) nbad = nbad + 1
          cycle
       end if
       dmax = max( dmax, &
            abs( real( pg(k,i,j,1), DP ) - real( pg0(k,i,j,1), DP ) * real( rz(i,j),   DP ) ), &
            abs( real( wd(k,i,j  ), DP ) - real( wd0(k,i,j  ), DP ) * real( rz(i,j),   DP ) ), &
            abs( real( dv(k,i,j,1), DP ) - real( dv0(k,i,j,1), DP ) * real( rz(i,j),   DP ) ), &
            abs( real( pg(k,i,j,2), DP ) - real( pg0(k,i,j,2), DP ) * real( rx(k,i,j), DP ) ), &
            abs( real( dv(k,i,j,2), DP ) - real( dv0(k,i,j,2), DP ) * real( rx(k,i,j), DP ) ), &
            abs( real( cf(k,i,j,1), DP ) - real( cf0(k,i,j,1), DP ) * real( rx(k,i,j), DP ) ), &
            abs( real( pg(k,i,j,3), DP ) - real( pg0(k,i,j,3), DP ) * real( ry(k,i,j), DP ) ), &
            abs( real( dv(k,i,j,3), DP ) - real( dv0(k,i,j,3), DP ) * real( ry(k,i,j), DP ) ), &
            abs( real( cf(k,i,j,2), DP ) - real( cf0(k,i,j,2), DP ) * real( ry(k,i,j), DP ) ) )
    end do
    end do
    end do
    dmax = gmax( dmax ) / real( epsilon(1.0_RP), DP )
    nbad = nint( gmax( real( nbad, DP ) ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-a scale: max |diff| / eps = ', dmax
    call AssertEqual( 'T37-a ATMOS_DYN_hist_tend_scale', .true., dmax <= T37TOLA )
    call AssertEqual( 'T37-a ATMOS_DYN_hist_tend_scale: the halos not written', 0, nbad )

    !--- the put and the copy of the test entry: the order of the items
    allocate( a5(KA,IA,JA,5), h5(KA,IA,JA,5), terms(KA,IA,JA,NHT,2) )
    call random_number( a5 ); call random_number( h5 )
    do n = 1, 2
       call ATMOS_DYN_hist_tend_test_request
       if ( n == 1 ) then
          call ATMOS_DYN_hist_tend_put( a5, h5, pg, wd, dv, cf, '', PRC_TwoD )
       else
          call ATMOS_DYN_hist_tend_put( a5, h5, pg, wd, dv, cf, '_se', PRC_TwoD )
       end if
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-a the number of the puts of each suffix', [ 2-n, n-1 ], nput )
       nbad = count( terms(:,:,:, 1: 5,n) /= a5 ) + count( terms(:,:,:, 6:10,n) /= h5 ) &
            + count( terms(:,:,:,11:13,n) /= pg ) + count( terms(:,:,:,14,n) /= wd ) &
            + count( terms(:,:,:,15:17,n) /= dv ) + count( terms(:,:,:,18:19,n) /= cf ) &
            + count( terms(:,:,:,:,3-n) /= 0.0_RP )
       call AssertEqual( 'T37-a the copy of the put: the items in the documented order', 0, nbad )
    end do
    ! without a request: no copy
    call ATMOS_DYN_hist_tend_put( a5, h5, pg, wd, dv, cf, '', PRC_TwoD )
    call ATMOS_DYN_hist_tend_test_get( terms, nput )
    call AssertEqual( 'T37-a no copy without a request', [ 0, 0 ], nput )
    deallocate( a5, h5, terms, pg, wd, dv, cf, pg0, wd0, dv0, cf0, rz, rx, ry )
  end subroutine test_t37_a

  !-----------------------------------------------------------------------------
  !> T37-b (a build with -DHIST_TEND): the tendency history of one direct short step of the scheme with last on the
  !! fields of set_fields (terrain, map factors, Coriolis force, divergence damping, Rayleigh damping and tendencies
  !! of the physics; FVM-HEVE also with the FCT of Theta and of the momenta on the jumps of set_jumps), through the
  !! copy of the test entry of ATMOS_DYN_hist_tend_put:
  !! 1. closure: ( v_RK - v0 ) / dt - v_t = the sum of the items of v for the five variables, within T37TOL epsilon
  !!    times the scale (the largest of the terms, of the change and of v0 / dt); FVM-HEVI-SplitExplicit: the slow
  !!    tendencies (first stage) = the items without suffix, and the change of the deviations of one fast step less
  !!    the slow and the physics tendencies = the items with '_se';
  !! 2. the terms against their definitions: the advection of the momenta from the stored momentum fluxes of the same
  !!    step ([ZXY]FLX_MOM[ZXY] integrated over the faces, T36), that of D and Theta from the returned mass fluxes and fluxes of
  !!    Theta (not Theta with the FCT of Theta: the returned flux is that of the high order), the Rayleigh damping
  !!    - wdamp_coef MOMZ of the stage (issue #4112; FVM-HEVI-SplitExplicit: the time n of the slow terms, the deviations
  !!    of the fast step) and the divergence damping from DDIV; FVM-HEVI-SplitExplicit (issue #3986): the items of
  !!    the divergence damping of the slow terms and that of MOMZ of the fast step exactly zero, those of MOMX and
  !!    MOMY of the fast step from the definition (se_dmp, the gradient along the coordinate surface) with the change
  !!    of dTheta over the step;
  !! 3. the pressure gradients of FVM-HEVI and FVM-HIVI are the residuals of the implicit solvers; their identities
  !!    with the pressure and the density of the new level are checked by check_equation_nv and check_pres/check_momz
  !!    in the cores (DEBUG builds); here by the closure only;
  !! 4. controls: the largest term dropped from the sum breaks the closure by more than 1E3 times the tolerance; last
  !!    = .false. puts nothing (the short step of each core, the fast step and the slow terms of the split-explicit
  !!    scheme);
  !! 5. FVM-HEVI-SplitExplicit with a large RK (last /= first): the slow terms of the first stage without last, then
  !!    those of a later stage (another stage) with last: one put; the items of D and Theta are those of the first
  !!    stage bitwise (HIST_SE_DR), the momenta close with the tendencies of the later stage; control: the items of
  !!    D are not the advection by the mass flux of the later stage;
  !! 6. no Coriolis force and uniform map factors (each core; the slow terms of the split-explicit scheme): the items
  !!    of the Coriolis and metric terms of MOMX and MOMY are exactly zero, and those of the pressure gradient are
  !!    not (control). The closure cannot see a swap of the pressure-gradient and the Coriolis slots of MOMX or MOMY
  !!    (both are summed): with the swap the pressure gradient is in the Coriolis item, which then is not zero.
  subroutine test_t37_b
#ifdef HIST_TEND
    real(DP), parameter :: T37TOL = 64.0_DP
    ! the time step of the direct short steps: the closure is resolved down to epsilon times the state divided by
    ! the time step (the rounding of the new state), so that a step longer than dts lets the controls of single
    ! precision (10 times the tolerance) see the smaller terms (FVM-HIVI MOMX: 2.7E2 with dts, 1.5E3 or more with 8 dts)
    real(RP), parameter :: T37DT = 8.0_RP * dts
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), mf(:,:,:,:,:), terms(:,:,:,:,:)
    real(RP), allocatable :: tse(:,:,:,:), dev(:,:,:,:), dev0(:,:,:,:), mse(:,:,:,:), tfse(:,:,:,:), zero5(:,:,:,:)
    real(RP), allocatable :: stg(:,:,:,:), terms1(:,:,:,:), d5n(:,:,:)
    ! the items of D and Theta (advcv, advch)
    integer, parameter :: IDT(4) = [ 1, 6, 5, 10 ]
    real(DP) :: d, dsc
    integer :: nput(2), pass, npass, nbad, n, k, i, j
    logical :: fct

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), mf(KA,IA,JA,3,3), terms(KA,IA,JA,NHT,2) )
    allocate( tse(KA,IA,JA,5), dev(KA,IA,JA,5), dev0(KA,IA,JA,5), mse(KA,IA,JA,3), tfse(KA,IA,JA,3) )
    allocate( zero5(KA,IA,JA,5), stg(KA,IA,JA,5), terms1(KA,IA,JA,NHT), d5n(KA,IA,JA) )
    zero5(:,:,:,:) = 0.0_RP
    if ( is_se( scheme ) ) then
       call set_fields
       ! the stage of T44 (a later stage of item 5; its potential temperature differs from that of the time n)
       call t44_stage( stg )
       state(:,:,:,:) = state0(:,:,:,:)
       call setup_dyn( trim(scheme), 'EULER' )
       !--- the slow terms of the first stage with last
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       tse(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_hist_tend_test_request
       call se_slow( .true., mflx, tflx, tse, momflx_=mf, last_=.true. )
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-b SE slow terms: one put without suffix', [ 1, 0 ], nput )
       call t37_check( 'SE slow', tse, zero5, zero5, 1.0_RP, terms(:,:,:,:,1), mf, mflx, tflx, .true., dtl, state0, &
                       ddiv, T37TOL )
       terms1(:,:,:,:) = terms(:,:,:,:,1)
       ! control: last = .false. puts nothing
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       tse(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_hist_tend_test_request
       call se_slow( .true., mflx, tflx, tse )
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-b control: the SE slow terms without last put nothing', [ 0, 0 ], nput )
       !--- 5. a large RK: the slow terms of a later stage (the stage of T44) with last, after the first stage above
       ! (without last); tse keeps the tendency of D of the first stage (not computed at a later stage), that of Theta
       ! is of the stage (issue #3894)
       state(:,:,:,:) = stg(:,:,:,:)
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       call ATMOS_DYN_hist_tend_test_request
       call se_slow( .false., mflx, tflx, tse, momflx_=mf, last_=.true. )
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-b SE slow terms of a later stage: one put without suffix', [ 1, 0 ], nput )
       call AssertEqual( 'T37-b SE slow later stage: the tendency and the items of Theta finite', .true., &
            all_finite( tse(KS:KE,IS:IE,JS:JE,I_RHOT) ) .and. all_finite( terms(KS:KE,IS:IE,JS:JE,IDT(3),1) ) &
            .and. all_finite( terms(KS:KE,IS:IE,JS:JE,IDT(4),1) ) .and. all_finite( terms1(KS:KE,IS:IE,JS:JE,IDT(3)) ) &
            .and. all_finite( terms1(KS:KE,IS:IE,JS:JE,IDT(4)) ) )
       nbad = 0
       do n = 1, 2
          nbad = nbad + count( terms(KS:KE,IS:IE,JS:JE,IDT(n),1) /= terms1(KS:KE,IS:IE,JS:JE,IDT(n)) )
       end do
       nbad = nint( gmax( real( nbad, DP ) ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') 'test_atmos_dyn_hevi_massflux: T37-b SE slow later stage: the '// &
            'points where the items of D differ from those of the first stage: ', nbad
       call AssertEqual( 'T37-b SE slow later stage: the items of D those of the first stage', 0, nbad )
       ! the items of Theta are those of the stage: they differ from those of the first stage on most of the points
       nbad = 0
       do n = 3, 4
          nbad = nbad + count( terms(KS:KE,IS:IE,JS:JE,IDT(n),1) /= terms1(KS:KE,IS:IE,JS:JE,IDT(n)) )
       end do
       d = gsum( real( nbad, DP ) ) / gsum( real( 2 * KMAX * ( IE - IS + 1 ) * ( JE - JS + 1 ), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,F6.3)') 'test_atmos_dyn_hevi_massflux: T37-b SE slow later stage: the '// &
            'fraction of the points where the items of Theta differ from those of the first stage: ', d
       call AssertEqual( 'T37-b SE slow later stage: the items of Theta those of the stage', .true., d > 0.5_DP )
       call t37_check( 'SE slow later', tse, zero5, zero5, 1.0_RP, terms(:,:,:,:,1), mf, mflx, tflx, .true., dtl, &
                       state0, ddiv, T37TOL, nodens_=.true. )
       ! control: the items of Theta of the first stage do not close the tendency of Theta of the later stage
       d = gmaxabs( tse(KS:KE,IS:IE,JS:JE,I_RHOT) - terms1(KS:KE,IS:IE,JS:JE,IDT(3)) - terms1(KS:KE,IS:IE,JS:JE,IDT(4)) ) &
         / ( gmaxabs( tse(KS:KE,IS:IE,JS:JE,I_RHOT) ) * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-b SE slow later stage '// &
            'control: the closure of Theta with the items of the first stage / (eps * scale) = ', d
       call AssertEqual( 'T37-b SE slow later stage control: the items of Theta of the first stage do not close', &
            .true., d > chg_min( 1.0E3_DP * T37TOL, T37TOL ) )
       ! control: the items of D are not the advection by the mass flux of this stage
       call t37_adv_dt( mflx, terms(:,:,:,I_DENS,1), terms(:,:,:,I_DENS+5,1), d, dsc )
       d = gmax( d ) / ( gmax( dsc ) * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-b SE slow later stage '// &
            'control: the items of D against the advection by the mass flux of the stage: max |diff| / (eps * scale) = ', d
       call AssertEqual( 'T37-b SE slow later stage control: the items of D not those of the stage', .true., &
            d > chg_min( 1.0E3_DP * T37TOL, T37TOL ) )
       state(:,:,:,:) = state0(:,:,:,:)
       !--- one fast step with last: the deviations of the stage of set_fields from the time n
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       tse(:,:,:,:) = 0.0_RP
       call se_slow( .true., mflx, tflx, tse )
       call set_fields
       dev(:,:,:,:) = state(:,:,:,:) - state0(:,:,:,:)
       ! a deviation of MOMZ also where the stage has none (the Rayleigh damping of the deviations)
       dev(KS:KE-1,:,:,I_MOMZ) = dev(KS:KE-1,:,:,I_MOMZ) + 0.01_RP * state(KS:KE-1,:,:,I_MOMY)
       dev0(:,:,:,:) = dev(:,:,:,:)
       mse(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_hist_tend_test_request
       call se_fast( dev, mse, tfse, state0(:,:,:,1), state0(:,:,:,5), tse, tend_s, dts, last_=.true. )
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-b SE fast step: one put with _se', [ 0, 1 ], nput )
       ! the new dTheta with its halo, for the quantity of the divergence damping (issue #3986)
       call t47_d5n( dev, d5n )
       ! the change of the deviations less the slow and the physics tendencies
       tse(:,:,:,:) = tse(:,:,:,:) + tend_s(:,:,:,:)
       call t37_check( 'SE fast', dev, dev0, tse, dts, terms(:,:,:,:,2), mf, mse, tfse, .true., dts, dev0, ddiv, T37TOL, &
                       d5n_=d5n )
       ! control: last = .false. puts nothing
       dev(:,:,:,:) = dev0(:,:,:,:)
       mse(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_hist_tend_test_request
       call se_fast( dev, mse, tfse, state0(:,:,:,1), state0(:,:,:,5), tse, tend_s, dts )
       call ATMOS_DYN_hist_tend_test_get( terms, nput )
       call AssertEqual( 'T37-b control: the SE fast step without last puts nothing', [ 0, 0 ], nput )
       call ATMOS_DYN_finalize
    else
       npass = 1
       if ( scheme == 'FVM-HEVE' ) npass = 2
       do pass = 1, npass
          fct = ( pass == 2 )
          call set_fields
          if ( fct ) call set_jumps
          call setup_dyn( trim(scheme), 'RK4' )
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call ATMOS_DYN_hist_tend_test_request
          call short_step( rk, mflx, tflx, divdmp_coef, dt_=T37DT, fct_t_=fct, fct_m_=fct, momflx_=mf )
          call ATMOS_DYN_hist_tend_test_get( terms, nput )
          call AssertEqual( 'T37-b '//trim(scheme)//': one put without suffix', [ 1, 0 ], nput )
          ! the Rayleigh damping of MOMZ of the stage (issue #4112)
          call t37_check( trim(scheme)//trim(merge(' FCT', '    ', fct)), rk, state0, tend_s, T37DT, terms(:,:,:,:,1), &
                          mf, mflx, tflx, .not. fct, T37DT, state, ddiv, T37TOL )
          ! control: last = .false. puts nothing
          mflx(:,:,:,:) = mflx_init(:,:,:,:)
          call ATMOS_DYN_hist_tend_test_request
          call short_step( rk, mflx, tflx, divdmp_coef, dt_=T37DT, fct_t_=fct, fct_m_=fct, last_=.false. )
          call ATMOS_DYN_hist_tend_test_get( terms, nput )
          call AssertEqual( 'T37-b control: '//trim(scheme)//' without last puts nothing', [ 0, 0 ], nput )
          call ATMOS_DYN_finalize
       end do
    end if
    !--- 6. no Coriolis force and uniform map factors: the items of the Coriolis and metric terms are zero
    call set_fields
    coriolis(:,:) = 0.0_RP
    mapf(:,:,:,:) = 1.0_RP
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    if ( is_se( scheme ) ) then
       state(:,:,:,:) = state0(:,:,:,:)
       call setup_dyn( trim(scheme), 'EULER' )
       tse(:,:,:,:) = 0.0_RP
       call ATMOS_DYN_hist_tend_test_request
       call se_slow( .true., mflx, tflx, tse, last_=.true. )
    else
       call setup_dyn( trim(scheme), 'RK4' )
       call ATMOS_DYN_hist_tend_test_request
       call short_step( rk, mflx, tflx, divdmp_coef, dt_=T37DT )
    end if
    call ATMOS_DYN_hist_tend_test_get( terms, nput )
    call AssertEqual( 'T37-b '//trim(scheme)//' without Coriolis: one put without suffix', [ 1, 0 ], nput )
    call ATMOS_DYN_finalize
    call t37_cf_zero( terms(:,:,:,:,1) )
    call set_fields
    deallocate( rk, mflx, tflx, mf, terms, tse, dev, dev0, mse, tfse, zero5, stg, terms1, d5n )
#else
    if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: T37-b skipped: built without HIST_TEND'
#endif
  end subroutine test_t37_b

#ifdef HIST_TEND
  !> T37-b: the closure ( an - a0 ) / dt - ten = the sum of the items (terms, the order of ATMOS_DYN_hist_tend_test_get)
  !! of the five variables, and the terms against their definitions (see test_t37_b); with SE fast (rhot_ = .false.
  !! and the label 'SE fast') the advection of the momenta is zero and the Rayleigh damping is that of the deviations
  !! (z0 = the deviations at the beginning of the step); otherwise z0 is the state whose MOMZ the Rayleigh damping
  !! uses (the stage of the direct short step, issue #4112; the time n of the SE slow terms); rhot_: the advection of
  !! Theta from tflx is checked
  subroutine t37_check( label, an, a0, ten, dt, terms, mf, mflx, tflx, rhot_, dtd, z0, ddv, tol, nodens_, d5n_ )
    character(len=*), intent(in) :: label
    real(RP), intent(in) :: an(KA,IA,JA,5), a0(KA,IA,JA,5), ten(KA,IA,JA,5), dt, terms(KA,IA,JA,NHT)
    real(RP), intent(in) :: mf(KA,IA,JA,3,3), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3)
    logical,  intent(in) :: rhot_
    real(RP), intent(in) :: dtd, z0(KA,IA,JA,5), ddv(KA,IA,JA)
    real(DP), intent(in) :: tol
    ! nodens_: the advection of D is not checked against mflx (the slow terms of a later stage: that of the first)
    logical,  intent(in), optional :: nodens_
    ! d5n_: SE fast: dTheta after the step with its halo (t47_d5n), for the divergence damping (issue #3986)
    real(RP), intent(in), optional :: d5n_(KA,IA,JA)
    character(len=4), parameter :: VN(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    ! the items of each variable (0: none)
    integer, parameter :: IT(5,5) = reshape( [ 1, 6, 0, 0, 0,   2, 7, 11, 14, 15,   3, 8, 12, 16, 18, &
                                               4, 9, 13, 17, 19,   5, 10, 0, 0, 0 ], [ 5, 5 ] )
    real(RP), allocatable :: zf(:,:,:,:,:), th(:,:,:)
    real(DP), allocatable :: qd(:,:,:)
    real(DP) :: lhs, sm, err, sc, big, ctl, o, d, dsc, dt8
    integer  :: v, n, k, i, j, ke1, ie1, je1, nbig, m, iv
    logical  :: fast, se

    fast = ( label == 'SE fast' )
    se = ( label(1:min(2,len(label))) == 'SE' )
    if ( fast ) call AssertEqual( 'T37-b SE fast: dTheta after the step given', .true., present(d5n_) )
    dt8 = real( dt, DP )
    !--- 1. the closure, and the control with the largest term dropped
    do v = 1, 5
       ke1 = merge( KE-1, KE, v == I_MOMZ )
       ie1 = IE
       if ( v == I_MOMX .and. BND_E ) ie1 = IE - 1
       je1 = JE
       if ( v == I_MOMY .and. BND_N ) je1 = JE - 1
       sc = 0.0_DP
       big = 0.0_DP
       nbig = IT(1,v)
       do n = 1, 5
          if ( IT(n,v) == 0 ) cycle
          if ( PRC_TwoD .and. v == I_MOMX .and. ( IT(n,v) == 12 .or. IT(n,v) == 16 ) ) cycle
          o = gmax( real( maxval( abs( terms(KS:ke1,IS:ie1,JS:je1,IT(n,v)) ) ), DP ) )
          if ( o > big ) then
             big = o
             nbig = IT(n,v)
          end if
       end do
       err = 0.0_DP
       ctl = 0.0_DP
       do j = JS, je1
       do i = IS, ie1
       do k = KS, ke1
          lhs = ( real( an(k,i,j,v), DP ) - real( a0(k,i,j,v), DP ) ) / dt8 - real( ten(k,i,j,v), DP )
          sm = 0.0_DP
          do n = 1, 5
             if ( IT(n,v) > 0 ) sm = sm + real( terms(k,i,j,IT(n,v)), DP )
          end do
          err = max( err, abs( lhs - sm ) )
          ctl = max( ctl, abs( lhs - sm + real( terms(k,i,j,nbig), DP ) ) )
          sc = max( sc, abs( lhs ), abs( real( a0(k,i,j,v), DP ) ) / dt8, abs( real( ten(k,i,j,v), DP ) ) )
       end do
       end do
       end do
       sc = max( gmax( sc ), big )
       err = gmax( err ) / ( sc * real( epsilon(1.0_RP), DP ) )
       ctl = gmax( ctl ) / ( sc * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3,A,ES10.3,A,I0,A,ES10.3,A,F5.1)') &
            'test_atmos_dyn_hevi_massflux: T37-b ', label, VN(v), ': closure max |diff| / (eps * scale) = ', err, &
            ', scale ', sc, ', control (item ', nbig, ' dropped) ', ctl, ', tolerance ', tol
       call AssertEqual( 'T37-b '//label//' '//VN(v)//' closure', .true., err <= tol )
       ! (all the items zero: MOMX of the fast step in 2-D, which has no term of the fast waves)
       if ( big > 0.0_DP ) &
       call AssertEqual( 'T37-b '//label//' '//VN(v)//' control: the largest term dropped', .true., &
            ctl > chg_min( 1.0E3_DP * tol, tol ) )
    end do

    !--- 2. the terms against their definitions
    ! the advection of the momenta from the stored momentum fluxes (not the fast step: zero)
    allocate( zf(KA,IA,JA,3,3) )
    zf(:,:,:,:,:) = 0.0_RP
    do m = 1, 3
       if ( PRC_TwoD .and. m == XDIR ) cycle
       iv = m + 1
       ke1 = merge( KE-1, KE, m == ZDIR )
       ie1 = IE
       if ( m == XDIR .and. BND_E ) ie1 = IE - 1
       je1 = JE
       if ( m == YDIR .and. BND_N ) je1 = JE - 1
       d = 0.0_DP
       dsc = 0.0_DP
       do j = JS, je1
       do i = IS, ie1
       do k = KS, ke1
          if ( fast ) then
             o = 0.0_DP
          else
             o = - ( t36_q( mf, zf, m, ZDIR, k, i, j ) - t36_q( mf, zf, m, ZDIR, k-1, i, j ) ) * t36_c( m, k, i, j )
          end if
          d = max( d, abs( real( terms(k,i,j,iv), DP ) - o ) )
          dsc = max( dsc, abs( o ) )
          if ( fast ) then
             o = 0.0_DP
          else
             o = - ( t36_q( mf, zf, m, YDIR, k, i, j ) - t36_q( mf, zf, m, YDIR, k, i, j-1 ) )
             if ( .not. PRC_TwoD ) o = o - ( t36_q( mf, zf, m, XDIR, k, i, j ) - t36_q( mf, zf, m, XDIR, k, i-1, j ) )
             o = o * t36_c( m, k, i, j )
          end if
          d = max( d, abs( real( terms(k,i,j,iv+5), DP ) - o ) )
          dsc = max( dsc, abs( o ) )
       end do
       end do
       end do
       call t37_assert( label, VN(iv)//' advection', d, dsc, tol, fast )
    end do
    ! D and Theta from the returned fluxes (integrated over the faces)
    do v = 1, 2
       if ( v == 1 .and. present(nodens_) ) then
          if ( nodens_ ) cycle
       end if
       if ( v == 2 .and. .not. rhot_ ) cycle
       iv = merge( I_DENS, I_RHOT, v == 1 )
       if ( v == 1 ) then
          call t37_adv_dt( mflx, terms(:,:,:,iv), terms(:,:,:,iv+5), d, dsc )
       else
          call t37_adv_dt( tflx, terms(:,:,:,iv), terms(:,:,:,iv+5), d, dsc )
       end if
       call t37_assert( label, VN(iv)//' advection', d, dsc, tol, .false. )
    end do
    ! the Rayleigh damping - wdamp_coef MOMZ of z0 (the stage; SE: the time n of the slow terms and the deviations of
    ! the fast step) and the divergence damping from DDIV
    d = 0.0_DP
    dsc = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
       o = - real( wdamp_coef(k), DP ) * real( z0(k,i,j,I_MOMZ), DP )
       d = max( d, abs( real( terms(k,i,j,14), DP ) - o ) )
       dsc = max( dsc, abs( o ) )
    end do
    end do
    end do
    call t37_assert( label, 'MOMZ Rayleigh damping', d, dsc, tol, .false. )
    ! the divergence damping: FVM-HEVI-SplitExplicit (issue #3986): the slow terms have none and the fast step none
    ! of MOMZ (the items exactly zero); that of MOMX and MOMY of the fast step from the definition (se_dmp) with the
    ! quantity of the change of dTheta over the step (d5n_ less dTheta of z0) and the potential temperature of the
    ! time n (that of the fast step of T37-b); the other cores: from DDIV
    if ( fast ) then
       allocate( th(KA,IA,JA), qd(KA,IA,JA) )
       th(:,:,:) = state0(:,:,:,I_RHOT) / state0(:,:,:,I_DENS)
       call se_qdmp_def( qd, d5n_, z0(:,:,:,I_RHOT), th )
    end if
    do m = 1, 3
       if ( PRC_TwoD .and. m == XDIR ) cycle
       ke1 = merge( KE-1, KE, m == ZDIR )
       ie1 = IE
       if ( m == XDIR .and. BND_E ) ie1 = IE - 1
       je1 = JE
       if ( m == YDIR .and. BND_N ) je1 = JE - 1
       d = 0.0_DP
       dsc = 0.0_DP
       do j = JS, je1
       do i = IS, ie1
       do k = KS, ke1
          if ( se ) then
             if ( fast .and. m == XDIR ) then
                o = se_dmp( qd, XDIR, k, i, j, divdmp_coef, dtd, 0 ) * real( RAREAX_UYZ(k,i,j), DP )
             else if ( fast .and. m == YDIR ) then
                o = se_dmp( qd, YDIR, k, i, j, divdmp_coef, dtd, 0 ) * real( RAREAY_XVZ(k,i,j), DP )
             else
                o = 0.0_DP
             end if
          else
             select case ( m )
             case ( ZDIR )
                o = real( VOL_XYW(k,i,j), DP ) * ( real( ddv(k+1,i,j), DP ) - real( ddv(k,i,j), DP ) ) &
                  * real( RAREAZ_XY(i,j), DP )
             case ( XDIR )
                o = real( VOL_UYZ(k,i,j), DP ) * ( real( ddv(k,i+1,j), DP ) - real( ddv(k,i,j), DP ) ) &
                  * real( RAREAX_UYZ(k,i,j), DP )
             case default
                o = real( VOL_XVZ(k,i,j), DP ) * ( real( ddv(k,i,j+1), DP ) - real( ddv(k,i,j), DP ) ) &
                  * real( RAREAY_XVZ(k,i,j), DP )
             end select
             o = o * real( divdmp_coef, DP ) / real( dtd, DP )
          end if
          d = max( d, abs( real( terms(k,i,j,14+m), DP ) - o ) )
          dsc = max( dsc, abs( o ) )
       end do
       end do
       end do
       call t37_assert( label, VN(m+1)//' divergence damping', d, dsc, tol, se .and. .not. ( fast .and. m /= ZDIR ) )
    end do
    if ( fast ) deallocate( th, qd )
    deallocate( zf )
  end subroutine t37_check

  !> T37-b: the items of the advection of D or Theta (vertical tv, horizontal th) against those from the fluxes flx
  !! (mass fluxes or fluxes of Theta in the present form): d the largest difference on this process, dsc the scale
  subroutine t37_adv_dt( flx, tv, th, d, dsc )
    real(RP), intent(in)  :: flx(KA,IA,JA,3), tv(KA,IA,JA), th(KA,IA,JA)
    real(DP), intent(out) :: d, dsc
    real(RP), allocatable :: fk(:,:,:,:)
    real(DP) :: o
    integer  :: k, i, j, n
    allocate( fk(KA,IA,JA,3) )
    fk(:,:,:,:) = flx(:,:,:,:)
    do n = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( fk(:,:,:,n), n, 1, KA, 1, IA, 1, JA )
    end do
    d = 0.0_DP
    dsc = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       o = - ( real( fk(k,i,j,ZDIR), DP ) - real( fk(k-1,i,j,ZDIR), DP ) ) * real( RVOL_XYZ(k,i,j), DP )
       d = max( d, abs( real( tv(k,i,j), DP ) - o ) )
       dsc = max( dsc, abs( o ) )
       o = - ( real( fk(k,i,j,YDIR), DP ) - real( fk(k,i,j-1,YDIR), DP ) )
       if ( .not. PRC_TwoD ) o = o - ( real( fk(k,i,j,XDIR), DP ) - real( fk(k,i-1,j,XDIR), DP ) )
       o = o * real( RVOL_XYZ(k,i,j), DP )
       d = max( d, abs( real( th(k,i,j), DP ) - o ) )
       dsc = max( dsc, abs( o ) )
    end do
    end do
    end do
    deallocate( fk )
  end subroutine t37_adv_dt

  !> T37-b (6): without the Coriolis force and with uniform map factors, the items of the Coriolis and metric terms of
  !! MOMX and MOMY (terms, the order of ATMOS_DYN_hist_tend_test_get) are exactly zero on the inner points; control:
  !! the items of the pressure gradient of MOMX (not in 2-D: none) and MOMY are not, so that a swap of the slots of the
  !! pressure gradient and of the Coriolis force makes the latter non-zero
  subroutine t37_cf_zero( terms )
    real(RP), intent(in) :: terms(KA,IA,JA,NHT)
    character(len=4), parameter :: VN(2) = [ 'MOMX', 'MOMY' ]
    real(DP) :: cf, pg
    integer  :: m, ie1, je1
    do m = 1, 2
       ie1 = IE
       if ( m == 1 .and. BND_E ) ie1 = IE - 1
       je1 = JE
       if ( m == 2 .and. BND_N ) je1 = JE - 1
       cf = gmax( real( maxval( abs( terms(KS:KE,IS:ie1,JS:je1,17+m) ) ), DP ) )
       pg = gmax( real( maxval( abs( terms(KS:KE,IS:ie1,JS:je1,11+m) ) ), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-b ', &
            trim(scheme), ' without Coriolis, uniform map factors ', VN(m), ': max |cf| (must be 0) = ', cf, &
            ', control max |pg| = ', pg
       call AssertEqual( 'T37-b '//trim(scheme)//' '//VN(m)//' without Coriolis and metric terms: cf zero', .true., &
            cf == 0.0_DP )
       if ( m == 1 .and. PRC_TwoD ) cycle
       call AssertEqual( 'T37-b '//trim(scheme)//' '//VN(m)//' control: pg not zero', .true., pg > 0.0_DP )
    end do
  end subroutine t37_cf_zero

  !> T37-b: one term against its definition: max |diff| d within tol epsilon of the scale dsc (zero: the term must be
  !! zero, zero_ = .true.)
  subroutine t37_assert( label, what, d, dsc, tol, zero_ )
    character(len=*), intent(in) :: label, what
    real(DP), intent(in) :: d, dsc, tol
    logical,  intent(in) :: zero_
    real(DP) :: r, s
    s = gmax( dsc )
    r = gmax( d )
    if ( zero_ ) then
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-b ', label, what, &
            ': max |term| (must be 0) = ', r
       call AssertEqual( 'T37-b '//label//' '//what//' zero', .true., r == 0.0_DP )
       return
    end if
    if ( s > 0.0_DP ) r = r / ( s * real( epsilon(1.0_RP), DP ) )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T37-b ', label, &
         what, ': max |diff| / (eps * scale) = ', r, ', scale ', s
    call AssertEqual( 'T37-b '//label//' '//what//' against its definition', .true., r <= tol )
    call AssertEqual( 'T37-b '//label//' '//what//' not zero', .true., s > 0.0_DP )
  end subroutine t37_assert
#endif

  !-----------------------------------------------------------------------------
  !> T38 (issue #3805, 2-D jobs of FVM-HEVE): the metric terms of one direct short step of FVM-HEVE in 2-D against
  !! their definition, in the configuration of T28: flat (GSQRT = 1, J13G = J23G = 0), m2 = 1, m1 varying in y (0.8 to
  !! 1.6), no Coriolis force, no numerical diffusion, no physics tendencies, DPRES0 = 0, DDIV = 0, the density uniform
  !! in y, no vertical momentum, the stage at the time n:
  !! (a) MOMX = rho U0, MOMY = 0: the change of MOMY / dt is + m1 m2 rho u u d(1/m1)/dy (COEF_CF_V(2), (4));
  !! (b) MOMX = rho U0 and Y = AREAY_XVZ MOMY uniform (Y0): the change of MOMX / dt is - m1 m2 (rho v) u d(1/m1)/dy
  !! with rho v = Y0 m1 / ( CDZ CDX ) at the point of MOMX;
  !! within TOL28 times epsilon times the largest term, which must be larger than 5 % of the largest change of the
  !! momentum. Control: the same steps with m1 uniform give zero within the same tolerance (of the scale of the varying
  !! case). Checked by a change of the code: the sign of the metric terms reversed fails
  subroutine test_t38
    use scale_atmos_dyn_fvm_metric, only: COEF_CF_U, COEF_CF_V
    real(DP), parameter :: TOL38 = merge( 1.0E3_DP, 300.0_DP, RP == DP )
    real(RP), parameter :: U0 = 10.0_RP, Y0 = 3.0E6_RP
    real(RP), allocatable :: rk(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), ex(:,:,:), chg(:,:,:)
    real(DP) :: d, scl, sclv(2), cmax
    integer  :: k, j, m, c, jeh_, iv, uni
    character(len=H_SHORT) :: lab
    allocate( rk(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), ex(KA,IA,JA), chg(KA,IA,JA) )
    jeh_ = min(JE,JEH)
    do uni = 0, 1
    do c = 1, 2
       call set_fields
       gsqrt(:,:,:,:) = 1.0_RP
       j13g(:,:,:,:) = 0.0_RP
       j23g(:,:,:,:) = 0.0_RP
       coriolis(:,:) = 0.0_RP
       num_diff(:,:,:,:,:) = 0.0_RP
       dpres0(:,:,:) = 0.0_RP
       ddiv(:,:,:) = 0.0_RP
       tend_s(:,:,:,:) = 0.0_RP
       do j = 1, JA
       do m = 1, I_XY_MAX
          ! the control (uni = 1): m1 uniform
          mapf(:,j,1,m) = 1.2_RP + 0.4_RP * wave( 120+m, KS, IS, j ) * real( 1 - uni, RP )
          mapf(:,j,2,m) = 1.0_RP
       end do
       do k = 1, KA
          ! the density, RHOT, the references and RT2P uniform in y: no pressure gradient
          state0(k,:,j,1) = ref_dens(k,IS,JS)
          state0(k,:,j,5) = ref_rhot(k,IS,JS)
          ref_dens(k,:,j) = ref_dens(k,IS,JS)
          ref_rhot(k,:,j) = ref_rhot(k,IS,JS)
          ref_pott(k,:,j) = ref_pott(k,IS,JS)
          ref_pres(k,:,j) = ref_pres(k,IS,JS)
          rt2p(k,:,j) = rt2p(k,IS,JS)
       end do
       end do
       state0(:,:,:,2) = 0.0_RP
       state0(:,:,:,3) = state0(:,:,:,1) * U0
       state0(:,:,:,4) = 0.0_RP
       call setup_dyn( 'FVM-HEVE', 'RK4', ftype_='CD4' )
       mf(:,:,:,:) = 0.0_RP
       if ( c == 2 ) then
          do j = 1, JA
          do k = KS, KE
             state0(k,:,j,4) = Y0 / AREAY_XVZ(k,IS,j)
             mf(k,:,j,YDIR) = Y0 / ( CDZ(k) * CDX(IS) )
          end do
          end do
       end if
       state(:,:,:,:) = state0(:,:,:,:)
       ex(:,:,:) = 0.0_RP
       if ( c == 1 ) then
          do j = JS, jeh_
          do k = KS, KE
             ex(k,IS,j) = COEF_CF_V(2,IS,j) * state0(k,IS,j,1) * U0 * U0 * COEF_CF_V(4,IS,j)
          end do
          end do
       else
          do j = JS, JE
          do k = KS, KE
             ex(k,IS,j) = - COEF_CF_U(2,IS,j) * ( Y0 * mapf(IS,j,1,I_UY) / ( CDZ(k) * CDX(IS) ) ) * U0 * COEF_CF_U(4,IS,j)
          end do
          end do
       end if
       call short_step( rk, mf, tf, 0.0_RP )
       call ATMOS_DYN_finalize
       iv = merge( 4, 3, c == 1 )
       chg(:,:,:) = ( rk(:,:,:,iv) - state0(:,:,:,iv) ) / dts
       lab = merge( 'MOMY', 'MOMX', c == 1 )
       if ( c == 1 ) then
          d = gmaxabs( chg(KS:KE,IS:IS,JS:jeh_) - ex(KS:KE,IS:IS,JS:jeh_) )
          scl = gmaxabs( ex(KS:KE,IS:IS,JS:jeh_) )
          cmax = gmaxabs( chg(KS:KE,IS:IS,JS:jeh_) )
       else
          d = gmaxabs( chg(KS:KE,IS:IS,JS:JE) - ex(KS:KE,IS:IS,JS:JE) )
          scl = gmaxabs( ex(KS:KE,IS:IS,JS:JE) )
          cmax = gmaxabs( chg(KS:KE,IS:IS,JS:JE) )
       end if
       if ( uni == 0 ) then
          sclv(c) = scl
          call AssertEqual( 'T38 '//trim(lab)//' the metric term is active', .true., scl > 0.05_DP * cmax .and. scl > 0.0_DP )
       else
          ! the control: zero with m1 uniform, in units of the scale of the varying case
          call AssertEqual( 'T38 control m1 uniform '//trim(lab)//' no metric term', .true., scl == 0.0_DP )
          scl = sclv(c)
       end if
       d = d / ( scl * real( epsilon(1.0_RP), DP ) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,ES10.3,A,ES12.5,A,ES12.5,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T38 ', &
            trim(merge('control m1 uniform ', '                   ', uni == 1))//' ', trim(lab), &
            ': max |change / dt - definition| / (eps * scale) = ', d, ', scale = ', scl, ', largest change = ', cmax, &
            ', tolerance = ', TOL38
       call AssertEqual( 'T38 '//trim(merge('control m1 uniform ', '                   ', uni == 1))//' '//trim(lab)// &
            ' the metric term of the definition', .true., d <= TOL38 )
    end do
    end do
    deallocate( rk, mf, tf, ex, chg )
    call set_fields
  end subroutine test_t38

  !-----------------------------------------------------------------------------
  !> T29: FVM-HEVI-SplitExplicit against FVM-HEVI (double precision) and FVM-HEVE (both precisions) from the same
  !! state: one large EULER step with one short step done by the test (the slow terms at the first stage, then one
  !! fast substep from zero deviations; REF_rhot is RHOT of the stage, so that the pressure is DPRES0, and the
  !! divergence of the fast step is zero), against one short step of the other core with the same time step:
  !! (a) for every type of the fluxes that the halos allow, MOMX and MOMY (the same equations from the same state)
  !! equal within TOL29A (4) times epsilon times the largest momentum; (b) (FVM-HEVI, double precision, CD4) the
  !! differences of DENS, MOMZ and RHOT (the continuity of the split-explicit scheme uses the updated momenta: forward-
  !! backward) are O(dt^2): the ratios of their RMS at T16DT0, T16DT0/2 and T16DT0/2, T16DT0/4 are 4 within W16 and
  !! W16/2, and the differences are beyond 1e5 epsilon times the scale
  subroutine test_t29
    real(RP), parameter :: TOL29A = 4.0_RP
    character(len=12), parameter :: FT(9) = [ character(len=12) :: 'UD1', 'CD2', 'UD3', 'UD3KOREN1993', 'CD4', &
         'UD5', 'CD6', 'UD7', 'CD8' ]
    integer, parameter :: FTH(9) = [ 1, 1, 2, 2, 2, 3, 3, 4, 4 ]
    character(len=8), parameter :: OTHER(2) = [ 'FVM-HEVI', 'FVM-HEVE' ]
    real(RP), allocatable :: rs(:,:,:,:), ro(:,:,:,:)
    real(DP) :: d, scl, rms(3,3), rat1, rat2
    ! the expected ratios: DENS and RHOT O(dt^2), MOMZ O(dt^3) (its equation is the same in the two cores; it differs
    ! only through the buoyancy of the densities, O(dt^2), times dt)
    real(DP), parameter :: rex(3) = [ 4.0_DP, 8.0_DP, 4.0_DP ]
    integer  :: f, o, iv, n, rng(6)
    integer  :: ivar ! the variable of iv: DENS, MOMZ, RHOT
    allocate( rs(KA,IA,JA,5), ro(KA,IA,JA,5) )
    do o = 1, 2
       if ( o == 1 .and. RP /= DP ) cycle
       do f = 1, 9
          if ( FTH(f) > min( IHALO, JHALO ) ) cycle
          if ( PRC_TwoD .and. FTH(f) > JHALO ) cycle
          call t29_pair( trim(OTHER(o)), trim(FT(f)), dts, rs, ro )
          do iv = 3, 4
             if ( iv == 3 .and. PRC_TwoD ) cycle
             call se_range( 4, iv, rng )
             scl = gmaxabs( state0(KS:KE,IS:IE,JS:JE,iv) )
             d = se_gdiff( rs(:,:,:,iv), ro(:,:,:,iv), rng ) / ( scl * real( epsilon(1.0_RP), DP ) )
             if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,1x,A,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: T29(a) ', &
                  trim(OTHER(o)), trim(FT(f)), trim(se_fname(iv)), ': max |SE - other| / (eps * scale) = ', d, &
                  ', tolerance = ', TOL29A
             call AssertEqual( 'T29(a) '//trim(OTHER(o))//' '//trim(FT(f))//' '//trim(se_fname(iv)), .true., &
                  d <= real( TOL29A, DP ) )
          end do
       end do
    end do
    ! (b) O(dt^2) against FVM-HEVI (CD4)
    if ( RP == DP .and. KMAX >= 3 ) then
       do n = 1, 3
          call t29_pair( 'FVM-HEVI', 'CD4', T16DT0 / 2.0_RP**(n-1), rs, ro )
          do iv = 1, 3
             ! the index in a variable: gfortran 15.2 with bounds checking rejects the merge as a section subscript (#4050)
             ivar = merge( 1, merge( 2, 5, iv == 2 ), iv == 1 )
             call se_range( 4, ivar, rng )
             rms(iv,n) = t29_rms( rs(:,:,:,ivar), ro(:,:,:,ivar), rng )
          end do
       end do
       do iv = 1, 3
          ivar = merge( 1, merge( 2, 5, iv == 2 ), iv == 1 )
          rat1 = rms(iv,1) / rms(iv,2)
          rat2 = rms(iv,2) / rms(iv,3)
          scl = gmaxabs( state0(KS:KE,IS:IE,JS:JE,ivar) )
          if ( iv == 2 ) scl = 10.0_DP * gmaxabs( state0(KS:KE,IS:IE,JS:JE,1) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,F8.4,A,F8.4,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: T29(b) ', &
               trim(se_fname(ivar)), ': RMS ratios ', rat1, ', ', rat2, &
               ', RMS at T16DT0 / (eps * scale) = ', rms(iv,1) / ( scl * real( epsilon(1.0_RP), DP ) )
          call AssertEqual( 'T29(b) '//trim(se_fname(ivar))//' ratio 1', .true., &
               abs( rat1 - rex(iv) ) <= W16 * rex(iv) / 4.0_DP )
          call AssertEqual( 'T29(b) '//trim(se_fname(ivar))//' ratio 2', .true., &
               abs( rat2 - rex(iv) ) <= 0.5_DP * W16 * rex(iv) / 4.0_DP )
          call AssertEqual( 'T29(b) '//trim(se_fname(ivar))//' beyond rounding', &
               .true., rms(iv,1) > 1.0E5_DP * scl * real( epsilon(1.0_RP), DP ) )
       end do
    end if
    deallocate( rs, ro )
    call set_fields
  end subroutine test_t29

  !> T29: the RMS over all the processes of a - b on the points rng
  real(DP) function t29_rms( a, b, rng )
    use mpi, only: MPI_SUM
    real(RP), intent(in) :: a(KA,IA,JA), b(KA,IA,JA)
    integer,  intent(in) :: rng(6)
    real(DP) :: sb(2), rb(2)
    integer  :: ierr
    sb(1) = sum( ( real( a(rng(1):rng(2),rng(3):rng(4),rng(5):rng(6)), DP ) &
                 - real( b(rng(1):rng(2),rng(3):rng(4),rng(5):rng(6)), DP ) )**2 )
    sb(2) = real( size( a(rng(1):rng(2),rng(3):rng(4),rng(5):rng(6)) ), DP )
    call MPI_Allreduce( sb, rb, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
    t29_rms = sqrt( rb(1) / rb(2) )
  end function t29_rms

  !> T29: the split-explicit step (rs) and one short step of the other core (ro) with the flux type ftype and the time
  !! step dt from the fields of set_fields (the stage is the time n; REF_rhot = RHOT; no divergence of the fast step)
  subroutine t29_pair( other, ftype, dt, rs, ro )
    character(len=*), intent(in)  :: other, ftype
    real(RP),         intent(in)  :: dt
    real(RP),         intent(out) :: rs(KA,IA,JA,5), ro(KA,IA,JA,5)
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:), tse(:,:,:,:), dev(:,:,:,:), mfs(:,:,:,:), dz(:,:,:)
    allocate( mf(KA,IA,JA,3), tf(KA,IA,JA,3), tse(KA,IA,JA,5), dev(KA,IA,JA,5), mfs(KA,IA,JA,3), dz(KA,IA,JA) )
    call set_fields
    state(:,:,:,:) = state0(:,:,:,:)
    ref_rhot(:,:,:) = state(:,:,:,5)
    ! no divergence damping (its terms are divided by the time step: O(1) terms in the implicit solvers, T16)
    ddiv(:,:,:) = 0.0_RP
    ! the split-explicit step: the slow terms with the time step of the stage dt, then one fast substep
    call setup_dyn( 'FVM-HEVI-SplitExplicit', 'EULER', ftype_=ftype )
    mf(:,:,:,:) = mflx_init(:,:,:,:)
    tse(:,:,:,:) = 0.0_RP
    call se_slow( .true., mf, tf, tse )
    dev(:,:,:,:) = 0.0_RP
    mfs(:,:,:,:) = 0.0_RP
    dz(:,:,:) = 0.0_RP
    call se_fast( dev, mfs, tf, state0(:,:,:,1), state0(:,:,:,5), tse, tend_s, dt, cd_ = 0.0_RP )
    rs(:,:,:,:) = state0(:,:,:,:) + dev(:,:,:,:)
    call ATMOS_DYN_finalize
    ! the other core
    call setup_dyn( other, 'RK4', ftype_=ftype )
    mf(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( ro, mf, tf, divdmp_coef, dt_=dt )
    call ATMOS_DYN_finalize
    deallocate( mf, tf, tse, dev, mfs, dz )
  end subroutine t29_pair

  !-----------------------------------------------------------------------------
  !> HIVI: the statistics of the linear solver of FVM-HIVI of the last setup: st(1) the number of the calls, st(2) the
  !! number of the iterations of the last call, st(3) its true relative residual, st(4) its precision floor rho, st(5)
  !! the number of the solutions accepted with a warning
  subroutine hivi_solve_stats( st )
    use iso_fortran_env, only: int64
    real(DP), intent(out) :: st(5)
    integer(int64) :: ncall, ntot
    integer  :: nmax, nwarn, niter
    real(DP) :: tres, rho
    call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall, ntot, nmax, nwarn, niter_last=niter, tres_last=tres, &
         rho_last=rho )
    st(1) = real( ncall, DP )
    st(2) = real( niter, DP )
    st(3) = tres
    st(4) = rho
    st(5) = real( nwarn, DP )
  end subroutine hivi_solve_stats

  !> HIVI: the silent bound of the verdict of the linear solver for the floor rho and the tolerance eps
  real(DP) function hv_silent( rho, eps )
    real(DP), intent(in) :: rho, eps
    hv_silent = max( HV_ACCEPT * eps, min( HV_C * rho, HV_RHO_CAP ) )
  end function hv_silent

  !> HIVI: EPSILON of the linear solver of the setups between hv_conf_push and hv_conf_pop: a copy of the configuration
  !! file (per process) with the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HIVI appended is read in its place
  subroutine hv_conf_push( eps, fid, saved )
    real(RP), intent(in)  :: eps
    integer,  intent(out) :: fid, saved
    character(len=H_LONG) :: line, tmp
    integer :: ios
    write(tmp,'(A,I0,A)') 'test_hivi_eps_', PRC_myrank, '.conf'
    open( newunit=fid, file=trim(tmp), status='replace', form='formatted', action='readwrite' )
    rewind( IO_FID_CONF )
    do
       read(IO_FID_CONF,'(A)',iostat=ios) line
       if ( ios /= 0 ) exit
       write(fid,'(A)') trim(line)
    end do
    rewind( IO_FID_CONF )
    write(fid,'(A)') '&PARAM_ATMOS_DYN_TSTEP_FVM_HIVI'
    write(fid,'(A,ES24.16E3,A)') ' EPSILON = ', eps, ','
    write(fid,'(A)') '/'
    saved = IO_FID_CONF
    IO_FID_CONF = fid
  end subroutine hv_conf_push
  subroutine hv_conf_pop( fid, saved )
    integer, intent(in) :: fid, saved
    IO_FID_CONF = saved
    close( fid, status='delete' )
  end subroutine hv_conf_pop

  !> HIVI: the vertical grid of the case r: the cases H1b (r = 2-5) have a stretched grid with a thin lowest layer
  !! (the faces at 20, 60, 140, 300, 620 m, then 500 m cells; (cs dt / dz)^2 is about 3E2, 3E3 and 1E4 at the lowest
  !! level at dt = 1, 3 and 6 s), the others the uniform grid of 500 m of the program
  subroutine hv_grid( r )
    integer, intent(in) :: r
    real(RP) :: fz(KMAX)
    integer  :: k
    if ( r >= 2 .and. r <= 5 ) then
       call t12_require( KMAX >= 6, 'the stretched grid of H1b needs KMAX >= 6' )
       fz(1:5) = [ 20.0_RP, 60.0_RP, 140.0_RP, 300.0_RP, 620.0_RP ]
       do k = 6, KMAX
          fz(k) = fz(k-1) + 500.0_RP
       end do
       call ATMOS_GRID_CARTESC_generate( DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP, FZ=fz, FZ_MAX=KMAX )
    else
       call ATMOS_GRID_CARTESC_generate( DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP )
    end if
  end subroutine hv_grid

  !> HIVI: the time step of the case r
  real(RP) function hv_dt( r )
    integer, intent(in) :: r
    real(RP), parameter :: DT(HVNC+1) = [ dts, 1.0_RP, 3.0_RP, 6.0_RP, 1.0_RP, dts, dts ]
    hv_dt = DT(r)
  end function hv_dt

  !> HIVI: the inputs of the case r (exactly representable, as T12; the grid of hv_grid must be set):
  !! r = 1 (H1): one direct call of the short step from the rest state at the stage (R1 of T12): the momenta of the
  !!             stage are zero, those of the time n are not, and the state of the time n differs from the stage in
  !!             all the variables; the full metric, map factors, num_diff of all the variables (that of the density
  !!             times 4, RHOT 8, the momenta 32, for the margins of their controls), the divergence
  !!             damping, the Rayleigh damping, the Coriolis force, the held mass fluxes and the tendencies.
  !! r = 2-4 (H1b): H1 without the metric (GSQRT = 1, J13G = J23G = 0) on the stretched grid, at dt = 1, 3 and 6 s.
  !! r = 5 (H1b): H1b at dt = 1 s with a uniform reference state (REF_dens = 1.25, REF_pott = 300 K): DPRES0 and the
  !!             deviation of the density have a large offset.
  !! r = 6 (H2): ATMOS_DYN with the Euler time integrators and one short step at rest at the time n (R2 of T12), the
  !!             numerical filter, the offsets of the lateral mass flux, QV and the tendencies of all the variables.
  subroutine hv_fields( r )
    integer, intent(in) :: r
    real(RP), parameter :: E10 = 0.0009765625_RP, E13 = 0.0001220703125_RP, E16 = 0.0000152587890625_RP
    integer :: k, i, j
    if ( r == HV_H3 ) then
       call hv_fields_live( r )
       return
    end if
    select case ( r )
    case ( 1:5 )
       call set_fields_t12( 1 )
       if ( r == 1 ) then
          ! num_diff enlarged (powers of two), so that the controls of num_diff (times 1 + 2^-20) move their fields
          ! by 10 or more times the tolerance of the tight record
          num_diff(:,:,:,I_DENS,:) = num_diff(:,:,:,I_DENS,:) * 4.0_RP
          num_diff(:,:,:,I_RHOT,:) = num_diff(:,:,:,I_RHOT,:) * 8.0_RP
          num_diff(:,:,:,I_MOMZ:I_MOMY,:) = num_diff(:,:,:,I_MOMZ:I_MOMY,:) * 32.0_RP
       end if
       if ( r >= 2 ) then
          gsqrt(:,:,:,:) = 1.0_RP
          j13g(:,:,:,:)  = 0.0_RP
          j23g(:,:,:,:)  = 0.0_RP
       end if
       if ( r == 5 ) then
          ref_dens(:,:,:) = 1.25_RP
          ref_pott(:,:,:) = 300.0_RP
          ref_rhot(:,:,:) = 375.0_RP
          ref_pres(:,:,:) = anint( P00 * ( Rdry * 375.0_RP / P00 )**( CPdry / CVdry ) * 16.0_RP ) / 16.0_RP
          do j = 1, JA
          do i = 1, IA
             do k = 1, KA
                dpres0(k,i,j) = rt2p(k,i,j) * ( state_init(k,i,j,5) - ref_rhot(k,i,j) )
             end do
             dpres0(KS-1,i,j) = dpres0(KS+1,i,j) + 6.0_RP + hw(18,KS,i,j)
             dpres0(KE+1,i,j) = dpres0(KE-1,i,j) - 5.0_RP + hw(19,KE,i,j)
          end do
          end do
       end if
    case ( 6 )
       call set_fields_t12( 2 )
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          tend(k,i,j,1) = E16 * hw(111,k,i,j)
          tend(k,i,j,2) = E13 * hw(112,k,i,j)
          tend(k,i,j,4) = E10 * hw(113,k,i,j)
       end do
       end do
       end do
    end select
    hv_s0(:,:,:,:) = state0(:,:,:,:)
    if ( r == 6 ) hv_s0(:,:,:,:) = state_init(:,:,:,:)
  end subroutine hv_fields

  !> HIVI: the inputs of the case r = 7 (H3) on the fields of set_fields: a shear flow:
  !! u(z), v(z), D(z) and Theta(x,y,z) at the stage and the time n (the time n differs by 0.1 %), w = 0, flat
  !! (GSQRT = 1, J13G = J23G = 0), map factors 1, the Coriolis force (on MOMX by v and on MOMY by u), no numerical
  !! diffusion of the density, the held mass fluxes those of the momenta. The fluxes of the momenta and of the mass do
  !! not vary horizontally, so that the advection of the momenta is zero (with u(y,z) and v(x,z) the present and the
  !! new form differed by their discretizations; H3 was compared with the present form when it was written)
  subroutine hv_fields_live( r )
    integer, intent(in) :: r
    real(RP) :: rho, sh, sv
    integer  :: k, i, j, n
    call set_fields
    select case ( r )
    case ( 7 )
       gsqrt(:,:,:,:) = 1.0_RP
       j13g(:,:,:,:)  = 0.0_RP
       j23g(:,:,:,:)  = 0.0_RP
       mapf(:,:,:,:)  = 1.0_RP
       num_diff(:,:,:,I_DENS,:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          sh = sin( 0.37_RP * real(k,RP) )
          sv = sin( 0.23_RP * real(k,RP) + 1.0_RP )
          rho = ref_dens(k,i,j) * ( 1.0_RP + 0.01_RP * sh )
          state_init(k,i,j,1) = rho
          state_init(k,i,j,2) = 0.0_RP
          state_init(k,i,j,3) = rho * ( 10.0_RP + 2.0_RP * sh )
          state_init(k,i,j,4) = rho * ( 5.0_RP + 1.5_RP * sv )
          state_init(k,i,j,5) = rho * ref_pott(k,i,j) * ( 1.0_RP + 0.003_RP * wave(5,k,i,j) )
          do n = 1, 5
             state0(k,i,j,n) = state_init(k,i,j,n) + 0.001_RP * abs(state_init(k,i,j,n)) * wave(5+n,k,i,j)
          end do
       end do
       end do
       end do
       state0(1:KS-1,:,:,2) = 0.0_RP
       state0(KE:KA ,:,:,2) = 0.0_RP
       state(:,:,:,:) = state_init(:,:,:,:)
       mflx_init(:,:,:,XDIR) = state(:,:,:,3)
       mflx_init(:,:,:,YDIR) = state(:,:,:,4)
       mflx_init(:,:,:,ZDIR) = 0.0_RP
    end select
    hv_s0(:,:,:,:) = state0(:,:,:,:)
    if ( r == 6 ) hv_s0(:,:,:,:) = state_init(:,:,:,:)
  end subroutine hv_fields_live

  !> HIVI: the code of the field f of the case r (0 if none): as se_code, 1-5 DENS, MOMZ, MOMX, MOMY, RHOT (the
  !! increments from the state at the beginning of the step), 6 QV, 7-9 the mass fluxes (z, x, y), 10-12 the fluxes of
  !! RHOT (values); no fluxes in x in 2-D
  integer function hv_code( r, f )
    integer, intent(in) :: r, f
    integer, parameter :: C1(11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ], C1TWOD(9) = [ 1, 2, 3, 4, 5, 7, 9, 10, 12 ]
    integer, parameter :: C6(6) = [ 1, 2, 3, 4, 5, 6 ]
    hv_code = 0
    if ( r == 6 ) then
       if ( f <= size(C6) ) hv_code = C6(f)
    else if ( PRC_TwoD ) then
       if ( f <= size(C1TWOD) ) hv_code = C1TWOD(f)
    else
       if ( f <= size(C1) ) hv_code = C1(f)
    end if
  end function hv_code

  !> HIVI: the number of the fields of the case r
  integer function hv_nf( r )
    integer, intent(in) :: r
    integer :: f
    hv_nf = 0
    do f = 1, HVNF
       if ( hv_code(r,f) > 0 ) hv_nf = f
    end do
  end function hv_nf

  !> HIVI: the name of the case r
  character(len=5) function hv_cname( r )
    integer, intent(in) :: r
    character(len=5), parameter :: CN(HVNC+1) = [ 'H1   ', 'H1b1 ', 'H1b3 ', 'H1b6 ', 'H1bo ', 'H2   ', 'H3   ' ]
    hv_cname = CN(r)
  end function hv_cname

  !> HIVI: the points of the field of the code c that are compared: the cells KS to KE (MOMZ and the vertical fluxes
  !! KS to KE-1) of the inner columns; MOMX from IS (the held face IE included: unchanged), the mass flux and the flux
  !! of RHOT in x from IS-1 (the held face at the western boundary: given), y likewise
  subroutine hv_range( c, rng )
    integer, intent(in)  :: c
    integer, intent(out) :: rng(6)
    rng(:) = [ KS, KE, IS, IE, JS, JE ]
    select case ( c )
    case ( 2, 7, 10 )
       rng(2) = KE - 1
    case ( 8, 11 )
       rng(3) = IS - 1
    case ( 9, 12 )
       rng(5) = JS - 1
    end select
  end subroutine hv_range

  !> HIVI: the fixed scales of the fields of the case r (as T12): max|DENS|, max|RHOT|, max|QV| of the state at the
  !! beginning of the step, 10 m/s times them for the momenta, the mass fluxes and the fluxes of RHOT
  subroutine hv_scales( r, scl )
    integer,  intent(in)  :: r
    real(DP), intent(out) :: scl(:)
    real(DP) :: sd, sr, sq
    integer  :: f
    sd = gmaxabs( hv_s0(KS:KE,IS:IE,JS:JE,1) )
    sr = gmaxabs( hv_s0(KS:KE,IS:IE,JS:JE,5) )
    sq = gmaxabs( q_init(KS:KE,IS:IE,JS:JE,I_QV) )
    scl(:) = 1.0_DP
    do f = 1, hv_nf(r)
       select case ( hv_code(r,f) )
       case ( 1 )
          scl(f) = sd
       case ( 2:4, 7:9 )
          scl(f) = 10.0_DP * sd
       case ( 5 )
          scl(f) = sr
       case ( 6 )
          scl(f) = sq
       case ( 10:12 )
          scl(f) = 10.0_DP * sr
       end select
    end do
  end subroutine hv_scales

  !> HIVI: the checksums of the inputs of the case (those of T12 and the vertical grid)
  subroutine hv_checksums( cx, cp )
    use iso_fortran_env, only: int64
    integer(int64), intent(out) :: cx(HVNIN), cp(HVNIN)
    call t12_checksums( cx(1:T12NIN), cp(1:T12NIN) )
    call t12_csum( CDZ, size(CDZ), cx(T12NIN+1), cp(T12NIN+1) )
    call t12_csum( FDZ, size(FDZ), cx(T12NIN+2), cp(T12NIN+2) )
  end subroutine hv_checksums

  !> HIVI: the sums of the inputs of the case (those of hv_checksums, in their order): cs(1,m) the sum of |x|, cs(2,m)
  !! the sum of x times 1 + mod(n-1,97)/97 (n the position of x in the array)
  subroutine hv_insums( cs )
    real(DP), intent(out) :: cs(2,HVNIN)
    call hv_asum( state_init, size(state_init), cs(:, 1) )
    call hv_asum( state0,     size(state0),     cs(:, 2) )
    call hv_asum( state,      size(state),      cs(:, 3) )
    call hv_asum( tend_s,     size(tend_s),     cs(:, 4) )
    call hv_asum( q_init,     size(q_init),     cs(:, 5) )
    call hv_asum( tend,       size(tend),       cs(:, 6) )
    call hv_asum( dpres0,     size(dpres0),     cs(:, 7) )
    call hv_asum( rt2p,       size(rt2p),       cs(:, 8) )
    call hv_asum( ref_dens,   size(ref_dens),   cs(:, 9) )
    call hv_asum( ref_rhot,   size(ref_rhot),   cs(:,10) )
    call hv_asum( ref_pott,   size(ref_pott),   cs(:,11) )
    call hv_asum( ref_pres,   size(ref_pres),   cs(:,12) )
    call hv_asum( ref_qv,     size(ref_qv),     cs(:,13) )
    call hv_asum( num_diff,   size(num_diff),   cs(:,14) )
    call hv_asum( ddiv,       size(ddiv),       cs(:,15) )
    call hv_asum( phi,        size(phi),        cs(:,16) )
    call hv_asum( gsqrt,      size(gsqrt),      cs(:,17) )
    call hv_asum( j13g,       size(j13g),       cs(:,18) )
    call hv_asum( j23g,       size(j23g),       cs(:,19) )
    call hv_asum( mapf,       size(mapf),       cs(:,20) )
    call hv_asum( coriolis,   size(coriolis),   cs(:,21) )
    call hv_asum( mflx_init,  size(mflx_init),  cs(:,22) )
    call hv_asum( offset_x,   size(offset_x),   cs(:,23) )
    call hv_asum( offset_y,   size(offset_y),   cs(:,24) )
    call hv_asum( wdamp_coef, size(wdamp_coef), cs(:,25) )
    call hv_asum( CDZ,        size(CDZ),        cs(:,T12NIN+1) )
    call hv_asum( FDZ,        size(FDZ),        cs(:,T12NIN+2) )
  end subroutine hv_insums

  !> HIVI: the sums of hv_insums of an array
  subroutine hv_asum( a, n, cs )
    integer,  intent(in)  :: n
    real(RP), intent(in)  :: a(n)
    real(DP), intent(out) :: cs(2)
    integer :: m
    cs(:) = 0.0_DP
    do m = 1, n
       cs(1) = cs(1) + abs( real( a(m), DP ) )
       cs(2) = cs(2) + real( a(m), DP ) * ( 1.0_DP + real( mod( m-1, 97 ), DP ) / 97.0_DP )
    end do
  end subroutine hv_asum

  !> HIVI: the name of the input m
  character(len=10) function hv_inname( m )
    integer, intent(in) :: m
    if ( m <= T12NIN ) then
       hv_inname = T12IN(m)
    else if ( m == T12NIN + 1 ) then
       hv_inname = 'cdz'
    else
       hv_inname = 'fdz'
    end if
  end function hv_inname

  !> HIVI: run the case r with FVM-HIVI and the control ctl (0: none; otherwise an input times 1 + 2^-20, hv_ctl), with EPSILON of the linear solver eps
  !! (the default if eps <= 0). out: the fields of the case (hv_code) on all the points; st: the statistics of the
  !! solver after the run (hivi_solve_stats; one call of the solver)
  subroutine hv_run( r, ctl, eps, out, st )
    integer,          intent(in)  :: r, ctl
    real(RP),         intent(in)  :: eps
    real(RP),         intent(out) :: out(KA,IA,JA,HVNF)
    real(DP),         intent(out) :: st(5)
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), res(:,:,:,:), resq(:,:,:,:)
    real(RP), allocatable :: wsave(:), tsave(:,:,:)
    real(RP) :: f2, dt, dtl6
    integer  :: f, c, fid, saved
    out(:,:,:,:) = 0.0_RP
    f2 = 1.0_RP + 2.0_RP**(-20)
    call hv_grid( r )
    call hv_fields( r )
    dt = hv_dt( r )
    dtl6 = dts
    select case ( r * 100 + ctl )
    case ( 101, 201, 301, 401, 501 )
       dt = dt * f2
    case ( 601 )
       dt = dt * f2
       dtl6 = dtl6 * f2
    case ( 102 )
       rt2p(:,:,:) = rt2p(:,:,:) * f2
    case ( 103 )
       phi(KS-1,:,:) = phi(KS-1,:,:) * f2
       phi(KE+1,:,:) = phi(KE+1,:,:) * f2
    case ( 104 )
       wdamp_coef(:) = wdamp_coef(:) * f2
    case ( 105 )
       ddiv(:,:,:) = ddiv(:,:,:) * f2
    case ( 106 )
       ref_dens(:,:,:) = ref_dens(:,:,:) * f2
    case ( 107 )
       mflx_init(:,:,:,:) = mflx_init(:,:,:,:) * f2
    case ( 108 )
       num_diff(:,:,:,I_DENS,:) = num_diff(:,:,:,I_DENS,:) * f2
    case ( 109 )
       num_diff(:,:,:,I_RHOT,:) = num_diff(:,:,:,I_RHOT,:) * f2
    case ( 110 )
       num_diff(:,:,:,I_MOMZ,:) = num_diff(:,:,:,I_MOMZ,:) * f2
    case ( 111 )
       num_diff(:,:,:,I_MOMX,:) = num_diff(:,:,:,I_MOMX,:) * f2
    case ( 112 )
       num_diff(:,:,:,I_MOMY,:) = num_diff(:,:,:,I_MOMY,:) * f2
    case ( 113 )
       tend_s(:,:,:,5) = tend_s(:,:,:,5) * f2
    case ( 114 )
       state0(:,:,:,3:4) = state0(:,:,:,3:4) * f2
    case ( 115 )
       state0(:,:,:,1) = state0(:,:,:,1) * f2
    case ( 116 )
       state0(:,:,:,5) = state0(:,:,:,5) * f2
    case ( 602 )
       tend(:,:,:,5) = tend(:,:,:,5) * f2
    case ( 701 )
       coriolis(:,:) = coriolis(:,:) * f2
    case ( 702 )
       state(:,:,:,3) = state(:,:,:,3) * f2
    case ( 703 )
       state(:,:,:,4) = state(:,:,:,4) * f2
    case ( 704 )
       state0(:,:,:,3) = state0(:,:,:,3) * f2
    case ( 705 )
       state0(:,:,:,4) = state0(:,:,:,4) * f2
    case ( 706 )
       state(:,:,:,5) = state(:,:,:,5) * f2
    end select
    if ( eps > 0.0_RP ) call hv_conf_push( eps, fid, saved )
    if ( r /= 6 ) then
       allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3) )
       call setup_dyn( 'FVM-HIVI', 'RK4', ftype_='CD4' )
       mflx(:,:,:,:) = mflx_init(:,:,:,:)
       ! the records of H1 and H1b were written with the Rayleigh damping of MOMZ of the time n (issue #4112; H3 has
       ! no MOMZ): after the control, so that that of wdamp_coef scales the damping given as the tendency
       allocate( wsave(KA), tsave(KA,IA,JA) )
       call old_wdamp_push( wsave, tsave )
       call short_step( rk, mflx, tflx, divdmp_coef, dt_=dt )
       call old_wdamp_pop( wsave, tsave )
       deallocate( wsave, tsave )
       call hivi_solve_stats( st )
       call ATMOS_DYN_finalize
       do f = 1, hv_nf(r)
          c = hv_code(r,f)
          select case ( c )
          case ( 1:5 )
             out(:,:,:,f) = rk(:,:,:,c) - hv_s0(:,:,:,c)
          case ( 7:9 )
             out(:,:,:,f) = mflx(:,:,:,c-6)
          case ( 10:12 )
             out(:,:,:,f) = tflx(:,:,:,c-9)
          end select
       end do
       deallocate( rk, mflx, tflx )
    else
       allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
       ! the Euler time integrators with one short step
       ! (the records of develop: without the pressure change by the tendencies of the tracers, issue #4111)
       call run_dyn( 'FVM-HIVI', 'EULER', res, resq, dtl_=dtl6, dts_=dt, ftype_='CD4', comp_=.true. )
       call hivi_solve_stats( st )
       do f = 1, 5
          out(:,:,:,f) = res(:,:,:,f) - hv_s0(:,:,:,f)
       end do
       out(:,:,:,6) = resq(:,:,:,I_QV) - q_init(:,:,:,I_QV)
       deallocate( res, resq )
    end if
    if ( eps > 0.0_RP ) call hv_conf_pop( fid, saved )
    if ( r >= 2 .and. r <= 5 ) call hv_grid( 0 )
    call t12_require( nint(st(1)) == 1, 'HIVI: one call of the linear solver in the case '//trim(hv_cname(r)) )
  end subroutine hv_run

  !> HIVI: the controls of the case r: the fields that the control ctl must move beyond the tolerance (codes; 0 for
  !! none) and those that must not change at all (bitwise against the run without the control in the same binary;
  !! same: 0 for none); nctl: the number of the controls of the case
  subroutine hv_ctl( r, ctl, label, codes, same, nctl )
    integer,          intent(in)  :: r, ctl
    character(len=*), intent(out) :: label
    integer,          intent(out) :: codes(12), same(12)
    integer,          intent(out) :: nctl
    integer :: c, c2
    codes(:) = 0
    same(:) = 0
    label = ''
    select case ( r )
    case ( 1 )
       nctl = 16
       select case ( ctl )
       case ( 1 )
          label = 'dt'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 2 )
          label = 'RT2P'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 3 )
          label = 'PHI(KS-1,KE+1)'
          codes(1:2) = [ 3, 4 ]
       case ( 4 )
          label = 'wdamp_coef'
          codes(1) = 2
       case ( 5 )
          label = 'DDIV'
          codes(1:3) = [ 2, 3, 4 ]
       case ( 6 )
          label = 'REF_dens'
          codes(1) = 2
       case ( 7 )
          label = 'held mass fluxes'
          codes(1:2) = [ 1, 5 ]
       case ( 8 )
          label = 'num_diff(DENS)'
          codes(1:2) = [ 1, 5 ]
       case ( 9 )
          label = 'num_diff(RHOT)'
          codes(1:2) = [ 1, 5 ]
       case ( 10 )
          label = 'num_diff(MOMZ)'
          codes(1) = 2
       case ( 11 )
          label = 'num_diff(MOMX)'
          codes(1) = 3
       case ( 12 )
          label = 'num_diff(MOMY)'
          codes(1) = 4
       case ( 13 )
          label = 'heating'
          codes(1:2) = [ 1, 5 ]
       case ( 14 )
          ! the horizontal momenta of the time n: the base state of the mass flux of the implicit level (issue #3904)
          label = 'MOMX0,MOMY0'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 15 )
          ! the density of the time n enters the update and the entropy correction of the mass flux, which is zero at
          ! rest at the stage
          label = 'DENS0'
          codes(1) = 1
          same(1:10) = [ 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 16 )
          ! Theta of the time n: the base state of the pressure of the implicit level (issue #3904)
          label = 'RHOT0'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       end select
       ! in 2-D MOMX has no pressure gradient and no divergence damping: it does not depend on the solver
       if ( PRC_TwoD .and. ( ctl == 2 .or. ctl == 3 .or. ctl == 5 .or. ctl == 16 ) ) where ( codes == 3 ) codes = 0
    case ( 2:5 )
       nctl = 1
       label = 'dt'
       codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
    case ( 6 )
       nctl = 2
       select case ( ctl )
       case ( 1 )
          label = 'dt'
          codes(1:6) = [ 1, 2, 3, 4, 5, 6 ]
       case ( 2 )
          label = 'heating'
          codes(1:2) = [ 1, 5 ]
       end select
    case ( HV_H3 )
       ! the fields moved by 10 or more times the tolerance of the tight record (measured: the Coriolis parameter moves
       ! MOMZ and the vertical fluxes by 0.8 times it in 3-D and 2.4 to 4.5 times in 2-D, not named), except the control
       ! MOMX in 2-D, which moves them as the Coriolis parameter does: 2.4 to 4.5 times it since the re-freeze of issue
       ! #3904 (K of the vertical fields of the record larger)
       nctl = 6
       select case ( ctl )
       case ( 1 )
          label = 'Coriolis'
          codes(1:8) = [ 1, 3, 4, 5, 8, 9, 11, 12 ]
       case ( 2 )
          label = 'MOMX'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 3 )
          label = 'MOMY'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 4 )
          ! the momenta of the time n: the base state of the mass flux of the implicit level (issue #3904); in 2-D
          ! MOMX0 enters the update of MOMX only
          label = 'MOMX0'
          if ( PRC_TwoD ) then
             codes(1) = 3
             same(1:10) = [ 1, 2, 4, 5, 7, 8, 9, 10, 11, 12 ]
          else
             codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
          end if
       case ( 5 )
          label = 'MOMY0'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       case ( 6 )
          label = 'RHOT'
          codes(1:11) = [ 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12 ]
       end select
       ! in 2-D MOMX has no pressure gradient: only the Coriolis force (by v) and MOMX0 move it
       if ( PRC_TwoD .and. ( ctl == 2 .or. ctl == 5 .or. ctl == 6 ) ) where ( codes == 3 ) codes = 0
    case default
       nctl = 0
    end select
    ! the fields that the case does not have (the fluxes in x in 2-D)
    do c = 1, 12
       if ( codes(c) > 0 ) then
          if ( .not. any( [ ( hv_code(r,c2), c2 = 1, HVNF ) ] == codes(c) ) ) codes(c) = 0
       end if
       if ( same(c) > 0 ) then
          if ( .not. any( [ ( hv_code(r,c2), c2 = 1, HVNF ) ] == same(c) ) ) same(c) = 0
       end if
    end do
  end subroutine hv_ctl

  !> HIVI: the largest absolute value of the field f of the record ref of the case r on its points
  real(DP) function hv_inc( r, f, ref, rngs )
    integer,  intent(in) :: r, f
    real(DP), intent(in) :: ref(:,:,:,:,:)
    integer,  intent(in) :: rngs(:,:,:)
    integer :: k, i, j
    hv_inc = 0.0_DP
    do j = rngs(5,f,r), rngs(6,f,r)
    do i = rngs(3,f,r), rngs(4,f,r)
    do k = rngs(1,f,r), rngs(2,f,r)
       hv_inc = max( hv_inc, abs( ref(k,i,j,f,r) ) )
    end do
    end do
    end do
  end function hv_inc

  !> HIVI: the largest difference of the field f of out from b (a run, DP) on the stored points of the case r
  !! (NaN-proof: a non-finite value gives huge)
  real(DP) function hv_diff( r, f, out, b, rngs )
    integer,  intent(in) :: r, f
    real(RP), intent(in) :: out(:,:,:,:)
    real(DP), intent(in) :: b(:,:,:,:)
    integer,  intent(in) :: rngs(:,:,:)
    real(DP) :: d
    integer :: k, i, j
    hv_diff = 0.0_DP
    do j = rngs(5,f,r), rngs(6,f,r)
    do i = rngs(3,f,r), rngs(4,f,r)
    do k = rngs(1,f,r), rngs(2,f,r)
       d = abs( real( out(k,i,j,f), DP ) - b(k,i,j,f) )
       if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
       hv_diff = max( hv_diff, d )
    end do
    end do
    end do
  end function hv_diff

  !> HIVI: compare the run out of the case r with b (a record of the file or another run) within the solver
  !! tolerance K tau inc + HV_ROUND epsilon scale of each field (tau = 2 times the true relative residual tres of
  !! the reference side, inc from the default record): every field within it (codes absent) or the fields of codes
  !! beyond it (a control; the others are printed). dmax: the largest ratio difference / tolerance. QV of H2 (ATMOS_DYN)
  !! is not compared with a record (ref_fct_skip); runs_: b is another run, all the fields compared (.false. if not given)
  subroutine hv_compare( r, label, out, b, refd, rngs, scl, kf, tres, dmax, codes, runs_ )
    integer,          intent(in)    :: r
    character(len=*), intent(in)    :: label
    real(RP),         intent(in)    :: out(:,:,:,:)
    real(DP),         intent(in)    :: b(:,:,:,:)
    real(DP),         intent(in)    :: refd(:,:,:,:,:)
    integer,          intent(in)    :: rngs(:,:,:)
    real(DP),         intent(in)    :: scl(:), kf(:)
    real(DP),         intent(in)    :: tres
    real(DP),         intent(inout) :: dmax
    integer,          intent(in), optional :: codes(:)
    logical,          intent(in), optional :: runs_
    real(DP) :: d, tol
    integer  :: f, c
    logical  :: runs
    character(len=H_MID) :: lab
    runs = .false.
    if ( present(runs_) ) runs = runs_
    do f = 1, hv_nf(r)
       c = hv_code(r,f)
       write(lab,'(A,A,1x,A,1x,A)') 'HIVI ', trim(hv_cname(r)), trim(label), trim(se_fname(c))
       ! the limiter of the FCT along the stream was changed by issue #3889 after the references were frozen; it is
       ! checked by T24(c), T40 and T25
       if ( ( .not. runs ) .and. ref_fct_skip( c, r == 6, .false. ) ) then
          call ref_fct_skip_note( lab )
          cycle
       end if
       d = hv_diff( r, f, out, b, rngs )
       tol = kf(f) * 2.0_DP * tres * hv_inc( r, f, refd, rngs ) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scl(f)
       write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
            ': max |diff| / (eps * scale) = ', d / ( scl(f) * real( epsilon(1.0_RP), DP ) ), &
            ', tolerance / (eps * scale) = ', tol / ( scl(f) * real( epsilon(1.0_RP), DP ) ), ', / tolerance = ', d / tol
       if ( present(codes) ) then
          if ( any( codes(:) == c ) ) then
             call AssertEqual( trim(lab)//' differs beyond the tolerance', .true., d > tol )
             dmax = min( dmax, d / tol )
          end if
       else
          call AssertEqual( trim(lab)//' within the tolerance', .true., d <= tol )
          dmax = max( dmax, d / tol )
       end if
    end do
  end subroutine hv_compare

  !> HIVI: the fields of same of the case r of out equal those of b bitwise on the stored points
  subroutine hv_same( r, label, out, b, rngs, same )
    integer,          intent(in) :: r
    character(len=*), intent(in) :: label
    real(RP),         intent(in) :: out(:,:,:,:), b(:,:,:,:)
    integer,          intent(in) :: rngs(:,:,:), same(:)
    real(DP), allocatable :: bd(:,:,:,:)
    integer :: f, c
    allocate( bd(KA,IA,JA,HVNF) )
    bd(:,:,:,:) = real( b(:,:,:,:), DP )
    do f = 1, hv_nf(r)
       c = hv_code(r,f)
       if ( .not. any( same(:) == c ) ) cycle
       call AssertEqual( 'HIVI '//trim(hv_cname(r))//' '//trim(label)//' '//trim(se_fname(c))//' unchanged (bitwise)', &
            .true., hv_diff( r, f, out, bd, rngs ) == 0.0_DP )
    end do
    deallocate( bd )
  end subroutine hv_same

  !> HIVI: read the cases rs of the file fname (fail-closed: the header must match the precision, the grid, the
  !! cases, their fields and the checksums of the inputs, and every case must have both records of the solver and the
  !! factor K of every field). refd, reft: the values of the default and the tight runs, rngs: the points, sd, st: the
  !! statistics (niter, tres, rho, scope as st of hv_run in 2-4 and 6), kf: K. H3 (live inputs): where the checksums
  !! differ, the sums cs of the inputs (hv_insums) must agree with those of the file within HV_INTOL
  subroutine hv_read( fname, rs, cx, cp, cs, refd, reft, rngs, sd, stt, kf )
    use iso_fortran_env, only: int64
    character(len=*), intent(in)    :: fname
    integer,          intent(in)    :: rs(:)
    integer(int64),   intent(in)    :: cx(:,:), cp(:,:)
    real(DP),         intent(in)    :: cs(:,:,:)
    real(DP),         intent(inout) :: refd(:,:,:,:,:), reft(:,:,:,:,:)
    integer,          intent(inout) :: rngs(:,:,:)
    real(DP),         intent(inout) :: sd(:,:), stt(:,:), kf(:,:)
    character(len=1024) :: line
    character(len=H_SHORT) :: key, name, s1, s2, s3, s4
    integer(int64) :: x, p, xk
    integer :: fid, ios, r, f, m, v(3), rng(6), np, k, i, j, n, nit, sc, nr
    logical :: ok, oks
    real(DP) :: csf(2), dcs
    open( newunit=fid, file=trim(fname), form='formatted', status='old', action='read', iostat=ios )
    call t12_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'magic '//HV_MAGIC, trim(fname)//': not a reference file of HIVI (magic)' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1)
    call t12_require( ios == 0 .and. key == 'precision' .and. v(1) == storage_size(1.0_RP), &
         trim(fname)//': the precision differs' )
    call t12_line( fid, fname, line )
    read(line,*,iostat=ios) key, v(1:3)
    call t12_require( ios == 0 .and. key == 'grid' .and. all( v(1:3) == [ KMAX, IMAX, JMAX ] ), &
         trim(fname)//': the grid differs' )
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'commit '//HV_SOURCE, trim(fname)//': not written by the library HV_SOURCE' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'HIVI ', trim(fname), ': ', trim(line)
    call t12_line( fid, fname, line )
    call t12_require( line(1:9) == 'compiler ', trim(fname)//': no compiler' )
    LOG_INFO("test_atmos_dyn_hevi_massflux",*) 'HIVI ', trim(fname), ': ', trim(line)
    do nr = 1, size(rs)
       r = rs(nr)
       call t12_line( fid, fname, line )
       read(line,*,iostat=ios) key, v(1), s1, v(2), s2, v(3)
       call t12_require( ios == 0 .and. key == 'case' .and. v(1) == r .and. s1 == 'nfield' .and. v(2) == hv_nf(r) &
            .and. s2 == 'ninput' .and. v(3) == HVNIN, trim(fname)//': the cases or the fields differ' )
       ok = .true.
       do m = 1, HVNIN
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, s1, p
          if ( ios == 0 ) read(s1,'(Z16)',iostat=ios) x
          call t12_require( ios == 0 .and. key == 'input' .and. name == hv_inname(m), &
               trim(fname)//': the list of the inputs differs' )
          if ( x /= cx(m,r) .or. p /= cp(m,r) ) then
             ok = .false.
             write(*,'(1x,A,A,A,A)') 'test_atmos_dyn_hevi_massflux: HIVI the input differs from that of the reference: ', &
                  trim(hv_cname(r)), ' ', trim(name)
          end if
       end do
       if ( r == HV_H3 ) then
          ! the live inputs: the sums within HV_INTOL where the checksums differ
          oks = .true.
          dcs = 0.0_DP
          do m = 1, HVNIN
             call t12_line( fid, fname, line )
             read(line,*,iostat=ios) key, name, s1, s2
             if ( ios == 0 ) read(s1,'(Z16)',iostat=ios) x
             if ( ios == 0 ) read(s2,'(Z16)',iostat=ios) p
             call t12_require( ios == 0 .and. key == 'inputsum' .and. name == hv_inname(m), &
                  trim(fname)//': the list of the sums of the inputs differs' )
             csf(:) = [ transfer( x, 1.0_DP ), transfer( p, 1.0_DP ) ]
             if ( csf(1) > 0.0_DP ) dcs = max( dcs, maxval( abs( csf(:) - cs(:,m,r) ) ) / csf(1) )
             if ( any( abs( csf(:) - cs(:,m,r) ) > HV_INTOL * csf(1) ) ) then
                oks = .false.
                write(*,'(1x,A,A,A,A,2ES24.16,A,2ES24.16)') 'test_atmos_dyn_hevi_massflux: HIVI the sums of the input ', &
                     'differ from those of the reference: ', trim(hv_cname(r))//' '//trim(name), ': ', cs(:,m,r), &
                     ', reference ', csf(:)
             end if
          end do
          call t12_require( oks, trim(fname)//': the live inputs differ from those of the reference (sums)' )
          if ( .not. ok ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A)') 'test_atmos_dyn_hevi_massflux: HIVI ', &
               trim(hv_cname(r)), ': the live inputs differ from those of the reference at the rounding (sums: ', &
               dcs, ' of the sum of |x|, tolerance ', HV_INTOL, '); compared'
          ok = .true.
       end if
       call t12_require( ok, trim(fname)//': the inputs differ from those of the reference (checksums)' )
       do n = 1, 2
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, s1, nit, s2, s3, sc
          if ( ios == 0 ) read(s2,'(Z16)',iostat=ios) x
          if ( ios == 0 ) read(s3,'(Z16)',iostat=ios) p
          call t12_require( ios == 0 .and. key == 'solve' .and. s1 == merge( 'default', 'tight  ', n == 1 ) .and. &
               ( sc == 0 .or. sc == 1 ), trim(fname)//': no record of the solver' )
          if ( n == 1 ) then
             sd(:,r) = [ 1.0_DP, real( nit, DP ), transfer( x, 1.0_DP ), transfer( p, 1.0_DP ), 0.0_DP, real( sc, DP ) ]
          else
             stt(:,r) = [ 1.0_DP, real( nit, DP ), transfer( x, 1.0_DP ), transfer( p, 1.0_DP ), 0.0_DP, real( sc, DP ) ]
          end if
       end do
       do f = 1, hv_nf(r)
          call t12_line( fid, fname, line )
          read(line,*,iostat=ios) key, name, rng(:), np, s4
          if ( ios == 0 ) read(s4,'(Z16)',iostat=ios) xk
          call t12_require( ios == 0 .and. key == 'field' .and. name == se_fname(hv_code(r,f)) .and. &
               np == ( rng(2) - rng(1) + 1 ) * ( rng(4) - rng(3) + 1 ) * ( rng(6) - rng(5) + 1 ) .and. &
               rng(1) >= 1 .and. rng(2) <= KA .and. rng(3) >= 1 .and. rng(4) <= IA .and. rng(5) >= 1 .and. &
               rng(6) <= JA, trim(fname)//': the fields differ' )
          kf(f,r) = transfer( xk, 1.0_DP )
          call t12_require( kf(f,r) >= 0.0_DP .and. kf(f,r) <= huge(1.0_DP), trim(fname)//': no factor K of a field' )
          rngs(:,f,r) = rng(:)
          do n = 1, 2
             do j = rng(5), rng(6)
             do i = rng(3), rng(4)
             do k = rng(1), rng(2)
                call t12_line( fid, fname, line )
                read(line,'(Z16)',iostat=ios) x
                call t12_require( ios == 0, trim(fname)//': a value cannot be read' )
                if ( n == 1 ) then
                   refd(k,i,j,f,r) = transfer( x, 1.0_DP )
                else
                   reft(k,i,j,f,r) = transfer( x, 1.0_DP )
                end if
             end do
             end do
             end do
          end do
       end do
    end do
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'end', trim(fname)//': no end' )
    close( fid )
  end subroutine hv_read

  !> HIVI: write the cases rs to the file fname (status 'replace'), in the format of hv_read: per case the checksums
  !! of the inputs, the statistics of the solves (sd, stt as hv_read), per field the points of hv_range, K (kf) and the
  !! values of the default (outd) and of the tight (outt) runs, Z16.16 of transfer(x, 0_int64); H3 also the sums of
  !! the inputs (cs, hv_insums)
  subroutine hv_write( fname, hdr, commit, rs, cx, cp, cs, outd, outt, sd, stt, kf )
    use iso_fortran_env, only: int64, compiler_version
    character(len=*), intent(in) :: fname, hdr(:), commit
    integer,          intent(in) :: rs(:)
    integer(int64),   intent(in) :: cx(:,:), cp(:,:)
    real(DP),         intent(in) :: cs(:,:,:)
    real(RP),         intent(in) :: outd(:,:,:,:,:), outt(:,:,:,:,:)
    real(DP),         intent(in) :: sd(:,:), stt(:,:), kf(:,:)
    integer :: fid, ios, r, f, m, l, n, nr, c, k, i, j, rng(6)
    open( newunit=fid, file=trim(fname), form='formatted', status='replace', action='write', iostat=ios )
    call t12_require( ios == 0, 'cannot write '//trim(fname) )
    do l = 1, size(hdr)
       write(fid,'(A,A)') '# ', trim(hdr(l))
    end do
    write(fid,'(A,A)') 'magic ', HV_MAGIC
    write(fid,'(A,I0)') 'precision ', storage_size(1.0_RP)
    write(fid,'(A,3(1x,I0))') 'grid', KMAX, IMAX, JMAX
    write(fid,'(A,A)') 'commit ', trim(commit)
    write(fid,'(A,A)') 'compiler ', compiler_version()
    do nr = 1, size(rs)
       r = rs(nr)
       write(fid,'(A,I0,A,I0,A,I0)') 'case ', r, ' nfield ', hv_nf(r), ' ninput ', HVNIN
       do m = 1, HVNIN
          write(fid,'(A,A,1x,Z16.16,1x,I0)') 'input ', trim(hv_inname(m)), cx(m,r), cp(m,r)
       end do
       if ( r == HV_H3 ) then
          do m = 1, HVNIN
             write(fid,'(A,A,1x,Z16.16,1x,Z16.16)') 'inputsum ', trim(hv_inname(m)), transfer( cs(1,m,r), 0_int64 ), &
                  transfer( cs(2,m,r), 0_int64 )
          end do
       end if
       write(fid,'(A,I0,1x,Z16.16,1x,Z16.16,1x,I0)') 'solve default ', nint(sd(2,r)), transfer( sd(3,r), 0_int64 ), &
            transfer( sd(4,r), 0_int64 ), nint(sd(6,r))
       write(fid,'(A,I0,1x,Z16.16,1x,Z16.16,1x,I0)') 'solve tight ', nint(stt(2,r)), transfer( stt(3,r), 0_int64 ), &
            transfer( stt(4,r), 0_int64 ), nint(stt(6,r))
       do f = 1, hv_nf(r)
          c = hv_code(r,f)
          call hv_range( c, rng )
          write(fid,'(A,A,7(1x,I0),1x,Z16.16)') 'field ', trim(se_fname(c)), rng(:), &
               ( rng(2) - rng(1) + 1 ) * ( rng(4) - rng(3) + 1 ) * ( rng(6) - rng(5) + 1 ), transfer( kf(f,r), 0_int64 )
          do n = 1, 2
             do j = rng(5), rng(6)
             do i = rng(3), rng(4)
             do k = rng(1), rng(2)
                if ( n == 1 ) then
                   write(fid,'(Z16.16)') transfer( real( outd(k,i,j,f,r), DP ), 0_int64 )
                else
                   write(fid,'(Z16.16)') transfer( real( outt(k,i,j,f,r), DP ), 0_int64 )
                end if
             end do
             end do
             end do
          end do
       end do
    end do
    write(fid,'(A)') 'end'
    close( fid )
    write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: HIVI references written: ', trim(fname)
  end subroutine hv_write

  !> HIVI: the checks of the solves of a run (st, as hv_run) against the record of the reference (sref, as hv_read):
  !! no warning; the true relative residual within max( 2 times that of the reference, the silent bound ); rho
  !! within 1 +- HV_RHO_TOL of that of the reference; the number of the iterations within niter_tol of that of the
  !! reference if the solve is in the scope of the per-solve criteria (HV_C rho < EPSILON of the reference)
  subroutine hv_solve_check( r, label, st, sref, eps, niter_tol )
    integer,          intent(in) :: r
    character(len=*), intent(in) :: label
    real(DP),         intent(in) :: st(:), sref(:)
    real(DP),         intent(in) :: eps
    integer,          intent(in) :: niter_tol
    character(len=H_MID) :: lab
    logical :: scope
    write(lab,'(A,A,1x,A)') 'HIVI ', trim(hv_cname(r)), trim(label)
    scope = sref(6) > 0.5_DP
    write(*,'(1x,A,A,A,I0,A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,L1,A,I0)') 'test_atmos_dyn_hevi_massflux: ', &
         trim(lab), ': iterations ', nint(st(2)), ' (reference ', nint(sref(2)), '), tres ', st(3), ' (reference ', &
         sref(3), '), rho ', st(4), ', tres / rho ', st(3) / max( st(4), tiny(1.0_DP) ), ', in scope ', scope, &
         ', warnings ', nint(st(5))
    call AssertEqual( trim(lab)//' no warning of the solver', 0, nint(st(5)) )
    call AssertEqual( trim(lab)//' true residual within the bound', .true., &
         st(3) <= max( 2.0_DP * sref(3), hv_silent( st(4), eps ) ) )
    call AssertEqual( trim(lab)//' rho as the reference', .true., abs( st(4) / sref(4) - 1.0_DP ) <= HV_RHO_TOL )
    if ( scope ) call AssertEqual( trim(lab)//' iterations as the reference', .true., &
         abs( nint(st(2)) - nint(sref(2)) ) <= niter_tol )
  end subroutine hv_solve_check

  !> HIVI: the frozen references of FVM-HIVI of the library HV_SOURCE (one process, 3-D
  !! run_dyn_hevi_ref_1x1.conf and 2-D run_dyn_hevi_massflux_2d_1.conf, double precision only), in
  !! test_atmos_dyn_hivi_ref{,3}_{3d,2d}_dp.txt, written by the mode "freeze_hv=HV_SOURCE" (H1-H3): per case the
  !! fields with the default EPSILON of the linear solver and with HV_EPS_TIGHT, the statistics of both solves, and
  !! per field K = 10 max|default - tight| / ( tres(default) inc ) (inc: the largest value of the default record), the
  !! amplification of the true relative residual into the field measured on that pair; the solver tolerance of the
  !! comparisons is K tau inc + HV_ROUND epsilon scale with tau = 2 tres of the record compared with.
  !! Mode "ref": read fail-closed and compared with FVM-HIVI: the default and the tight runs against their records,
  !! the default against the tight run, the statistics of the solves (hv_solve_check; the iterations within 1); the
  !! controls of
  !! the new variables (each input of hv_ctl times 1 + 2^-20, with HV_EPS_TIGHT) move the fields named there beyond the
  !! tolerance of the tight record, and those of the time n leave the others bitwise
  subroutine test_hivi_ref( mode, commit )
    use iso_fortran_env, only: int64
    character(len=*), intent(in) :: mode, commit
    character(len=H_LONG) :: fname, fname3
    character(len=H_LONG) :: hdr(14), hdr3(15)
    character(len=H_MID)  :: label
    real(RP), allocatable :: outd(:,:,:,:,:), outt(:,:,:,:,:), out(:,:,:,:)
    real(DP), allocatable :: refd(:,:,:,:,:), reft(:,:,:,:,:), bd(:,:,:,:)
    integer(int64) :: cx(HVNIN,HV_H3), cp(HVNIN,HV_H3)
    real(DP) :: cs(2,HVNIN,HV_H3)
    real(DP) :: scl(HVNF,HV_H3), kf(HVNF,HV_H3), st(5), sref_d(6,HV_H3), sref_t(6,HV_H3)
    real(DP) :: epsd, dmax, dmin
    integer  :: rngs(6,HVNF,HV_H3), codes(12), same(12)
    integer  :: r, f, ctl, nctl
    integer, parameter :: CCODES(3) = [ 1, 2, 5 ]

    call t12_require( PRC_NUM_X * PRC_NUM_Y == 1, 'the HIVI references run on one process' )
    fname = 'test_atmos_dyn_hivi_ref_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
    fname3 = 'test_atmos_dyn_hivi_ref3_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
    epsd = merge( 1.0E-10_DP, 1.0E-6_DP, RP == DP )

    allocate( hv_s0(KA,IA,JA,5) )
    do r = 1, HV_H3
       call hv_grid( r )
       call hv_fields( r )
       call hv_checksums( cx(:,r), cp(:,r) )
       call hv_insums( cs(:,:,r) )
       call hv_scales( r, scl(:,r) )
       call hv_grid( 0 )
    end do
    allocate( outd(KA,IA,JA,HVNF,HV_H3), outt(KA,IA,JA,HVNF,HV_H3), out(KA,IA,JA,HVNF) )
    allocate( refd(KA,IA,JA,HVNF,HV_H3), reft(KA,IA,JA,HVNF,HV_H3), bd(KA,IA,JA,HVNF) )
    refd(:,:,:,:,:) = 0.0_DP
    reft(:,:,:,:,:) = 0.0_DP
    rngs(:,:,:) = 1
    do r = 1, HV_H3
       do f = 1, hv_nf(r)
          call hv_range( hv_code(r,f), rngs(:,f,r) )
       end do
    end do

    select case ( mode )
    case ( 'freeze_hv' )
       ! H1, H1b, H2 and H3: written with the library of HV_SOURCE (the tree of scalelib/src), the label checked
       call t12_require( commit == HV_SOURCE, 'freeze_hv needs the label HV_SOURCE (freeze_hv='//HV_SOURCE//')' )
       do r = 1, HV_H3
          call hv_run( r, 0, 0.0_RP, outd(:,:,:,:,r), st )
          call t12_require( nint(st(5)) == 0, trim(hv_cname(r))//': a warning of the solver (default)' )
          sref_d(:,r) = [ st(1:4), 0.0_DP, merge( 1.0_DP, 0.0_DP, HV_C * st(4) < epsd ) ]
          call hv_run( r, 0, HV_EPS_TIGHT, outt(:,:,:,:,r), st )
          call t12_require( nint(st(5)) == 0, trim(hv_cname(r))//': a warning of the solver (tight)' )
          sref_t(:,r) = [ st(1:4), 0.0_DP, merge( 1.0_DP, 0.0_DP, HV_C * st(4) < real( HV_EPS_TIGHT, DP ) ) ]
          ! K of each field from this pair
          call hv_kpair( r, outd(:,:,:,:,r), outt(:,:,:,:,r), sref_d(:,r), kf(:,r) )
       end do
       hdr(1) = 'Frozen references of FVM-HIVI for test_atmos_dyn_hevi_massflux.f90 (issues #3869, #3904), double precision:'
       hdr(2) = 'the results of FVM-HIVI (the new variables, the default IMPLICIT_OFFCENTER) of the library whose scalelib/src'
       hdr(3) = 'has the git tree of the label below (git rev-parse <commit>:scalelib/src), written with "scheme=FVM-HIVI'
       hdr(4) = 'freeze_hv=<label>" on one process, the DEBUG build of the unit tests with gfortran (Linux64-gnu-ompi).'
       hdr(5) = 'They supersede those of develop ac2ab6258 (H1-H2) and f62fd5cb8 (H3): issue #3904 changed the results (the'
       hdr(6) = 'time level of the implicit terms, the entropy correction of the mass flux, the buoyancy of the stage). The'
       hdr(7) = 'scheme is validated by the oracles of test_atmos_dyn.f90 (check_hivi_identity, check_hivi_flux,'
       hdr(8) = 'check_hivi_wequation, check_hivi_heve, check_hivi_column, check_hivi_bnd_heve, check_hivi_order,'
       hdr(9) = 'check_hivi_entropy_wave, check_hivi_beta_gravity). Regenerate only for a reviewed change of the results.'
       hdr3(1:9) = hdr(1:9)
       hdr(10) = 'H1 one short step at rest at the stage, H1b1/3/6 H1 without metric on a thin lowest layer at dt = 1, 3, 6 s,'
       hdr(11) = 'H1bo H1b1 with a uniform reference state, H2 ATMOS_DYN (Euler, one short step). Per case the solves with the'
       hdr(12) = 'default EPSILON and 1E-13 (niter, tres, rho, scope); field: the name, the points k0 k1 i0 i1 j0 j1, their'
       hdr(13) = 'number, K (from this pair); then the values of the default and of the tight run, Z16.16 of transfer(x, 0_int64).'
       hdr(14) = 'The inputs are checked by their checksums (input: name, xor of the bits, polynomial hash).'
       call hv_write( fname, hdr(1:14), commit, [ ( r, r = 1, HVNC ) ], cx, cp, cs, outd, outt, sref_d, sref_t, kf )
       hdr3(10) = 'H3: the shear flow of hv_fields_live(7) (u(z), v(z), D(z), Theta(x,y,z), flat, map factors 1, the Coriolis'
       hdr3(11) = 'force, the time n not the stage), one short step. Per case the solves with the default EPSILON and 1E-13'
       hdr3(12) = '(niter, tres, rho, scope); field: the name, the points k0 k1 i0 i1 j0 j1, their number, K (from this pair);'
       hdr3(13) = 'then the values of the default and of the tight run. The inputs are checked by their checksums (input: name,'
       hdr3(14) = 'xor of the bits, polynomial hash); where they differ, by their sums (inputsum: name, sum of |x|, sum of'
       hdr3(15) = 'x (1 + mod(n-1,97)/97)) within HV_INTOL (libm, compilers).'
       call hv_write( fname3, hdr3(1:15), commit, [ HV_H3 ], cx, cp, cs, outd, outt, sref_d, sref_t, kf )
    case ( 'ref' )
       call hv_read( fname, [ ( r, r = 1, HVNC ) ], cx, cp, cs, refd, reft, rngs, sref_d, sref_t, kf )
       call hv_read( fname3, [ HV_H3 ], cx, cp, cs, refd, reft, rngs, sref_d, sref_t, kf )
       do r = 1, HV_H3
          ! the default and the tight runs against their records (the iterations within 1 for the solves in the scope
          ! of the per-solve criteria)
          dmax = 0.0_DP
          call hv_run( r, 0, 0.0_RP, outd(:,:,:,:,r), st )
          call hv_compare( r, 'NEW default', outd(:,:,:,:,r), refd(:,:,:,:,r), refd, rngs, scl(:,r), kf(:,r), &
               sref_d(3,r), dmax )
          call hv_solve_check( r, 'NEW default', st, sref_d(:,r), epsd, 1 )
          call hv_run( r, 0, HV_EPS_TIGHT, outt(:,:,:,:,r), st )
          call hv_compare( r, 'NEW tight', outt(:,:,:,:,r), reft(:,:,:,:,r), refd, rngs, scl(:,r), kf(:,r), &
               sref_t(3,r), dmax )
          call hv_solve_check( r, 'NEW tight', st, sref_t(:,r), real( HV_EPS_TIGHT, DP ), 1 )
          ! the default against the tight run
          bd(:,:,:,:) = real( outt(:,:,:,:,r), DP )
          call hv_compare( r, 'NEW default - tight', outd(:,:,:,:,r), bd, refd, rngs, scl(:,r), kf(:,r), &
               sref_d(3,r), dmax, runs_=.true. )
          write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI ', trim(hv_cname(r)), &
               ' NEW: the largest difference / tolerance ', dmax
          ! the controls (tight), against the tight record
          call hv_ctl( r, 1, label, codes, same, nctl )
          do ctl = 1, nctl
             call hv_ctl( r, ctl, label, codes, same, nctl )
             call hv_run( r, ctl, HV_EPS_TIGHT, out, st )
             dmin = huge(1.0_DP)
             call hv_compare( r, 'NEW control '//trim(label), out, reft(:,:,:,:,r), refd, rngs, scl(:,r), kf(:,r), &
                  sref_t(3,r), dmin, codes )
             write(*,'(1x,A,A,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI ', trim(hv_cname(r)), ' NEW control ', &
                  trim(label), ': the smallest margin (difference / tolerance) ', dmin
             if ( any( same(:) > 0 ) ) call hv_same( r, 'NEW control '//trim(label), out, outt(:,:,:,:,r), rngs, same )
          end do
       end do
       ! H3: the control of the solver tolerance (as T31): EPSILON times 1000 differs from the default record beyond the
       ! tolerance in DENS, MOMZ and RHOT (measured 24, 18, 24 times it), in 2-D in MOMZ (9.9; DENS and RHOT 2.1)
       r = HV_H3
       call hv_run( r, 0, real( epsd, RP ) * 1000.0_RP, out, st )
       dmin = huge(1.0_DP)
       if ( PRC_TwoD ) then
          call hv_compare( r, 'NEW control EPSILON x 1000', out, refd(:,:,:,:,r), refd, rngs, scl(:,r), kf(:,r), &
               sref_d(3,r), dmin, [ 2 ] )
       else
          call hv_compare( r, 'NEW control EPSILON x 1000', out, refd(:,:,:,:,r), refd, rngs, scl(:,r), kf(:,r), &
               sref_d(3,r), dmin, CCODES )
       end if
       write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI ', trim(hv_cname(r)), &
            ' NEW control EPSILON x 1000: the smallest margin (difference / tolerance) ', dmin
    case default
       call t12_require( .false., 'unknown mode '//trim(mode)//' of the HIVI references' )
    end select
    deallocate( outd, outt, out, refd, reft, bd, hv_s0 )
    call set_fields
  end subroutine test_hivi_ref

  !-----------------------------------------------------------------------------
  !> HIVI: the largest difference of the field f (of the case r, on the points of hv_range) of a from b over all the
  !! processes (NaN-proof)
  real(DP) function hv_gdiff( r, f, a, b )
    integer,  intent(in) :: r, f
    real(RP), intent(in) :: a(:,:,:,:), b(:,:,:,:)
    real(DP) :: d, dm
    integer  :: rng(6), k, i, j
    call hv_range( hv_code(r,f), rng )
    dm = 0.0_DP
    do j = rng(5), rng(6)
    do i = rng(3), rng(4)
    do k = rng(1), rng(2)
       d = abs( real( a(k,i,j,f), DP ) - real( b(k,i,j,f), DP ) )
       if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
       dm = max( dm, d )
    end do
    end do
    end do
    hv_gdiff = gmax( dm )
  end function hv_gdiff

  !> HIVI: the largest absolute value of the field f of a (the case r, on the points of hv_range) over all the processes
  real(DP) function hv_gmax( r, f, a )
    integer,  intent(in) :: r, f
    real(RP), intent(in) :: a(:,:,:,:)
    integer  :: rng(6)
    call hv_range( hv_code(r,f), rng )
    hv_gmax = gmaxabs( a(rng(1):rng(2),rng(3):rng(4),rng(5):rng(6),f) )
  end function hv_gmax

  !> HIVI: K of each field of the case r from the pair of runs with the default EPSILON (outd, the statistics std) and
  !! with a tight EPSILON (outt), in the same binary: K = 10 max|default - tight| / ( tres inc )
  subroutine hv_kpair( r, outd, outt, std, kf )
    integer,  intent(in)  :: r
    real(RP), intent(in)  :: outd(:,:,:,:), outt(:,:,:,:)
    real(DP), intent(in)  :: std(:)
    real(DP), intent(out) :: kf(:)
    real(DP) :: inc
    integer  :: f
    kf(:) = 0.0_DP
    do f = 1, hv_nf(r)
       inc = hv_gmax( r, f, outd )
       if ( std(3) > 0.0_DP .and. inc > 0.0_DP ) kf(f) = 10.0_DP * hv_gdiff( r, f, outd, outt ) / ( std(3) * inc )
    end do
  end subroutine hv_kpair

  !-----------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !> HIVI T7: the setup again: FVM-HIVI, FVM-HEVI and FVM-HIVI, one call of ATMOS_DYN (RK4) each: the selection of the
  !! new variables at each setup; the run of FVM-HIVI after another scheme is the same bitwise; the persistent
  !! variables of the grid are the same at each setup of FVM-HIVI; the statistics of the solver are reset by each setup
  !! (4 calls per short step)
  subroutine test_hivi_t7
    integer, parameter :: NSEQ = 3
    character(len=H_SHORT), parameter :: SEQ(NSEQ) = [ character(len=H_SHORT) :: 'FVM-HIVI', 'FVM-HEVI', 'FVM-HIVI' ]
    character(len=4), parameter :: VNAME(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    real(RP), allocatable :: res(:,:,:,:,:), resq(:,:,:,:,:)
    integer :: npc(NSEQ), n, iv
    real(DP) :: ndiff, st(5)

    allocate( res(KA,IA,JA,5,NSEQ), resq(KA,IA,JA,QA,NSEQ) )
    call set_fields
    do n = 1, NSEQ
       call run_dyn( trim(SEQ(n)), 'RK4', res(:,:,:,:,n), resq(:,:,:,:,n), npc(n) )
       if ( SEQ(n) == 'FVM-HIVI' ) then
          call hivi_solve_stats( st )
          ! RK4: four solves per short step, dtl / dts short steps
          call AssertEqual( 'HIVI T7 the solver calls since the setup '//char(ichar('0')+n), 4 * nint( dtl / dts ), &
               nint(st(1)) )
       end if
    end do
    do iv = 1, 5
       ndiff = gmax( real( count( res(:,:,:,iv,3) /= res(:,:,:,iv,1) ), DP ) )
       call AssertEqual( 'HIVI T7 FVM-HIVI set up again '//VNAME(iv)//' bitwise', .true., ndiff == 0.0_DP )
    end do
    ndiff = gmax( real( count( resq(:,:,:,:,3) /= resq(:,:,:,:,1) ), DP ) )
    call AssertEqual( 'HIVI T7 tracers set up again bitwise', .true., ndiff == 0.0_DP )
    call AssertEqual( 'HIVI T7 FVM-HIVI differs from FVM-HEVI', .true., &
         gmaxabs( res(KS:KE,IS:IE,JS:JE,3,2) - res(KS:KE,IS:IE,JS:JE,3,1) ) > 0.0_DP )

    if ( PRC_myrank == 0 ) write(*,'(1x,A,3(1x,I0))') &
         'test_atmos_dyn_hevi_massflux: HIVI T7 persistent variables of the grid at the setups (FVM-HIVI, FVM-HEVI,'// &
         ' FVM-HIVI):', npc(:)
    if ( npc(1) >= 0 ) then
       call AssertEqual( 'HIVI T7 persistent variables of FVM-HIVI set up again', npc(1), npc(3) )
       call AssertEqual( 'HIVI T7 persistent variables of FVM-HIVI - FVM-HEVI', 0, npc(1) - npc(2) )
    else
       if ( PRC_myrank == 0 ) write(*,*) 'test_atmos_dyn_hevi_massflux: HIVI T7 persistent variables not checked', &
            ' (no persistent communication)'
    end if

    deallocate( res, resq )
    call set_fields
  end subroutine test_hivi_t7

  !-----------------------------------------------------------------------------
  !> HIVI T11 (cell-wise): one direct call of the short step from the fields of set_fields (the stage differs from the
  !! time n): ( D_RK - D0 ) / dt + the difference of the mass fluxes returned - D_t = 0 and the same for Theta with the
  !! fluxes of Theta, in every inner cell, in the new variables (the outputs of the short step before the conversion
  !! back), within TOL (30 epsilon times the scale: the terms of the cell and the values at the beginning and at the end
  !! of the step divided by dt); the difference of the fluxes is more than 1E3 times the tolerance
  subroutine test_hivi_budget
    real(DP), parameter :: TOL = 30.0_DP
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), rkn(:,:,:,:), mfn(:,:,:,:), tn(:,:,:,:)
    real(RP), allocatable :: s0n(:,:,:,:)
    real(DP) :: em(2), sm(2), cm(2), r, sc, dv
    real(RP) :: div(2)
    integer  :: k, i, j, m

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), rkn(KA,IA,JA,5), mfn(KA,IA,JA,3) )
    allocate( tn(KA,IA,JA,5), s0n(KA,IA,JA,5) )
    call set_fields
    state(:,:,:,:) = state_init(:,:,:,:)
    call setup_dyn( 'FVM-HIVI', 'RK4' )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp_coef, rkn_=rkn, mflxn_=mfn )
    ! the fluxes of Theta returned in [K kg/s]: tflx back in kg/s with the coefficients of the mass flux
    do m = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_kgs( tflx(:,:,:,m), m, 1, KA, 1, IA, 1, JA )
    end do
    call ATMOS_DYN_FVM_massflux_to_nv( tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
         tend_s(:,:,:,1), tend_s(:,:,:,2), tend_s(:,:,:,3), tend_s(:,:,:,4), tend_s(:,:,:,5) )
    call ATMOS_DYN_FVM_massflux_to_nv( s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
         state0(:,:,:,1), state0(:,:,:,2), state0(:,:,:,3), state0(:,:,:,4), state0(:,:,:,5) )
    call ATMOS_DYN_finalize
    em(:) = 0.0_DP
    cm(:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       div(1) = ( mfn(k,i,j,ZDIR) - mfn(k-1,i,j,ZDIR) ) + ( mfn(k,i,j,YDIR) - mfn(k,i,j-1,YDIR) )
       div(2) = ( tflx(k,i,j,ZDIR) - tflx(k-1,i,j,ZDIR) ) + ( tflx(k,i,j,YDIR) - tflx(k,i,j-1,YDIR) )
       sm(1) = abs( mfn(k,i,j,ZDIR) ) + abs( mfn(k-1,i,j,ZDIR) ) + abs( mfn(k,i,j,YDIR) ) + abs( mfn(k,i,j-1,YDIR) )
       sm(2) = abs( tflx(k,i,j,ZDIR) ) + abs( tflx(k-1,i,j,ZDIR) ) + abs( tflx(k,i,j,YDIR) ) + abs( tflx(k,i,j-1,YDIR) )
       if ( .not. PRC_TwoD ) then
          div(1) = div(1) + ( mfn(k,i,j,XDIR) - mfn(k,i-1,j,XDIR) )
          div(2) = div(2) + ( tflx(k,i,j,XDIR) - tflx(k,i-1,j,XDIR) )
          sm(1) = sm(1) + abs( mfn(k,i,j,XDIR) ) + abs( mfn(k,i-1,j,XDIR) )
          sm(2) = sm(2) + abs( tflx(k,i,j,XDIR) ) + abs( tflx(k,i-1,j,XDIR) )
       end if
       do m = 1, 2
          dv = real( rkn(k,i,j,merge(1,5,m==1)), DP ) - real( s0n(k,i,j,merge(1,5,m==1)), DP )
          r = dv / real( dts, DP ) + real( div(m), DP ) - real( tn(k,i,j,merge(1,5,m==1)), DP )
          ! the scale: the terms, and the values at the beginning and at the end of the step divided by dt (the
          ! update D_RK = D0 + dt * ( ... ) is rounded relative to D0)
          sc = ( ( abs( real( s0n(k,i,j,merge(1,5,m==1)), DP ) ) + abs( real( rkn(k,i,j,merge(1,5,m==1)), DP ) ) ) &
                 / real( dts, DP ) + sm(m) + abs( real( tn(k,i,j,merge(1,5,m==1)), DP ) ) ) * real( epsilon(1.0_RP), DP )
          if ( .not. ( abs(r) <= huge(1.0_DP) ) ) r = huge(1.0_DP)
          em(m) = max( em(m), abs(r) / sc )
          cm(m) = max( cm(m), abs( real( div(m), DP ) ) / sc )
       end do
    end do
    end do
    end do
    do m = 1, 2
       em(m) = gmax( em(m) )
       cm(m) = gmax( cm(m) )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: HIVI T11 cell-wise ', &
            merge('D    ','Theta',m==1), ': max |residual| / (eps * scale) = ', em(m), ', the divergence ', cm(m), &
            ', tolerance ', TOL
       call AssertEqual( 'HIVI T11 cell-wise budget '//trim(merge('D    ','Theta',m==1)), .true., em(m) <= TOL )
       call AssertEqual( 'HIVI T11 cell-wise budget '//trim(merge('D    ','Theta',m==1))//' the fluxes change it', .true., &
            cm(m) > chg_min( 1.0E3_DP * TOL, TOL ) )
    end do
    deallocate( rk, mflx, tflx, rkn, mfn, tn, s0n )
    call set_fields
  end subroutine test_hivi_budget

  !-----------------------------------------------------------------------------
  !> HIVI: the check of the preconditioner (ATMOS_DYN_Tstep_short_fvm_hivi_test_precond): one direct short step and one
  !! call of ATMOS_DYN (RK4) of FVM-HIVI from the fields of set_fields (the full metric J13G, J23G, map factors, GSQRT
  !! varying), with the check requested: PM against the operator without the metric terms on the probe vectors,
  !! within PCTOL (6) times epsilon times the scale of the row; the number of the cells checked is that of the probes
  !! (not vacuous; at least a third of the cells of the domain per solve)
  subroutine test_hivi_precond
    real(DP), parameter :: PCTOL = 6.0_DP
    real(RP), allocatable :: rk(:,:,:,:), mflx(:,:,:,:), tflx(:,:,:,:), res(:,:,:,:), resq(:,:,:,:)
    real(DP) :: err, st(5)
    integer  :: np, nmin

    allocate( rk(KA,IA,JA,5), mflx(KA,IA,JA,3), tflx(KA,IA,JA,3), res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
    call set_fields
    state(:,:,:,:) = state_init(:,:,:,:)
    call setup_dyn( 'FVM-HIVI', 'RK4' )
    call ATMOS_DYN_Tstep_short_fvm_hivi_test_precond( .true. )
    mflx(:,:,:,:) = mflx_init(:,:,:,:)
    call short_step( rk, mflx, tflx, divdmp_coef )
    call ATMOS_DYN_Tstep_short_fvm_hivi_test_precond( .false., err, np )
    call hivi_solve_stats( st )
    call ATMOS_DYN_finalize
    ! every probed cell is checked once per solve (KMAX IMAX JMAX cells per process, less those skipped in an odd
    ! periodic direction)
    nmin = ( KMAX * IMAX * JMAX * PRC_NUM_X * PRC_NUM_Y ) / 3
    if ( PRC_myrank == 0 ) write(*,'(1x,A,ES10.3,A,I0,A,ES9.2)') 'test_atmos_dyn_hevi_massflux: HIVI precond (short step):'// &
         ' max |PM - M| / (eps * scale) = ', err, ', cells checked = ', np, ', tolerance = ', PCTOL
    call AssertEqual( 'HIVI precond (short step) within the tolerance', .true., err >= 0.0_DP .and. err <= PCTOL )
    call AssertEqual( 'HIVI precond (short step) cells checked', .true., np >= nmin * nint(st(1)) )
    ! ATMOS_DYN: the request is made after the setup (which clears it) by the first short step only if made here;
    ! it is set between the setup and the step through a setup of the scheme in run_dyn: request after run_dyn's setup
    ! is not possible, so the request made here before run_dyn must be cleared by its setup (checked)
    call ATMOS_DYN_Tstep_short_fvm_hivi_test_precond( .true. )
    call run_dyn( 'FVM-HIVI', 'RK4', res, resq )
    call ATMOS_DYN_Tstep_short_fvm_hivi_test_precond( .false., err, np )
    if ( PRC_myrank == 0 ) write(*,'(1x,A,I0)') 'test_atmos_dyn_hevi_massflux: HIVI precond: cells checked after a setup'// &
         ' that clears the request = ', np
    call AssertEqual( 'HIVI precond the setup clears the request', 0, np )
    deallocate( rk, mflx, tflx, res, resq )
    call set_fields
  end subroutine test_hivi_precond

  !-----------------------------------------------------------------------------
  !> HIVI: K of the variables names (the largest K of the field of that name over the cases of the frozen references
  !! of develop, test_atmos_dyn_hivi_ref_{3d,2d}_dp.txt, 3-D or 2-D as the job) and tres_max, the largest true relative
  !! residual of the solves with the default EPSILON; read fail-closed (every name found, K finite), the values in
  !! double precision in any precision of the build, on any grid (the records of the fields are not read)
  subroutine hv_read_k( names, need, kmax, tres_max )
    use iso_fortran_env, only: int64
    character(len=*), intent(in)  :: names(:)
    logical,          intent(in)  :: need(:)   ! the names that must be found
    real(DP),         intent(out) :: kmax(:)
    real(DP),         intent(out) :: tres_max
    character(len=H_LONG) :: fname
    character(len=1024) :: line
    character(len=H_SHORT) :: key, name, s1, s2, s3, s4
    integer(int64) :: x
    integer :: fid, ios, rng(6), np, nit, sc, v
    logical :: found(size(names))
    real(DP) :: k
    fname = 'test_atmos_dyn_hivi_ref_'//merge('2d','3d',PRC_TwoD)//'_dp.txt'
    open( newunit=fid, file=trim(fname), form='formatted', status='old', action='read', iostat=ios )
    call t12_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
    call t12_line( fid, fname, line )
    call t12_require( trim(line) == 'magic '//HV_MAGIC, trim(fname)//': not a reference file of HIVI (magic)' )
    kmax(:) = 0.0_DP
    found(:) = .false.
    tres_max = 0.0_DP
    do
       read(fid,'(A)',iostat=ios) line
       call t12_require( ios == 0, trim(fname)//': no end' )
       if ( trim(line) == 'end' ) exit
       if ( line(1:14) == 'solve default ' ) then
          read(line,*,iostat=ios) key, s1, nit, s2, s3, sc
          if ( ios == 0 ) read(s2,'(Z16)',iostat=ios) x
          call t12_require( ios == 0, trim(fname)//': a record of the solver cannot be read' )
          tres_max = max( tres_max, transfer( x, 1.0_DP ) )
       else if ( line(1:6) == 'field ' ) then
          read(line,*,iostat=ios) key, name, rng(:), np, s4
          if ( ios == 0 ) read(s4,'(Z16)',iostat=ios) x
          call t12_require( ios == 0, trim(fname)//': a field cannot be read' )
          k = transfer( x, 1.0_DP )
          call t12_require( k >= 0.0_DP .and. k <= huge(1.0_DP), trim(fname)//': no factor K of a field' )
          do v = 1, size(names)
             if ( trim(name) == trim(names(v)) ) then
                kmax(v) = max( kmax(v), k )
                found(v) = .true.
             end if
          end do
       end if
    end do
    close( fid )
    do v = 1, size(names)
       if ( need(v) ) call t12_require( found(v), trim(fname)//': no field '//trim(names(v)) )
    end do
    call t12_require( tres_max > 0.0_DP .and. tres_max <= huge(1.0_DP), trim(fname)//': no true residual' )
  end subroutine hv_read_k

  !-----------------------------------------------------------------------------
  !> HIVI T32: the wiring of the stages by the integrator only. ATMOS_DYN_Tinteg_short with RK4 and RK3 (short_step
  !! with ninteg = 1, the new variables) from the fields of set_fields against its replay by the test with direct short
  !! steps (short_step): each stage from the state of the previous stage (the halos exchanged, the lateral boundaries,
  !! the held faces and the levels outside the domain from the time n, as Copy_boundary), the time n fixed, the time
  !! step of the stage, the held mass fluxes given unchanged at every stage, and the combination of the integrator (the
  !! states, the mass fluxes and the fluxes of RHOT). The integrator and the replay call the same short step, so an
  !! error inside the short step (a missing term, a wrong map factor or held face) is the same on both sides and is
  !! not seen here (the other tests see those). The two equal within the solver tolerance, taken from the frozen
  !! references (never from the run under test): K of each field KFAC32 times the largest K of the field
  !! in test_atmos_dyn_hivi_ref_{3d,2d}_dp.txt, tau = 2 TFAC32 times the largest true residual of its default solves
  !! (hv_read_k; the pair of FVM-HIVI through the same integrator on these fields gave K and tres within 0.39 and 1.08
  !! of those of the references of HV_SOURCE); the true residual of the new form within
  !! max( tau, the silent bound ). Controls: the replay with the momenta of the time n in place of those of the
  !! stage (1), and with the stage in place of the time n in the update (2), from the second stage, differ by more
  !! than CTL32 times the tolerance
  subroutine test_hivi_t32
    use iso_fortran_env, only: int64
    character(len=3), parameter :: TINTS(2) = [ 'RK4', 'RK3' ]
    character(len=8), parameter :: VN(11) = [ 'DENS ', 'MOMZ ', 'MOMX ', 'MOMY ', 'RHOT ', 'MFLXZ', 'MFLXX', &
                                              'MFLXY', 'TFLXZ', 'TFLXX', 'TFLXY' ]
    real(RP), allocatable :: s0(:,:,:,:), ri(:,:,:,:), mi(:,:,:,:), ti(:,:,:,:), rr(:,:,:,:), mr(:,:,:,:), tr(:,:,:,:)
    real(DP) :: kv(11), tres, tresn, rhon, d, tol, inc, scl(11), dmax, dmin, epsd, kfile(11), tfile
    integer(int64) :: ncall, ntot
    integer  :: nmax, nwarn, t, v, ctl
    logical  :: need(11)
    character(len=H_MID) :: lab
    ! the bounds of the controls in units of the tolerance. Control 1 (1E2): since issue #3904 the momenta of the
    ! stage enter the short step only through the explicit tendencies, the entropy correction of the mass flux and the
    ! term of dtb = - IMPLICIT_OFFCENTER dt / 2 of the buoyancy (the base state of the implicit terms is the time n),
    ! so the control moves the states much less than when they entered the implicit terms; measured 4.1E2 to 5.8E2 in
    ! 2-D and 1.0E3 to 2.4E3 in 3-D with the K and tau of the references of HV_SOURCE, while the replay is within 2E-7
    ! of the tolerance. Control 2 (1E3): measured 9.8E4 or more
    real(DP), parameter :: CTL32(2) = [ 1.0E2_DP, 1.0E3_DP ]

    allocate( s0(KA,IA,JA,5), ri(KA,IA,JA,5), mi(KA,IA,JA,3), ti(KA,IA,JA,3), rr(KA,IA,JA,5), mr(KA,IA,JA,3), &
              tr(KA,IA,JA,3) )
    epsd = merge( 1.0E-10_DP, 1.0E-6_DP, RP == DP )
    ! K and tau from the frozen references
    need(:) = .true.
    if ( PRC_TwoD ) need([3,7,10]) = .false.
    call hv_read_k( VN, need, kfile, tfile )
    kv(:) = KFAC32 * kfile(:)
    tres = TFAC32 * tfile

    do t = 1, 2
       call set_fields
       state(:,:,:,:) = state_init(:,:,:,:)
       ! the time n of the integrator is its initial state (also for the held faces of short_step, define_unwritten)
       state0(:,:,:,:) = state(:,:,:,:)
       s0(:,:,:,:) = state(:,:,:,:)
       ! the integrator
       call setup_dyn( 'FVM-HIVI', TINTS(t) )
       mi(:,:,:,:) = mflx_init(:,:,:,:)
       call short_step( ri, mi, ti, divdmp_coef, ninteg=1 )
       call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall, ntot, nmax, nwarn, tres_max=tresn, rho_last=rhon )
       call ATMOS_DYN_finalize
       write(lab,'(A,A)') 'HIVI T32 ', TINTS(t)
       call AssertEqual( trim(lab)//' no warning of the solver', 0, nwarn )
       call AssertEqual( trim(lab)//' true residual within the bound', .true., &
            tresn <= max( 2.0_DP * tres, hv_silent( rhon, epsd ) ) )
       ! the scales: the largest increment of the states and value of the fluxes of the integrator
       do v = 1, 11
          scl(v) = t32_max( v, ri, mi, ti, s0 )
       end do
       ! the replay
       call t32_replay( TINTS(t), 0, s0, rr, mr, tr )
       dmax = 0.0_DP
       do v = 1, 11
          if ( PRC_TwoD .and. ( v == 3 .or. v == 7 .or. v == 10 ) ) cycle
          d = t32_diff( v, ri, mi, ti, rr, mr, tr )
          inc = scl(v)
          tol = kv(v) * 2.0_DP * tres * inc + HV_ROUND * real( epsilon(1.0_RP), DP ) * inc
          write(lab,'(A,A,A,A)') 'HIVI T32 ', TINTS(t), ' replay ', trim(VN(v))
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ': max |diff| / tolerance = ', d / tol, ', tolerance / (eps * scale) = ', &
               tol / ( max( inc, tiny(1.0_DP) ) * real( epsilon(1.0_RP), DP ) )
          call AssertEqual( trim(lab)//' within the tolerance', .true., d <= tol )
          dmax = max( dmax, d / tol )
       end do
       ! the controls: the time-n momenta in place of those of the stage (1), the stage in place of the time n (2)
       do ctl = 1, 2
          call t32_replay( TINTS(t), ctl, s0, rr, mr, tr )
          dmin = huge(1.0_DP)
          do v = 1, 5
             if ( PRC_TwoD .and. v == 3 ) cycle
             d = t32_diff( v, ri, mi, ti, rr, mr, tr )
             tol = kv(v) * 2.0_DP * tres * scl(v) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scl(v)
             dmin = min( dmin, d / tol )
          end do
          write(lab,'(A,A,A,I0)') 'HIVI T32 ', TINTS(t), ' control ', ctl
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: ', trim(lab), &
               ': the smallest difference of the states / tolerance = ', dmin
          call AssertEqual( trim(lab)//' differs beyond CTL32 times the tolerance', .true., dmin > CTL32(ctl) )
       end do
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') &
            'test_atmos_dyn_hevi_massflux: HIVI T32 ', TINTS(t), ': the largest difference / tolerance ', dmax, &
            ', largest K ', maxval(kv), ', tau / 2 ', tres, ', tres (new form) ', tresn
    end do

    deallocate( s0, ri, mi, ti, rr, mr, tr )
    call set_fields
  end subroutine test_hivi_t32

  !> HIVI T32: the largest increment of the state v (1-5) from s0, or the largest value of the flux (6-8 the mass
  !! fluxes, 9-11 those of RHOT), on the inner points, over all the processes
  real(DP) function t32_max( v, r, m, t, s0 )
    integer,  intent(in) :: v
    real(RP), intent(in) :: r(:,:,:,:), m(:,:,:,:), t(:,:,:,:), s0(:,:,:,:)
    integer :: ke1
    ke1 = KE
    if ( v == 2 .or. v == 6 .or. v == 9 ) ke1 = KE - 1
    select case ( v )
    case ( 1:5 )
       t32_max = gmaxabs( r(KS:ke1,IS:IE,JS:JE,v) - s0(KS:ke1,IS:IE,JS:JE,v) )
    case ( 6:8 )
       t32_max = gmaxabs( m(KS:ke1,IS:IE,JS:JE,v-5) )
    case default
       t32_max = gmaxabs( t(KS:ke1,IS:IE,JS:JE,v-8) )
    end select
  end function t32_max

  !> HIVI T32: the largest difference of the field v (as t32_max) of two runs, on the inner points
  real(DP) function t32_diff( v, r1, m1, t1, r2, m2, t2 )
    integer,  intent(in) :: v
    real(RP), intent(in) :: r1(:,:,:,:), m1(:,:,:,:), t1(:,:,:,:), r2(:,:,:,:), m2(:,:,:,:), t2(:,:,:,:)
    integer :: ke1
    real(RP), allocatable :: d(:,:,:)
    real(DP) :: nnan
    ke1 = KE
    if ( v == 2 .or. v == 6 .or. v == 9 ) ke1 = KE - 1
    select case ( v )
    case ( 1:5 )
       d = r1(KS:ke1,IS:IE,JS:JE,v) - r2(KS:ke1,IS:IE,JS:JE,v)
    case ( 6:8 )
       d = m1(KS:ke1,IS:IE,JS:JE,v-5) - m2(KS:ke1,IS:IE,JS:JE,v-5)
    case default
       d = t1(KS:ke1,IS:IE,JS:JE,v-8) - t2(KS:ke1,IS:IE,JS:JE,v-8)
    end select
    t32_diff = gmaxabs( d )
    ! a NaN must fail: maxval may skip the NaN of some points, so they are counted point by point
    nnan = gmax( real( count( .not. ( abs(d) <= huge(1.0_RP) ) ), DP ) )
    if ( nnan > 0.0_DP .or. .not. ( t32_diff <= huge(1.0_DP) ) ) t32_diff = huge(1.0_DP)
  end function t32_diff

  !> HIVI T32 (and T36-d): the replay of the integrator tint (RK4, RK3; with momflx_ also RK3WS2002) of the scheme
  !! dtype_ (FVM-HIVI if not given) with direct short steps from the time n s0 (also the first stage); ctl: 0 none,
  !! 1 the time-n momenta in place of those of the stage (from the second stage), 2 the stage in place of the time n in
  !! the update (from the second stage). r: the state, m, t: the mass fluxes and the fluxes of RHOT combined as the
  !! integrator does; momflx_: the momentum fluxes of the stages combined with the weights of the integrator (wfac_:
  !! the weights of the stages times these factors, the control of T36-d). Each stage is given the coefficient of the
  !! divergence damping times its time step over dts (cfac, the same arithmetic as the integrators; issue #3999)
  subroutine t32_replay( tint, ctl, s0, r, m, t, dtype_, momflx_, wfac_ )
    character(len=*), intent(in)  :: tint
    integer,          intent(in)  :: ctl
    real(RP),         intent(in)  :: s0(KA,IA,JA,5)
    real(RP),         intent(out) :: r(KA,IA,JA,5), m(KA,IA,JA,3), t(KA,IA,JA,3)
    character(len=*), intent(in),  optional :: dtype_
    real(RP),         intent(out), optional :: momflx_(KA,IA,JA,3,3)
    real(RP),         intent(in),  optional :: wfac_(4)
    real(RP), allocatable :: rk(:,:,:,:,:), mk(:,:,:,:,:), tk(:,:,:,:,:), stg(:,:,:,:), mfk(:,:,:,:,:,:)
    real(RP) :: dts_n(4), w(4), wm(4), cfac(4)
    integer  :: n, ns, k, i, j
    logical  :: out_dom
    character(len=H_SHORT) :: dtype

    dtype = 'FVM-HIVI'
    if ( present(dtype_) ) dtype = dtype_
    allocate( rk(KA,IA,JA,5,4), mk(KA,IA,JA,3,4), tk(KA,IA,JA,3,4), stg(KA,IA,JA,5) )
    if ( present(momflx_) ) allocate( mfk(KA,IA,JA,3,3,4) )
    select case ( tint )
    case ( 'RK4' )
       ns = 4
       dts_n(:) = [ 0.5_RP, 0.5_RP, 1.0_RP, 1.0_RP ] * dts
       cfac(:) = [ 0.5_RP, 0.5_RP, 1.0_RP, 1.0_RP ]
       wm(:) = [ 1.0_RP, 2.0_RP, 2.0_RP, 1.0_RP ] / 6.0_RP
    case ( 'RK3WS2002' )
       ns = 3
       dts_n(1:3) = [ 1.0_RP / 3.0_RP, 0.5_RP, 1.0_RP ] * dts
       cfac(1:3) = [ 1.0_RP / 3.0_RP, 1.0_RP / 2.0_RP, 1.0_RP ]
       wm(:) = [ 0.0_RP, 0.0_RP, 1.0_RP, 0.0_RP ]
    case default
       ns = 3
       dts_n(1:3) = [ 1.0_RP / 3.0_RP, 2.0_RP / 3.0_RP, 1.0_RP ] * dts
       cfac(1:3) = [ 1.0_RP / 3.0_RP, 2.0_RP / 3.0_RP, 1.0_RP ]
       wm(:) = [ 0.25_RP, 0.0_RP, 0.75_RP, 0.0_RP ]
    end select
    if ( present(wfac_) ) wm(:) = wm(:) * wfac_(:)
    call setup_dyn( trim(dtype), tint )
    stg(:,:,:,:) = s0(:,:,:,:)
    do n = 1, ns
       state0(:,:,:,:) = s0(:,:,:,:)
       state(:,:,:,:) = stg(:,:,:,:)
       if ( n >= 2 .and. ctl == 1 ) state(:,:,:,2:4) = s0(:,:,:,2:4)
       if ( n >= 2 .and. ctl == 2 ) state0(:,:,:,:) = stg(:,:,:,:)
       mk(:,:,:,:,n) = mflx_init(:,:,:,:)
       if ( present(momflx_) ) then
          call short_step( rk(:,:,:,:,n), mk(:,:,:,:,n), tk(:,:,:,:,n), divdmp_coef * cfac(n), dt_=dts_n(n), dtshort_=dts, &
                           momflx_=mfk(:,:,:,:,:,n) )
       else
          call short_step( rk(:,:,:,:,n), mk(:,:,:,:,n), tk(:,:,:,:,n), divdmp_coef * cfac(n), dt_=dts_n(n), dtshort_=dts )
       end if
       ! the next stage: the halos between the processes exchanged; the lateral boundaries, the held faces and the
       ! levels outside the domain from the time n (as Copy_boundary of the integrator)
       stg(:,:,:,:) = rk(:,:,:,:,n)
       call exchange5( stg )
       do j = 1, JA
       do i = 1, IA
          out_dom = ( BND_W .and. i < IS ) .or. ( BND_E .and. i > IE ) .or. ( BND_S .and. j < JS ) .or. ( BND_N .and. j > JE )
          if ( out_dom ) then
             stg(:,i,j,:) = s0(:,i,j,:)
             cycle
          end if
          do k = 1, KA
             if ( k < KS .or. k > KE ) then
                stg(k,i,j,1) = s0(k,i,j,1)
                stg(k,i,j,3:5) = s0(k,i,j,3:5)
             end if
             if ( k < KS-1 .or. k > KE ) stg(k,i,j,2) = s0(k,i,j,2)
          end do
          if ( BND_E .and. i == IE .and. ( .not. PRC_TwoD ) ) stg(:,i,j,3) = s0(:,i,j,3)
          if ( BND_N .and. j == JE ) stg(:,i,j,4) = s0(:,i,j,4)
       end do
       end do
    end do
    call ATMOS_DYN_finalize
    state0(:,:,:,:) = s0(:,:,:,:)

    ! the combination of the integrator
    if ( tint == 'RK4' ) then
       r(:,:,:,:) = s0(:,:,:,:) + ( ( rk(:,:,:,:,1) - s0(:,:,:,:) ) * 2.0_RP + ( rk(:,:,:,:,2) - s0(:,:,:,:) ) * 4.0_RP &
                                  + ( rk(:,:,:,:,3) - s0(:,:,:,:) ) * 2.0_RP + ( rk(:,:,:,:,4) - s0(:,:,:,:) ) ) &
                                * ( 1.0_RP / 6.0_RP )
       w(:) = [ 1.0_RP, 2.0_RP, 2.0_RP, 1.0_RP ] / 6.0_RP
       m(:,:,:,:) = ( mk(:,:,:,:,1) + mk(:,:,:,:,2) * 2.0_RP + mk(:,:,:,:,3) * 2.0_RP + mk(:,:,:,:,4) ) * ( 1.0_RP / 6.0_RP )
       t(:,:,:,:) = ( tk(:,:,:,:,1) + tk(:,:,:,:,2) * 2.0_RP + tk(:,:,:,:,3) * 2.0_RP + tk(:,:,:,:,4) ) * ( 1.0_RP / 6.0_RP )
    else if ( tint == 'RK3WS2002' ) then
       r(:,:,:,:) = rk(:,:,:,:,3)
       m(:,:,:,:) = mk(:,:,:,:,3)
       t(:,:,:,:) = tk(:,:,:,:,3)
    else
       r(:,:,:,:) = ( rk(:,:,:,:,1) * 3.0_RP + rk(:,:,:,:,3) * 3.0_RP - s0(:,:,:,:) * 2.0_RP ) / 4.0_RP
       m(:,:,:,:) = ( mk(:,:,:,:,1) + mk(:,:,:,:,3) * 3.0_RP ) / 4.0_RP
       t(:,:,:,:) = ( tk(:,:,:,:,1) + tk(:,:,:,:,3) * 3.0_RP ) / 4.0_RP
    end if
    if ( present(momflx_) ) then
       momflx_(:,:,:,:,:) = 0.0_RP
       do n = 1, ns
          momflx_(:,:,:,:,:) = momflx_(:,:,:,:,:) + mfk(:,:,:,:,:,n) * wm(n)
       end do
       deallocate( mfk )
    end if
    deallocate( rk, mk, tk, stg )
  end subroutine t32_replay

  !-----------------------------------------------------------------------------
  !> HIVI T8 (decomposition, with the solver tolerance): ATMOS_DYN with RK4 and RK3 (the numerical filter, the
  !! divergence damping, the offsets of the lateral mass flux). "write" (one process): the inner values of FVM-HIVI,
  !! the largest true relative residual of its solves (tau = 2 times it) and K of each variable from the pair of
  !! FVM-HIVI of the same run (default and tight EPSILON; the tight one 1E-13 in double precision, 1E-9 in single
  !! precision; K from the frozen references, hv_read_k, leaves the control below the tolerance), to test_atmos_dyn_hivi_massflux_t8_<PX><PY>_h<IHALO>_<KMAX>x<IMAXG>x<JMAXG>.dat (the halo and the grid
  !! in the name: the jobs with another halo do not share the file);
  !! "compare" (e.g. 2x2): the values within K tau inc + 100 epsilon scale (inc, scale: the largest increment and
  !! value written); the iterations of the solves are printed. Control (compare only, double precision only): the
  !! same run with EPSILON times 1000 differs beyond the tolerance in some variable
  subroutine test_hivi_t8( mode )
    use iso_fortran_env, only: int64
    character(len=*), intent(in) :: mode
    character(len=4), parameter :: VNAME(6) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT', 'QV  ' ]
    character(len=3), parameter :: TINTS(2) = [ 'RK4', 'RK3' ]
    character(len=H_LONG) :: fname
    real(RP), allocatable :: res(:,:,:,:), resq(:,:,:,:), buf(:,:,:), recv(:,:,:,:)
    real(RP), allocatable :: rest2(:,:,:,:), resqt2(:,:,:,:)
    real(RP), allocatable :: glob(:,:,:), refs(:,:,:,:), glob0(:,:,:)
    real(DP) :: kv(6), tres, inc(6), diff(6), scale(6), tol, epsd, dm
    integer(int64) :: ncall, ntot
    integer  :: hdr(4), t, iv, p, px, py, fid, nmax, nwarn, ctl, fidc, savedc
    logical  :: write_mode

    write_mode = mode == 'write'
    epsd = merge( 1.0E-10_DP, 1.0E-6_DP, RP == DP )
    write(fname,'(A,L1,L1,A,I0,A,I0,A,I0,A,I0,A)') 'test_atmos_dyn_hivi_massflux_t8_', PRC_PERIODIC_X, PRC_PERIODIC_Y, &
         '_h', IHALO, '_', KMAX, 'x', IMAX*PRC_NUM_X, 'x', JMAX*PRC_NUM_Y, '.dat'
    allocate( res(KA,IA,JA,5), resq(KA,IA,JA,QA) )
    allocate( rest2(KA,IA,JA,5), resqt2(KA,IA,JA,QA) )
    allocate( buf(KMAX,IMAX,JMAX), recv(KMAX,IMAX,JMAX,PRC_NUM_X*PRC_NUM_Y) )
    allocate( glob(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y), refs(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y,6) )
    allocate( glob0(KMAX,IMAX*PRC_NUM_X,JMAX*PRC_NUM_Y) )
    if ( PRC_myrank == 0 ) then
       if ( write_mode ) then
          open( newunit=fid, file=trim(fname), access='stream', form='unformatted', status='replace', action='write' )
          write(fid) KMAX, IMAX*PRC_NUM_X, JMAX*PRC_NUM_Y, storage_size(1.0_RP)
       else
          open( newunit=fid, file=trim(fname), access='stream', form='unformatted', status='old', action='read' )
          read(fid) hdr
          call AssertEqual( 'HIVI T8 the grid and the precision of '//trim(fname), .true., &
               all( hdr == [ KMAX, IMAX*PRC_NUM_X, JMAX*PRC_NUM_Y, storage_size(1.0_RP) ] ) )
       end if
    end if

    call set_fields
    do t = 1, 2
       call run_dyn( 'FVM-HIVI', TINTS(t), res, resq )
       call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall, ntot, nmax, nwarn, tres_max=tres )
       if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,I0,A,I0,A,I0,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI T8 ', TINTS(t), &
            ': solves ', ncall, ', iterations ', ntot, ' (max ', nmax, '), largest true residual ', tres
       call AssertEqual( 'HIVI T8 '//TINTS(t)//' no warning', 0, nwarn )
       if ( write_mode ) then
          ! K from the pair of FVM-HIVI (the default run above and a run with the tight EPSILON)
          call hv_conf_push( merge( HV_EPS_TIGHT, 1.0E-9_RP, RP == DP ), fidc, savedc )
          call run_dyn( 'FVM-HIVI', TINTS(t), rest2, resqt2 )
          call hv_conf_pop( fidc, savedc )
          do iv = 1, 5
             inc(iv) = gmaxabs( res(KS:KE,IS:IE,JS:JE,iv) - state_init(KS:KE,IS:IE,JS:JE,iv) )
             kv(iv) = 10.0_DP * gmaxabs( res(KS:KE,IS:IE,JS:JE,iv) - rest2(KS:KE,IS:IE,JS:JE,iv) ) / ( tres * inc(iv) )
          end do
          inc(6) = gmaxabs( resq(KS:KE,IS:IE,JS:JE,I_QV) - q_init(KS:KE,IS:IE,JS:JE,I_QV) )
          kv(6) = 10.0_DP * gmaxabs( resq(KS:KE,IS:IE,JS:JE,I_QV) - resqt2(KS:KE,IS:IE,JS:JE,I_QV) ) / ( tres * inc(6) )
          if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,6ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI T8 ', TINTS(t), &
               ': K (FVM-HIVI) ', kv(:)
       end if
       ! the control in double precision only: in single precision the solves are at the floor and EPSILON x 1000
       ! changes the result by less than the tolerance (measured 0.03 to 0.6 of it)
       do ctl = 0, merge( 0, 1, write_mode .or. RP /= DP )
          if ( ctl == 1 ) then
             call hv_conf_push( real( epsd, RP ) * 1000.0_RP, fidc, savedc )
             call run_dyn( 'FVM-HIVI', TINTS(t), res, resq )
             call hv_conf_pop( fidc, savedc )
          end if
          do iv = 1, 6
             if ( iv <= 5 ) then
                buf(:,:,:) = res(KS:KE,IS:IE,JS:JE,iv)
             else
                buf(:,:,:) = resq(KS:KE,IS:IE,JS:JE,I_QV)
             end if
             call AssertEqual( 'HIVI T8 '//TINTS(t)//' '//trim(VNAME(iv))//' finite', .true., all_finite( buf ) )
             call COMM_gather( KMAX, IMAX, JMAX, buf, recv )
             if ( iv <= 5 ) then
                buf(:,:,:) = state_init(KS:KE,IS:IE,JS:JE,iv)
             else
                buf(:,:,:) = q_init(KS:KE,IS:IE,JS:JE,I_QV)
             end if
             call COMM_gather( KMAX, IMAX, JMAX, buf, recv )
             diff(iv) = 0.0_DP
             tol = 0.0_DP
             if ( PRC_myrank == 0 ) then
                do p = 0, PRC_NUM_X*PRC_NUM_Y-1
                   px = PRC_2Drank(p,1)
                   py = PRC_2Drank(p,2)
                   glob0(:,px*IMAX+1:(px+1)*IMAX,py*JMAX+1:(py+1)*JMAX) = recv(:,:,:,p+1)
                end do
             end if
             if ( iv <= 5 ) then
                buf(:,:,:) = res(KS:KE,IS:IE,JS:JE,iv)
             else
                buf(:,:,:) = resq(KS:KE,IS:IE,JS:JE,I_QV)
             end if
             call COMM_gather( KMAX, IMAX, JMAX, buf, recv )
             if ( PRC_myrank == 0 ) then
                do p = 0, PRC_NUM_X*PRC_NUM_Y-1
                   px = PRC_2Drank(p,1)
                   py = PRC_2Drank(p,2)
                   glob(:,px*IMAX+1:(px+1)*IMAX,py*JMAX+1:(py+1)*JMAX) = recv(:,:,:,p+1)
                end do
                if ( write_mode ) then
                   write(fid) glob, kv(iv), 2.0_DP * tres
                else if ( ctl == 0 ) then
                   read(fid) refs(:,:,:,iv), kv(iv), tres
                   dm = real( maxval(abs(glob-refs(:,:,:,iv))), DP )
                   if ( .not. ( dm <= huge(1.0_DP) ) ) dm = huge(1.0_DP)
                   diff(iv) = dm
                   inc(iv) = real( maxval(abs(refs(:,:,:,iv)-glob0)), DP )
                   scale(iv) = real( maxval(abs(refs(:,:,:,iv))), DP )
                   tol = kv(iv) * tres * inc(iv) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scale(iv)
                   diff(iv) = diff(iv) / tol
                else
                   dm = real( maxval(abs(glob-refs(:,:,:,iv))), DP )
                   if ( .not. ( dm <= huge(1.0_DP) ) ) dm = huge(1.0_DP)
                   tol = kv(iv) * tres * inc(iv) + HV_ROUND * real( epsilon(1.0_RP), DP ) * scale(iv)
                   diff(iv) = dm / tol
                end if
             end if
             if ( .not. write_mode ) then
                diff(iv) = gmax( diff(iv) )
                if ( PRC_myrank == 0 ) write(*,'(1x,A,A,1x,A,A,A,ES10.3)') 'test_atmos_dyn_hevi_massflux: HIVI T8 ', &
                     TINTS(t), trim(VNAME(iv)), trim(merge(' control EPSILON x 1000', '                       ', ctl == 1)), &
                     ': max |diff from the reference| / tolerance = ', diff(iv)
                if ( ctl == 0 ) then
                   call AssertEqual( 'HIVI T8 '//TINTS(t)//' '//trim(VNAME(iv))//' decomposition', .true., diff(iv) <= 1.0_DP )
                end if
             end if
          end do
          if ( ctl == 1 ) then
             call AssertEqual( 'HIVI T8 '//TINTS(t)//' control EPSILON x 1000 beyond the tolerance', .true., &
                  maxval( diff(1:6) ) > 1.0_DP )
          end if
       end do
    end do

    if ( PRC_myrank == 0 ) then
       close( fid )
       if ( write_mode ) then
          write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: HIVI T8 written: ', trim(fname)
       else
          write(*,'(1x,A,A)') 'test_atmos_dyn_hevi_massflux: HIVI T8 compared with ', trim(fname)
       end if
    end if
    deallocate( res, resq, rest2, resqt2, buf, recv, glob, refs, glob0 )
    call set_fields
  end subroutine test_hivi_t8

end program test_atmos_dyn_hevi_massflux
