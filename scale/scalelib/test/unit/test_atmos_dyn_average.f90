!-------------------------------------------------------------------------------
!> FVM dynamics snapshot regression for #3430, and the numerical filter (#3582, #3597).
!> Run each scheme in a fresh MPI job.
!> Arguments: configuration file, scheme, and optionally a configuration file of the communication
!> (PARAM_COMM_CARTESC; e.g., comm_dyn.conf).
!> The short time integration is EULER, or that given by TINTEG_SHORT_TYPE of
!> PARAM_TEST_ATMOS_DYN_AVERAGE in the configuration file. The groups of the persistent exchanges
!> declared by the dynamics (COMM_vars_group_init) are checked after the setup.
!> The density nudging of the column-mass anomaly (scale_atmos_dyn_denscol, #3725) is checked
!> against a direct calculation, and in the dynamics.
!> With MAPF_TEST of PARAM_TEST_ATMOS_DYN_AVERAGE (run_dyn_2d_mapf.conf, 2-D), only the checks of the
!> map factors in 2-D (#3796, #3805) are run: check_mapf_coef, check_mapf_uniform, check_mapf_conserve and
!> check_mapf_metric.
!> With NDK_TEST of PARAM_TEST_ATMOS_DYN_AVERAGE (run_numfilter_k{2,3,4,5}.conf: KMAX = 2 to 5 on a stretched grid),
!> only the checks of the numerical filter with few levels (issue #3871) are run: check_ndk, for each order
!> NDK_LAPLACIAN_NUM of the configuration. With NDK_UNIFORM also (run_numfilter_k{2,3,4,5,12}u.conf: a uniform grid,
!> the orders 1, 2, 3, 4 and 6), check_ndk and check_ndk_flip (issue #3971: the symmetry of the filter under a vertical
!> flip of the column and the vertical filter of MOMZ against its definition). With NDK_STRETCH also
!> (run_numfilter_k12g.conf: 12 layers growing by 1.2 from 100 m; run_numfilter_k40s.conf: 40 layers growing by 1.2
!> from 20 m to 400 m; run_numfilter_k40j.conf: 20 layers of 200 m and 20 of 400 m), only check_ndk_damp. In all the
!> jobs of NDK_TEST with KMAX >= 3, check_ndk_damp (issue #3971: the vertical filter of MOMZ on the grid of the job
!> against its definition, no growing mode, and the stability of its step) and check_ndk_full (issue #4019: the same
!> for the vertical filter of DENS, RHOT, MOMX and MOMY; also run_numfilter_k22s.conf, 22 layers growing by 1.2 from
!> 20 m, and run_numfilter_k20sym.conf, 20 layers symmetric under a flip, with check_ndk_flip), both with
!> ndk_eig_check (issue #4018: the largest eigenvalue of ATMOS_DYN_fvm_numfilter_eigmax_z against the kernel and the
!> stability of the step with it; also run_numfilter_k40j3.conf, run_numfilter_k40j44.conf, run_numfilter_k24j5.conf
!> and run_numfilter_k26g.conf, jumps of the thickness and a stretching by 1.35, and run_numfilter_k40jc.conf, the grid
!> of run_numfilter_k40j.conf with the cell centres at 25 % of each layer from its bottom (NDK_CZ_SHIFT); issue #4049:
!> run_numfilter_k40sc.conf, run_numfilter_k3c.conf, run_numfilter_k5c.conf and run_numfilter_k2c.conf, the grids of
!> run_numfilter_k40s.conf and of 3, 5 and 2 layers growing by 1.2 with the centres off the midpoints, where the
!> definitions of check_ndk_damp and check_ndk_full mirror the grid geometrically about the levels of both offsets;
!> with KMAX = 2 check_ndk_eig_k2). The definitions of the vertical filter of MOMZ in check_ndk and check_ndk_damp use
!> the grid mirrored about the levels of w KS and KE-1 also in the third derivative of the even orders (issue #4056).
!> With NDK_BUFFER_N
!> (run_numfilter_buf{,_4x1,_1x4,_1x1}.conf: the buffers of the generator in x and y), only check_ndk_buf (issue
!> #4019: the horizontal filter against its definition; on one process also its mirror symmetry and eigenvalues).
!> With NDK_DEV (run_numfilter_k12u.conf, run_numfilter_k4.conf) and in the 2-D jobs of the filter
!> (run_numfilter_2d.conf, run_numfilter_2d_nonperiodic.conf), FVM-HEVE only, check_numfilter_dev (issue #4048: the
!> filter without the reference state acts on the deviation from the smoothed field).
!-------------------------------------------------------------------------------
#include "scalelib.h"
program test_atmos_dyn_average
  use scale
  use mpi, only: MPI_DOUBLE_PRECISION, MPI_SUM, MPI_MAX
  use scale_index
  use scale_tracer
  use scale_atmos_grid_cartesC_index
  use scale_prc, only: PRC_myrank
  use scale_prc_cartesC, only: PRC_CARTESC_setup, PRC_CARTESC_finalize, PRC_PERIODIC_X, PRC_PERIODIC_Y
  use scale_file, only: FILE_setup
  use scale_comm_cartesC, only: COMM_setup, COMM_regist, COMM_finalize, COMM_vars8, COMM_wait, &
     COMM_vars8_init, COMM_get_vsize_max, COMM_get_pc_info, &
     COMM_PC_GROUP_NONE, COMM_PC_GROUP_CHECK, COMM_PC_GROUP_BATCH
  use scale_prc_cartesC, only: PRC_TwoD, PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N
  use scale_atmos_grid_cartesC, only: &
     ATMOS_GRID_CARTESC_allocate, ATMOS_GRID_CARTESC_generate, ATMOS_GRID_CARTESC_finalize, &
     CDZ => ATMOS_GRID_CARTESC_CDZ, CDX => ATMOS_GRID_CARTESC_CDX, CDY => ATMOS_GRID_CARTESC_CDY, &
     FDZ => ATMOS_GRID_CARTESC_FDZ, FDX => ATMOS_GRID_CARTESC_FDX, FDY => ATMOS_GRID_CARTESC_FDY, &
     RCDZ => ATMOS_GRID_CARTESC_RCDZ, RCDX => ATMOS_GRID_CARTESC_RCDX, RCDY => ATMOS_GRID_CARTESC_RCDY, &
     RFDZ => ATMOS_GRID_CARTESC_RFDZ, RFDX => ATMOS_GRID_CARTESC_RFDX, RFDY => ATMOS_GRID_CARTESC_RFDY, &
     FZ => ATMOS_GRID_CARTESC_FZ, CZ => ATMOS_GRID_CARTESC_CZ
  use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_setup, ATMOS_HYDROMETEOR_regist, I_QV
  use scale_atmos_dyn, only: ATMOS_DYN_setup, ATMOS_DYN, ATMOS_DYN_finalize
  use scale_atmos_dyn_tstep_short_fvm_hevi, only: ATMOS_DYN_Tstep_short_fvm_hevi_centered
  use scale_atmos_dyn_tstep_short, only: ATMOS_DYN_Tstep_short_regist
  use scale_atmos_dyn_tinteg_large, only: ATMOS_DYN_Tinteg_large_setup
  use scale_atmos_dyn_fvm_numfilter, only: ATMOS_DYN_fvm_apply_numfilter, ATMOS_DYN_fvm_numfilter_eigmax_z, &
     ATMOS_DYN_fvm_numfilter_stab_ratio
  use scale_atmos_dyn_denscol, only: ATMOS_DYN_denscol_setup, ATMOS_DYN_denscol_finalize, &
     ATMOS_DYN_denscol_weight, ATMOS_DYN_denscol_tend
  use dc_test, only: AssertEqual
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef _OPENACC
  use openacc, only: acc_is_present
#endif
  implicit none

  character(len=16), parameter :: large_types(3) = [ character(len=16) :: 'EULER', 'RK2', 'RK3WS2002' ]
  real(RP), parameter :: dt = 1.0_RP
  ! the schemes of the fluxes given to ATMOS_DYN_setup (also restored by check_tracer_nd_switch)
  character(len=*), parameter :: flux_type = 'CD4', flux_type_tracer = 'UD3KOREN1993'
  character(len=H_SHORT) :: tracer_type, names(1), units(1)
  character(len=H_MID) :: descs(1)
  ! state, q and prog are registered for the persistent communication (ATMOS_DYN_setup), which is
  ! bound to their addresses: TARGET is preventive (this test has no such assignment today), since
  ! without it an assignment to the whole array may give it new storage
  real(RP), allocatable, target :: state(:,:,:,:), q(:,:,:,:), prog(:,:,:,:)
  real(RP), allocatable :: state_av(:,:,:,:), tend(:,:,:,:)
  real(RP), allocatable :: q_av(:,:,:,:), source(:,:,:,:)
  real(RP), allocatable :: damp(:,:,:,:), alpha(:,:,:,:)
  real(RP), allocatable :: phi(:,:,:), gsqrt(:,:,:,:), j13g(:,:,:,:), j23g(:,:,:,:), mapf(:,:,:,:)
  real(RP), allocatable :: ref_dens(:,:,:), ref_pott(:,:,:), ref_qv(:,:,:), ref_pres(:,:,:), coriolis(:,:)
  real(RP), allocatable :: offset_x(:,:,:), offset_y(:,:,:), aq_r(:), aq_cv(:), aq_cp(:), aq_mass(:)
  integer, allocatable :: bnd_iq(:)
  real(RP) :: phase
  integer :: gid, q0, parent, child, stationary, nlarge
  integer :: k, i, j, iq
  integer :: ksrc                     ! the level of q copied into level k of q_av
  logical :: averaging
  character(len=32) :: dynamics_type
  real(DP) :: large_dt, small_dt
  real(RP), allocatable :: average_answer(:,:,:,:)
  real(RP), allocatable :: dens_ref(:,:,:,:), q_init(:,:,:,:)
  integer :: n
  character(len=H_LONG) :: comm_conf
  character(len=H_LONG) :: first_conf
  integer :: fid_comm, saved_conf, fid_first
  character(len=H_SHORT) :: short_type
  character(len=H_SHORT) :: eval_type ! EVAL_TYPE_NUMFILTER of the configuration
  integer :: nd_lap = 2               ! ND_LAPLACIAN_NUM of advance
  real(RP) :: bnd_fact = 0.0_RP       ! BND_SMOOTHER_FACT of advance
  logical :: batch
  real(RP), allocatable :: probe(:,:,:)
  logical :: test_mapf_2d             ! MAPF_TEST of the configuration
  logical :: test_ndk                 ! NDK_TEST of the configuration
  logical :: test_ndk_uniform         ! NDK_UNIFORM of the configuration (NDK_TEST on a uniform grid)
  logical :: test_ndk_dev             ! NDK_DEV of the configuration (NDK_TEST: also check_numfilter_dev; issue #4048)
  integer :: ndk_laps(5)              ! NDK_LAPLACIAN_NUM of the configuration (0: not used)
  ! NDK_STRETCH of the configuration (NDK_TEST on a stretched grid; the thickness of the layer k = 1 to KMAX):
  ! 'GEOMETRIC': 100 m times 1.2^(k-1); 'SURFACE': 20 m for k <= NDK_FLAT_N, 20 m times NDK_GROWTH^(k-NDK_FLAT_N)
  ! above, at most 400 m; 'STEP': 200 m for k <= KMAX / 2, NDK_STEP_DZ above; 'SYMMETRIC': 20 m times
  ! 1.2^min(k-1, KMAX-k), symmetric under a flip (issue #4019)
  character(len=16) :: test_ndk_stretch
  ! NDK_STEP_DZ, NDK_GROWTH and NDK_FLAT_N (at least 1) of the configuration (issue #4018; the defaults 400 m, 1.2
  ! and 1 are the grids before)
  real(RP) :: ndk_dz_step
  real(RP) :: ndk_grow
  integer :: ndk_nflat
  ! NDK_CZ_SHIFT of the configuration (issue #4018; NDK_STRETCH only): the cell centres moved from the midpoints of
  ! their layers by this fraction of the layer thickness (-0.25: at 25 % of each layer from its bottom), as in a grid
  ! read from a file (ATMOS_GRID_CARTESC_IN_BASENAME); FDZ from the moved centres (0: the midpoints, the grids before).
  ! The oracles mirror the grid geometrically about the levels of both offsets (issue #4049): the spacings across the
  ! mirror levels from CZ and FZ
  real(RP) :: ndk_czs
  ! NDK_EIG_C and NDK_EIG_W of the configuration (issue #4018): the expected largest moduli of the eigenvalues of the
  ! vertical filter per unit coefficient (ATMOS_DYN_fvm_numfilter_eigmax_z) of the orders NDK_LAPLACIAN_NUM, of the
  ! variables at the full levels and of MOMZ, from an independent emulation (0: not checked)
  real(RP) :: ndk_eigc_ref(5)
  real(RP) :: ndk_eigw_ref(5)
  integer :: ndk_amp_ctl(5)           ! NDK_AMP_CONTROL of the configuration: the orders whose control of the growing
                                      ! modes in check_ndk_damp must grow (0: not used)
  integer :: ndk_stab_ctl(5)          ! NDK_STAB_CONTROL of the configuration: the orders whose control of the
                                      ! stability in check_ndk_damp must be unstable (0: not used)
  integer :: ndk_amp_ctl_f(5)         ! NDK_AMP_CONTROL_F of the configuration: the orders whose control of the
                                      ! growing modes in check_ndk_full must grow (0: not used; issue #4019)
  ! NDK_BUFFER_N and NDK_BUFFFACT of the configuration (issue #4019): the horizontal buffers of the generator
  ! (BUFFER_NX = BUFFER_NY, BUFFFACT_X = BUFFFACT_Y), with which only check_ndk_buf runs (0: no buffer)
  integer :: ndk_nbuf
  real(RP) :: ndk_fbuf
  ! the face heights of the stretched grid of NDK_TEST (the first KMAX are used): layers of 1 to 3 m, so that the
  ! values of a higher derivative left in the work array of the filter by another variable (with layers of 300 m,
  ! 1E-19 times those of the variable) change the result beyond the rounding (check_ndk); on the uniform grid of
  ! NDK_UNIFORM that part of check_ndk is not sensitive, and those jobs add only check_ndk_flip
  real(RP), parameter :: ndk_fz(5) = [ 1.0_RP, 2.5_RP, 4.5_RP, 7.0_RP, 10.0_RP ]
  character(len=4), parameter :: ndk_names(5) = [ 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
  real(RP), parameter :: ko_dtl = 1.0_RP
  ! the work of check_tracer_kgs_oracle_2d and its helpers ko_* (issue #3869); the tolerances in units of epsilon,
  ! relative to max|q| (ko_TOLQ) and to max|flux| of each direction (ko_TOLF), as in check_tracer_kgs_oracle of
  ! test_atmos_dyn.f90: about 4 times the largest measured over the jobs of run-average with gfortran in double and
  ! single precision (3.8 and 83, in the non-periodic jobs: the fluxes after the correction of the limiter cancel in part)
  real(RP), parameter :: ko_TOLQ = 16.0_RP, ko_TOLF = 400.0_RP
  real(RP), allocatable :: ko_qt(:,:,:), ko_qt0(:,:,:), ko_qref(:,:,:), ko_qn(:,:,:), ko_dens0(:,:,:), ko_dens1(:,:,:)
  real(RP), allocatable :: ko_rhoq(:,:,:), ko_rhoqc(:,:,:), ko_d0(:,:,:), ko_d1(:,:,:), ko_qoP(:,:,:), ko_qoF(:,:,:)
  real(RP), allocatable :: ko_mflxP(:,:,:,:), ko_mflxF(:,:,:,:), ko_mflxC(:,:,:,:), ko_ndP(:,:,:,:), ko_ndG(:,:,:,:), ko_ndF(:,:,:,:)
  real(RP), allocatable :: ko_nd0(:,:,:,:), ko_qrefP(:,:,:,:), ko_qrefF(:,:,:,:), ko_qfP(:,:,:,:), ko_qfF(:,:,:,:)
  real(RP), allocatable :: ko_qlP(:,:,:,:), ko_qaP(:,:,:,:)
  real(RP) :: ko_rc, ko_rcmin
  integer :: ko_pass, ko_ioff

  call SCALE_init('Dynamics average regression (#3430)')
  tracer_type = 'EULER'
  call get_command_argument(2, dynamics_type)
  large_dt = real(dt,DP)
  small_dt = large_dt / 3.0_DP
  averaging = .false.
  call PRC_CARTESC_setup
  call FILE_setup(PRC_myrank)
  call ATMOS_GRID_CARTESC_INDEX_setup(KMAX=10, IMAX=10, JMAX=2, IBLOCK=5, JBLOCK=1)
  call ATMOS_HYDROMETEOR_setup
  call ATMOS_HYDROMETEOR_regist(1, 0, ['QV','QC'], ['QV','QC'], ['kg/kg','kg/kg'], q0)
  ! REF is a negative offset within the same registration group, not an absolute ID.
  call TRACER_regist(parent, 2, [character(len=6) :: 'PARENT', 'CHILD'], &
       [character(len=16) :: 'reference mass', 'reference number'], &
       [character(len=5) :: 'kg/kg', '1/kg'], REF=[0,-1])
  child = parent + 1
  call AssertEqual('Reference tracer registration', parent, TRACER_REF(child))
  call TRACER_regist(stationary, 1, ['STATIC'], ['stationary tracer'], ['kg/kg'], ADVC=[.false.])
  ! PARAM_COMM_CARTESC is read from the configuration file given as the argument 3 if any (it
  ! replaces the namelist in the first file); the other namelists are read from the first file
  saved_conf = IO_FID_CONF
  if ( command_argument_count() >= 3 ) then
     call get_command_argument( 3, comm_conf )
     LOG_INFO("test_atmos_dyn_average",*) 'communication configuration: ', trim(comm_conf)
     open( newunit=fid_comm, file=trim(comm_conf), status="old", form="formatted", action="read" )
     IO_FID_CONF = fid_comm
  end if
  call COMM_setup
  call read_batch
  if ( command_argument_count() >= 3 ) then
     IO_FID_CONF = saved_conf
     close( fid_comm )
  end if
  ! the other namelists are read from the first file again: one read from the file of the
  ! communication would silently have its default values
  call get_command_argument( 1, first_conf )
  inquire( file=trim(first_conf), number=fid_first )
  call AssertEqual( 'configuration file connected after COMM_setup', fid_first, IO_FID_CONF )
  call read_test_conf
  call COMM_regist(KA, IA, JA, IHALO, JHALO, gid)
  call ATMOS_GRID_CARTESC_allocate
  if ( test_ndk .and. ndk_nbuf > 0 ) then
    ! the horizontal buffers of the generator (issue #4019)
    call AssertEqual('NDK_BUFFER_N with NDK_STRETCH', .true., test_ndk_stretch /= '')
    call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP, FZ=ndk_stretch_fz(), FZ_MAX=KMAX, &
         BUFFER_NX=ndk_nbuf, BUFFER_NY=ndk_nbuf, BUFFFACT_X=ndk_fbuf, BUFFFACT_Y=ndk_fbuf)
  else if ( test_ndk .and. test_ndk_stretch /= '' ) then
    call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP, FZ=ndk_stretch_fz(), FZ_MAX=KMAX)
    if ( ndk_czs /= 0.0_RP ) call ndk_shift_centres
  else if ( test_ndk .and. .not. test_ndk_uniform ) then
    call AssertEqual('KMAX of NDK_TEST at most 5', .true., KMAX <= size(ndk_fz))
    call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP, FZ=ndk_fz(1:KMAX), FZ_MAX=KMAX)
  else
    call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP)
  end if
  call ATMOS_DYN_Tstep_short_regist(trim(dynamics_type), VA, names, descs, units)

  allocate(state(KA,IA,JA,5), state_av(KA,IA,JA,5), tend(KA,IA,JA,5))
  allocate(q(KA,IA,JA,QA), q_av(KA,IA,JA,QA), source(KA,IA,JA,QA))
  allocate(prog(KA,IA,JA,VA))
  allocate(damp(KA,IA,JA,5+QA), alpha(KA,IA,JA,5+QA), bnd_iq(QA))
  allocate(phi(KA,IA,JA), gsqrt(KA,IA,JA,I_XYZ_MAX), j13g(KA,IA,JA,I_XYZ_MAX), j23g(KA,IA,JA,I_XYZ_MAX))
  allocate(mapf(IA,JA,2,I_XY_MAX), coriolis(IA,JA), offset_x(KA,JA,2), offset_y(KA,IA,2))
  allocate(ref_dens(KA,IA,JA), ref_pott(KA,IA,JA), ref_qv(KA,IA,JA), ref_pres(KA,IA,JA))
  allocate(aq_r(QA), aq_cv(QA), aq_cp(QA), aq_mass(QA))
  prog = 0.0_RP
  damp = 0.0_RP
  alpha = 0.0_RP
  bnd_iq = -1
  phi = 0.0_RP
  gsqrt = 1.0_RP
  j13g = 0.0_RP
  j23g = 0.0_RP
  mapf = 1.0_RP
  coriolis = 0.0_RP
  offset_x = 0.0_RP
  offset_y = 0.0_RP
  aq_r = TRACER_R(1:QA)
  aq_cv = TRACER_CV(1:QA)
  aq_cp = TRACER_CP(1:QA)
  aq_mass = TRACER_MASS(1:QA)
  call initialize(.false.)

  ! Tracer transport uses the common FVM implementation for all fast solvers.
  call ATMOS_DYN_setup(trim(short_type), trim(tracer_type), 'EULER', 'FVM-HEVE', 'FVM-HEVE', trim(dynamics_type), &
       flux_type, flux_type_tracer, state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, &
       prog, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDX, RCDY, RFDX, RFDY, coriolis, mapf, gsqrt, &
       10.0_RP, 0.0_RP, CZ, FZ, dt, real(small_dt,RP), J33G=1.0_RP, J13G=j13g, J23G=j23g)
  ! the checks of FVM-HEVI are written for IMPLICIT_SCHEME = "BACKWARD", which the configuration file must give
  ! (the default is "CENTERED", issue #4111)
  if ( trim(dynamics_type) == 'FVM-HEVI' ) then
    call AssertEqual('IMPLICIT_SCHEME of FVM-HEVI is CENTERED', .false., ATMOS_DYN_Tstep_short_fvm_hevi_centered)
  end if
  call check_groups

  ! the map factors in 2-D (#3796, #3805): only these checks with MAPF_TEST. HEVI checks the equation with a
  ! tolerance of 1e-6 in the debug builds, which the state of these checks exceeds in single precision
  ! (as with the numerical filter below): the HEVI schemes and HIVI are checked in double precision only.
  if ( test_ndk ) then
    ! the numerical filter with few levels (issue #3871): only these checks with NDK_TEST
    call AssertEqual('EVAL_TYPE_NUMFILTER = "FILTER" with NDK_TEST', 'FILTER', trim(eval_type))
    call check_ndk_stab_ratio
    do n = 1, size(ndk_laps)
      if ( ndk_laps(n) > 0 ) then
        if ( ndk_nbuf > 0 ) then
          ! the horizontal buffers: only the horizontal checks (issue #4019)
          call check_ndk_buf(ndk_laps(n))
          cycle
        end if
        if ( test_ndk_uniform .or. test_ndk_stretch == 'SYMMETRIC' ) call check_ndk_flip(ndk_laps(n))
        ! check_ndk is sized for few levels: its state grows with k, and its controls at the bottom are not above
        ! 1E3 times its tolerance with 40 levels in single precision
        if ( test_ndk_stretch == '' ) call check_ndk(ndk_laps(n))
        ! the filter without the reference state (issue #4048)
        if ( test_ndk_dev .and. trim(dynamics_type) == 'FVM-HEVE' ) call check_numfilter_dev(ndk_laps(n), test_ndk_uniform)
        if ( KMAX >= 3 ) then
          call check_ndk_damp(ndk_laps(n), ndk_eigw_ref(n))
          call check_ndk_full(ndk_laps(n), ndk_eigc_ref(n))
        else
          call check_ndk_eig_k2(ndk_laps(n), ndk_eigc_ref(n))
        end if
      end if
    end do
  else if ( test_mapf_2d ) then
    call AssertEqual('2-D configuration of MAPF_TEST', .true., PRC_TwoD)
    if ( trim(dynamics_type) == 'FVM-HEVE' .or. RP == DP ) then
      call check_mapf_coef
      call check_mapf_uniform(.false.)
      call check_mapf_uniform(.true.)
      call check_mapf_conserve(.false.)
      call check_mapf_conserve(.true.)
      call check_mapf_metric(.false., .false.)
      call check_mapf_metric(.true., .false.)
      call check_mapf_metric(.false., .true.)
    else
      LOG_INFO("test_atmos_dyn_average",*) 'the checks of the map factors in 2-D are skipped: ', &
                                           trim(dynamics_type), ' in single precision'
    end if
  else
    allocate(average_answer(KA,IA,JA,5))
    ! An independent reference: average three individually completed short steps.
    ! HEVI-SplitExplicit evaluates slow terms once per large stage, so its
    ! short-step reference is intentionally not a sequence of separate large steps.
    ! Separate calls also reset fixed physical boundaries between steps; restrict
    ! this evolving-flow reference to periodic grids. All grids check halos below.
    if ( trim(dynamics_type) /= 'FVM-HEVI-SplitExplicit' .and. PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) then
      call initialize(.true.)
      ! Accelerate the flow so the short-step mean cannot equal the endpoint.
      tend(:,:,:,3) = 3.0_RP
      average_answer = 0.0_RP
      large_dt = small_dt
      do n = 1, 3
        call advance(.false., .false., 0.0_RP, 0.0_RP)
        average_answer = average_answer + state / 3.0_RP
      enddo
      call initialize(.true.)
      tend(:,:,:,3) = 3.0_RP
      large_dt = real(dt,DP)
      averaging = .true.
      call advance(.false., .false., 0.0_RP, 0.0_RP)
      call AssertEqual('Short-step average', average_answer(KS:KE,IS:IE,JS:JE,:), &
           state_av(KS:KE,IS:IE,JS:JE,:), precision(1.0_RP)-4, -10)
      call AssertEqual('Average differs from endpoint', .true., &
           maxval(abs(state_av(KS:KE,IS:IE,JS:JE,3) - state(KS:KE,IS:IE,JS:JE,3))) > 0.1_RP)
    endif

    do nlarge = 1, size(large_types)
      call ATMOS_DYN_Tinteg_large_setup(trim(large_types(nlarge)))
      call initialize(.true.)
      state_av = -123.0_RP
      q_av = -456.0_RP
      averaging = .true.
      call advance(.false., .false., 0.0_RP, 0.0_RP)
      ! A fresh exchange of the returned average is an oracle for both halo
      ! layers and corners. It must not alter any returned cell, including faces.
      average_answer = state_av
      do n = 1, 5
        call COMM_vars8(average_answer(:,:,:,n), n)
        call COMM_wait(average_answer(:,:,:,n), n, .false.)
      enddo
      call AssertEqual(trim(large_types(nlarge))//' average halos', average_answer, state_av)
      do n = 1, 5
        if ( n == 2 ) then
          call AssertEqual('Bottom MOMZ halo', 0.0_RP, maxval(abs(state_av(1:KS-1,:,:,n))))
          call AssertEqual('Top MOMZ halo', 0.0_RP, maxval(abs(state_av(KE+1:KA,:,:,n))))
        else
          do k = 1, KS-1
            call AssertEqual('Bottom average halo', state_av(KS,:,:,n), state_av(k,:,:,n))
          enddo
          do k = KE+1, KA
            call AssertEqual('Top average halo', state_av(KE,:,:,n), state_av(k,:,:,n))
          enddo
        endif
      enddo
      do iq = 1, QA
      do k = 1, KA
        ! the index in a variable: gfortran 15.2 with bounds checking rejects min(max(k,KS),KE) as a section subscript (#4050)
        ksrc = min( max( k, KS ), KE )
        call AssertEqual('Completed tracer snapshot', q(ksrc,:,:,iq), q_av(k,:,:,iq))
      enddo
      enddo
    enddo

    ! The numerical filter (#3582): the tracers must be advected with the mass flux that changed the
    ! density, including that of the filter with EVAL_TYPE_NUMFILTER = "FILTER" (run_numfilter*.conf),
    ! so that a uniform mixing ratio stays uniform. Also with the fourth-order filter
    ! (ND_LAPLACIAN_NUM = 4), whose calc_numdiff exchanges between the fluxes of the variables.
    ! The references without the filter (ND_COEF = 0) are made first; with "FILTER", the filter has its
    ! own work array, and does not leave its fluxes in num_diff (#3597): check_numfilter_history.
    ! HEVI checks the equation with a tolerance of 1e-6 in the debug builds, which the perturbed
    ! density exceeds in single precision: the HEVI schemes are checked in double precision only.
    if ( trim(dynamics_type) == 'FVM-HEVE' .or. RP == DP ) then
      allocate(dens_ref(KA,IA,JA,size(large_types)), q_init(KA,IA,JA,QA))
      averaging = .false.
      do nlarge = 1, size(large_types)
        call ATMOS_DYN_Tinteg_large_setup(trim(large_types(nlarge)))
        call initialize_numfilter
        call advance(.false., .false., 0.0_RP, 0.0_RP)
        dens_ref(:,:,:,nlarge) = state(:,:,:,1)
      enddo
      call check_numfilter_history
      do nlarge = 1, size(large_types)
        call ATMOS_DYN_Tinteg_large_setup(trim(large_types(nlarge)))
        call check_numfilter_cwc(.false.)
        call check_numfilter_cwc(.true.)
        nd_lap = 4
        call check_numfilter_cwc(.false.)
        nd_lap = 2
      enddo
      deallocate(dens_ref, q_init)
    endif

    ! The tracer fluxes without the numerical diffusion (issue #3869), independent of the scheme
    if ( trim(dynamics_type) == 'FVM-HEVE' ) then
      call check_tracer_nd_switch
      call check_tracer_nd_large
      ! the tracer step with the mass fluxes in [kg/s] against its present form (issue #3869)
      call check_tracer_kgs_oracle_2d
    end if

    ! The tracers of ATMOS_DYN with the mean mass flux in [kg/s] (issue #3869); in double precision only for the HEVI
    ! schemes and HIVI, as the numerical filter above (the perturbed density)
    if ( trim(dynamics_type) == 'FVM-HEVE' .or. RP == DP ) then
      call check_tracer_kgs_large
    end if

    ! The filter applied directly (EVAL_TYPE_NUMFILTER = "FILTER"; #3597), independent of the scheme
    if ( eval_type == 'FILTER' ) then
      if ( .not. allocated(q_init) ) allocate(q_init(KA,IA,JA,QA))
      call check_apply_numfilter(2, .false.)
      call check_apply_numfilter(2, .true.)
      call check_apply_numfilter(4, .false.)
      call check_apply_numfilter(4, .true.)
      deallocate(q_init)
      ! the filter without the reference state in 2-D (issue #4048; run_numfilter_2d.conf and
      ! run_numfilter_2d_nonperiodic.conf, uniform grids), independent of the scheme
      if ( PRC_TwoD .and. trim(dynamics_type) == 'FVM-HEVE' ) then
        do n = 1, 4
          call check_numfilter_dev(n, .true.)
        end do
      end if
    endif

    ! The density nudging of the column-mass anomaly (#3725): the operator with and without the upper
    ! sponge, and in the dynamics (in double precision only for the HEVI schemes, as above)
    call check_denscol_operator(.true.)
    call check_denscol_operator(.false.)
    if ( trim(dynamics_type) == 'FVM-HEVE' .or. RP == DP ) then
      call check_denscol_dyn
    endif
  end if

  call ATMOS_DYN_finalize
  ! the array registered by check_groups is released by ATMOS_DYN_finalize (COMM_vars_finalize)
  if ( allocated(probe) ) then
    !$acc exit data delete(probe)
    deallocate(probe)
  end if
  call ATMOS_GRID_CARTESC_finalize
  call COMM_finalize
  call PRC_CARTESC_finalize
  call SCALE_finalize

contains
  ! COMM_USE_BATCH of the configuration of the communication (read by COMM_setup)
  subroutine read_batch
    integer :: COMM_vsize_max, COMM_vsize_max_pc
    logical :: COMM_USE_MPI_PC, COMM_USE_MPI_ONESIDED, COMM_USE_PC_LAYOUT2, COMM_USE_BATCH, COMM_USE_NONPC_LAYOUT2, COMM_USE_NONPC_BATCH
    integer :: COMM_nsend_posted_max
    logical :: COMM_USE_PROGRESS
    namelist / PARAM_COMM_CARTESC / &
       COMM_vsize_max, &
       COMM_vsize_max_pc, &
       COMM_USE_MPI_PC, &
       COMM_USE_MPI_ONESIDED, &
       COMM_USE_PC_LAYOUT2, &
       COMM_USE_BATCH, &
       COMM_USE_NONPC_LAYOUT2, &
       COMM_USE_NONPC_BATCH, &
       COMM_nsend_posted_max, &
       COMM_USE_PROGRESS
    integer :: ierr
    ! the defaults of COMM_setup (issue #3615)
    COMM_USE_MPI_PC = .true.
#ifdef __FUJITSU
    COMM_USE_MPI_ONESIDED = .true.
#else
    COMM_USE_MPI_ONESIDED = .false.
#endif
#ifdef _OPENACC
    COMM_USE_MPI_ONESIDED = .false.
    COMM_USE_BATCH = .true.
#else
    COMM_USE_BATCH = .false.
#endif
    COMM_USE_PROGRESS = .false.
    rewind( IO_FID_CONF )
    read( IO_FID_CONF, nml=PARAM_COMM_CARTESC, iostat=ierr )
    if ( ierr > 0 ) call AssertEqual( 'PARAM_COMM_CARTESC read by the test', 0, ierr )
    ! the batch is not used in 2-D: the groups are checked only
    batch = COMM_USE_BATCH .and. COMM_USE_MPI_PC .and. .not. COMM_USE_MPI_ONESIDED .and. .not. PRC_TwoD
  end subroutine read_batch

  ! the namelist of the test in the first configuration file
  subroutine read_test_conf
    character(len=H_SHORT) :: TINTEG_SHORT_TYPE
    logical :: MAPF_TEST
    logical :: NDK_TEST
    logical :: NDK_UNIFORM
    logical :: NDK_DEV
    integer :: NDK_LAPLACIAN_NUM(5)
    character(len=16) :: NDK_STRETCH
    integer :: NDK_AMP_CONTROL(5)
    integer :: NDK_STAB_CONTROL(5)
    integer :: NDK_AMP_CONTROL_F(5)
    integer :: NDK_BUFFER_N
    real(RP) :: NDK_BUFFFACT
    real(RP) :: NDK_STEP_DZ
    real(RP) :: NDK_GROWTH
    integer :: NDK_FLAT_N
    real(RP) :: NDK_CZ_SHIFT
    real(RP) :: NDK_EIG_C(5)
    real(RP) :: NDK_EIG_W(5)
    namelist / PARAM_TEST_ATMOS_DYN_AVERAGE / &
       TINTEG_SHORT_TYPE, &
       MAPF_TEST, &
       NDK_TEST, &
       NDK_UNIFORM, &
       NDK_DEV, &
       NDK_LAPLACIAN_NUM, &
       NDK_STRETCH, &
       NDK_AMP_CONTROL, &
       NDK_STAB_CONTROL, &
       NDK_AMP_CONTROL_F, &
       NDK_BUFFER_N, &
       NDK_BUFFFACT, &
       NDK_STEP_DZ, &
       NDK_GROWTH, &
       NDK_FLAT_N, &
       NDK_CZ_SHIFT, &
       NDK_EIG_C, &
       NDK_EIG_W
    character(len=H_SHORT) :: EVAL_TYPE_NUMFILTER
    namelist / ATMOS_DYN_TSTEP_LARGE_FVM_HEVE / &
       EVAL_TYPE_NUMFILTER
    integer :: ierr
    TINTEG_SHORT_TYPE = 'EULER'
    MAPF_TEST = .false.
    NDK_TEST = .false.
    NDK_UNIFORM = .false.
    NDK_DEV = .false.
    NDK_LAPLACIAN_NUM(:) = 0
    NDK_STRETCH = ''
    NDK_AMP_CONTROL(:) = 0
    NDK_STAB_CONTROL(:) = 0
    NDK_AMP_CONTROL_F(:) = 0
    NDK_BUFFER_N = 0
    NDK_BUFFFACT = 1.0_RP
    NDK_STEP_DZ = 400.0_RP
    NDK_GROWTH = 1.2_RP
    NDK_FLAT_N = 1
    NDK_CZ_SHIFT = 0.0_RP
    NDK_EIG_C(:) = 0.0_RP
    NDK_EIG_W(:) = 0.0_RP
    rewind( IO_FID_CONF )
    read( IO_FID_CONF, nml=PARAM_TEST_ATMOS_DYN_AVERAGE, iostat=ierr )
    if ( ierr > 0 ) call AssertEqual( 'PARAM_TEST_ATMOS_DYN_AVERAGE read by the test', 0, ierr )
    short_type = TINTEG_SHORT_TYPE
    test_mapf_2d = MAPF_TEST
    test_ndk = NDK_TEST
    test_ndk_uniform = NDK_UNIFORM
    test_ndk_dev = NDK_DEV
    ndk_laps(:) = NDK_LAPLACIAN_NUM(:)
    test_ndk_stretch = NDK_STRETCH
    ndk_amp_ctl(:) = NDK_AMP_CONTROL(:)
    ndk_stab_ctl(:) = NDK_STAB_CONTROL(:)
    ndk_amp_ctl_f(:) = NDK_AMP_CONTROL_F(:)
    ndk_nbuf = NDK_BUFFER_N
    ndk_fbuf = NDK_BUFFFACT
    ndk_dz_step = NDK_STEP_DZ
    ndk_grow = NDK_GROWTH
    ndk_nflat = NDK_FLAT_N
    call AssertEqual('NDK_FLAT_N at least 1', .true., ndk_nflat >= 1)
    ndk_czs = NDK_CZ_SHIFT
    call AssertEqual('NDK_CZ_SHIFT only with NDK_STRETCH (not SYMMETRIC: the shift breaks the flip), within the layer', &
                     .true., ndk_czs == 0.0_RP .or. &
                     ( NDK_STRETCH /= '' .and. NDK_STRETCH /= 'SYMMETRIC' .and. NDK_BUFFER_N == 0 .and. abs(ndk_czs) < 0.5_RP ))
    ndk_eigc_ref(:) = NDK_EIG_C(:)
    ndk_eigw_ref(:) = NDK_EIG_W(:)
    call AssertEqual('NDK_BUFFER_N only with NDK_TEST', .true., test_ndk .or. ndk_nbuf == 0)
    call AssertEqual('NDK_UNIFORM only with NDK_TEST', .true., test_ndk .or. .not. test_ndk_uniform)
    call AssertEqual('NDK_DEV only with NDK_TEST, without NDK_STRETCH and NDK_BUFFER_N', .true., .not. test_ndk_dev &
                     .or. ( test_ndk .and. test_ndk_stretch == '' .and. ndk_nbuf == 0 ))
    call AssertEqual('NDK_STRETCH only with NDK_TEST, without NDK_UNIFORM', .true., &
                     test_ndk_stretch == '' .or. ( test_ndk .and. .not. test_ndk_uniform ))
    call AssertEqual('NDK_STRETCH GEOMETRIC, SURFACE, STEP or SYMMETRIC', .true., &
                     test_ndk_stretch == '' .or. test_ndk_stretch == 'GEOMETRIC' .or. test_ndk_stretch == 'SURFACE' &
                     .or. test_ndk_stretch == 'STEP' .or. test_ndk_stretch == 'SYMMETRIC')
    LOG_INFO("test_atmos_dyn_average",*) 'NDK_TEST: ', test_ndk, ', NDK_UNIFORM: ', test_ndk_uniform, ', NDK_DEV: ', test_ndk_dev, &
                                         ', NDK_LAPLACIAN_NUM: ', ndk_laps, ', NDK_STRETCH: ', trim(test_ndk_stretch), &
                                         ', NDK_AMP_CONTROL: ', ndk_amp_ctl, ', NDK_STAB_CONTROL: ', ndk_stab_ctl, &
                                         ', NDK_AMP_CONTROL_F: ', ndk_amp_ctl_f, ', NDK_BUFFER_N: ', ndk_nbuf, &
                                         ', NDK_BUFFFACT: ', ndk_fbuf
    LOG_INFO("test_atmos_dyn_average",*) 'NDK_STEP_DZ: ', ndk_dz_step, ', NDK_GROWTH: ', ndk_grow, &
                                         ', NDK_FLAT_N: ', ndk_nflat, ', NDK_EIG_C: ', ndk_eigc_ref, ', NDK_EIG_W: ', ndk_eigw_ref, &
                                         ', NDK_CZ_SHIFT: ', ndk_czs
    LOG_INFO("test_atmos_dyn_average",*) 'short time integration: ', trim(short_type), ', MAPF_TEST: ', test_mapf_2d
    ! the namelist of the large step (read again by its setup)
    EVAL_TYPE_NUMFILTER = 'TENDENCY'
    rewind( IO_FID_CONF )
    read( IO_FID_CONF, nml=ATMOS_DYN_TSTEP_LARGE_FVM_HEVE, iostat=ierr )
    if ( ierr > 0 ) call AssertEqual( 'ATMOS_DYN_TSTEP_LARGE_FVM_HEVE read by the test', 0, ierr )
    eval_type = EVAL_TYPE_NUMFILTER
    LOG_INFO("test_atmos_dyn_average",*) 'EVAL_TYPE_NUMFILTER: ', trim(eval_type)
  end subroutine read_test_conf

  ! The groups of the persistent exchanges declared in the setup of the dynamics (issue #3594): all
  ! the persistent variables of the grid are queried (COMM_get_pc_info), up to an array registered
  ! here after the setup. The members of the groups are counted by the size of their group, and
  ! must be in the state of the configuration (batch with COMM_USE_BATCH, checked otherwise)
  subroutine check_groups
    integer :: vid, vid_probe, vsize_max, nreq, gstate, nreq_group, nmem_group
    integer :: NMAX ! the largest group: the 15 fluxes of the numerical filter, or the tracers
    integer, allocatable :: nmem(:), expect(:)
    integer :: nstage, m, nbnd
    integer :: nbatch, ncheck
    character(len=128) :: label

    allocate( probe(KA,IA,JA) )
    probe(:,:,:) = 0.0_RP
    !$acc enter data copyin(probe)
    vid_probe = 1
    call COMM_vars8_init( 'probe', probe, vid_probe, gid )
    vsize_max = COMM_get_vsize_max()
    if ( vid_probe <= vsize_max ) then
       LOG_INFO("test_atmos_dyn_average",*) 'persistent communication is not used: the groups are not checked'
       return
    end if

    NMAX = max( 15, QA )
    allocate( nmem(NMAX), expect(NMAX) )
    nmem(:) = 0
    nbatch = 0
    ncheck = 0
    do vid = vsize_max + 1, vid_probe - 1
       call COMM_get_pc_info( vid, nreq=nreq, state=gstate, nreq_group=nreq_group, nmem_group=nmem_group, gid=gid )
       select case ( gstate )
       case ( COMM_PC_GROUP_NONE )
          call AssertEqual( 'size of the group of a variable not in a group', 0, nmem_group )
       case ( COMM_PC_GROUP_CHECK )
          ncheck = ncheck + 1
          call AssertEqual( 'requests of a group not in batch', 0, nreq_group )
       case ( COMM_PC_GROUP_BATCH )
          nbatch = nbatch + 1
          ! a process without neighbours (one process, not periodic) has no request
          if ( PRC_HAS_W .or. PRC_HAS_E .or. PRC_HAS_S .or. PRC_HAS_N ) then
             call AssertEqual( 'requests of a group in batch (1 to 16)', .true., nreq_group >= 1 .and. nreq_group <= 16 )
          else
             call AssertEqual( 'requests of a group in batch without neighbours', 0, nreq_group )
          end if
       end select
       if ( gstate /= COMM_PC_GROUP_NONE ) then
          call AssertEqual( 'size of a group (1 to the largest)', .true., nmem_group >= 1 .and. nmem_group <= NMAX )
          nmem(nmem_group) = nmem(nmem_group) + 1
       end if
    end do

    ! the expected members (VA = 0 in FVM: the groups of PROG have no member, and are not checked)
    call AssertEqual( 'VA of the FVM dynamics', 0, VA )
    select case ( short_type )
    case ( 'RK3' )
       nstage = 2
    case ( 'RK4' )
       nstage = 3
    case default
       nstage = 0
    end select
    expect(:) = 0
    expect(5) = 5 + 5 * nstage                           ! large step (DENS to RHOT), short step (each stage)
    if ( PRC_TwoD ) then
       expect(2)  = 2 + 2                                ! mass flux, numerical filter of a tracer (without x)
       expect(10) = 10                                   ! numerical filter (without x)
    else
       expect(3)  = 3 + 3                                ! mass flux, numerical filter of a tracer
       expect(15) = 15                                   ! numerical filter
    end if
    expect(3) = expect(3) + 3 + 3                        ! tendencies of the large step (two groups)
    if ( trim(dynamics_type) == 'FVM-HEVI-SplitExplicit' ) expect(2) = expect(2) + 2 ! DDENS, DRHOT
    ! FVM-HEVI and FVM-HEVE (issue #3869):
    ! the velocities of the short step, and the held mass fluxes at the lateral boundaries of the large step
    ! (3-D; two for each direction that is not periodic)
    if ( PRC_TwoD ) then
       expect(1) = expect(1) + 1                      ! VELY
    else
       expect(2) = expect(2) + 2                      ! VELX, VELY
       nbnd = 0
       if ( .not. PRC_PERIODIC_X ) nbnd = nbnd + 2
       if ( .not. PRC_PERIODIC_Y ) nbnd = nbnd + 2
       if ( nbnd > 0 ) expect(nbnd) = expect(nbnd) + nbnd
    end if
#ifdef _OPENACC
    ! the large step exchanges the new variables (NV_DENS to NV_RHOT, always on the device)
    if ( acc_is_present(q) ) expect(QA) = expect(QA) + QA ! tracers of the large step
#else
    expect(QA) = expect(QA) + QA                         ! tracers of the large step
#endif
    do m = 1, NMAX
       write(label,'(a,i0,a,l1,a)') 'members of the groups of ', m, ' members (2-D: ', PRC_TwoD, ')'
       call AssertEqual( trim(label), expect(m), nmem(m) )
    end do
    if ( batch ) then
       call AssertEqual( 'members of the groups in batch', sum(expect(2:NMAX)), nbatch )
       call AssertEqual( 'members of the groups checked', expect(1), ncheck )
    else
       call AssertEqual( 'members of the groups in batch', 0, nbatch )
       call AssertEqual( 'members of the groups checked', sum(expect(:)), ncheck )
    end if
    LOG_INFO("test_atmos_dyn_average",*) 'members of the groups by the size of the group: ', nmem(:), &
                                         ', checked: ', ncheck, ', batch: ', nbatch
  end subroutine check_groups

  subroutine initialize(moving)
    logical, intent(in) :: moving
    state = 0.0_RP
    state(:,:,:,1) = 1.25_RP
    state(:,:,:,5) = 300.0_RP
    if ( moving ) then
      state(:,:,:,3) = 62.5_RP
      state(:,:,:,4) = -25.0_RP
    end if
    q = 0.0_RP
    q(:,:,:,parent) = 0.2_RP
    q(:,:,:,child) = 0.1_RP
    q(:,:,:,stationary) = 0.3_RP
    if ( moving ) then
      do j = 1, JA
      do i = 1, IA
      do k = 1, KA
        phase = 2.0_RP * acos(-1.0_RP) * real(i-IS,RP) / real(IE-IS+1,RP)
        q(k,i,j,parent) = 0.2_RP + 0.05_RP*sin(phase)
        q(k,i,j,child) = 0.1_RP + 0.02_RP*cos(phase)
      end do
      end do
      end do
    end if
    source = 0.0_RP
    tend = 0.0_RP
    ref_dens = state(:,:,:,1)
    ref_pott = 240.0_RP
    ref_qv = 0.0_RP
    ref_pres = 1000.0_RP
    call exchange_tracers
  end subroutine initialize

  ! The initial state of the checks of the numerical filter: uniform mixing ratios of the advected
  ! tracers and a density with 2-grid noise, which the filter (ND_USE_RS = .true.) smooths.
  subroutine initialize_numfilter
    call initialize(.true.)
    q(:,:,:,q0) = 0.01_RP
    q(:,:,:,q0+1) = 0.001_RP
    q(:,:,:,parent) = 0.2_RP
    q(:,:,:,child) = 0.1_RP
    call exchange_tracers
    call perturb_density
    q_init = q
  end subroutine initialize_numfilter

  ! A 2-grid noise of the density; ref_dens is kept uniform. IMAX and JMAX are even, so that the
  ! parity is continuous across the ranks.
  subroutine perturb_density
    integer :: n
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      state(k,i,j,1) = 1.25_RP * ( 1.0_RP + 0.02_RP * real( (-1)**(k+i+j), RP ) )
    end do
    end do
    end do
    state(:,:,:,5) = 300.0_RP * state(:,:,:,1)
    do n = 1, 5
      call COMM_vars8(state(:,:,:,n), n)
      call COMM_wait(state(:,:,:,n), n, .false.)
    end do
  end subroutine perturb_density

  ! Conservation with the numerical filter: a uniform mixing ratio of the advected tracers stays
  ! uniform. The tracer STATIC is not advected, so that its mixing ratio follows the density.
  ! A uniform potential temperature stays uniform too: the filter transports it with its mass flux (#3597).
  subroutine check_numfilter_cwc(limit_flux)
    logical, intent(in) :: limit_flux
    character(len=64) :: label
    write(label,'(a,a,l1,a,i0,a)') trim(large_types(nlarge)), ' (FCT=', limit_flux, ', order ', nd_lap, ')'
    call initialize_numfilter
    call advance(.false., limit_flux, 0.1_RP, 0.0_RP)
    call AssertEqual('Numerical filter is active '//trim(label), .true., &
         maxval(abs(state(KS:KE,IS:IE,JS:JE,1) - dens_ref(KS:KE,IS:IE,JS:JE,nlarge))) > 1.0E-4_RP)
    do iq = 1, QA
      if ( .not. TRACER_ADVC(iq) ) cycle
      call AssertEqual('Uniform tracer with the numerical filter '//trim(label)//' '//trim(TRACER_NAME(iq)), &
           q_init(KS:KE,IS:IE,JS:JE,iq), q(KS:KE,IS:IE,JS:JE,iq), merge(12, 4, RP == DP), -10)
    enddo
    call AssertEqual('Uniform potential temperature with the numerical filter '//trim(label), &
         spread(spread(spread(300.0_RP, 1, KE-KS+1), 2, IE-IS+1), 3, JE-JS+1), &
         state(KS:KE,IS:IE,JS:JE,5) / state(KS:KE,IS:IE,JS:JE,1), merge(12, 4, RP == DP), -10)
  end subroutine check_numfilter_cwc

  ! The fluxes of the filter must not be left for the next call (HEVI-SplitExplicit used them as a
  ! tendency in the next large step): two calls from the same state give the same result.
  ! These are the first calls with ND_COEF > 0 in the job.
  subroutine check_numfilter_history
    real(RP), allocatable :: state1(:,:,:,:), q1(:,:,:,:)
    allocate(state1(KA,IA,JA,5), q1(KA,IA,JA,QA))
    call initialize_numfilter
    call advance(.false., .false., 0.1_RP, 0.0_RP)
    state1 = state
    q1 = q
    call initialize_numfilter
    call advance(.false., .false., 0.1_RP, 0.0_RP)
    call AssertEqual('Numerical filter independent of the previous call', &
         state1(KS:KE,IS:IE,JS:JE,:), state(KS:KE,IS:IE,JS:JE,:))
    call AssertEqual('Numerical filter independent of the previous call (tracers)', &
         q1(KS:KE,IS:IE,JS:JE,:), q(KS:KE,IS:IE,JS:JE,:))
    deallocate(state1, q1)
  end subroutine check_numfilter_history

  ! The tracer fluxes without the numerical diffusion (issue #3869): with FLAG_NUM_DIFF = .false., the tracer
  ! step (ATMOS_DYN_Tstep_tracer), the tracer integrators EULER, RK3WS2002 and LINRK3s (ATMOS_DYN_Tinteg_tracer)
  ! and the step with a reference tracer (TRACER_REF, ATMOS_DYN_Tstep_tracer_fvm_heve_ref) must not read
  ! num_diff, and must equal bitwise the calls with num_diff = 0 and FLAG_NUM_DIFF = .true. (what ATMOS_DYN did
  ! with ND_COEF_Q = 0, where num_diff_q is zero): with and without FCT (not for the reference tracer), in 3-D
  ! and in 2-D (PRC_TwoD), for schemes of the tracers of the orders 2 to 4. The controls: a non-zero num_diff
  ! with FLAG_NUM_DIFF = .true. changes the fluxes of each direction and the result, and each integrator with
  ! FLAG_NUM_DIFF = .true. equals its replay with ATMOS_DYN_Tstep_tracer (replay_tinteg_tracer), which passes
  ! .true. in every stage (equal within the rounding in the OpenACC builds): an integrator that drops the flag
  ! in one of its stages fails one of them. The schemes of the fluxes and the tracer integrator of the job are
  ! set back at the end. The fluxes are integrated over the faces [kg/s] (their values are free) and the masses
  ! of the cells VOL_XYZ DENS [kg] are given on the inner cells only (UNDEF elsewhere), as in the large step.
  subroutine check_tracer_nd_switch
    use scale_const, only: UNDEF => CONST_UNDEF
    use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYZ
    use scale_atmos_dyn_fvm_flux, only: ATMOS_DYN_FVM_flux_setup
    use scale_atmos_dyn_tstep_tracer, only: ATMOS_DYN_Tstep_tracer
    use scale_atmos_dyn_tinteg_tracer, only: ATMOS_DYN_Tinteg_tracer, ATMOS_DYN_Tinteg_tracer_setup, &
       ATMOS_DYN_Tinteg_tracer_finalize
    use scale_atmos_dyn_tstep_tracer_fvm_heve_ref, only: ATMOS_DYN_Tstep_tracer_fvm_heve_ref
    character(len=16), parameter :: schemes(4) = [ character(len=16) :: 'CD2', 'UD3', 'CD4', 'UD3KOREN1993' ]
    character(len=16), parameter :: modes(5) = [ character(len=16) :: 'step', 'EULER', 'RK3WS2002', 'LINRK3s', &
                                                 'reference' ]
    real(RP), parameter :: dtl = 1.0_RP
    real(RP), allocatable :: qtrc_i(:,:,:), qtrc0_i(:,:,:), rhoq_t(:,:,:), dens0_i(:,:,:), dens_i(:,:,:)
    real(RP), allocatable :: mflx_i(:,:,:,:), qflx_r(:,:,:,:), nd(:,:,:,:), ndx(:,:,:,:)
    real(RP), allocatable :: d0_i(:,:,:), d_i(:,:,:), qo(:,:,:,:), qf(:,:,:,:,:)
    real(RP) :: fx, fy, fz, diff, afac
    logical :: fct, flag, bnd(4), integ
    integer :: ns, mode, ifct, nc, nce, ii, jj, kk, n
    character(len=80) :: label
    character(len=6), parameter :: dname(3) = [ 'QFLX_Z', 'QFLX_X', 'QFLX_Y' ]

    allocate(qtrc_i(KA,IA,JA), qtrc0_i(KA,IA,JA), rhoq_t(KA,IA,JA), dens0_i(KA,IA,JA), dens_i(KA,IA,JA))
    allocate(mflx_i(KA,IA,JA,3), qflx_r(KA,IA,JA,3), nd(KA,IA,JA,3), ndx(KA,IA,JA,3))
    allocate(d0_i(KA,IA,JA), d_i(KA,IA,JA), qo(KA,IA,JA,4), qf(KA,IA,JA,3,4))

    do jj = 1, JA
    do ii = 1, IA
      fx = sin( 0.7_RP * real(ii,RP) )
      fy = cos( 0.9_RP * real(jj,RP) )
      do kk = 1, KA
        fz = sin( 0.5_RP * real(kk,RP) )
        dens0_i(kk,ii,jj) = 1.2_RP - 0.02_RP * real(kk,RP) + 0.01_RP * fx * fz
        dens_i (kk,ii,jj) = dens0_i(kk,ii,jj) * ( 1.0_RP + 0.002_RP * fy )
        ! a jump, on which FCT limits the fluxes
        qtrc0_i(kk,ii,jj) = 0.01_RP * ( 1.0_RP + 0.3_RP * fx * fy + 0.2_RP * fz ) &
                          + merge( 0.02_RP, 0.0_RP, mod(ii+jj+kk,5) == 0 )
        qtrc_i (kk,ii,jj) = qtrc0_i(kk,ii,jj) * ( 1.0_RP - 0.05_RP * fx + 0.04_RP * fy * fz )
        rhoq_t (kk,ii,jj) = 1.0E-6_RP * fx * fz
        mflx_i(kk,ii,jj,ZDIR) = 0.3_RP * fx * fy
        mflx_i(kk,ii,jj,XDIR) = 2.0_RP + fx
        mflx_i(kk,ii,jj,YDIR) = -1.5_RP + fy * fz
        nd(kk,ii,jj,ZDIR) = 1.0E-3_RP * cos( 0.3_RP * real(kk+ii,RP) )
        nd(kk,ii,jj,XDIR) = 1.0E-3_RP * sin( 0.4_RP * real(kk+jj,RP) )
        nd(kk,ii,jj,YDIR) = 1.0E-3_RP * cos( 0.6_RP * real(ii+jj+kk,RP) )
      end do
    end do
    end do
    mflx_i(1:KS-1,:,:,ZDIR) = 0.0_RP
    mflx_i(KE:KA ,:,:,ZDIR) = 0.0_RP
    nd(1:KS-1,:,:,ZDIR) = 0.0_RP
    nd(KE:KA ,:,:,ZDIR) = 0.0_RP
    if ( PRC_TwoD ) then
      mflx_i(:,:,:,XDIR) = 0.0_RP
      nd(:,:,:,XDIR) = 0.0_RP
    end if
    ! the mass fluxes and num_diff integrated over the faces [kg/s]: the values above times an area of a cell, so that
    ! num_diff changes the tracer by more than the rounding also in single precision (D = VOL_XYZ DENS)
    afac = VOL_XYZ(KS,IS,JS) / CDZ(KS)
    mflx_i(:,:,:,:) = afac * mflx_i(:,:,:,:)
    nd(:,:,:,:) = afac * nd(:,:,:,:)
    qflx_r(:,:,:,:) = 0.2_RP * mflx_i(:,:,:,:)
    d0_i(:,:,:) = UNDEF
    d_i (:,:,:) = UNDEF
    d0_i(KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * dens0_i(KS:KE,IS:IE,JS:JE)
    d_i (KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * dens_i (KS:KE,IS:IE,JS:JE)
    ! the lateral boundaries as in ATMOS_DYN_setup
    bnd(1) = ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD )
    bnd(2) = ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD )
    bnd(3) = .not. PRC_HAS_S
    bnd(4) = .not. PRC_HAS_N

    do mode = 1, size(modes)
      integ = ( mode >= 2 .and. mode <= 4 )
      if ( integ ) then
        call ATMOS_DYN_Tinteg_tracer_finalize
        call ATMOS_DYN_Tinteg_tracer_setup( trim(modes(mode)) )
      end if
      do ns = 1, size(schemes)
      call ATMOS_DYN_FVM_flux_setup(flux_type, trim(schemes(ns)))
      do ifct = 0, 1
        fct = ( ifct == 1 )
        if ( mode == 5 .and. fct ) cycle
        write(label,'(5a,l1,a,l1,a)') 'tracer fluxes without num_diff: ', trim(modes(mode)), ' ', trim(schemes(ns)), &
             ' (FCT=', fct, ', 2-D=', PRC_TwoD, ')'
        ! nc = 1: num_diff = 0 and FLAG_NUM_DIFF = .true., 2: num_diff /= 0 and .false., 3: num_diff /= 0 and .true.,
        ! 4 (integrators): the replay of 3
        nce = 3
        if ( integ ) nce = 4
        do nc = 1, nce
          if ( nc == 1 ) then
            ndx(:,:,:,:) = 0.0_RP
          else
            ndx(:,:,:,:) = nd(:,:,:,:)
          end if
          flag = ( nc /= 2 )
          qo(:,:,:,nc) = qtrc_i(:,:,:)
          if ( nc == 4 ) then
            call replay_tinteg_tracer( trim(modes(mode)), qo(:,:,:,nc), qf(:,:,:,:,nc), qtrc0_i, rhoq_t, &
                 d0_i, d_i, dens0_i, dens_i, mflx_i, ndx, bnd, dtl, fct )
            cycle
          end if
          select case ( mode )
          case ( 1 )
            call ATMOS_DYN_Tstep_tracer( qo(:,:,:,nc), qf(:,:,:,:,nc), qtrc_i, qtrc0_i, rhoq_t, &
                 d0_i, d_i, dens0_i, dens_i, mflx_i, ndx, CDZ, &
                 PRC_TwoD, dtl, fct, .false., flag )
          case ( 2:4 )
            call ATMOS_DYN_Tinteg_tracer( qo(:,:,:,nc), qf(:,:,:,:,nc), qtrc0_i, rhoq_t, &
                 d0_i, d_i, dens0_i, dens_i, mflx_i, ndx, CDZ, &
                 bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD, dtl, fct, .false., flag )
          case ( 5 )
            ! a reference tracer that differs from the tracer: the ratio of the mixing ratios is not uniform
            call ATMOS_DYN_Tstep_tracer_fvm_heve_ref( qo(:,:,:,nc), qf(:,:,:,:,nc), qtrc0_i, rhoq_t, qtrc_i, &
                 d0_i, d_i, qflx_r, ndx, CDZ, &
                 PRC_TwoD, dtl, flag )
          end select
        end do
        call AssertEqual(trim(label)//' QTRC', qo(KS:KE,IS:IE,JS:JE,1), qo(KS:KE,IS:IE,JS:JE,2))
        call AssertEqual(trim(label)//' QFLX_Z', qf(KS:KE-1,IS:IE,JS:JE,ZDIR,1), qf(KS:KE-1,IS:IE,JS:JE,ZDIR,2))
        call AssertEqual(trim(label)//' QFLX_Y', qf(KS:KE,IS:IE,JS:JE,YDIR,1), qf(KS:KE,IS:IE,JS:JE,YDIR,2))
        if ( .not. PRC_TwoD ) &
        call AssertEqual(trim(label)//' QFLX_X', qf(KS:KE,IS:IE,JS:JE,XDIR,1), qf(KS:KE,IS:IE,JS:JE,XDIR,2))
        diff = maxval( abs( qo(KS:KE,IS:IE,JS:JE,3) - qo(KS:KE,IS:IE,JS:JE,1) ) )
        call AssertEqual(trim(label)//' control: num_diff changes QTRC', .true., diff > 0.0_RP)
        ! the controls of each direction (the fluxes of the last stage of the integrators)
        do n = 1, 3
          if ( n == XDIR .and. PRC_TwoD ) cycle
          if ( n == ZDIR ) then
            diff = maxval( abs( qf(KS:KE-1,IS:IE,JS:JE,n,3) - qf(KS:KE-1,IS:IE,JS:JE,n,1) ) )
          else
            diff = maxval( abs( qf(KS:KE,IS:IE,JS:JE,n,3) - qf(KS:KE,IS:IE,JS:JE,n,1) ) )
          end if
          call AssertEqual(trim(label)//' control: num_diff changes '//dname(n), .true., diff > 0.0_RP)
        end do
        if ( nce == 4 ) then
#ifdef _OPENACC
          call AssertEqual(trim(label)//' replay QTRC', qo(KS:KE,IS:IE,JS:JE,4), qo(KS:KE,IS:IE,JS:JE,3), &
               precision(1.0_RP)-1, -20)
          call AssertEqual(trim(label)//' replay QFLX_Z', qf(KS:KE-1,IS:IE,JS:JE,ZDIR,4), &
               qf(KS:KE-1,IS:IE,JS:JE,ZDIR,3), precision(1.0_RP)-1, -20)
          call AssertEqual(trim(label)//' replay QFLX_Y', qf(KS:KE,IS:IE,JS:JE,YDIR,4), &
               qf(KS:KE,IS:IE,JS:JE,YDIR,3), precision(1.0_RP)-1, -20)
          if ( .not. PRC_TwoD ) &
          call AssertEqual(trim(label)//' replay QFLX_X', qf(KS:KE,IS:IE,JS:JE,XDIR,4), &
               qf(KS:KE,IS:IE,JS:JE,XDIR,3), precision(1.0_RP)-1, -20)
#else
          call AssertEqual(trim(label)//' replay QTRC', qo(KS:KE,IS:IE,JS:JE,4), qo(KS:KE,IS:IE,JS:JE,3))
          call AssertEqual(trim(label)//' replay QFLX_Z', qf(KS:KE-1,IS:IE,JS:JE,ZDIR,4), &
               qf(KS:KE-1,IS:IE,JS:JE,ZDIR,3))
          call AssertEqual(trim(label)//' replay QFLX_Y', qf(KS:KE,IS:IE,JS:JE,YDIR,4), qf(KS:KE,IS:IE,JS:JE,YDIR,3))
          if ( .not. PRC_TwoD ) &
          call AssertEqual(trim(label)//' replay QFLX_X', qf(KS:KE,IS:IE,JS:JE,XDIR,4), qf(KS:KE,IS:IE,JS:JE,XDIR,3))
#endif
        end if
      end do
      end do
    end do
    call ATMOS_DYN_FVM_flux_setup(flux_type, flux_type_tracer)
    call ATMOS_DYN_Tinteg_tracer_finalize
    call ATMOS_DYN_Tinteg_tracer_setup( trim(tracer_type) )

    deallocate(qtrc_i, qtrc0_i, rhoq_t, dens0_i, dens_i, mflx_i, qflx_r, nd, ndx, d0_i, d_i, qo, qf)
  end subroutine check_tracer_nd_switch

  ! The replay of the tracer integrator ttype (EULER, RK3WS2002 or LINRK3s) with ATMOS_DYN_Tstep_tracer and
  ! FLAG_NUM_DIFF = .true. in every stage: the stages of ATMOS_DYN_Tinteg_tracer_{euler,rk3,linrk}, with their
  ! boundary copies and halo exchanges; the masses of the cells of the intermediate stages d_rk on the inner
  ! cells (UNDEF elsewhere).
  subroutine replay_tinteg_tracer( ttype, qtrc, qflx, qtrc0, rhoq_t, d0, d, dens0, dens, mflx, nd, &
                                   bnd, dtl, fct )
    use scale_const, only: UNDEF => CONST_UNDEF
    use scale_atmos_dyn_tstep_tracer, only: ATMOS_DYN_Tstep_tracer
    use scale_atmos_dyn_common, only: ATMOS_DYN_Copy_boundary_tracer
    character(len=*), intent(in) :: ttype
    real(RP), intent(inout) :: qtrc(KA,IA,JA)
    real(RP), intent(out) :: qflx(KA,IA,JA,3)
    real(RP), intent(in) :: qtrc0(KA,IA,JA), rhoq_t(KA,IA,JA), dens0(KA,IA,JA), dens(KA,IA,JA)
    real(RP), intent(in) :: d0(KA,IA,JA), d(KA,IA,JA)
    real(RP), intent(in) :: mflx(KA,IA,JA,3), nd(KA,IA,JA,3)
    logical, intent(in) :: bnd(4), fct
    real(RP), intent(in) :: dtl
    real(RP), allocatable :: qrk(:,:,:,:), d_rk(:,:,:)
    real(RP) :: coef
    integer :: nstage, nowstage, i_in, i_out, i_tmp

    allocate(qrk(KA,IA,JA,2), d_rk(KA,IA,JA))
    qrk(:,:,:,:) = UNDEF
    d_rk(:,:,:) = UNDEF
    select case ( ttype )
    case ( 'EULER' )
      qrk(:,:,:,1) = qtrc(:,:,:)
      call ATMOS_DYN_Tstep_tracer( qtrc, qflx, qrk(:,:,:,1), qtrc0, rhoq_t, d0, d, dens0, dens, mflx, nd, &
           CDZ, PRC_TwoD, dtl, fct, .false., .true. )
    case ( 'RK3WS2002' )
      d_rk(KS:KE,IS:IE,JS:JE) = d0(KS:KE,IS:IE,JS:JE) + ( d(KS:KE,IS:IE,JS:JE) - d0(KS:KE,IS:IE,JS:JE) ) * ( 1.0_RP / 3.0_RP )
      call ATMOS_DYN_Tstep_tracer( qrk(:,:,:,1), qflx, qtrc, qtrc0, rhoq_t, d0, d_rk, dens0, dens, mflx, nd, &
           CDZ, PRC_TwoD, dtl / 3.0_RP, .false., .false., .true. )
      ! the boundary copy launches async kernels inside its own data region without a wait: keep qrk on the device
      !$acc data copy(qrk(:,:,:,1))
      call ATMOS_DYN_Copy_boundary_tracer( qrk(:,:,:,1), qtrc0, bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD )
      !$acc wait
      !$acc end data
      call COMM_vars8( qrk(:,:,:,1), 1 )
      call COMM_wait ( qrk(:,:,:,1), 1, .false. )
      d_rk(KS:KE,IS:IE,JS:JE) = d0(KS:KE,IS:IE,JS:JE) + ( d(KS:KE,IS:IE,JS:JE) - d0(KS:KE,IS:IE,JS:JE) ) * 0.5_RP
      call ATMOS_DYN_Tstep_tracer( qrk(:,:,:,2), qflx, qrk(:,:,:,1), qtrc0, rhoq_t, d0, d_rk, dens0, dens, mflx, nd, &
           CDZ, PRC_TwoD, dtl / 2.0_RP, .false., .false., .true. )
      ! the boundary copy launches async kernels inside its own data region without a wait: keep qrk on the device
      !$acc data copy(qrk(:,:,:,2))
      call ATMOS_DYN_Copy_boundary_tracer( qrk(:,:,:,2), qtrc0, bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD )
      !$acc wait
      !$acc end data
      call COMM_vars8( qrk(:,:,:,2), 1 )
      call COMM_wait ( qrk(:,:,:,2), 1, .false. )
      call ATMOS_DYN_Tstep_tracer( qtrc, qflx, qrk(:,:,:,2), qtrc0, rhoq_t, d0, d, dens0, dens, mflx, nd, &
           CDZ, PRC_TwoD, dtl, fct, .false., .true. )
    case ( 'LINRK3s' )
      nstage = 3
      i_in = 1
      i_out = 2
      qrk(KS:KE,IS:IE,JS:JE,i_in) = qtrc0(KS:KE,IS:IE,JS:JE)
      do nowstage = 1, nstage
        coef = 1.0_RP / real(nstage - nowstage + 1, kind=RP)
        ! the boundary copy launches async kernels inside its own data region without a wait: keep qrk on the device
        !$acc data copy(qrk(:,:,:,i_in))
        call ATMOS_DYN_Copy_boundary_tracer( qrk(:,:,:,i_in), qtrc0, bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD )
        !$acc wait
        !$acc end data
        call COMM_vars8( qrk(:,:,:,i_in), 1 )
        call COMM_wait ( qrk(:,:,:,i_in), 1, .false. )
        if ( nowstage < nstage ) then
          d_rk(KS:KE,IS:IE,JS:JE) = d0(KS:KE,IS:IE,JS:JE) + ( d(KS:KE,IS:IE,JS:JE) - d0(KS:KE,IS:IE,JS:JE) ) * coef
          call ATMOS_DYN_Tstep_tracer( qrk(:,:,:,i_out), qflx, qrk(:,:,:,i_in), qtrc0, rhoq_t, d0, d_rk, &
               dens0, dens, mflx, nd, CDZ, PRC_TwoD, dtl * coef, .false., .false., .true. )
        else
          call ATMOS_DYN_Tstep_tracer( qtrc, qflx, qrk(:,:,:,i_in), qtrc0, rhoq_t, d0, d, &
               dens0, dens, mflx, nd, CDZ, PRC_TwoD, dtl, fct, .false., .true. )
        end if
        i_tmp = i_out
        i_out = i_in
        i_in = i_tmp
      end do
    end select
    deallocate(qrk, d_rk)
  end subroutine replay_tinteg_tracer

  ! The large step (ATMOS_DYN, FVM-HEVE) passes FLAG_NUM_DIFF = ND_COEF_Q > 0 to the tracer integrator and to the
  ! step of a reference tracer, each with and without ATMOS_DYN_FLAG_TRACER_SPLIT_TEND (issue #3869): the control
  ! that ND_COEF_Q > 0 changes QC (integrator) and CHILD (reference tracer of PARENT) in each of the four calls.
  ! PARENT is uniform, so that its fluxes, which CHILD uses, depend on ND_COEF_Q only at the rounding (checked).
  ! CHILD is checked in a second pair of runs with QC uniform too: a varying QC changes the dynamics of the
  ! later stages of the large step through the thermodynamics, and so CHILD also without its own num_diff.
  subroutine check_tracer_nd_large
    real(RP), parameter :: nd_coef_q = 0.01_RP
    real(RP), allocatable :: q1(:,:,:,:)
    real(RP) :: diff, diff_p
    logical :: split, averaging_save
    integer :: isp
    character(len=80) :: label

    allocate(q1(KA,IA,JA,QA))
    averaging_save = averaging
    averaging = .false.
    do isp = 0, 1
      split = ( isp == 1 )
      write(label,'(a,l1,a,l1,a)') 'tracer fluxes with ND_COEF_Q in ATMOS_DYN (SPLIT_TEND=', split, &
           ', 2-D=', PRC_TwoD, ')'
      call initialize_tracer_nd(.true.)
      call advance(split, .false., 0.0_RP, 0.0_RP)
      q1(:,:,:,:) = q(:,:,:,:)
      call initialize_tracer_nd(.true.)
      call advance(split, .false., 0.0_RP, nd_coef_q)
      diff = maxval( abs( q(KS:KE,IS:IE,JS:JE,q0+1) - q1(KS:KE,IS:IE,JS:JE,q0+1) ) )
      call AssertEqual(trim(label)//' control: QC changed', .true., diff > 0.0_RP)
      ! QC uniform: ND_COEF_Q changes only CHILD
      call initialize_tracer_nd(.false.)
      call advance(split, .false., 0.0_RP, 0.0_RP)
      q1(:,:,:,:) = q(:,:,:,:)
      call initialize_tracer_nd(.false.)
      call advance(split, .false., 0.0_RP, nd_coef_q)
      ! the relative changes: that of PARENT is at the rounding, that of CHILD comes from its own num_diff
      diff_p = maxval( abs( q(KS:KE,IS:IE,JS:JE,parent) - q1(KS:KE,IS:IE,JS:JE,parent) ) ) / 0.2_RP
      diff = maxval( abs( q(KS:KE,IS:IE,JS:JE,child) - q1(KS:KE,IS:IE,JS:JE,child) ) ) / 0.1_RP
      call AssertEqual(trim(label)//' PARENT unchanged but for the rounding', .true., &
           diff_p <= 100.0_RP * epsilon(1.0_RP))
      call AssertEqual(trim(label)//' control: CHILD changed by its own num_diff', .true., &
           diff > 1000.0_RP * max( diff_p, epsilon(1.0_RP) ))
    end do
    averaging = averaging_save
    deallocate(q1)
  end subroutine check_tracer_nd_large

  ! The state of check_tracer_nd_large: a moving flow, PARENT uniform, CHILD and, if qc_varies, QC varying also
  ! in y and z (QC uniform otherwise)
  subroutine initialize_tracer_nd(qc_varies)
    logical, intent(in) :: qc_varies
    call initialize(.true.)
    q(:,:,:,parent) = 0.2_RP
    q(:,:,:,q0+1) = 1.0E-3_RP
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      if ( qc_varies ) &
      q(k,i,j,q0+1) = 1.0E-3_RP * ( 1.0_RP + 0.3_RP * sin( 0.9_RP * real(k,RP) + 0.7_RP * real(i,RP) &
                                                         + 1.1_RP * real(j,RP) ) )
      q(k,i,j,child) = 0.1_RP * ( 1.0_RP + 0.2_RP * cos( 0.8_RP * real(k,RP) + 0.5_RP * real(i,RP) &
                                                       + 0.6_RP * real(j,RP) ) )
    end do
    end do
    end do
    call exchange_tracers
  end subroutine initialize_tracer_nd

  ! The tracer step in the new variables of the large step (ATMOS_DYN_Tstep_tracer_fvm_heve and the step with a
  ! reference tracer; issue #3869) against its present form written here, on the grid of the job (the metric of the
  ! mass-flux form as set up by the job) and with the map factors varying in y (set_mapf, restored at the end), in 3-D
  ! and in 2-D (the limiter in 2-D runs only in a 2-D job): the construction of check_tracer_kgs_oracle of
  ! test_atmos_dyn.f90. The present side: the fluxes by the kernels of the mass-flux form with the present mass flux
  ! mflx_p and num_diff GSQRT(face) nd_p, the low-order fluxes on the ranges of the step, ATMOS_DYN_fvm_fct with RCDZ,
  ! RCDX, RCDY, GSQRT(I_XYZ) and MAPF(I_XY), its correction and the present update (2-D: without the x terms, on the
  ! column IS); the step is given these integrated over the faces (times CAREA) and the masses of the cells VOL_XYZ
  ! DENS (inner cells, UNDEF elsewhere). Its result and its fluxes divided by CAREA must equal the present ones within
  ! the rounding, for CD2, UD3, UD3KOREN1993 and CD4, without and with FCT (along the stream false and true), with
  ! FLAG_NUM_DIFF true and false (num_diff = 0 on the present side). The controls (more than 100 times the
  ! tolerance): D0 := D, RHOQ_t / VOL_XYZ, the mass flux in y without CAREA and the limiter of the present side with
  ! the factors of the differences of the fluxes doubled. The schemes of the job are set back at the end.
  subroutine check_tracer_kgs_oracle_2d
    use scale_const, only: UNDEF => CONST_UNDEF
    use scale_atmos_dyn_fvm_flux, only: ATMOS_DYN_FVM_flux_setup
    use scale_atmos_dyn_tstep_tracer_fvm_heve_ref, only: ATMOS_DYN_Tstep_tracer_fvm_heve_ref
    use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYZ, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY
    character(len=16), parameter :: schemes(4) = [ character(len=16) :: 'CD2', 'UD3', 'UD3KOREN1993', 'CD4' ]
    real(RP) :: ay, ax, rq, rf, rqmax, rfmax
    logical :: fct, along, flag
    integer :: ns, ic, ind, n, ig, jg
    character(len=112) :: label

    allocate(ko_qt(KA,IA,JA), ko_qt0(KA,IA,JA), ko_qref(KA,IA,JA), ko_qn(KA,IA,JA), ko_dens0(KA,IA,JA), ko_dens1(KA,IA,JA))
    allocate(ko_rhoq(KA,IA,JA), ko_rhoqc(KA,IA,JA), ko_d0(KA,IA,JA), ko_d1(KA,IA,JA), ko_qoP(KA,IA,JA), ko_qoF(KA,IA,JA))
    allocate(ko_mflxP(KA,IA,JA,3), ko_mflxF(KA,IA,JA,3), ko_mflxC(KA,IA,JA,3), ko_ndP(KA,IA,JA,3), ko_ndG(KA,IA,JA,3))
    allocate(ko_ndF(KA,IA,JA,3), ko_nd0(KA,IA,JA,3), ko_qrefP(KA,IA,JA,3), ko_qrefF(KA,IA,JA,3), ko_qfP(KA,IA,JA,3))
    allocate(ko_qfF(KA,IA,JA,3), ko_qlP(KA,IA,JA,3), ko_qaP(KA,IA,JA,3))
    ko_ioff = merge(0, 1, PRC_TwoD)

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      ig = IS_inG + i - IS
      jg = JS_inG + j - JS
      ax = 2.0_RP * acos(-1.0_RP) * real(ig,RP) / real(IMAXG,RP)
      if ( PRC_TwoD ) ax = 0.0_RP
      ay = 2.0_RP * acos(-1.0_RP) * real(jg,RP) / real(JMAXG,RP)
      ko_dens0(k,i,j) = 1.2_RP * ( 1.0_RP + 0.05_RP * sin( ax + 0.3_RP ) * cos( 0.4_RP * real(k,RP) ) + 0.03_RP * cos( ay ) )
      ko_dens1(k,i,j) = ko_dens0(k,i,j) * ( 1.0_RP + 0.02_RP * sin( ax + ay + 0.5_RP * real(k,RP) ) )
      ! jumps, on which the limiter is active
      ko_qt0(k,i,j) = 0.01_RP * ( 1.0_RP + 0.3_RP * sin( ax + 0.2_RP ) * cos( 0.5_RP * real(k,RP) + ay ) ) &
                 + merge( 0.02_RP, 0.0_RP, mod( merge(0, ig, PRC_TwoD) + jg + k, 5 ) == 0 )
      ko_qt(k,i,j) = ko_qt0(k,i,j) * ( 1.0_RP + 0.05_RP * cos( ax - 0.3_RP * real(k,RP) + ay ) )
      ko_qref(k,i,j) = ko_qt0(k,i,j) * ( 2.0_RP + 0.5_RP * sin( 0.7_RP * real(k,RP) + ax - ay ) )
      ko_rhoq(k,i,j) = 1.2E-4_RP * sin( ax + 0.7_RP * real(k,RP) ) * cos( ay )
      ko_mflxP(k,i,j,XDIR) = 45.0_RP * ( 1.0_RP + 0.3_RP * sin( ax + 0.2_RP * real(k,RP) ) )
      ko_mflxP(k,i,j,YDIR) = -35.0_RP * ( 1.0_RP + 0.3_RP * cos( ay + 0.3_RP * real(k,RP) + ax ) )
      ko_ndP(k,i,j,XDIR) = 0.05_RP * sin( 0.4_RP * real(k+jg,RP) + ax )
      ko_ndP(k,i,j,YDIR) = 0.05_RP * cos( 0.6_RP * real(jg+k,RP) + ax )
      if ( k >= KS .and. k < KE ) then
        ko_mflxP(k,i,j,ZDIR) = 20.0_RP * sin( ax + 0.5_RP * real(k,RP) ) * cos( ay )
        ko_ndP(k,i,j,ZDIR) = 0.05_RP * cos( 0.3_RP * real(k,RP) + ay )
      else
        ko_mflxP(k,i,j,ZDIR) = 0.0_RP
        ko_ndP(k,i,j,ZDIR) = 0.0_RP
      end if
      do n = 1, 3
        ko_qrefP(k,i,j,n) = 0.02_RP * ko_mflxP(k,i,j,n) * ( 1.0_RP + 0.1_RP * cos( 0.9_RP * real(k,RP) + ay + real(n,RP) ) )
      end do
    end do
    end do
    end do
    if ( PRC_TwoD ) then
      ko_mflxP(:,:,:,XDIR) = 0.0_RP
      ko_ndP(:,:,:,XDIR) = 0.0_RP
      ko_qrefP(:,:,:,XDIR) = 0.0_RP
    end if
    ko_nd0(:,:,:,:) = 0.0_RP

    do ko_pass = 1, 2
      if ( ko_pass == 2 ) call set_mapf(.true., 1.0_RP, 1.0_RP)
      do j = 1, JA
      do i = 1, IA
      do k = 1, KA
        ko_ndG(k,i,j,ZDIR) = gsqrt(k,i,j,I_XYW) * ko_ndP(k,i,j,ZDIR)
        ko_ndG(k,i,j,XDIR) = gsqrt(k,i,j,I_UYZ) * ko_ndP(k,i,j,XDIR)
        ko_ndG(k,i,j,YDIR) = gsqrt(k,i,j,I_XVZ) * ko_ndP(k,i,j,YDIR)
        ko_mflxF(k,i,j,ZDIR) = ko_mflxP(k,i,j,ZDIR) * CAREAZ_XY(i,j)
        ko_mflxF(k,i,j,XDIR) = ko_mflxP(k,i,j,XDIR) * CAREAX_ZY(k,j)
        ko_mflxF(k,i,j,YDIR) = ko_mflxP(k,i,j,YDIR) * CAREAY_ZX(k,i)
        ko_ndF(k,i,j,ZDIR) = ko_ndG(k,i,j,ZDIR) * CAREAZ_XY(i,j)
        ko_ndF(k,i,j,XDIR) = ko_ndG(k,i,j,XDIR) * CAREAX_ZY(k,j)
        ko_ndF(k,i,j,YDIR) = ko_ndG(k,i,j,YDIR) * CAREAY_ZX(k,i)
        ko_qrefF(k,i,j,ZDIR) = ko_qrefP(k,i,j,ZDIR) * CAREAZ_XY(i,j)
        ko_qrefF(k,i,j,XDIR) = ko_qrefP(k,i,j,XDIR) * CAREAX_ZY(k,j)
        ko_qrefF(k,i,j,YDIR) = ko_qrefP(k,i,j,YDIR) * CAREAY_ZX(k,i)
      end do
      end do
      end do
      ko_d0(:,:,:) = UNDEF
      ko_d1(:,:,:) = UNDEF
      ko_d0(KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * ko_dens0(KS:KE,IS:IE,JS:JE)
      ko_d1(KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * ko_dens1(KS:KE,IS:IE,JS:JE)

      rqmax = 0.0_RP
      rfmax = 0.0_RP
      do ns = 1, size(schemes)
        call ATMOS_DYN_FVM_flux_setup(flux_type, trim(schemes(ns)))
        do ic = 1, 3
          fct = ( ic >= 2 )
          along = ( ic == 3 )
          do ind = 0, 1
            flag = ( ind == 1 )
            if ( flag ) then
              call ko_present_step(fct, along, ko_ndG, 1.0_RP)
            else
              call ko_present_step(fct, along, ko_nd0, 1.0_RP)
            end if
            call ko_tested_step(ko_d0, ko_d1, ko_rhoq, ko_mflxF, fct, along, flag)
            call ko_compare(rq, rf)
            write(label,'(a,i0,3a,l1,a,l1,a,l1,a,l1,a)') 'tracer step in kg/s (pass ', ko_pass, ') ', &
                 trim(schemes(ns)), ' (FCT=', fct, ', along=', along, ', num_diff=', flag, ', 2-D=', PRC_TwoD, ')'
            call AssertEqual(trim(label)//' QTRC', .true., rq <= ko_TOLQ)
            call AssertEqual(trim(label)//' fluxes', .true., rf <= ko_TOLF)
            rqmax = max(rqmax, rq)
            rfmax = max(rfmax, rf)
          end do
        end do
        do ind = 0, 1
          flag = ( ind == 1 )
          if ( flag ) then
            call ko_present_ref(ko_ndG)
          else
            call ko_present_ref(ko_nd0)
          end if
          ko_qoF(:,:,:) = ko_qt0(:,:,:)
          call ATMOS_DYN_Tstep_tracer_fvm_heve_ref(ko_qoF, ko_qfF, ko_qt0, ko_rhoq, ko_qref, ko_d0, ko_d1, ko_qrefF, ko_ndF, CDZ, &
               PRC_TwoD, ko_dtl, flag)
          call ko_compare(rq, rf)
          write(label,'(a,i0,3a,l1,a)') 'tracer step with a reference tracer in kg/s (pass ', ko_pass, ') ', &
               trim(schemes(ns)), ' (num_diff=', flag, ')'
          call AssertEqual(trim(label)//' QTRC', .true., rq <= ko_TOLQ)
          call AssertEqual(trim(label)//' fluxes', .true., rf <= ko_TOLF)
          rqmax = max(rqmax, rq)
          rfmax = max(rfmax, rf)
        end do
      end do
      LOG_INFO("check_tracer_kgs_oracle_2d",*) 'pass ', ko_pass, ', 2-D: ', PRC_TwoD, &
           ', the largest differences from the present form (eps): QTRC ', rqmax, ', fluxes ', rfmax

      ! the controls (UD3, FCT along the stream, num_diff)
      call ATMOS_DYN_FVM_flux_setup(flux_type, 'UD3')
      ko_rcmin = huge(1.0_RP)
      call ko_present_step(.true., .true., ko_ndG, 1.0_RP)
      call ko_tested_step(ko_d1, ko_d1, ko_rhoq, ko_mflxF, .true., .true., .true.)
      call ko_control('D0 := D')
      ko_rhoqc(:,:,:) = ko_rhoq(:,:,:) / VOL_XYZ(:,:,:)
      call ko_tested_step(ko_d0, ko_d1, ko_rhoqc, ko_mflxF, .true., .true., .true.)
      call ko_control('RHOQ_t without VOL_XYZ')
      ko_mflxC(:,:,:,:) = ko_mflxF(:,:,:,:)
      ko_mflxC(:,:,:,YDIR) = ko_mflxP(:,:,:,YDIR)
      call ko_tested_step(ko_d0, ko_d1, ko_rhoq, ko_mflxC, .true., .true., .true.)
      call ko_control('mass flux Y without CAREA')
      call ko_present_step(.true., .true., ko_ndG, 2.0_RP)
      call ko_tested_step(ko_d0, ko_d1, ko_rhoq, ko_mflxF, .true., .true., .true.)
      call ko_control('FCT with RCDZ, RCDX, RCDY doubled')
      LOG_INFO("check_tracer_kgs_oracle_2d",*) 'pass ', ko_pass, ', 2-D: ', PRC_TwoD, &
           ', the smallest control / tolerance: ', ko_rcmin
    end do
    call set_mapf(.false., 1.0_RP, 1.0_RP)
    call ATMOS_DYN_FVM_flux_setup(flux_type, flux_type_tracer)

    deallocate(ko_qt, ko_qt0, ko_qref, ko_qn, ko_dens0, ko_dens1, ko_rhoq, ko_rhoqc, ko_d0, ko_d1, ko_qoP, ko_qoF, ko_mflxP, ko_mflxF, ko_mflxC, ko_ndP, ko_ndG, ko_ndF)
    deallocate(ko_nd0, ko_qrefP, ko_qrefF, ko_qfP, ko_qfF, ko_qlP, ko_qaP)

  end subroutine check_tracer_kgs_oracle_2d

  ! check_tracer_kgs_oracle_2d: the present form of the step (rfac multiplies the factors of the differences of the fluxes in the limiter)
  subroutine ko_present_step(fct, along, nd, rfac)
    use scale_const, only: UNDEF => CONST_UNDEF
    use scale_atmos_dyn_fvm_flux, only: ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer, ATMOS_DYN_FVM_fluxMFX_XYZ_tracer, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_tracer
    use scale_atmos_dyn_fvm_flux_ud1, only: ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1, ATMOS_DYN_FVM_fluxMFX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_ud1
    use scale_atmos_dyn_fvm_fct, only: ATMOS_DYN_fvm_fct
    logical, intent(in) :: fct, along
    real(RP), intent(in) :: nd(KA,IA,JA,3), rfac
    ko_qfP(:,:,:,:) = UNDEF
    ko_qlP(:,:,:,:) = UNDEF
    ! The flux routines launch their kernels asynchronously and close their data regions without a wait: keep the
    ! arrays on the device around the calls and wait before they are copied back.
    !$acc data copy(ko_qfP, ko_qlP) copyin(ko_mflxP, ko_qt, ko_qt0, nd)
    call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer(ko_qfP(:,:,:,ZDIR), ko_mflxP(:,:,:,ZDIR), ko_qt, nd(:,:,:,ZDIR), CDZ, IS, IE, JS, JE, .true.)
    if ( .not. PRC_TwoD ) &
    call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer(ko_qfP(:,:,:,XDIR), ko_mflxP(:,:,:,XDIR), ko_qt, nd(:,:,:,XDIR), CDZ, IS, IE, JS, JE, .true.)
    call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer(ko_qfP(:,:,:,YDIR), ko_mflxP(:,:,:,YDIR), ko_qt, nd(:,:,:,YDIR), CDZ, IS, IE, JS, JE, .true.)
    if ( fct ) then
      call ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1(ko_qlP(:,:,:,ZDIR), ko_mflxP(:,:,:,ZDIR), ko_qt0, nd(:,:,:,ZDIR), CDZ, &
           IS-ko_ioff, IE+ko_ioff, JS-1, JE+1, .true.)
      if ( .not. PRC_TwoD ) &
      call ATMOS_DYN_FVM_fluxMFX_XYZ_ud1(ko_qlP(:,:,:,XDIR), ko_mflxP(:,:,:,XDIR), ko_qt0, nd(:,:,:,XDIR), CDZ, &
           IS-ko_ioff, IE+ko_ioff, JS-1, JE+1, .true.)
      call ATMOS_DYN_FVM_fluxMFY_XYZ_ud1(ko_qlP(:,:,:,YDIR), ko_mflxP(:,:,:,YDIR), ko_qt0, nd(:,:,:,YDIR), CDZ, &
           IS-ko_ioff, IE+ko_ioff, JS-1, JE+1, .true.)
    end if
    !$acc wait
    !$acc end data
    if ( fct ) then
      call ATMOS_DYN_fvm_fct(ko_qaP, ko_qt0, ko_dens0, ko_dens1, ko_qfP, ko_qlP, ko_mflxP, RCDZ(:) * rfac, RCDX(:) * rfac, &
           RCDY(:) * rfac, gsqrt(:,:,:,I_XYZ), mapf(:,:,:,I_XY), PRC_TwoD, ko_dtl, along)
      ko_qfP(KS-1:KE,IS:IE,JS:JE,ZDIR) = ko_qfP(KS-1:KE,IS:IE,JS:JE,ZDIR) - ko_qaP(KS-1:KE,IS:IE,JS:JE,ZDIR)
      if ( .not. PRC_TwoD ) &
      ko_qfP(KS:KE,IS-1:IE,JS:JE,XDIR) = ko_qfP(KS:KE,IS-1:IE,JS:JE,XDIR) - ko_qaP(KS:KE,IS-1:IE,JS:JE,XDIR)
      ko_qfP(KS:KE,IS:IE,JS-1:JE,YDIR) = ko_qfP(KS:KE,IS:IE,JS-1:JE,YDIR) - ko_qaP(KS:KE,IS:IE,JS-1:JE,YDIR)
    end if
    call ko_present_update(ko_qt0)
  end subroutine ko_present_step

  ! the present form of the step with a reference tracer
  subroutine ko_present_ref(nd)
    use scale_const, only: UNDEF => CONST_UNDEF, EPS => CONST_EPS
    use scale_atmos_dyn_fvm_flux, only: ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer, ATMOS_DYN_FVM_fluxMFX_XYZ_tracer, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_tracer
    real(RP), intent(in) :: nd(KA,IA,JA,3)
    integer :: k, i, j
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      if ( ko_qref(k,i,j) > EPS ) then
        ko_qn(k,i,j) = ko_qt0(k,i,j) / ko_qref(k,i,j)
      else
        ko_qn(k,i,j) = 0.0_RP
      end if
    end do
    end do
    end do
    ko_qfP(:,:,:,:) = UNDEF
    ! The flux routines launch their kernels asynchronously and close their data regions without a wait: keep the
    ! arrays on the device around the calls and wait before they are copied back.
    !$acc data copy(ko_qfP) copyin(ko_qrefP, ko_qn, nd)
    call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer(ko_qfP(:,:,:,ZDIR), ko_qrefP(:,:,:,ZDIR), ko_qn, nd(:,:,:,ZDIR), CDZ, IS, IE, JS, JE, .true.)
    if ( .not. PRC_TwoD ) &
    call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer(ko_qfP(:,:,:,XDIR), ko_qrefP(:,:,:,XDIR), ko_qn, nd(:,:,:,XDIR), CDZ, IS, IE, JS, JE, .true.)
    call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer(ko_qfP(:,:,:,YDIR), ko_qrefP(:,:,:,YDIR), ko_qn, nd(:,:,:,YDIR), CDZ, IS, IE, JS, JE, .true.)
    !$acc wait
    !$acc end data
    call ko_present_update(ko_qt0)
  end subroutine ko_present_ref

  ! the present update (with GSQRT, the map factors and the reciprocals of the widths; 2-D: no x term)
  subroutine ko_present_update(qbase)
    real(RP), intent(in) :: qbase(KA,IA,JA)
    real(RP) :: dx
    integer :: k, i, j
    ko_qoP(:,:,:) = ko_qt(:,:,:)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      if ( PRC_TwoD ) then
        ko_qoP(k,i,j) = ( qbase(k,i,j) * ko_dens0(k,i,j) * gsqrt(k,i,j,I_XYZ) &
                     + ko_dtl * ( - ( ( ko_qfP(k,i,j,ZDIR) - ko_qfP(k-1,i,j,ZDIR) ) * RCDZ(k) &
                                 + ( ko_qfP(k,i,j,YDIR) - ko_qfP(k,i,j-1,YDIR) ) * RCDY(j) &
                                 ) * mapf(i,j,1,I_XY) * mapf(i,j,2,I_XY) &
                             + ko_rhoq(k,i,j) * gsqrt(k,i,j,I_XYZ) ) ) / ( ko_dens1(k,i,j) * gsqrt(k,i,j,I_XYZ) )
      else
        dx = ( ko_qfP(k,i,j,XDIR) - ko_qfP(k,i-1,j,XDIR) ) * RCDX(i)
        ko_qoP(k,i,j) = ( qbase(k,i,j) * ko_dens0(k,i,j) * gsqrt(k,i,j,I_XYZ) &
                     + ko_dtl * ( - ( ( ko_qfP(k,i,j,ZDIR) - ko_qfP(k-1,i,j,ZDIR) ) * RCDZ(k) &
                                 + dx &
                                 + ( ko_qfP(k,i,j,YDIR) - ko_qfP(k,i,j-1,YDIR) ) * RCDY(j) &
                                 ) * mapf(i,j,1,I_XY) * mapf(i,j,2,I_XY) &
                             + ko_rhoq(k,i,j) * gsqrt(k,i,j,I_XYZ) ) ) / ( ko_dens1(k,i,j) * gsqrt(k,i,j,I_XYZ) )
      end if
    end do
    end do
    end do
  end subroutine ko_present_update

  ! ATMOS_DYN_Tstep_tracer_fvm_heve into ko_qoF and ko_qfF
  subroutine ko_tested_step(d0_t, d_t, rhoq_t, mflx_t, fct, along, flag)
    use scale_atmos_dyn_tstep_tracer_fvm_heve, only: ATMOS_DYN_Tstep_tracer_fvm_heve
    real(RP), intent(in) :: d0_t(KA,IA,JA), d_t(KA,IA,JA), rhoq_t(KA,IA,JA), mflx_t(KA,IA,JA,3)
    logical, intent(in) :: fct, along, flag
    ko_qoF(:,:,:) = ko_qt(:,:,:)
    call ATMOS_DYN_Tstep_tracer_fvm_heve(ko_qoF, ko_qfF, ko_qt, ko_qt0, rhoq_t, d0_t, d_t, ko_dens0, ko_dens1, mflx_t, ko_ndF, CDZ, &
         PRC_TwoD, ko_dtl, fct, along, flag)
  end subroutine ko_tested_step

  ! the differences of ko_qoF from ko_qoP relative to max|ko_qoP| and of ko_qfF / CAREA from ko_qfP relative to max|ko_qfP| of each
  ! direction (the largest), in units of epsilon
  subroutine ko_compare(rq, rf)
    use scale_atmos_dyn_fvm_metric_massflux, only: CAREAX_ZY, CAREAY_ZX, CAREAZ_XY
    real(RP), intent(out) :: rq, rf
    real(RP) :: e(4), s(4)
    integer :: k, i, j, n
    e(:) = 0.0_RP
    s(:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      e(4) = max(e(4), abs(ko_qoF(k,i,j) - ko_qoP(k,i,j)))
      s(4) = max(s(4), abs(ko_qoP(k,i,j)))
    end do
    do k = KS-1, KE
      e(ZDIR) = max(e(ZDIR), abs(ko_qfF(k,i,j,ZDIR) / CAREAZ_XY(i,j) - ko_qfP(k,i,j,ZDIR)))
      s(ZDIR) = max(s(ZDIR), abs(ko_qfP(k,i,j,ZDIR)))
    end do
    end do
    end do
    if ( .not. PRC_TwoD ) then
      do j = JS, JE
      do i = IS-1, IE
      do k = KS, KE
        e(XDIR) = max(e(XDIR), abs(ko_qfF(k,i,j,XDIR) / CAREAX_ZY(k,j) - ko_qfP(k,i,j,XDIR)))
        s(XDIR) = max(s(XDIR), abs(ko_qfP(k,i,j,XDIR)))
      end do
      end do
      end do
    end if
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
      e(YDIR) = max(e(YDIR), abs(ko_qfF(k,i,j,YDIR) / CAREAY_ZX(k,i) - ko_qfP(k,i,j,YDIR)))
      s(YDIR) = max(s(YDIR), abs(ko_qfP(k,i,j,YDIR)))
    end do
    end do
    end do
    call gmax(e)
    call gmax(s)
    rq = e(4) / ( s(4) * epsilon(1.0_RP) )
    rf = 0.0_RP
    do n = 1, 3
      if ( n == XDIR .and. PRC_TwoD ) cycle
      rf = max(rf, e(n) / ( s(n) * epsilon(1.0_RP) ))
    end do
  end subroutine ko_compare

  ! a control: the difference must exceed 100 times its tolerance
  subroutine ko_control(name)
    character(len=*), intent(in) :: name
    real(RP) :: rq, rf
    call ko_compare(rq, rf)
    ko_rc = max(rq / ko_TOLQ, rf / ko_TOLF)
    ko_rcmin = min(ko_rcmin, ko_rc)
    LOG_INFO("check_tracer_kgs_oracle_2d",*) 'control ', name, ' (pass ', ko_pass, '): difference / tolerance: ', ko_rc
    call AssertEqual('tracer step in kg/s: control '//name, .true., ko_rc > 100.0_RP)
  end subroutine ko_control

  ! the global maxima of the values (in place)
  subroutine gmax(v)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    real(RP), intent(inout) :: v(:)
    real(DP) :: sbuf(size(v)), rbuf(size(v))
    integer :: ierr
    sbuf(:) = real(v(:),DP)
    call MPI_Allreduce(sbuf, rbuf, size(v), MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    v(:) = real(rbuf(:),RP)
  end subroutine gmax

  ! The tracers advected by ATMOS_DYN (FVM-HEVE large step) with the mean mass flux in [kg/s] and the masses of the
  ! cells VOL_XYZ DENS0 and NV_DENS (issue #3869), for the tracer integrators EULER, RK3WS2002 and LINRK3s, without
  ! and with FCT and with and without ATMOS_DYN_FLAG_TRACER_SPLIT_TEND (one large step each):
  ! (a) uniform mixing ratios stay uniform in a moving flow over a density with 2-grid noise (the mass flux equals the
  !     change of the mass of the cells: a missing or double conversion of the mass flux, or the mass of the wrong time,
  !     is not at the rounding);
  ! (b) a uniform source changes a uniform tracer by dt RHOQ_tp / DENS ((q0 D0 + dt RHOQ_t VOL_XYZ - dt div(q0 mflx)) / D,
  !     where the flux divergence is q0 (D0 - D) in the nearly resting state of initialize(.false.), which moves slowly
  !     as it is not in balance: a source of the tracer that varies in space would be advected by it; the dynamics
  !     of develop, without the pressure change by the source of the mass tracers (issue #4111), which moves the air);
  ! (c) a reference tracer CHILD = r PARENT (r uniform, PARENT varying) stays r PARENT in the moving flow (the flux of
  !     the parent in [kg/s] is that of the step with a reference tracer, saved before any conversion to the output form);
  ! (d) in the jobs periodic in x and y, the total of q DENS VOL_XYZ of each advected tracer of (c) is conserved
  !     (relative to the total of its absolute values).
  ! The controls of (a)-(c) are the changes in the step of the density, of q by the source and of PARENT, which must be
  ! more than 100 times the tolerance of each check (the smallest ratio is logged).
  ! The state of the history and the monitor (the conversion of the fluxes to the output form at the last stage) is not
  ! checked here: this binary sets up no history. The tolerances are in units of epsilon; the measured values are logged.
  subroutine check_tracer_kgs_large
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    use scale_atmos_dyn_tinteg_tracer, only: ATMOS_DYN_Tinteg_tracer_setup, ATMOS_DYN_Tinteg_tracer_finalize
    use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYZ
    use scale_atmos_dyn_common, only: ATMOS_DYN_prep_pres_composition
    character(len=16), parameter :: ttypes(3) = [ character(len=16) :: 'EULER', 'RK3WS2002', 'LINRK3s' ]
    ! tolerances in units of epsilon: about 4 times the largest measured over the jobs of run-average (gfortran, double
    ! and single precision: (a) 1.95, (b) 0.62, (c) 2.12, (d) 3.23)
    real(RP), parameter :: TOL_UNIFORM = 8.0_RP, TOL_SOURCE = 4.0_RP, TOL_REF = 10.0_RP
    real(DP), parameter :: TOL_CONS = 16.0_DP
    real(RP), parameter :: r = 0.3_RP
    real(RP), allocatable :: q1(:,:,:,:), dens1(:,:,:), xc(:,:,:), zero3(:,:,:)
    real(RP) :: e(1), s(1), c(1), m_uni, m_src, m_ref, m_ctl, ax, ay
    real(DP) :: tot0(2), tot1(2), totabs(2), sbuf(2), m_cons
    logical :: split, fct, averaging_save, periodic
    integer :: nt, ifct, isp, n, ierr, ig, jg
    character(len=96) :: label

    allocate(q1(KA,IA,JA,QA), dens1(KA,IA,JA), xc(KA,IA,JA), zero3(KA,IA,JA))
    zero3(:,:,:) = 0.0_RP
    averaging_save = averaging
    averaging = .false.
    periodic = PRC_PERIODIC_X .and. PRC_PERIODIC_Y
    m_uni = 0.0_RP
    m_src = 0.0_RP
    m_ref = 0.0_RP
    m_cons = 0.0_DP
    m_ctl = huge(1.0_RP)
    do nt = 1, size(ttypes)
      call ATMOS_DYN_Tinteg_tracer_finalize
      call ATMOS_DYN_Tinteg_tracer_setup(trim(ttypes(nt)))
      do isp = 0, 1
        split = ( isp == 1 )
        do ifct = 0, 1
          fct = ( ifct == 1 )
          write(label,'(3a,l1,a,l1,a,l1,a)') 'tracers of ATMOS_DYN in kg/s: ', trim(ttypes(nt)), ' (FCT=', fct, &
               ', SPLIT_TEND=', split, ', 2-D=', PRC_TwoD, ')'

          ! (a) uniform mixing ratios
          call initialize(.true.)
          q(:,:,:,q0) = 0.01_RP
          q(:,:,:,q0+1) = 0.001_RP
          q(:,:,:,parent) = 0.2_RP
          q(:,:,:,child) = 0.1_RP
          call exchange_tracers
          call perturb_density
          q1(:,:,:,:) = q(:,:,:,:)
          dens1(:,:,:) = state(:,:,:,1)
          call advance(split, fct, 0.0_RP, 0.0_RP)
          ! control: the largest relative change of the density in the step / the tolerance of (a)
          c(1) = maxval(abs(state(KS:KE,IS:IE,JS:JE,1) - dens1(KS:KE,IS:IE,JS:JE)) / dens1(KS:KE,IS:IE,JS:JE)) &
               / ( TOL_UNIFORM * epsilon(1.0_RP) )
          call gmax(c)
          m_ctl = min(m_ctl, c(1))
          call AssertEqual(trim(label)//' (a) control: the density changes', .true., c(1) > 100.0_RP)
          do iq = 1, QA
            if ( .not. TRACER_ADVC(iq) ) cycle
            e(1) = maxval(abs(q(KS:KE,IS:IE,JS:JE,iq) - q1(KS:KE,IS:IE,JS:JE,iq))) / q1(KS,IS,JS,iq) / epsilon(1.0_RP)
            call gmax(e)
            m_uni = max(m_uni, e(1))
            call AssertEqual(trim(label)//' (a) uniform '//trim(TRACER_NAME(iq)), .true., e(1) <= TOL_UNIFORM)
          end do

          ! (b) a uniform source in the (nearly) resting state
          call initialize(.false.)
          do iq = 1, QA
            if ( .not. TRACER_ADVC(iq) ) cycle
            source(:,:,:,iq) = 2.0E-4_RP * real(iq,RP)
          end do
          q1(:,:,:,:) = q(:,:,:,:)
          ! the dynamics of develop, without the pressure change by the source of the mass tracers (issue #4111),
          ! which would move the air: RHOT_tp - X, and X dt added to RHOT after the step
          call ATMOS_DYN_prep_pres_composition( xc, state(:,:,:,5), q, state(:,:,:,1), tend(:,:,:,1), zero3, source, &
                                                aq_r, aq_cv, aq_cp, aq_mass )
          !$acc wait
          tend(:,:,:,5) = tend(:,:,:,5) - xc(:,:,:)
          call advance(split, fct, 0.0_RP, 0.0_RP)
          tend(:,:,:,5) = tend(:,:,:,5) + xc(:,:,:)
          state(:,:,:,5) = state(:,:,:,5) + xc(:,:,:) * real(large_dt,RP)
          do iq = 1, QA
            if ( .not. TRACER_ADVC(iq) ) cycle
            e(1) = 0.0_RP
            s(1) = 0.0_RP
            c(1) = 0.0_RP
            do j = JS, JE
            do i = IS, IE
            do k = KS, KE
              e(1) = max(e(1), abs(q(k,i,j,iq) - ( q1(k,i,j,iq) + real(large_dt,RP) * source(k,i,j,iq) / state(k,i,j,1) )))
              s(1) = max(s(1), abs(q(k,i,j,iq)))
              c(1) = max(c(1), real(large_dt,RP) * source(k,i,j,iq) / state(k,i,j,1))
            end do
            end do
            end do
            call gmax(e)
            call gmax(s)
            call gmax(c)
            e(1) = e(1) / ( s(1) * epsilon(1.0_RP) )
            m_src = max(m_src, e(1))
            call AssertEqual(trim(label)//' (b) source at rest '//trim(TRACER_NAME(iq)), .true., e(1) <= TOL_SOURCE)
            ! control: the change by the source / the tolerance of (b)
            c(1) = c(1) / ( s(1) * epsilon(1.0_RP) * TOL_SOURCE )
            m_ctl = min(m_ctl, c(1))
            call AssertEqual(trim(label)//' (b) control: the source changes q', .true., c(1) > 100.0_RP)
          end do
          source(:,:,:,:) = 0.0_RP

          ! (c) the reference tracer, (d) conservation
          call initialize(.true.)
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
            ig = IS_inG + i - IS
            jg = JS_inG + j - JS
            ax = 2.0_RP * acos(-1.0_RP) * real(ig,RP) / real(IMAXG,RP)
            if ( PRC_TwoD ) ax = 0.0_RP
            ay = 2.0_RP * acos(-1.0_RP) * real(jg,RP) / real(JMAXG,RP)
            q(k,i,j,parent) = 0.2_RP * ( 1.0_RP + 0.25_RP * sin( ax + ay + 0.6_RP * real(k,RP) ) ) &
                            + merge( 0.05_RP, 0.0_RP, mod( merge(0, ig, PRC_TwoD) + jg + k, 4 ) == 0 )
            q(k,i,j,child) = r * q(k,i,j,parent)
          end do
          end do
          end do
          call exchange_tracers
          call perturb_density
          call ko_sums(tot0, totabs)
          q1(:,:,:,:) = q(:,:,:,:)
          call advance(split, fct, 0.0_RP, 0.0_RP)
          c(1) = maxval(abs(q(KS:KE,IS:IE,JS:JE,parent) - q1(KS:KE,IS:IE,JS:JE,parent)))
          e(1) = maxval(abs(q(KS:KE,IS:IE,JS:JE,child) - r * q(KS:KE,IS:IE,JS:JE,parent)))
          s(1) = maxval(abs(q(KS:KE,IS:IE,JS:JE,parent)))
          call gmax(c)
          call gmax(e)
          call gmax(s)
          e(1) = e(1) / ( r * s(1) * epsilon(1.0_RP) )
          m_ref = max(m_ref, e(1))
          call AssertEqual(trim(label)//' (c) CHILD = r PARENT', .true., e(1) <= TOL_REF)
          ! control: the relative change of PARENT in the step / the tolerance of (c)
          c(1) = c(1) / ( s(1) * epsilon(1.0_RP) * TOL_REF )
          m_ctl = min(m_ctl, c(1))
          call AssertEqual(trim(label)//' (c) control: PARENT changes', .true., c(1) > 100.0_RP)
          if ( periodic ) then
            call ko_sums(tot1, sbuf)
            sbuf(:) = tot0(:)
            call MPI_Allreduce(sbuf, tot0, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
            sbuf(:) = tot1(:)
            call MPI_Allreduce(sbuf, tot1, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
            sbuf(:) = totabs(:)
            call MPI_Allreduce(sbuf, totabs, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
            do n = 1, 2
              m_cons = max(m_cons, abs(tot1(n) - tot0(n)) / totabs(n) / real(epsilon(1.0_RP),DP))
              call AssertEqual(trim(label)//' (d) conservation', .true., &
                   abs(tot1(n) - tot0(n)) <= TOL_CONS * real(epsilon(1.0_RP),DP) * totabs(n))
            end do
          end if
        end do
      end do
    end do
    LOG_INFO("check_tracer_kgs_large",*) '2-D: ', PRC_TwoD, ', the largest differences (eps): (a) uniform ', m_uni, &
         ', (b) source ', m_src, ', (c) reference ', m_ref, ', (d) conservation ', m_cons, &
         '; the smallest control / tolerance: ', m_ctl
    call ATMOS_DYN_Tinteg_tracer_finalize
    call ATMOS_DYN_Tinteg_tracer_setup(trim(tracer_type))
    averaging = averaging_save
    deallocate(q1, dens1, xc, zero3)

  end subroutine check_tracer_kgs_large

  ! check_tracer_kgs_large: the totals of q DENS VOL_XYZ of PARENT and CHILD over the domain of this process, and of their absolute values
  subroutine ko_sums(tot, totabs)
    use scale_atmos_dyn_fvm_metric_massflux, only: VOL_XYZ
    real(DP), intent(out) :: tot(2), totabs(2)
    real(DP) :: x
    integer :: k, i, j, m
    tot(:) = 0.0_DP
    totabs(:) = 0.0_DP
    do m = 1, 2
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      x = real(q(k,i,j,merge(parent, child, m == 1)),DP) * real(state(k,i,j,1),DP) * real(VOL_XYZ(k,i,j),DP)
      tot(m) = tot(m) + x
      totabs(m) = totabs(m) + abs(x)
    end do
    end do
    end do
    end do
  end subroutine ko_sums

  ! The filter applied directly (ATMOS_DYN_fvm_apply_numfilter), on the perturbed state with a 2-grid
  ! noise of the momenta too (the velocity in x and y is uniform otherwise, as the noise of the density
  ! cancels in its average at the faces), and of the potential temperature if noise_pott (it is uniform otherwise): each
  ! variable is changed by dt times the divergence of the flux returned (MAPF = GSQRT = 1), at the
  ! points where it is updated (MOMZ at KS:KE-1, MOMX at IS:min(IE,IEH), and IS:IE in 2-D, also not
  ! periodic in x, MOMY at JS:min(JE,JEH)); MOMX and MOMY at the eastern and northern boundary of a
  ! non-periodic domain are not changed.
  ! The fluxes of the momentum in the direction of the momentum are stored with the index shifted by -1.
  subroutine check_apply_numfilter(lap, noise_pott)
    integer, intent(in) :: lap
    logical, intent(in) :: noise_pott
    real(RP), allocatable :: old(:,:,:,:), expect(:,:,:)
    real(RP), allocatable :: mflx_nf(:,:,:,:), tflx_nf(:,:,:,:), momflx_nf(:,:,:,:,:)
    real(RP) :: dtf, tnd
    integer :: iee, jee, digits, n
    logical :: bnd_w, bnd_e, bnd_s, bnd_n
    character(len=64) :: label
    allocate(old(KA,IA,JA,5), expect(KA,IA,JA))
    allocate(mflx_nf(KA,IA,JA,3), tflx_nf(KA,IA,JA,3), momflx_nf(KA,IA,JA,3,3))
    digits = merge(12, 5, RP == DP)
    write(label,'(a,i0,a,l1,a)') ' (direct, order ', lap, ', noise of PT=', noise_pott, ')'
    call initialize_numfilter
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
      state(k,i,j,2) = 0.1_RP * real( (-1)**(k+i+j), RP )
    end do
    do k = KS, KE
      state(k,i,j,3) = state(k,i,j,3) * ( 1.0_RP + 0.01_RP * real( (-1)**(k+i+j), RP ) )
      state(k,i,j,4) = state(k,i,j,4) * ( 1.0_RP + 0.01_RP * real( (-1)**(k+i+j), RP ) )
    end do
    end do
    end do
    if ( noise_pott ) then
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        state(k,i,j,5) = state(k,i,j,5) * ( 1.0_RP + 0.01_RP * real( (-1)**(k+i+j), RP ) )
      end do
      end do
      end do
    end if
    do n = 2, 5
      call COMM_vars8(state(:,:,:,n), n)
      call COMM_wait(state(:,:,:,n), n, .false.)
    end do
    old = state
    dtf = real(small_dt, RP)
    bnd_w = ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD )
    bnd_e = ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD )
    bnd_s = .not. PRC_HAS_S
    bnd_n = .not. PRC_HAS_N
    call ATMOS_DYN_fvm_apply_numfilter( &
         state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), &
         mflx_nf, tflx_nf, momflx_nf, &
         CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         PRC_TwoD, bnd_w, bnd_e, bnd_s, bnd_n, dtf, gsqrt, mapf, ref_dens, ref_pott, &
         0.1_RP, lap, 1.0_RP, .true., .true. )
    iee = min(IE,IEH)
    if ( PRC_TwoD ) iee = IE
    jee = min(JE,JEH)

    ! no mass flux of the filter through the boundary of a non-periodic domain, where the prescribed
    ! mass flux is kept, as with "TENDENCY"
    if ( bnd_w ) call AssertEqual('No mass flux of the filter through the western boundary'//trim(label), &
         0.0_RP, maxval(abs(mflx_nf(KS:KE,IS-1,JS:JE,XDIR))))
    if ( bnd_e ) call AssertEqual('No mass flux of the filter through the eastern boundary'//trim(label), &
         0.0_RP, maxval(abs(mflx_nf(KS:KE,IE,JS:JE,XDIR))))
    if ( bnd_s ) call AssertEqual('No mass flux of the filter through the southern boundary'//trim(label), &
         0.0_RP, maxval(abs(mflx_nf(KS:KE,IS:IE,JS-1,YDIR))))
    if ( bnd_n ) call AssertEqual('No mass flux of the filter through the northern boundary'//trim(label), &
         0.0_RP, maxval(abs(mflx_nf(KS:KE,IS:IE,JE,YDIR))))

    ! DENS and RHOT
    do n = 1, 5, 4
      expect(:,:,:) = 0.0_RP
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        if ( n == 1 ) then
          tnd = - ( mflx_nf(k,i,j,ZDIR) - mflx_nf(k-1,i,j,ZDIR) ) * RCDZ(k) &
                 - ( mflx_nf(k,i,j,YDIR) - mflx_nf(k,i,j-1,YDIR) ) * RCDY(j)
          if ( .not. PRC_TwoD ) tnd = tnd - ( mflx_nf(k,i,j,XDIR) - mflx_nf(k,i-1,j,XDIR) ) * RCDX(i)
        else
          tnd = - ( tflx_nf(k,i,j,ZDIR) - tflx_nf(k-1,i,j,ZDIR) ) * RCDZ(k) &
                 - ( tflx_nf(k,i,j,YDIR) - tflx_nf(k,i,j-1,YDIR) ) * RCDY(j)
          if ( .not. PRC_TwoD ) tnd = tnd - ( tflx_nf(k,i,j,XDIR) - tflx_nf(k,i-1,j,XDIR) ) * RCDX(i)
        end if
        expect(k,i,j) = old(k,i,j,n) + dtf * tnd
      end do
      end do
      end do
      call AssertEqual('Filter changes '//trim(merge('DENS','RHOT',n==1))//' by its flux'//trim(label), &
           expect(KS:KE,IS:IE,JS:JE), state(KS:KE,IS:IE,JS:JE,n), digits, -10)
      call AssertEqual('Filter is active on '//trim(merge('DENS','RHOT',n==1))//trim(label), .true., &
           maxval(abs(state(KS:KE,IS:IE,JS:JE,n) - old(KS:KE,IS:IE,JS:JE,n))) > 0.0_RP)
    end do
    ! the filter transports the potential temperature with its mass flux: a uniform one stays uniform
    if ( .not. noise_pott ) &
    call AssertEqual('Uniform potential temperature with the filter'//trim(label), &
         spread(spread(spread(300.0_RP, 1, KE-KS+1), 2, IE-IS+1), 3, JE-JS+1), &
         state(KS:KE,IS:IE,JS:JE,5) / state(KS:KE,IS:IE,JS:JE,1), merge(12, 4, RP == DP), -10)

    ! MOMZ
    expect(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
      tnd = - ( momflx_nf(k,i,j,ZDIR,ZDIR) - momflx_nf(k-1,i,j,ZDIR,ZDIR) ) * RFDZ(k) &
             - ( momflx_nf(k,i,j,YDIR,ZDIR) - momflx_nf(k,i,j-1,YDIR,ZDIR) ) * RCDY(j)
      if ( .not. PRC_TwoD ) tnd = tnd - ( momflx_nf(k,i,j,XDIR,ZDIR) - momflx_nf(k,i-1,j,XDIR,ZDIR) ) * RCDX(i)
      expect(k,i,j) = old(k,i,j,2) + dtf * tnd
    end do
    end do
    end do
    call AssertEqual('Filter changes MOMZ by its flux'//trim(label), &
         expect(KS:KE-1,IS:IE,JS:JE), state(KS:KE-1,IS:IE,JS:JE,2), digits, -10)
    call AssertEqual('Filter is active on MOMZ'//trim(label), .true., &
         maxval(abs(state(KS:KE-1,IS:IE,JS:JE,2) - old(KS:KE-1,IS:IE,JS:JE,2))) > 0.0_RP)

    ! MOMX
    expect(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, iee
    do k = KS, KE
      tnd = - ( momflx_nf(k,i,j,ZDIR,XDIR) - momflx_nf(k-1,i,j,ZDIR,XDIR) ) * RCDZ(k) &
             - ( momflx_nf(k,i,j,YDIR,XDIR) - momflx_nf(k,i,j-1,YDIR,XDIR) ) * RCDY(j)
      if ( .not. PRC_TwoD ) tnd = tnd - ( momflx_nf(k,i,j,XDIR,XDIR) - momflx_nf(k,i-1,j,XDIR,XDIR) ) * RFDX(i)
      expect(k,i,j) = old(k,i,j,3) + dtf * tnd
    end do
    end do
    end do
    if ( iee >= IS ) then
      call AssertEqual('Filter changes MOMX by its flux'//trim(label), &
           expect(KS:KE,IS:iee,JS:JE), state(KS:KE,IS:iee,JS:JE,3), digits, -10)
      call AssertEqual('Filter is active on MOMX'//trim(label), .true., &
           maxval(abs(state(KS:KE,IS:iee,JS:JE,3) - old(KS:KE,IS:iee,JS:JE,3))) > 0.0_RP)
    end if

    ! MOMY
    expect(:,:,:) = 0.0_RP
    do j = JS, jee
    do i = IS, IE
    do k = KS, KE
      tnd = - ( momflx_nf(k,i,j,ZDIR,YDIR) - momflx_nf(k-1,i,j,ZDIR,YDIR) ) * RCDZ(k) &
             - ( momflx_nf(k,i,j,YDIR,YDIR) - momflx_nf(k,i,j-1,YDIR,YDIR) ) * RFDY(j)
      if ( .not. PRC_TwoD ) tnd = tnd - ( momflx_nf(k,i,j,XDIR,YDIR) - momflx_nf(k,i-1,j,XDIR,YDIR) ) * RCDX(i)
      expect(k,i,j) = old(k,i,j,4) + dtf * tnd
    end do
    end do
    end do
    if ( jee >= JS ) then
      call AssertEqual('Filter changes MOMY by its flux'//trim(label), &
           expect(KS:KE,IS:IE,JS:jee), state(KS:KE,IS:IE,JS:jee,4), digits, -10)
      call AssertEqual('Filter is active on MOMY'//trim(label), .true., &
           maxval(abs(state(KS:KE,IS:IE,JS:jee,4) - old(KS:KE,IS:IE,JS:jee,4))) > 0.0_RP)
    end if

    if ( bnd_e ) call AssertEqual('MOMX at the eastern boundary not changed by the filter'//trim(label), &
         old(KS:KE,IE,JS:JE,3), state(KS:KE,IE,JS:JE,3))
    if ( bnd_n ) call AssertEqual('MOMY at the northern boundary not changed by the filter'//trim(label), &
         old(KS:KE,IS:IE,JE,4), state(KS:KE,IS:IE,JE,4))

    deallocate(old, expect, mflx_nf, tflx_nf, momflx_nf)
  end subroutine check_apply_numfilter

  ! The numerical filter with few levels (issue #3871; NDK_TEST: KMAX = 2 to 5 on a stretched grid, or on a uniform
  ! grid with NDK_UNIFORM), applied directly
  ! (ATMOS_DYN_fvm_apply_numfilter; ND_COEF = 0.1, GSQRT = MAPF = 1) with the order lap (ND_LAPLACIAN_NUM):
  ! - lap = 2 (calc_diff3 alone): the vertical fluxes of DENS (ND_USE_RS, phi = DENS - REF_dens; at the faces KS to
  !   KE-1) and of MOMZ (phi = w; at the levels KS+1 to KE-1) against the third derivative from its definition
  !   (ndk_d3: nested differences on the stretched grid) with the boundary values of the filter: for DENS the
  !   values mirrored at the boundaries, phi(KS-1) = phi(KS+1) and phi(KE+1) = phi(KE-1); for MOMZ the values of w
  !   mirrored about its first and last levels, w(KS-1) = w(KS+1) and w(KE) = w(KE-2) (issue #3971; w(KE) = 0 before),
  !   with the spacings of the grid mirrored about these levels (issue #4056; those of the real grid before).
  !   The flux in z is ND_COEF / (2^4 dt) FDZ(k)^4 times the third derivative for DENS (the spacing at the face k;
  !   CDZ(k) before issue #4019), and ND_COEF / (2^4 dt) CDZ(k)^4 DENS(k) times it for MOMZ (the spacing at the level k;
  !   FDZ(k) before issue #3971).
  !   At KMAX = 2 (a single face, no inner level of MOMZ) the
  !   flux of DENS is also checked against the closed form 2 (a + b) (phi(KS) - phi(KS+1)) times the coefficient,
  !   a = 1 / (FDZ(KS)^2 CDZ(KS+1)), b = 1 / (FDZ(KS)^2 CDZ(KS)). The tolerance is NDK_TOL epsilon times the largest
  !   expected value; the controls, the oracles with zero gradients at the boundaries instead (phi(KS-1) = phi(KS),
  !   phi(KE+1) = phi(KE); for MOMZ w(KS-1) = w(KS) at the bottom) and, for MOMZ, the former value at the top
  !   (w(KE) = 0) and, on the stretched grid, the former spacings of the real grid next to the mirror levels (ndk_d3
  !   with ctl = 3), must differ from the result by more than 1E3 times the tolerance.
  ! - every order, with and without ND_USE_RS: rows or halos of the work arrays not written for a variable in a call
  !   must not be read (before issue #3871, KMAX = 2 read rows of phi outside KS to KE, and the halos of diff copied
  !   rows not yet computed for KMAX <= 5, which keep the values of the previous variable or call): the result (the
  !   fluxes returned and the state updated) on a state A after a call on a state B1 equals bitwise that after a
  !   call on another state B2 (the history of the calls), and the result on 2 A (all the variables and REF_dens
  !   doubled, which the filter scales exactly by 2: the velocities and the potential temperature unchanged) equals
  !   bitwise 2 times that on A (the values left by the variable before in the same call: DENS before MOMZ, whose
  !   velocity is not scaled); the result is finite (the fluxes on the faces where they are defined, the state at KS
  !   to KE) and the vertical flux of MOMZ is zero at the levels KS and KE.
  subroutine check_ndk(lap)
    integer, intent(in) :: lap
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: NDK_TOL = 64.0_RP
    real(RP), allocatable :: sa(:,:,:,:), sb1(:,:,:,:), sb2(:,:,:,:), s(:,:,:,:), s1(:,:,:,:), s2(:,:,:,:)
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP), allocatable :: mf1(:,:,:,:), tf1(:,:,:,:), mom1(:,:,:,:,:)
    real(RP), allocatable :: mf2(:,:,:,:), tf2(:,:,:,:), mom2(:,:,:,:,:), ref2(:,:,:)
    real(RP) :: col(KA), d3(KA), d3c(KA)
    real(RP) :: dtf, cf, ex, v(8), tol_d, tol_w
    logical :: rs
    integer :: irs, kk, ii, jj
    character(len=64) :: label

    allocate(sa(KA,IA,JA,5), sb1(KA,IA,JA,5), sb2(KA,IA,JA,5), s(KA,IA,JA,5), s1(KA,IA,JA,5), s2(KA,IA,JA,5))
    allocate(mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(mf1(KA,IA,JA,3), tf1(KA,IA,JA,3), mom1(KA,IA,JA,3,3))
    allocate(mf2(KA,IA,JA,3), tf2(KA,IA,JA,3), mom2(KA,IA,JA,3,3), ref2(KA,IA,JA))
    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    dtf = real(small_dt, RP)
    call initialize(.false.) ! ref_dens = 1.25, ref_pott = 240
    ref2(:,:,:) = 2.0_RP * ref_dens(:,:,:)
    call ndk_state(1.0_RP, sa)
    call ndk_state(5.0_RP, sb1)
    call ndk_state(-3.0_RP, sb2)

    if ( lap == 2 ) then
      s = sa
      call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'oracles'//trim(label))
      cf = ndk_coef / ( 16.0_RP * dtf )
      ! v: 1, 2: the error and the largest expected value of DENS; 3, 4: those of MOMZ; 5, 6, 7, 8: the differences of
      ! the controls of DENS, of MOMZ at the bottom and at the top, and of MOMZ with the spacings of the real grid
      ! (the result is finite: ndk_finite)
      v(:) = 0.0_RP
      do jj = JS, JE
      do ii = IS, IE
        ! DENS, at the faces KS to KE-1
        col(:) = 0.0_RP
        col(KS:KE) = sa(KS:KE,ii,jj,1) - ref_dens(KS:KE,ii,jj)
        call ndk_d3(0, col, 0, d3)
        call ndk_d3(0, col, 1, d3c)
        do kk = KS, KE-1
          ex = cf * FDZ(kk)**4 * d3(kk)
          v(1) = max(v(1), abs(mf(kk,ii,jj,ZDIR) - ex))
          v(2) = max(v(2), abs(ex))
          v(5) = max(v(5), abs(mf(kk,ii,jj,ZDIR) - cf * FDZ(kk)**4 * d3c(kk)))
        end do
        if ( KMAX == 2 ) then
          ex = cf * FDZ(KS)**4 * 2.0_RP * ( 1.0_RP / ( FDZ(KS)**2 * CDZ(KS+1) ) + 1.0_RP / ( FDZ(KS)**2 * CDZ(KS) ) ) &
             * ( col(KS) - col(KS+1) )
          v(1) = max(v(1), abs(mf(KS,ii,jj,ZDIR) - ex))
        end if
        ! MOMZ, at the levels KS+1 to KE-1 (stored at k-1)
        col(:) = 0.0_RP
        do kk = KS, KE-1
          col(kk) = 2.0_RP * sa(kk,ii,jj,2) / ( sa(kk+1,ii,jj,1) + sa(kk,ii,jj,1) )
        end do
        call ndk_d3(1, col, 0, d3)
        call ndk_d3(1, col, 1, d3c)
        do kk = KS+1, KE-1
          ex = cf * CDZ(kk)**4 * sa(kk,ii,jj,1) * d3(kk)
          v(3) = max(v(3), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - ex))
          v(4) = max(v(4), abs(ex))
          v(6) = max(v(6), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - cf * CDZ(kk)**4 * sa(kk,ii,jj,1) * d3c(kk)))
        end do
        call ndk_d3(1, col, 2, d3c)
        do kk = KS+1, KE-1
          v(7) = max(v(7), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - cf * CDZ(kk)**4 * sa(kk,ii,jj,1) * d3c(kk)))
        end do
        call ndk_d3(1, col, 3, d3c)
        do kk = KS+1, KE-1
          v(8) = max(v(8), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - cf * CDZ(kk)**4 * sa(kk,ii,jj,1) * d3c(kk)))
        end do
      end do
      end do
      call gmax(v)
      tol_d = NDK_TOL * epsilon(1.0_RP) * v(2)
      tol_w = NDK_TOL * epsilon(1.0_RP) * v(4)
      LOG_INFO("check_ndk",*) 'DENS in z'//trim(label)//': error / tolerance, control / tolerance: ', &
                              v(1) / tol_d, v(5) / tol_d
      call AssertEqual('filter: DENS in z against its definition'//trim(label), .true., v(1) <= tol_d)
      call AssertEqual('filter: DENS in z, control'//trim(label), .true., v(5) > 1.0E3_RP * tol_d)
      if ( KMAX >= 3 ) then
        LOG_INFO("check_ndk",*) 'MOMZ in z'//trim(label)//': error / tolerance, controls (bottom, top, real grid) / ' &
                                //'tolerance: ', v(3) / tol_w, v(6) / tol_w, v(7) / tol_w, v(8) / tol_w
        call AssertEqual('filter: MOMZ in z against its definition'//trim(label), .true., v(3) <= tol_w)
        call AssertEqual('filter: MOMZ in z, control at the bottom'//trim(label), .true., v(6) > 1.0E3_RP * tol_w)
        call AssertEqual('filter: MOMZ in z, control at the top'//trim(label), .true., v(7) > 1.0E3_RP * tol_w)
        ! the spacings of the real grid next to the mirror levels (issue #4056), equal to those of the mirrored grid
        ! on the uniform grid
        if ( .not. test_ndk_uniform ) &
          call AssertEqual('filter: MOMZ in z, control with the real grid'//trim(label), .true., &
                           v(8) > 1.0E3_RP * tol_w)
      end if
    end if

    do irs = 1, 2
      rs = ( irs == 1 )
      write(label,'(a,i0,a,i0,a,l1,a)') ' (KMAX = ', KMAX, ', order ', lap, ', ND_USE_RS = ', rs, ')'
      ! the history of the calls: A after B1 (s1) and A after B2 (s)
      s = sb1
      call ndk_apply(lap, s, ref_dens, rs, mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'B1'//trim(label))
      s2 = s
      s1 = sa
      call ndk_apply(lap, s1, ref_dens, rs, mf1, tf1, mom1)
      call ndk_finite(s1, mf1, tf1, mom1, 'A after B1'//trim(label))
      s = sb2
      call ndk_apply(lap, s, ref_dens, rs, mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'B2'//trim(label))
      call AssertEqual('filter: the states B1 and B2 differ after the filter'//trim(label), .true., &
           maxval(abs(s2(KS:KE,IS:IE,JS:JE,:) - s(KS:KE,IS:IE,JS:JE,:))) > 0.0_RP)
      s = sa
      call ndk_apply(lap, s, ref_dens, rs, mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'A after B2'//trim(label))
      call AssertEqual('filter: active on DENS'//trim(label), .true., &
           maxval(abs(s(KS:KE,IS:IE,JS:JE,1) - sa(KS:KE,IS:IE,JS:JE,1))) > 0.0_RP)
      call ndk_compare('independent of the previous call'//trim(label), 1.0_RP, s1, mf1, tf1, mom1, s, mf, tf, mom)
      ! the scaling: 2 A after A (s2) against 2 times A after B2 (s)
      s2 = 2.0_RP * sa
      call ndk_apply(lap, s2, ref2, rs, mf2, tf2, mom2)
      call ndk_finite(s2, mf2, tf2, mom2, '2 A'//trim(label))
      call ndk_compare('scaled exactly'//trim(label), 2.0_RP, s, mf, tf, mom, s2, mf2, tf2, mom2)
      ! the vertical flux of MOMZ is zero at KS and KE (all of it at KMAX = 2: no inner level of MOMZ)
      call AssertEqual('filter: MOMZ in z zero at KS'//trim(label), 0.0_RP, maxval(abs(mom(KS-1,IS:IE,JS:JE,ZDIR,ZDIR))))
      call AssertEqual('filter: MOMZ in z zero at KE'//trim(label), 0.0_RP, maxval(abs(mom(KE-1,IS:IE,JS:JE,ZDIR,ZDIR))))
    end do

    deallocate(sa, sb1, sb2, s, s1, s2, mf, tf, mom, mf1, tf1, mom1, mf2, tf2, mom2, ref2)
  end subroutine check_ndk

  ! A state of check_ndk: a 2-grid noise of amplitude amp, growing with k (not symmetric in z), in the density,
  ! the momenta and the potential temperature; MOMZ is zero at KE and below KS, the halos are exchanged
  subroutine ndk_state(amp, st)
    real(RP), intent(in) :: amp
    real(RP), intent(out) :: st(KA,IA,JA,5)
    real(RP) :: sg, f
    integer :: kk, ii, jj, nn
    st(:,:,:,1) = 1.25_RP
    st(:,:,:,2) = 0.0_RP
    st(:,:,:,3) = 62.5_RP
    st(:,:,:,4) = -25.0_RP
    st(:,:,:,5) = 300.0_RP * 1.25_RP
    do jj = JS, JE
    do ii = IS, IE
    do kk = KS, KE
      sg = real( (-1)**(kk+ii+jj), RP )
      f = 1.0_RP + 0.37_RP * real(kk-KS,RP)
      st(kk,ii,jj,1) = 1.25_RP * ( 1.0_RP + 0.02_RP * amp * sg * f )
      if ( kk < KE ) st(kk,ii,jj,2) = 0.1_RP * amp * sg * f
      st(kk,ii,jj,3) = 62.5_RP * ( 1.0_RP + 0.01_RP * amp * sg )
      st(kk,ii,jj,4) = -25.0_RP * ( 1.0_RP + 0.01_RP * amp * sg )
      st(kk,ii,jj,5) = 300.0_RP * ( 1.0_RP + 0.01_RP * amp * sg * f ) * st(kk,ii,jj,1)
    end do
    end do
    end do
    do nn = 1, 5
      call COMM_vars8(st(:,:,:,nn), nn)
      call COMM_wait(st(:,:,:,nn), nn, .false.)
    end do
  end subroutine ndk_state

  ! The filter of check_ndk applied to st (in place) with the reference density rf and the reference potential
  ! temperature rpot (ref_pott if absent), with the fluxes returned
  subroutine ndk_apply(lap, st, rf, rs, mf, tf, mom, rpot)
    integer, intent(in) :: lap
    real(RP), intent(inout) :: st(KA,IA,JA,5)
    real(RP), intent(in) :: rf(KA,IA,JA)
    logical, intent(in) :: rs
    real(RP), intent(out) :: mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3)
    real(RP), intent(in), optional :: rpot(KA,IA,JA)
    if ( present(rpot) ) then
      call ATMOS_DYN_fvm_apply_numfilter( &
           st(:,:,:,1), st(:,:,:,2), st(:,:,:,3), st(:,:,:,4), st(:,:,:,5), &
           mf, tf, mom, &
           CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
           PRC_TwoD, ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD ), ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD ), &
           .not. PRC_HAS_S, .not. PRC_HAS_N, real(small_dt, RP), gsqrt, mapf, rf, rpot, &
           0.1_RP, lap, 1.0_RP, rs, .true. )
    else
      call ATMOS_DYN_fvm_apply_numfilter( &
           st(:,:,:,1), st(:,:,:,2), st(:,:,:,3), st(:,:,:,4), st(:,:,:,5), &
           mf, tf, mom, &
           CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
           PRC_TwoD, ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD ), ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD ), &
           .not. PRC_HAS_S, .not. PRC_HAS_N, real(small_dt, RP), gsqrt, mapf, rf, ref_pott, &
           0.1_RP, lap, 1.0_RP, rs, .true. )
    end if
  end subroutine ndk_apply

  ! The numerical filter without the reference state (ND_USE_RS = .false.; issue #4048), applied directly with
  ! ndk_apply (ND_COEF = gamma = 0.1, the order lap), acts on the deviation from the smoothed field, D = X - S(X) for
  ! X = DENS and the potential temperature (ndk_dev_def: the 19-point smoothing, 13 in 2-D, with the values at KS-1
  ! and KE+1 extrapolated linearly):
  ! (i) with uniform (the grid uniform and periodic in x and y; the global numbers of the cells even), the two-grid
  !   (checkerboard) mode c = (-1)^(i+j+k) of the global indices: state 1, DENS = X0 (1 + e c) with a uniform
  !   potential temperature TH0 (RHOT = TH0 DENS); state 2, a uniform DENS = X0 with RHOT = X0 TH0 (1 + e c). After
  !   one step, at the levels KS+lap+1 to KE-lap-1 (the stencil does not reach KS and KE, where 1 - S differs), the
  !   change of DENS is - gamma L X0 e c (that of RHOT TH0 times it) for state 1, and that of RHOT - gamma L X0 TH0 e c
  !   (DENS unchanged) for state 2: L = 3 x 24/19 in 3-D, 2 x 16/13 in 2-D (the eigenvalue of the filter, 1 per
  !   direction, times the response of 1 - S). The tolerance is 32 epsilon max|X| gamma (nh + 1) + 32 epsilon
  !   |expected| + 4 epsilon max|X| (nh: the number of horizontal directions). The filter of the smoothed field (the
  !   kernel before issue #4048) has the opposite sign there, with L = 3 x (-5/19).
  ! (ii) on any grid, the state of ndk_state: with ND_USE_RS = .true. and the reference state REF_dens = DENS - D,
  !   REF_pott = POTT - D(POTT) (D on the inner points by its definition and exchanged, the halos at the lateral
  !   boundaries filled as the filter does), the state after the step must equal that with ND_USE_RS = .false. within
  !   64 epsilon max|X| (1 + gamma (nh + A)) for each variable, A = 3 times the largest eigenvalue of the vertical
  !   filter per unit coefficient (ATMOS_DYN_fvm_numfilter_eigmax_z) (D and X - REF differ by the rounding of X).
  ! The control is the test run against the kernel before issue #4048: (i) has the opposite sign, (ii) fails by more
  ! than 1E3 times the tolerance
  subroutine check_numfilter_dev(lap, uniform)
    integer, intent(in) :: lap
    logical, intent(in) :: uniform
    real(RP), parameter :: gam = 0.1_RP   ! ND_COEF of ndk_apply
    real(RP), parameter :: x0 = 1.25_RP, th0 = 300.0_RP, amp = 0.01_RP
    real(RP), allocatable :: s0(:,:,:,:), s1(:,:,:,:), s2(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP), allocatable :: dd(:,:,:), dpt(:,:,:), rd(:,:,:), rpt(:,:,:), pt(:,:,:)
    real(RP) :: lam, nh, cs, ex(5), xmax(5), v(10), eig_c, eig_w
    integer :: ist, kk, ii, jj, nn
    character(len=64) :: label

    allocate(s0(KA,IA,JA,5), s1(KA,IA,JA,5), s2(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(dd(KA,IA,JA), dpt(KA,IA,JA), rd(KA,IA,JA), rpt(KA,IA,JA), pt(KA,IA,JA))
    if ( PRC_TwoD ) then
      lam = 2.0_RP * 16.0_RP / 13.0_RP
      nh = 1.0_RP
    else
      lam = 3.0_RP * 24.0_RP / 19.0_RP
      nh = 2.0_RP
    end if
    rd(:,:,:) = x0
    rpt(:,:,:) = th0

    ! (i) the two-grid mode
    if ( uniform .and. PRC_PERIODIC_X .and. PRC_PERIODIC_Y .and. KS+lap+1 <= KE-lap-1 ) then
      call AssertEqual('check_numfilter_dev: even global numbers of the cells (the two-grid mode is periodic)', .true., &
                       ( PRC_TwoD .or. mod(IMAXG,2) == 0 ) .and. mod(JMAXG,2) == 0)
      do ist = 1, 2
        write(label,'(a,i0,a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ', state ', ist, ')'
        s0(:,:,:,:) = 0.0_RP
        s0(:,:,:,1) = x0
        s0(:,:,:,5) = x0 * th0
        do jj = JS, JE
        do ii = IS, IE
        do kk = KS, KE
          cs = real( 1 - 2 * modulo( kk + IS_inG + ii - IS + JS_inG + jj - JS, 2 ), RP )
          if ( ist == 1 ) then
            s0(kk,ii,jj,1) = x0 * ( 1.0_RP + amp * cs )
            s0(kk,ii,jj,5) = th0 * s0(kk,ii,jj,1)
          else
            s0(kk,ii,jj,5) = x0 * th0 * ( 1.0_RP + amp * cs )
          end if
        end do
        end do
        end do
        do nn = 1, 5
          call COMM_vars8(s0(:,:,:,nn), nn)
          call COMM_wait(s0(:,:,:,nn), nn, .false.)
        end do
        s1(:,:,:,:) = s0(:,:,:,:)
        call ndk_apply(lap, s1, rd, .false., mf, tf, mom)
        call ndk_finite(s1, mf, tf, mom, 'two-grid mode'//trim(label))
        xmax(:) = 0.0_RP
        do nn = 1, 5
          xmax(nn) = maxval(abs(s0(KS:KE,IS:IE,JS:JE,nn)))
        end do
        ! v: 1, 2: the largest error and expected change of DENS; 3, 4: those of RHOT; 5, 6: the largest change of
        ! DENS against its expectation with the opposite sign (the kernel before), the largest change of RHOT
        v(:) = 0.0_RP
        do jj = JS, JE
        do ii = IS, IE
        do kk = KS+lap+1, KE-lap-1
          cs = real( 1 - 2 * modulo( kk + IS_inG + ii - IS + JS_inG + jj - JS, 2 ), RP )
          if ( ist == 1 ) then
            ex(1) = - gam * lam * x0 * amp * cs
            ex(5) = th0 * ex(1)
          else
            ex(1) = 0.0_RP
            ex(5) = - gam * lam * x0 * th0 * amp * cs
          end if
          v(1) = max(v(1), abs(s1(kk,ii,jj,1) - s0(kk,ii,jj,1) - ex(1)))
          v(2) = max(v(2), abs(ex(1)))
          v(3) = max(v(3), abs(s1(kk,ii,jj,5) - s0(kk,ii,jj,5) - ex(5)))
          v(4) = max(v(4), abs(ex(5)))
        end do
        end do
        end do
        call gmax(v)
        call gmax(xmax)
        ! the tolerances of DENS and RHOT
        v(5) = 32.0_RP * epsilon(1.0_RP) * ( xmax(1) * gam * ( nh + 1.0_RP ) + v(2) ) + 4.0_RP * epsilon(1.0_RP) * xmax(1)
        v(6) = 32.0_RP * epsilon(1.0_RP) * ( xmax(5) * gam * ( nh + 1.0_RP ) + v(4) ) + 4.0_RP * epsilon(1.0_RP) * xmax(5)
        LOG_INFO("check_numfilter_dev",*) 'two-grid mode'//trim(label)//': error / tolerance of DENS, RHOT: ', &
                                          v(1) / v(5), v(3) / v(6)
        call AssertEqual('filter without the reference state: two-grid mode, DENS'//trim(label), .true., v(1) <= v(5))
        call AssertEqual('filter without the reference state: two-grid mode, RHOT'//trim(label), .true., v(3) <= v(6))
      end do
    end if

    ! (ii) against the filter of the deviation given as the reference state
    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    call ndk_state(1.0_RP, s0)
    pt(:,:,:) = th0
    pt(KS:KE,:,:) = s0(KS:KE,:,:,5) / s0(KS:KE,:,:,1)
    call ndk_dev_def(s0(:,:,:,1), dd, 1)
    call ndk_dev_def(pt, dpt, 2)
    rd(:,:,:) = s0(:,:,:,1) - dd(:,:,:)
    rpt(:,:,:) = pt(:,:,:) - dpt(:,:,:)
    s1(:,:,:,:) = s0(:,:,:,:)
    call ndk_apply(lap, s1, rd, .false., mf, tf, mom)
    call ndk_finite(s1, mf, tf, mom, 'without the reference state'//trim(label))
    s2(:,:,:,:) = s0(:,:,:,:)
    call ndk_apply(lap, s2, rd, .true., mf, tf, mom, rpt)
    call ndk_finite(s2, mf, tf, mom, 'with the deviation as the reference state'//trim(label))
    call ATMOS_DYN_fvm_numfilter_eigmax_z( KA, KS, KE, CDZ, FDZ, CZ, FZ, lap, eig_c, eig_w )
    v(:) = 0.0_RP
    do nn = 1, 5
      v(nn) = maxval(abs(s1(KS:KE,IS:IE,JS:JE,nn) - s2(KS:KE,IS:IE,JS:JE,nn)))
      v(5+nn) = maxval(abs(s0(KS:KE,IS:IE,JS:JE,nn)))
    end do
    call gmax(v)
    do nn = 1, 5
      v(5+nn) = 64.0_RP * epsilon(1.0_RP) * v(5+nn) * ( 1.0_RP + gam * ( nh + 3.0_RP * eig_c ) )
    end do
    LOG_INFO("check_numfilter_dev",*) 'deviation as the reference state'//trim(label)//': eig_c = ', eig_c, &
                                      ', error / tolerance of DENS, MOMZ, MOMX, MOMY, RHOT: ', v(1:5) / v(6:10)
    do nn = 1, 5
      call AssertEqual('filter without the reference state against the deviation as the reference state, '// &
                       trim(ndk_names(nn))//trim(label), .true., v(nn) <= v(5+nn))
    end do

    deallocate(s0, s1, s2, mf, tf, mom, dd, dpt, rd, rpt, pt)
  end subroutine check_numfilter_dev

  ! The deviation of x from its smoothed field (issue #4048) from its definition: d = x - S(x) on the inner points, S
  ! the average over 19 points (13 in 2-D, without x) with the weights 3 (the point), 2 (the nearest neighbours in each
  ! direction) and 1 (the second-nearest in x and y), the values at KS-1 and KE+1 extrapolated linearly
  ! (2 x(KS) - x(KS+1), 2 x(KE) - x(KE-1)); the halos of d exchanged with the vid vid (those at the lateral boundaries
  ! filled, as the filter does), zero outside KS to KE
  subroutine ndk_dev_def(x, d, vid)
    real(RP), intent(in) :: x(KA,IA,JA)
    real(RP), intent(out) :: d(KA,IA,JA)
    integer, intent(in) :: vid
    real(RP) :: c(KA), sm
    integer :: kk, ii, jj
    d(:,:,:) = 0.0_RP
    do jj = JS, JE
    do ii = IS, IE
      c(:) = 0.0_RP
      c(KS:KE) = x(KS:KE,ii,jj)
      c(KS-1) = 2.0_RP * x(KS,ii,jj) - x(KS+1,ii,jj)
      c(KE+1) = 2.0_RP * x(KE,ii,jj) - x(KE-1,ii,jj)
      do kk = KS, KE
        if ( PRC_TwoD ) then
          sm = ( 3.0_RP * c(kk) + 2.0_RP * ( x(kk,ii,jj-1) + x(kk,ii,jj+1) + c(kk-1) + c(kk+1) ) &
               + x(kk,ii,jj-2) + x(kk,ii,jj+2) ) / 13.0_RP
        else
          sm = ( 3.0_RP * c(kk) &
               + 2.0_RP * ( x(kk,ii-1,jj) + x(kk,ii+1,jj) + x(kk,ii,jj-1) + x(kk,ii,jj+1) + c(kk-1) + c(kk+1) ) &
               + x(kk,ii-2,jj) + x(kk,ii+2,jj) + x(kk,ii,jj-2) + x(kk,ii,jj+2) ) / 19.0_RP
        end if
        d(kk,ii,jj) = x(kk,ii,jj) - sm
      end do
    end do
    end do
    call COMM_vars8(d, vid)
    call COMM_wait(d, vid)
  end subroutine ndk_dev_def

  ! The result of ndk_apply is finite: the state at KS to KE, the fluxes of DENS and RHOT on the faces of their
  ! divergence and the momentum fluxes (zero where they are not calculated)
  subroutine ndk_finite(st, mf, tf, mom, name)
    real(RP), intent(in) :: st(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3)
    character(len=*), intent(in) :: name
    logical :: fin
    fin = all( ieee_is_finite( st(KS:KE,IS:IE,JS:JE,:) ) ) &
          .and. all( ieee_is_finite( mf(KS-1:KE,IS:IE,JS:JE,ZDIR) ) ) &
          .and. all( ieee_is_finite( mf(KS:KE,IS:IE,JS-1:JE,YDIR) ) ) &
          .and. all( ieee_is_finite( tf(KS-1:KE,IS:IE,JS:JE,ZDIR) ) ) &
          .and. all( ieee_is_finite( tf(KS:KE,IS:IE,JS-1:JE,YDIR) ) ) &
          .and. all( ieee_is_finite( mom ) )
    if ( .not. PRC_TwoD ) &
      fin = fin .and. all( ieee_is_finite( mf(KS:KE,IS-1:IE,JS:JE,XDIR) ) ) &
                .and. all( ieee_is_finite( tf(KS:KE,IS-1:IE,JS:JE,XDIR) ) )
    call AssertEqual('filter: fluxes and state finite, '//name, .true., fin)
  end subroutine ndk_finite

  ! Two results of ndk_apply are equal bitwise, the first times fac (a power of 2): the state at KS to KE, the
  ! fluxes of DENS and RHOT on the faces of their divergence and the momentum fluxes
  subroutine ndk_compare(name, fac, st1, mf1, tf1, mom1, st2, mf2, tf2, mom2)
    character(len=*), intent(in) :: name
    real(RP), intent(in) :: fac
    real(RP), intent(in) :: st1(KA,IA,JA,5), mf1(KA,IA,JA,3), tf1(KA,IA,JA,3), mom1(KA,IA,JA,3,3)
    real(RP), intent(in) :: st2(KA,IA,JA,5), mf2(KA,IA,JA,3), tf2(KA,IA,JA,3), mom2(KA,IA,JA,3,3)
    integer :: nn
    do nn = 1, 5
      call AssertEqual('filter: state '//trim(ndk_names(nn))//' '//name, &
           fac * st1(KS:KE,IS:IE,JS:JE,nn), st2(KS:KE,IS:IE,JS:JE,nn))
    end do
    call AssertEqual('filter: mass flux in z '//name, fac * mf1(KS-1:KE,IS:IE,JS:JE,ZDIR), mf2(KS-1:KE,IS:IE,JS:JE,ZDIR))
    call AssertEqual('filter: mass flux in y '//name, fac * mf1(KS:KE,IS:IE,JS-1:JE,YDIR), mf2(KS:KE,IS:IE,JS-1:JE,YDIR))
    call AssertEqual('filter: flux of RHOT in z '//name, fac * tf1(KS-1:KE,IS:IE,JS:JE,ZDIR), tf2(KS-1:KE,IS:IE,JS:JE,ZDIR))
    call AssertEqual('filter: flux of RHOT in y '//name, fac * tf1(KS:KE,IS:IE,JS-1:JE,YDIR), tf2(KS:KE,IS:IE,JS-1:JE,YDIR))
    if ( .not. PRC_TwoD ) then
      call AssertEqual('filter: mass flux in x '//name, fac * mf1(KS:KE,IS-1:IE,JS:JE,XDIR), mf2(KS:KE,IS-1:IE,JS:JE,XDIR))
      call AssertEqual('filter: flux of RHOT in x '//name, fac * tf1(KS:KE,IS-1:IE,JS:JE,XDIR), tf2(KS:KE,IS-1:IE,JS:JE,XDIR))
    end if
    do nn = 1, 3
      call AssertEqual('filter: fluxes of '//trim(ndk_names(nn+1))//' '//name, &
           reshape(fac * mom1(:,:,:,:,nn), [KA*IA*JA*3]), reshape(mom2(:,:,:,:,nn), [KA*IA*JA*3]))
    end do
  end subroutine ndk_compare

  ! The third derivative in z of a column from its definition (nested differences) on the grid (CDZ, FDZ):
  ! ko = 0: phi at KS to KE, the derivative at the faces KS to KE-1; the gradients at the faces KS-1 and KE are
  ! mirrored (phi(KS-1) = phi(KS+1), phi(KE+1) = phi(KE-1)), or zero if ctl = 1 (the control)
  ! ko = 1: w at the faces KS to KE-1, the derivative at the levels KS+1 to KE-1; w mirrored about its first and last
  ! levels, w(KS-1) = w(KS+1) and w(KE) = w(KE-2) (issue #3971), on the grid mirrored about them: the cells KS and KE
  ! are the images CDZ(KS+1) and CDZ(KE-1), and the distances across the levels of w KS and KE-1 twice those of the
  ! levels KS+1 and KE-1 from them, from the positions CZ and FZ (issue #4056); or the controls: w(KS-1) = w(KS) if
  ! ctl = 1, the former w(KE) = 0 if ctl = 2, the former spacings of the real grid (CDZ(KS), FDZ(KS), CDZ(KE),
  ! FDZ(KE-1)) if ctl = 3
  subroutine ndk_d3(ko, cl, ctl, d)
    integer, intent(in) :: ko
    real(RP), intent(in) :: cl(KA)
    integer, intent(in) :: ctl
    real(RP), intent(out) :: d(KA)
    real(RP) :: g(KA), l(KA), w(KA), cm(KA), fm(KA)
    integer :: kk
    d(:) = 0.0_RP
    if ( ko == 0 ) then
      do kk = KS, KE-1
        g(kk) = ( cl(kk+1) - cl(kk) ) / FDZ(kk) ! at the face kk
      end do
      if ( ctl == 1 ) then
        g(KS-1) = 0.0_RP
        g(KE)   = 0.0_RP
      else
        g(KS-1) = - g(KS)
        g(KE)   = - g(KE-1)
      end if
      do kk = KS, KE
        l(kk) = ( g(kk) - g(kk-1) ) / CDZ(kk) ! at the level kk
      end do
      do kk = KS, KE-1
        d(kk) = ( l(kk+1) - l(kk) ) / FDZ(kk)
      end do
    else
      w(KS:KE-1) = cl(KS:KE-1)
      if ( KE - KS >= 2 ) then
        if ( ctl == 2 ) then
          w(KE) = 0.0_RP
        else
          w(KE) = w(KE-2)
        end if
        if ( ctl == 1 ) then
          w(KS-1) = w(KS)
        else
          w(KS-1) = w(KS+1)
        end if
      else
        ! KMAX = 2: a single level of w and no inner level of MOMZ (d is not used)
        w(KS-1) = w(KS)
        w(KE)   = w(KS)
      end if
      cm(KS:KE)   = CDZ(KS:KE)
      fm(KS:KE-1) = FDZ(KS:KE-1)
      if ( KE - KS >= 2 .and. ctl /= 3 ) then
        cm(KS)   = CDZ(KS+1)
        cm(KE)   = CDZ(KE-1)
        fm(KS)   = 2.0_RP * ( CZ(KS+1) - FZ(KS) )
        fm(KE-1) = 2.0_RP * ( FZ(KE-1) - CZ(KE-1) )
      end if
      do kk = KS, KE
        g(kk) = ( w(kk) - w(kk-1) ) / cm(kk) ! at the level kk
      end do
      do kk = KS, KE-1
        l(kk) = ( g(kk+1) - g(kk) ) / fm(kk) ! at the face kk
      end do
      do kk = KS+1, KE-1
        d(kk) = ( l(kk) - l(kk-1) ) / CDZ(kk)
      end do
    end if
  end subroutine ndk_d3

  ! The symmetry of the numerical filter under a vertical flip of the column, and the vertical filter of MOMZ against
  ! its definition for every order (issue #3971; NDK_UNIFORM: on a uniform grid, which is asserted; NDK_STRETCH =
  ! 'SYMMETRIC': on a stretched grid symmetric under the flip, which is asserted, only the flip, issue #4019: before,
  ! the operators of the higher orders and the scaling of the fluxes at the faces were not symmetric on a stretched
  ! grid). The filter is applied directly as in check_ndk
  ! (ND_SFC_FACT = 1, ND_USE_RS, REF_dens uniform) with the order lap on the state A of check_ndk and on its flip A'
  ! (whole arrays, with the halos: DENS, MOMX, MOMY and RHOT of the level k at k' = M - k, M = KS + KE, and MOMZ of the
  ! face k at k' = M - 1 - k with the sign changed). The relations, within FLIP_TOL (FLIP_TOL_S on the stretched grid)
  ! epsilon times the largest value
  ! (for the increments, the largest value of the state plus dt / DZ times the largest flux):
  ! - the mass flux in z, mf'(M-1-k) = - mf(k), and the increment of DENS, dD'(M-k) = dD(k) (the positive control:
  !   KO = 0, symmetric before issue #3971 too);
  ! - the flux of MOMZ in z (of the level m+1, stored at m), mom'(M-2-m) = mom(m); its fluxes in x and y and the
  !   increment of MOMZ, x'(M-1-k) = - x(k);
  ! - the fluxes in z of RHOT, MOMX and MOMY, x'(M-1-k) = - x(k) (issue #4019).
  ! On the uniform grid with KMAX >= 3, the flux of MOMZ in z at the levels KS+1 to KE-1 against its definition: the
  ! coefficient of the filter - (-1)^(lap+1) ND_COEF / (2^(2 lap) dt) times DZ DENS(k) times the difference of order 2
  ! lap - 1 of w in units of DZ (ndk_dw), w extended by the mirror about its first and last levels, within FLIP_TOL
  ! epsilon times the scale |coefficient| DZ max(DENS) 2^(2 lap - 1) max|w|. The control, the boundary rows and halos
  ! before issue #3971 (w(KE) = 0 at the top, the halos of calc_diff4 of KO = 0), must differ by more than 1E3 times it,
  ! except for lap = 1, whose flux does not read the boundary values. The checksums of the fluxes and of the state that
  ! issue #3971 does not change are written in the log (ndk_cksums): a manual diagnostic for comparing two builds, not
  ! asserted.
  subroutine check_ndk_flip(lap)
    integer, intent(in) :: lap
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: FLIP_TOL = 64.0_RP
    real(RP), parameter :: FLIP_TOL_S = 256.0_RP ! the flip on the stretched grid (measured 52 epsilon in double, 88 in
                                                 ! single precision: the mass flux at the order 6)
    real(RP) :: ft
    real(RP), allocatable :: sa(:,:,:,:), sf(:,:,:,:), s(:,:,:,:), inc(:,:,:,:), incf(:,:,:,:)
    real(RP), allocatable :: mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP), allocatable :: mff(:,:,:,:), tff(:,:,:,:), momf(:,:,:,:,:)
    real(RP) :: col(KA), dn(KA), dold(KA)
    real(RP) :: dz, dtf, cf, ex, v(9), sc(9), tol(8)
    logical :: unif, sym
    integer :: mm, kk, ii, jj, nn
    character(len=64) :: label

    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    ! the grid is uniform, also the spacings next to the boundaries that the coefficients of the filter read, or
    ! (NDK_STRETCH = 'SYMMETRIC') stretched and symmetric under the flip; dz: the smallest spacing
    dz = CDZ(KS)
    unif = maxval(abs(CDZ(KS-1:KE+1) - dz)) <= 1.0E3_RP * epsilon(dz) * dz &
           .and. maxval(abs(FDZ(KS-1:KE) - dz)) <= 1.0E3_RP * epsilon(dz) * dz
    dz = minval(CDZ(KS:KE))
    sym = maxval(abs(CDZ(KS:KE) - CDZ(KE:KS:-1))) <= 1.0E3_RP * epsilon(dz) * dz &
          .and. maxval(abs(FDZ(KS:KE-1) - FDZ(KE-1:KS:-1))) <= 1.0E3_RP * epsilon(dz) * dz
    if ( test_ndk_stretch == 'SYMMETRIC' ) then
      call AssertEqual('filter flip: stretched grid symmetric under the flip'//trim(label), .true., sym .and. .not. unif)
    else
      call AssertEqual('filter flip: uniform grid'//trim(label), .true., unif)
    end if

    allocate(sa(KA,IA,JA,5), sf(KA,IA,JA,5), s(KA,IA,JA,5), inc(KA,IA,JA,5), incf(KA,IA,JA,5))
    allocate(mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(mff(KA,IA,JA,3), tff(KA,IA,JA,3), momf(KA,IA,JA,3,3))
    dtf = real(small_dt, RP)
    call initialize(.false.) ! ref_dens = 1.25 (uniform), ref_pott = 240
    call ndk_state(1.0_RP, sa)
    ! the flip of A (KS + KE - 1 = KA: all the levels of the arrays)
    do kk = 1, KA
      do nn = 1, 5
        if ( nn == 2 ) cycle
        sf(kk,:,:,nn) = sa(KS+KE-kk,:,:,nn)
      end do
      if ( KS+KE-1-kk >= 1 ) then
        sf(kk,:,:,2) = - sa(KS+KE-1-kk,:,:,2)
      else
        sf(kk,:,:,2) = 0.0_RP
      end if
    end do

    s = sa
    call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
    call ndk_finite(s, mf, tf, mom, 'flip A'//trim(label))
    inc = s - sa
    call ndk_cksums(lap, s, mf, tf, mom, label)
    s = sf
    call ndk_apply(lap, s, ref_dens, .true., mff, tff, momf)
    call ndk_finite(s, mff, tff, momf, 'flip A'''//trim(label))
    incf = s - sf

    ! v: the errors of 1: the mass flux in z, 2: the increment of DENS, 3: the flux of MOMZ in z, 4: its fluxes in x
    ! and y, 5: the increment of MOMZ, 8: the flux of RHOT in z, 9: the fluxes of MOMX and MOMY in z; sc: the largest
    ! values of 1: the mass flux in z, 2: the flux of MOMZ in z, 3: its fluxes in x and y, 4: DENS, 5: MOMZ, 7: the
    ! flux of RHOT in z, 8: the fluxes of MOMX and MOMY in z
    v(:) = 0.0_RP
    sc(:) = 0.0_RP
    do jj = JS, JE
    do ii = IS, IE
      do kk = KS-1, KE
        v(1) = max(v(1), abs(mff(KS+KE-1-kk,ii,jj,ZDIR) + mf(kk,ii,jj,ZDIR)))
        sc(1) = max(sc(1), abs(mf(kk,ii,jj,ZDIR)))
        v(8) = max(v(8), abs(tff(KS+KE-1-kk,ii,jj,ZDIR) + tf(kk,ii,jj,ZDIR)))
        sc(7) = max(sc(7), abs(tf(kk,ii,jj,ZDIR)))
        do nn = XDIR, YDIR
          v(9) = max(v(9), abs(momf(KS+KE-1-kk,ii,jj,ZDIR,nn) + mom(kk,ii,jj,ZDIR,nn)))
          sc(8) = max(sc(8), abs(mom(kk,ii,jj,ZDIR,nn)))
        end do
      end do
      do kk = KS, KE
        v(2) = max(v(2), abs(incf(KS+KE-kk,ii,jj,1) - inc(kk,ii,jj,1)))
        sc(4) = max(sc(4), abs(sa(kk,ii,jj,1)))
      end do
      do kk = KS, KE-1
        v(5) = max(v(5), abs(incf(KS+KE-1-kk,ii,jj,2) + inc(kk,ii,jj,2)))
        sc(5) = max(sc(5), abs(sa(kk,ii,jj,2)))
      end do
    end do
    end do
    do jj = 1, JA
    do ii = 1, IA
      do mm = KS-1, KE-1
        v(3) = max(v(3), abs(momf(KS+KE-2-mm,ii,jj,ZDIR,ZDIR) - mom(mm,ii,jj,ZDIR,ZDIR)))
        sc(2) = max(sc(2), abs(mom(mm,ii,jj,ZDIR,ZDIR)))
      end do
      do nn = XDIR, YDIR
      do kk = KS-1, KE
        v(4) = max(v(4), abs(momf(KS+KE-1-kk,ii,jj,nn,ZDIR) + mom(kk,ii,jj,nn,ZDIR)))
        sc(3) = max(sc(3), abs(mom(kk,ii,jj,nn,ZDIR)))
      end do
      end do
    end do
    end do
    call gmax(v)
    call gmax(sc)
    ft = FLIP_TOL
    if ( .not. unif ) ft = FLIP_TOL_S
    tol(1) = ft * epsilon(1.0_RP) * sc(1)
    tol(2) = ft * epsilon(1.0_RP) * ( sc(4) + dtf / dz * sc(1) )
    tol(3) = ft * epsilon(1.0_RP) * sc(2)
    tol(4) = ft * epsilon(1.0_RP) * sc(3)
    tol(5) = ft * epsilon(1.0_RP) * ( sc(5) + dtf / dz * max(sc(2), sc(3)) )
    tol(7) = ft * epsilon(1.0_RP) * sc(7)
    tol(8) = ft * epsilon(1.0_RP) * sc(8)
    LOG_INFO("check_ndk_flip",*) 'flip'//trim(label)//': error / tolerance of the mass flux in z, the increment of DENS: ', &
                                 ndk_ratio(v(1), tol(1)), ndk_ratio(v(2), tol(2))
    LOG_INFO("check_ndk_flip",*) 'flip'//trim(label)//': error / tolerance of the flux of MOMZ in z, in x and y, ', &
                                 'the increment of MOMZ: ', &
                                 ndk_ratio(v(3), tol(3)), ndk_ratio(v(4), tol(4)), ndk_ratio(v(5), tol(5))
    call AssertEqual('filter flip: the mass flux in z'//trim(label), .true., v(1) <= tol(1))
    call AssertEqual('filter flip: the increment of DENS'//trim(label), .true., v(2) <= tol(2))
    call AssertEqual('filter flip: the flux of MOMZ in z'//trim(label), .true., v(3) <= tol(3))
    call AssertEqual('filter flip: the fluxes of MOMZ in x and y'//trim(label), .true., v(4) <= tol(4))
    call AssertEqual('filter flip: the increment of MOMZ'//trim(label), .true., v(5) <= tol(5))
    LOG_INFO("check_ndk_flip",*) 'flip'//trim(label)//': error / tolerance of the fluxes in z of RHOT, of MOMX and ', &
                                 'MOMY: ', ndk_ratio(v(8), tol(7)), ndk_ratio(v(9), tol(8))
    call AssertEqual('filter flip: the flux of RHOT in z'//trim(label), .true., v(8) <= tol(7))
    call AssertEqual('filter flip: the fluxes of MOMX and MOMY in z'//trim(label), .true., v(9) <= tol(8))

    if ( KMAX >= 3 .and. unif ) then
      ! the flux of MOMZ in z against its definition (v(6)) and the control (v(7)); sc(6): max|w|
      cf = - real( (-1)**mod(lap+1,2), RP ) * ndk_coef / ( 2.0_RP**(2*lap) * dtf )
      v(6:7) = 0.0_RP
      sc(6) = 0.0_RP
      do jj = JS, JE
      do ii = IS, IE
        col(:) = 0.0_RP
        do kk = KS, KE-1
          col(kk) = 2.0_RP * sa(kk,ii,jj,2) / ( sa(kk+1,ii,jj,1) + sa(kk,ii,jj,1) )
        end do
        call ndk_dw(lap, col, .false., dn)
        call ndk_dw(lap, col, .true., dold)
        do kk = KS+1, KE-1
          ex = cf * dz * sa(kk,ii,jj,1) * dn(kk)
          v(6) = max(v(6), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - ex))
          v(7) = max(v(7), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - cf * dz * sa(kk,ii,jj,1) * dold(kk)))
        end do
        sc(6) = max(sc(6), maxval(abs(col(KS:KE-1))))
      end do
      end do
      call gmax(v)
      call gmax(sc)
      tol(6) = FLIP_TOL * epsilon(1.0_RP) * abs(cf) * dz * sc(4) * 2.0_RP**(2*lap-1) * sc(6)
      LOG_INFO("check_ndk_flip",*) 'MOMZ in z'//trim(label)//': error / tolerance, control / tolerance: ', &
                                   ndk_ratio(v(6), tol(6)), ndk_ratio(v(7), tol(6))
      call AssertEqual('filter: MOMZ in z against its definition'//trim(label), .true., v(6) <= tol(6))
      if ( lap /= 1 ) &
        call AssertEqual('filter: MOMZ in z, control'//trim(label), .true., v(7) > 1.0E3_RP * tol(6))
    end if

    deallocate(sa, sf, s, inc, incf, mf, tf, mom, mff, tff, momf)
  end subroutine check_ndk_flip

  ! a / b, zero if b is zero (then a is zero too in the checks that call it)
  function ndk_ratio(a, b) result(r)
    real(RP), intent(in) :: a, b
    real(RP) :: r
    r = a / max(b, tiny(b))
  end function ndk_ratio

  ! The difference of order 2 lap - 1 of w (given at the faces KS to KE-1, KMAX >= 3) at the levels KS+1 to KE-1 of a
  ! uniform grid, in units of DZ: old = .false.: the binomial stencil on w extended by the mirror about its first and
  ! last levels (period 2 (KE - KS - 1)); old = .true. (the control): the boundary rows and the halos of calc_diff1 (odd
  ! lap) or calc_diff3 (even lap) and of the iterations of calc_diff4 before issue #3971 (w(KE) = 0 at the top)
  subroutine ndk_dw(lap, w, old, d)
    integer, intent(in) :: lap
    real(RP), intent(in) :: w(KA)
    logical, intent(in) :: old
    real(RP), intent(out) :: d(KA)
    real(RP) :: dd(KS-2:KE+2), e(KS-2:KE+2), b
    integer :: np, jj, kk, r, it, niter
    d(:) = 0.0_RP
    if ( .not. old ) then
      np = 2 * ( KE - KS - 1 )
      do kk = KS+1, KE-1
        b = 1.0_RP ! the binomial coefficient of 2 lap - 1 and jj
        do jj = 0, 2*lap-1
          r = modulo( kk + lap - 1 - jj - KS, np )
          if ( r > KE - KS - 1 ) r = np - r
          d(kk) = d(kk) + real( (-1)**jj, RP ) * b * w(KS+r)
          b = b * real( 2*lap-1-jj, RP ) / real( jj+1, RP )
        end do
      end do
    else
      dd(:) = 0.0_RP
      if ( mod(lap,2) == 0 ) then
        do kk = KS+2, KE-2
          dd(kk) = w(kk+1) - 3.0_RP * w(kk) + 3.0_RP * w(kk-1) - w(kk-2)
        end do
        if ( KE - KS >= 3 ) then
          dd(KS+1) = w(KS+2) - 3.0_RP * w(KS+1) + 3.0_RP * w(KS) - w(KS+1)
          dd(KE-1) = - 3.0_RP * w(KE-1) + 3.0_RP * w(KE-2) - w(KE-3)
        else
          dd(KS+1) = - 3.0_RP * w(KS+1) + 3.0_RP * w(KS) - w(KS+1)
        end if
        dd(KE  ) = 4.0_RP * w(KE-1) - w(KE-2)
        dd(KE+1) = - dd(KE  )
        dd(KE+2) = - dd(KE-1)
        dd(KS  ) = - dd(KS+1)
        dd(KS-1) = - dd(KS+2)
        dd(KS-2) = - dd(KS+3)
        niter = lap / 2 - 1
      else
        do kk = KS+1, KE-1
          dd(kk) = w(kk) - w(kk-1)
        end do
        dd(KS  ) = w(KS) - w(KS+1)
        dd(KE  ) = - w(KE-1)
        dd(KE+1) = - dd(KE  )
        dd(KE+2) = - dd(KE-1)
        dd(KS-1) = - dd(KS+2)
        dd(KS-2) = - dd(KS+3)
        niter = lap / 2
      end if
      do it = 1, niter
        e(:) = 0.0_RP
        do kk = KS, KE-1
          e(kk) = dd(kk+2) - 4.0_RP * dd(kk+1) + 6.0_RP * dd(kk) - 4.0_RP * dd(kk-1) + dd(kk-2)
        end do
        e(KS-1) = - e(KS  )
        e(KE  ) = - e(KE-1)
        e(KS-2) = - e(KS+1)
        e(KE+1) = - e(KE-2)
        dd(:) = e(:)
      end do
      d(KS+1:KE-1) = dd(KS+1:KE-1)
    end if
  end subroutine ndk_dw

  ! The checksums of the result of check_ndk_flip on A that issue #3971 does not change, written in the log: the
  ! fluxes of DENS and RHOT, the fluxes of MOMX and MOMY, the fluxes of MOMZ in x and y, the flux of MOMZ in z of the
  ! levels whose stencil does not reach the boundary rows that changed (lap = 1: all; 2: KS+1 to KE-2; 3: to KE-3;
  ! 4: to KE-4; 6: KS+3 to KE-6; stored at the level - 1), and the state of DENS, MOMX, MOMY and RHOT
  subroutine ndk_cksums(lap, st, mf, tf, mom, label)
    integer, intent(in) :: lap
    real(RP), intent(in) :: st(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3)
    character(len=*), intent(in) :: label
    integer :: mlo, mhi, nn
    call ndk_cksum('mass flux in z'//trim(label), pack(mf(KS-1:KE,IS:IE,JS:JE,ZDIR), .true.))
    call ndk_cksum('mass flux in y'//trim(label), pack(mf(KS:KE,IS:IE,JS-1:JE,YDIR), .true.))
    call ndk_cksum('flux of RHOT in z'//trim(label), pack(tf(KS-1:KE,IS:IE,JS:JE,ZDIR), .true.))
    call ndk_cksum('flux of RHOT in y'//trim(label), pack(tf(KS:KE,IS:IE,JS-1:JE,YDIR), .true.))
    if ( .not. PRC_TwoD ) then
      call ndk_cksum('mass flux in x'//trim(label), pack(mf(KS:KE,IS-1:IE,JS:JE,XDIR), .true.))
      call ndk_cksum('flux of RHOT in x'//trim(label), pack(tf(KS:KE,IS-1:IE,JS:JE,XDIR), .true.))
    end if
    call ndk_cksum('fluxes of MOMX'//trim(label), pack(mom(:,:,:,:,XDIR), .true.))
    call ndk_cksum('fluxes of MOMY'//trim(label), pack(mom(:,:,:,:,YDIR), .true.))
    call ndk_cksum('fluxes of MOMZ in x and y'//trim(label), pack(mom(:,:,:,XDIR:YDIR,ZDIR), .true.))
    mlo = KS - 1
    select case ( lap )
    case ( 1 )
      mhi = KE - 1
    case ( 2 )
      mhi = KE - 3
    case ( 3 )
      mhi = KE - 4
    case ( 4 )
      mhi = KE - 5
    case default
      mlo = KS + 2
      mhi = KE - 7
    end select
    if ( mhi >= mlo ) &
      call ndk_cksum('flux of MOMZ in z (not changed)'//trim(label), pack(mom(mlo:mhi,:,:,ZDIR,ZDIR), .true.))
    do nn = 1, 5
      if ( nn == 2 ) cycle
      call ndk_cksum('state '//trim(ndk_names(nn))//trim(label), pack(st(KS:KE,IS:IE,JS:JE,nn), .true.))
    end do
  end subroutine ndk_cksums

  ! A checksum of the bits of the values (in double precision) over the processes, written in the log: the xor of
  ! the rotated bits in each process, whose four 16-bit parts are summed over the processes modulo 2^16 (exactly,
  ! in double precision: the MPI buffers are real)
  subroutine ndk_cksum(name, a)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    use, intrinsic :: iso_fortran_env, only: int64
    character(len=*), intent(in) :: name
    real(RP), intent(in) :: a(:)
    integer(int64) :: h, hg
    real(DP) :: sbuf(4), rbuf(4)
    integer :: n, ierr
    h = 0_int64
    do n = 1, size(a)
      h = ieor( h, ishftc( transfer( real(a(n),DP), 0_int64 ), mod( n + 17 * PRC_myrank, 63 ) + 1 ) )
    end do
    do n = 1, 4
      sbuf(n) = real( ibits( h, 16*(n-1), 16 ), DP )
    end do
    call MPI_Allreduce(sbuf, rbuf, 4, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    hg = 0_int64
    do n = 1, 4
      hg = ior( hg, ishft( mod( nint( rbuf(n), int64 ), 65536_int64 ), 16*(n-1) ) )
    end do
    LOG_INFO("ndk_cksum",'(1x,a,1x,z16.16)') 'checksum of '//trim(name)//':', hg
  end subroutine ndk_cksum

  ! The vertical filter of the variables at the full levels, DENS, RHOT, MOMX and MOMY, of the order lap on the grid
  ! of the job (issue #4019; KMAX >= 3; also stretched), applied directly as in check_ndk_damp (ND_COEF = 0.1,
  ! ND_SFC_FACT = 1, ND_USE_RS, REF_dens uniform) to the states with one variable one at one level of KS to KE and
  ! zero elsewhere (uniform in the horizontal): DENS - REF_dens (the others uniform), and in another state the
  ! potential temperature - REF_pott, u and v (DENS = REF_dens), so that each variable changes by A_v x (A_v: the
  ! matrix of its step, its columns from these states):
  ! - the fluxes in z at the faces KS to KE-1 (the mass flux, the flux of RHOT, the fluxes of MOMX and MOMY in z)
  !   against their definition (ndk_zdef: the derivative of order 2 lap - 1 by nested differences of the variable
  !   mirrored about its first and last levels on the grid mirrored about them, its cells KS and KE 2 (FZ(KS) - CZ(KS))
  !   and 2 (CZ(KE) - FZ(KE-1)) thick, issue #4049), the coefficient - (-1)^(lap+1)
  !   ND_COEF / (2^(2 lap) dt) times FDZ(k)^(2 lap) (the spacing at the face k) times DENS, within DAMP_TOL epsilon
  !   times the largest flux of the variable. The controls on the stretched grids: the fourth derivatives of the
  !   operator of the other grid (the coefficients CNZ4(:,:,1) before issue #4019; lap >= 3) and the scaling with
  !   CDZ(k)^(2 lap) (before issue #4019; every order) must differ by more than 1E3 times the tolerance;
  ! - no growing mode: the largest real part of the eigenvalues of each A_v at most EIG_TOL epsilon(DP) times their
  !   largest modulus times the magnitude of the state relative to the unit change (smag, below) (double precision only,
  !   as in check_ndk_damp). The control: the matrix of the step of DENS with the fluxes before issue #4019 (the
  !   operator of the other grid, the scaling with CDZ) must have a larger real part than 1E3 times the tolerance for
  !   the orders of NDK_AMP_CONTROL_F;
  ! - stability of the step: the eigenvalues of I + A_v in the unit disk within STAB_TOL epsilon times the magnitude
  !   of the state relative to the unit change (the rounding of the columns of A_v). The control: the step I + 50 A_v
  !   (ND_COEF = 5) must leave it by more than 1E3 times DAMP_TOL epsilon (1 + the largest modulus of A_v), the
  !   tolerance of check_ndk_damp (the tolerance above, scaled with the state, exceeds 1 in single precision);
  ! - the largest modulus of the eigenvalues per unit coefficient eig_c of ATMOS_DYN_fvm_numfilter_eigmax_z (issue
  !   #4018; ndk_eig_check, with the tolerance of the stability above): against that of each A_v divided by ND_COEF,
  !   and the step stable if and only if ND_COEF eig_c < 2.
  subroutine check_ndk_full(lap, eig_ref)
    integer, intent(in) :: lap
    real(RP), intent(in) :: eig_ref ! NDK_EIG_C of the order (0: not checked)
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: DAMP_TOL = 64.0_RP
    real(DP), parameter :: EIG_TOL = 1.0E4_DP
    real(DP), parameter :: STAB_TOL = 1024.0_DP ! the rounding of the gravest modes (measured 83 epsilon: k40s, order 6)
    character(len=4), parameter :: vn(4) = [ 'DENS', 'RHOT', 'MOMX', 'MOMY' ]
    real(RP), allocatable :: s(:,:,:,:), s0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP), allocatable :: amat(:,:,:), cmat(:,:)
    real(DP), allocatable :: ad(:,:)
    real(RP) :: col(KA), dn(KA), dc(KA), flx(KA), fc(KA)
    real(RP) :: dtf, cf, rd, v(4,4), tol(4), sw, sc
    real(DP) :: maxre(4), rad(4), maxre_c, rad_c, tol_e, rad_s(4), rad_x(4), tol_s, tol_c, dummy, smag(4)
    real(RP) :: eig_c, eig_w
    logical :: ok, ok_all, ctl
    integer :: n, mm, kk, ii, jj, iv, irun
    character(len=64) :: label

    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    n = KE - KS + 1
    call ATMOS_DYN_fvm_numfilter_eigmax_z( KA, KS, KE, CDZ, FDZ, CZ, FZ, lap, eig_c, eig_w )
    allocate(s(KA,IA,JA,5), s0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(amat(n,n,4), cmat(n,n), ad(n,n))
    dtf = real(small_dt, RP)
    cf = - real( (-1)**mod(lap+1,2), RP ) * ndk_coef / ( 2.0_RP**(2*lap) * dtf )
    call initialize(.false.) ! ref_dens = 1.25 (uniform), ref_pott = 240
    rd = ref_dens(KS,IS,JS)

    ! v(:,iv): 1: the error of the flux of the variable iv, 2: its control of the operator, 3: its control of the
    ! scaling, 4: its largest flux
    v(:,:) = 0.0_RP
    cmat(:,:) = 0.0_RP
    do irun = 1, 2
    do mm = 1, n
      s0(:,:,:,1) = ref_dens(:,:,:)
      s0(:,:,:,2) = 0.0_RP
      s0(:,:,:,3) = 50.0_RP * ref_dens(:,:,:)
      s0(:,:,:,4) = -20.0_RP * ref_dens(:,:,:)
      s0(:,:,:,5) = ref_pott(:,:,:) * ref_dens(:,:,:)
      if ( irun == 1 ) then
        s0(KS+mm-1,:,:,1) = ref_dens(KS+mm-1,:,:) + 1.0_RP
        s0(:,:,:,5) = ref_pott(:,:,:) * s0(:,:,:,1)
      else
        s0(KS+mm-1,:,:,3) = ( 50.0_RP + 1.0_RP ) * rd
        s0(KS+mm-1,:,:,4) = ( -20.0_RP + 1.0_RP ) * rd
        s0(KS+mm-1,:,:,5) = ( ref_pott(KS+mm-1,:,:) + 1.0_RP ) * rd
      end if
      s = s0
      call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'full'//trim(label))
      if ( irun == 1 ) then
        amat(:,mm,1) = s(KS:KE,IS,JS,1) - s0(KS:KE,IS,JS,1)
      else
        amat(:,mm,2) = ( s(KS:KE,IS,JS,5) - s0(KS:KE,IS,JS,5) ) / rd
        amat(:,mm,3) = ( s(KS:KE,IS,JS,3) - s0(KS:KE,IS,JS,3) ) / rd
        amat(:,mm,4) = ( s(KS:KE,IS,JS,4) - s0(KS:KE,IS,JS,4) ) / rd
      end if
      do jj = JS, JE
      do ii = IS, IE
        do iv = 1, 4
          if ( ( irun == 1 ) .neqv. ( iv == 1 ) ) cycle
          ! the input of the filter, as the kernel computes it
          col(:) = 0.0_RP
          do kk = KS, KE
            select case ( iv )
            case ( 1 )
              col(kk) = s0(kk,ii,jj,1) - ref_dens(kk,ii,jj)
            case ( 2 )
              col(kk) = s0(kk,ii,jj,5) / s0(kk,ii,jj,1) - ref_pott(kk,ii,jj)
            case ( 3 )
              col(kk) = 2.0_RP * s0(kk,ii,jj,3) / ( s0(kk,ii+1,jj,1) + s0(kk,ii,jj,1) )
            case ( 4 )
              col(kk) = 2.0_RP * s0(kk,ii,jj,4) / ( s0(kk,ii,jj+1,1) + s0(kk,ii,jj,1) )
            end select
          end do
          call ndk_zdef(lap, col, .false., dn, sc)
          call ndk_zdef(lap, col, .true., dc, sc)
          flx(:) = 0.0_RP
          do kk = KS, KE-1
            select case ( iv )
            case ( 1 )
              flx(kk) = mf(kk,ii,jj,ZDIR)
              sw = 1.0_RP
            case ( 2 )
              flx(kk) = tf(kk,ii,jj,ZDIR)
              sw = rd
            case ( 3 )
              flx(kk) = mom(kk,ii,jj,ZDIR,XDIR)
              sw = rd
            case ( 4 )
              flx(kk) = mom(kk,ii,jj,ZDIR,YDIR)
              sw = rd
            end select
            v(1,iv) = max(v(1,iv), abs(flx(kk) - cf * ( FDZ(kk) / sc )**(2*lap) * sc * sw * dn(kk)))
            v(2,iv) = max(v(2,iv), abs(flx(kk) - cf * ( FDZ(kk) / sc )**(2*lap) * sc * sw * dc(kk)))
            v(3,iv) = max(v(3,iv), abs(flx(kk) - cf * ( CDZ(kk) / sc )**(2*lap) * sc * sw * dn(kk)))
            v(4,iv) = max(v(4,iv), abs(flx(kk)))
          end do
          ! the step of DENS with the fluxes before issue #4019 (the operator of the other grid, the scaling with CDZ;
          ! zero at the faces KS-1 and KE)
          if ( iv == 1 .and. ii == IS .and. jj == JS ) then
            fc(:) = 0.0_RP
            do kk = KS, KE-1
              fc(kk) = cf * ( CDZ(kk) / sc )**(2*lap) * sc * dc(kk)
            end do
            do kk = KS, KE
              cmat(kk-KS+1,mm) = - dtf * ( fc(kk) - fc(kk-1) ) / CDZ(kk)
            end do
          end if
        end do
      end do
      end do
    end do
    end do
    call gmax(v(1,:))
    call gmax(v(2,:))
    call gmax(v(3,:))
    call gmax(v(4,:))
    ctl = .not. test_ndk_uniform
    do iv = 1, 4
      tol(iv) = DAMP_TOL * epsilon(1.0_RP) * v(4,iv)
      LOG_INFO("check_ndk_full",*) vn(iv)//' in z'//trim(label)//': error / tolerance, controls (operator, ', &
                                   'scaling) / tolerance: ', ndk_ratio(v(1,iv), tol(iv)), ndk_ratio(v(2,iv), tol(iv)), &
                                   ndk_ratio(v(3,iv), tol(iv))
      call AssertEqual('filter full: '//vn(iv)//' in z against its definition'//trim(label), .true., v(1,iv) <= tol(iv))
      if ( ctl .and. lap >= 3 ) &
        call AssertEqual('filter full: '//vn(iv)//' in z, control of the operator'//trim(label), .true., &
                         v(2,iv) > 1.0E3_RP * tol(iv))
      if ( ctl ) &
        call AssertEqual('filter full: '//vn(iv)//' in z, control of the scaling'//trim(label), .true., &
                         v(3,iv) > 1.0E3_RP * tol(iv))
    end do

    ! the eigenvalues of A_v, of the control, of I + A_v and of I + 50 A_v; the rounding of the columns of A_v is that
    ! of the state (DENS, RHOT, MOMX, MOMY) relative to the unit change: smag
    smag(1) = real( maxval(ref_dens(KS:KE,IS,JS)) + 1.0_RP, DP )
    smag(2) = real( maxval(ref_pott(KS:KE,IS,JS)) + 1.0_RP, DP )
    smag(3) = 51.0_DP
    smag(4) = 21.0_DP
    ok_all = .true.
    do iv = 1, 4
      ad(:,:) = real(amat(:,:,iv), DP)
      call ndk_eig(n, ad, maxre(iv), rad(iv), ok)
      ok_all = ok_all .and. ok
      ad(:,:) = real(amat(:,:,iv), DP)
      do kk = 1, n
        ad(kk,kk) = ad(kk,kk) + 1.0_DP
      end do
      call ndk_eig(n, ad, dummy, rad_s(iv), ok)
      ok_all = ok_all .and. ok
      ad(:,:) = 50.0_DP * real(amat(:,:,iv), DP)
      do kk = 1, n
        ad(kk,kk) = ad(kk,kk) + 1.0_DP
      end do
      call ndk_eig(n, ad, dummy, rad_x(iv), ok)
      ok_all = ok_all .and. ok
    end do
    ad(:,:) = real(cmat(:,:), DP)
    call ndk_eig(n, ad, maxre_c, rad_c, ok)
    ok_all = ok_all .and. ok
    call AssertEqual('filter full: eigenvalues converged'//trim(label), .true., ok_all)
    do iv = 1, 4
      tol_e = EIG_TOL * epsilon(1.0_DP) * rad(iv) * smag(iv)
      tol_s = STAB_TOL * real(epsilon(1.0_RP), DP) * ( 1.0_DP + rad(iv) ) * smag(iv)
      tol_c = real(DAMP_TOL, DP) * real(epsilon(1.0_RP), DP) * ( 1.0_DP + rad(iv) )
      LOG_INFO("check_ndk_full",*) vn(iv)//trim(label)//': largest real part / tolerance, largest modulus, ', &
                                   '(largest modulus of I + A - 1) / tolerance, of I + 50 A / tolerance of the control: ', &
                                   maxre(iv) / max(tol_e, tiny(tol_e)), rad(iv), ( rad_s(iv) - 1.0_DP ) / tol_s, &
                                   ( rad_x(iv) - 1.0_DP ) / tol_c
      if ( RP == DP ) &
        call AssertEqual('filter full: no growing mode of '//vn(iv)//trim(label), .true., maxre(iv) <= tol_e)
      call AssertEqual('filter full: unstable step of the control (ND_COEF x 50) of '//vn(iv)//trim(label), .true., &
                       rad_x(iv) > 1.0_DP + 1.0E3_DP * tol_c)
      ! the largest modulus per unit coefficient of ATMOS_DYN_fvm_numfilter_eigmax_z (issue #4018), and the stability
      ! of the step with it (replaces the check that the step is stable)
      call ndk_eig_check('full: '//vn(iv)//trim(label), amat(:,:,iv), n, ndk_coef, eig_c, eig_ref, rad(iv), &
                         rad_s(iv), STAB_TOL * real(epsilon(1.0_RP), DP), smag(iv))
    end do
    tol_e = EIG_TOL * epsilon(1.0_DP) * rad(1) * smag(1)
    LOG_INFO("check_ndk_full",*) 'growing modes of the control of the operator'//trim(label)//': largest real part ', &
                                 '/ tolerance: ', maxre_c / max(tol_e, tiny(tol_e))
    if ( RP == DP .and. any( ndk_amp_ctl_f(:) == lap ) ) &
      call AssertEqual('filter full: growing mode of the control'//trim(label), .true., maxre_c > 1.0E3_DP * tol_e)

    deallocate(s, s0, mf, tf, mom, amat, cmat, ad)
  end subroutine check_ndk_full

  ! The derivative of order 2 lap - 1 in z of a variable at the full levels (given at KS to KE, KMAX >= 2) of the
  ! numerical filter, from its definition (issue #4019), at the faces KS to KE-1: nested differences of the variable
  ! mirrored about its first and last levels (period 2 (KMAX - 1)) on the grid mirrored about them, one stage at a
  ! time as the kernel (ndk_line_first, then ndk_line_d4), with the spacings divided by a power of two sc (so that
  ! the oracle is within the range of real(RP)): d is the derivative times sc^(2 lap - 1). The cells KS and KE of the
  ! mirrored grid lie between the faces next to the levels KS and KE and their images, 2 (FZ(KS) - CZ(KS)) and
  ! 2 (CZ(KE) - FZ(KE-1)) thick (issue #4049; before, CDZ(KS) and CDZ(KE), equal only with the centres at the
  ! midpoints). They are taken from the positions directly, not in the form of the kernel (CDZ plus twice the offset
  ! of the centre from the midpoint; the two differ by the rounding of the stored positions): do not copy the form of
  ! the kernel here. old = .true. (the control): the fourth derivatives of the operator of the other grid
  subroutine ndk_zdef(lap, cl, old, d, sc)
    integer, intent(in) :: lap
    real(RP), intent(in) :: cl(KA)
    logical, intent(in) :: old
    real(RP), intent(out) :: d(KA)
    real(RP), intent(out) :: sc
    integer, parameter :: NX = 16
    real(RP) :: p(KS-NX:KE+NX), a(KS-NX:KE+NX), b(KS-NX:KE+NX), c(KS-NX:KE+NX), f(KS-NX:KE+NX)
    integer :: nf, kk, r, it, niter
    nf = KE - KS ! the faces KS to KE-1
    sc = ndk_pow2(maxval(CDZ(KS:KE)))
    do kk = KS-NX, KE+NX
      ! the centres: even about the levels KS and KE
      r = modulo( kk - KS, 2*nf )
      if ( r > nf ) r = 2*nf - r
      p(kk) = cl(KS+r)
      if ( r == 0 ) then
        c(kk) = 2.0_RP * ( FZ(KS) - CZ(KS) ) / sc
      else if ( r == nf ) then
        c(kk) = 2.0_RP * ( CZ(KE) - FZ(KE-1) ) / sc
      else
        c(kk) = CDZ(KS+r) / sc
      end if
      ! the faces kk (between the levels kk and kk+1)
      r = modulo( kk - KS, 2*nf )
      if ( r >= nf ) r = 2*nf - 1 - r
      f(kk) = FDZ(KS+r) / sc
    end do
    niter = ( lap - 1 ) / 2
    if ( mod(lap,2) == 0 ) niter = lap / 2 - 1
    a(:) = 0.0_RP
    call ndk_line_first(lap, 0, KS-NX, KE+NX, p, c, f, KS, KE-1, a)
    do it = 1, niter
      call ndk_zodd(KS-NX, KE+NX, nf, a)
      b(:) = 0.0_RP
      call ndk_line_d4(0, old, KS-NX, KE+NX, a, c, f, KS, KE-1, b)
      a(:) = b(:)
    end do
    d(:) = 0.0_RP
    d(KS:KE-1) = a(KS:KE-1)
  end subroutine ndk_zdef

  ! ndk_zdef: the data at the faces lo:hi (index k: between the levels k and k+1) odd about the levels KS and KE
  subroutine ndk_zodd(lo, hi, nf, e)
    integer, intent(in) :: lo, hi, nf
    real(RP), intent(inout) :: e(lo:hi)
    real(RP) :: e0(KS:KE-1)
    integer :: kk, r
    e0(:) = e(KS:KE-1)
    do kk = lo, hi
      r = modulo( kk - KS, 2*nf )
      if ( r < nf ) then
        e(kk) = e0(KS+r)
      else
        e(kk) = - e0(KS+2*nf-1-r)
      end if
    end do
  end subroutine ndk_zodd

  ! The power of two nearest above x / 2 (a reference length of the oracles)
  function ndk_pow2(x) result(r)
    real(RP), intent(in) :: x
    real(RP) :: r
    r = 2.0_RP**( exponent(x) - 1 )
  end function ndk_pow2

  ! The first stage of the derivative of order 2 lap - 1 of the numerical filter from its definition (issue #4019),
  ! on a line lo:hi with the spacings c(i) (the cell of the centre i) and f(i) (between the centres i and i+1), at
  ! the points p0:p1: io = 0: the data at the centres, the first (odd lap) or the third derivative at the faces i+1/2
  ! (index i); io = 1: the data at the faces i+1/2 (index i), the derivatives at the centres
  subroutine ndk_line_first(lap, io, lo, hi, p, c, f, p0, p1, d)
    integer, intent(in) :: lap, io, lo, hi, p0, p1
    real(RP), intent(in) :: p(lo:hi), c(lo:hi), f(lo:hi)
    real(RP), intent(inout) :: d(lo:hi)
    real(RP) :: g(3), l(2)
    integer :: i, m
    do i = p0, p1
      if ( io == 0 ) then
        if ( mod(lap,2) == 1 ) then
          d(i) = ( p(i+1) - p(i) ) / f(i)
        else
          do m = 1, 3 ! the faces i-1, i, i+1
            g(m) = ( p(i+m-1) - p(i+m-2) ) / f(i+m-2)
          end do
          do m = 1, 2 ! the centres i, i+1
            l(m) = ( g(m+1) - g(m) ) / c(i+m-1)
          end do
          d(i) = ( l(2) - l(1) ) / f(i)
        end if
      else
        if ( mod(lap,2) == 1 ) then
          d(i) = ( p(i) - p(i-1) ) / c(i)
        else
          do m = 1, 3 ! the centres i-1, i, i+1
            g(m) = ( p(i+m-2) - p(i+m-3) ) / c(i+m-2)
          end do
          do m = 1, 2 ! the faces i-1, i
            l(m) = ( g(m+1) - g(m) ) / f(i+m-2)
          end do
          d(i) = ( l(2) - l(1) ) / c(i)
        end if
      end if
    end do
  end subroutine ndk_line_first

  ! One fourth derivative of the numerical filter from its definition (issue #4019), on a line as ndk_line_first,
  ! at the points p0:p1: io = 0: the data at the faces, the derivative at the faces; io = 1: the data at the centres,
  ! the derivative at the centres. old = .true. (the control): the operator of the other offset (that of the data
  ! at the centres for io = 0), as the coefficients before issue #4019
  subroutine ndk_line_d4(io, old, lo, hi, e, c, f, p0, p1, d)
    integer, intent(in) :: io, lo, hi, p0, p1
    logical, intent(in) :: old
    real(RP), intent(in) :: e(lo:hi), c(lo:hi), f(lo:hi)
    real(RP), intent(inout) :: d(lo:hi)
    real(RP) :: h1(4), h2(3), h3(2)
    integer :: i, m, jo
    jo = io
    if ( old ) jo = 1 - io
    do i = p0, p1
      if ( jo == 0 ) then
        do m = 1, 4 ! the centres i-1 to i+2
          h1(m) = ( e(i+m-2) - e(i+m-3) ) / c(i+m-2)
        end do
        do m = 1, 3 ! the faces i-1 to i+1
          h2(m) = ( h1(m+1) - h1(m) ) / f(i+m-2)
        end do
        do m = 1, 2 ! the centres i, i+1
          h3(m) = ( h2(m+1) - h2(m) ) / c(i+m-1)
        end do
        d(i) = ( h3(2) - h3(1) ) / f(i)
      else
        do m = 1, 4 ! the faces i-2 to i+1
          h1(m) = ( e(i+m-2) - e(i+m-3) ) / f(i+m-3)
        end do
        do m = 1, 3 ! the centres i-1 to i+1
          h2(m) = ( h1(m+1) - h1(m) ) / c(i+m-2)
        end do
        do m = 1, 2 ! the faces i-1, i
          h3(m) = ( h2(m+1) - h2(m) ) / f(i+m-2)
        end do
        d(i) = ( h3(2) - h3(1) ) / c(i)
      end if
    end do
  end subroutine ndk_line_d4

  ! The horizontal filter on the buffers of the generator (issue #4019; NDK_BUFFER_N, NDK_BUFFFACT: cells of 500 m
  ! and buffers growing by NDK_BUFFFACT on both sides, in x and y), of the order lap, applied directly as in
  ! check_ndk (ND_COEF = 0.1, ND_SFC_FACT = 1, ND_USE_RS, REF_dens uniform) to two states, the noise of ndk_hstate
  ! in DENS (the others uniform), and in the potential temperature, w, u and v (DENS = REF_dens):
  ! - the fluxes in x and y of DENS, RHOT, MOMZ, MOMX and MOMY on all the inner points (with the faces next to the
  !   lateral boundaries, except those where the mass flux of a non-periodic domain is zero) against their
  !   definition (ndk_hdef: nested differences of the input of the kernel with the spacings of the generator, one
  !   stage at a time, the halos of each stage exchanged as the kernel exchanges them, so that next to a lateral
  !   boundary the definition has the copied halos), the coefficient - (-1)^(lap+1) ND_COEF / (2^(2 lap) dt) times
  !   the spacing at the position of the flux to the power 2 lap (FDX at the faces, CDX at the centres: MOMX in x and
  !   MOMY in y) times DENS, within DAMP_TOL epsilon times the largest flux of the variable and the direction. The
  !   controls: the operators of the other offset (before issue #4019; lap >= 3) and the scaling with the spacing of
  !   the cell of the same index (CDX at the faces, FDX at the centres; before issue #4019; every order) must differ
  !   by more than 1E3 times the tolerance. The reference lengths of the filter are those of the whole domain: the
  !   jobs on four processes, of which two hold no buffer, check it.
  ! - on one process: the symmetry under the mirror of the domain in x (and in y): the fluxes of the mirrored state
  !   are the mirror of the fluxes (scalars at the faces: F'(M-1-i) = - F(i); MOMX at the centres, negated with the
  !   state: F'(M-i) = F(i)), on the points whose stencils do not reach the halos at the lateral boundaries (which
  !   are copied, not mirrored, from the inner values), within 256 epsilon times the largest flux; no growing
  !   mode of the step of DENS and of MOMX in x and of MOMY in y (matrices from the states one at one column, double
  !   precision only) and the stability of the step at ND_COEF = 0.1 (the control I + 50 A as in check_ndk_full).
  subroutine check_ndk_buf(lap)
    use scale_prc_cartesC, only: PRC_NUM_X, PRC_NUM_Y
    integer, intent(in) :: lap
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: DAMP_TOL = 64.0_RP
    character(len=4), parameter :: vn(5) = [ 'DENS', 'RHOT', 'MOMZ', 'MOMX', 'MOMY' ]
    character(len=1), parameter :: dn(3) = [ 'z', 'x', 'y' ]
    real(RP), allocatable :: s(:,:,:,:), s0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP), allocatable :: flx(:,:,:,:,:), phi(:,:,:), dd(:,:,:), dc(:,:,:)
    real(RP) :: dtf, cf, rd, v(4,5,3), tol, ex, exo, exs, dl, dlo, sc, scc
    integer :: iv, idir, io, kk, ii, jj, k1, i0, i1, j0, j1, irun
    logical :: one
    character(len=64) :: label

    write(label,'(a,i0,a)') ' (order ', lap, ')'
    allocate(s(KA,IA,JA,5), s0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(flx(KA,IA,JA,5,3), phi(KA,IA,JA), dd(KA,IA,JA), dc(KA,IA,JA))
    dtf = real(small_dt, RP)
    cf = - real( (-1)**mod(lap+1,2), RP ) * ndk_coef / ( 2.0_RP**(2*lap) * dtf )
    call initialize(.false.) ! ref_dens = 1.25 (uniform), ref_pott = 240
    rd = ref_dens(KS,IS,JS)
    one = PRC_NUM_X * PRC_NUM_Y == 1

    ! v(:,iv,idir): 1: the error of the flux, 2: the control of the operator, 3: the control of the scaling, 4: the
    ! largest flux
    v(:,:,:) = 0.0_RP
    do irun = 1, 2
      call ndk_hstate(irun, .false., .false., s0)
      s = s0
      call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'buffer'//trim(label))
      call ndk_hflux(mf, tf, mom, flx)
      do iv = 1, 5
        if ( ( irun == 1 ) .neqv. ( iv == 1 ) ) cycle
        call ndk_hinput(iv, s0, phi)
        k1 = KE
        if ( iv == 3 ) k1 = KE - 1
        do idir = XDIR, YDIR
          if ( idir == XDIR .and. PRC_TwoD ) cycle
          io = 0
          if ( ( iv == 4 .and. idir == XDIR ) .or. ( iv == 5 .and. idir == YDIR ) ) io = 1
          call ndk_hdef(lap, idir, io, .false., phi, dd, sc)
          call ndk_hdef(lap, idir, io, .true., phi, dc, scc)
          i0 = IS
          i1 = IE
          j0 = JS
          j1 = JE
          ! the faces of the lateral boundaries of a non-periodic domain: the mass flux is zero there
          if ( iv == 1 .and. idir == XDIR .and. .not. PRC_HAS_E ) i1 = IE - 1
          if ( iv == 1 .and. idir == YDIR .and. .not. PRC_HAS_N ) j1 = JE - 1
          do jj = j0, j1
          do ii = i0, i1
          do kk = KS, k1
            if ( idir == XDIR ) then
              dl = ndk_hspc(XDIR, io, ii)
              dlo = ndk_hspc(XDIR, 1-io, ii)
            else
              dl = ndk_hspc(YDIR, io, jj)
              dlo = ndk_hspc(YDIR, 1-io, jj)
            end if
            ex  = cf * ( dl  / sc )**(2*lap) * sc * rd * dd(kk,ii,jj)
            exo = cf * ( dl  / sc )**(2*lap) * sc * rd * dc(kk,ii,jj)
            exs = cf * ( dlo / sc )**(2*lap) * sc * rd * dd(kk,ii,jj)
            if ( iv == 1 ) then
              ex = ex / rd
              exo = exo / rd
              exs = exs / rd
            end if
            v(1,iv,idir) = max(v(1,iv,idir), abs(flx(kk,ii,jj,iv,idir) - ex))
            v(2,iv,idir) = max(v(2,iv,idir), abs(flx(kk,ii,jj,iv,idir) - exo))
            v(3,iv,idir) = max(v(3,iv,idir), abs(flx(kk,ii,jj,iv,idir) - exs))
            v(4,iv,idir) = max(v(4,iv,idir), abs(flx(kk,ii,jj,iv,idir)))
          end do
          end do
          end do
        end do
      end do
    end do
    do idir = XDIR, YDIR
      if ( idir == XDIR .and. PRC_TwoD ) cycle
      do iv = 1, 5
        call gmax(v(:,iv,idir))
        tol = DAMP_TOL * epsilon(1.0_RP) * v(4,iv,idir)
        LOG_INFO("check_ndk_buf",*) vn(iv)//' in '//dn(idir)//trim(label)//': error / tolerance, controls ', &
                                    '(operator, scaling) / tolerance: ', ndk_ratio(v(1,iv,idir), tol), &
                                    ndk_ratio(v(2,iv,idir), tol), ndk_ratio(v(3,iv,idir), tol)
        call AssertEqual('filter buffer: '//vn(iv)//' in '//dn(idir)//' against its definition'//trim(label), .true., &
                         v(1,iv,idir) <= tol)
        if ( lap >= 3 ) &
          call AssertEqual('filter buffer: '//vn(iv)//' in '//dn(idir)//', control of the operator'//trim(label), &
                           .true., v(2,iv,idir) > 1.0E3_RP * tol)
        call AssertEqual('filter buffer: '//vn(iv)//' in '//dn(idir)//', control of the scaling'//trim(label), &
                         .true., v(3,iv,idir) > 1.0E3_RP * tol)
      end do
    end do

    if ( one ) then
      call ndk_buf_mirror(lap, label)
      call ndk_buf_eig(lap, label)
    end if

    deallocate(s, s0, mf, tf, mom, flx, phi, dd, dc)
  end subroutine check_ndk_buf

  ! The spacing at the points of the offset io in the direction idir, at the index n: io = 0: between the centres n
  ! and n+1 (FDX, FDY); io = 1: the width of the cell n (CDX, CDY)
  function ndk_hspc(idir, io, n) result(d)
    integer, intent(in) :: idir, io, n
    real(RP) :: d
    if ( idir == XDIR ) then
      if ( io == 0 ) then
        d = FDX(n)
      else
        d = CDX(n)
      end if
    else
      if ( io == 0 ) then
        d = FDY(n)
      else
        d = CDY(n)
      end if
    end if
  end function ndk_hspc

  ! The states of check_ndk_buf: irun = 1: a noise in DENS (REF_dens + ...), the momenta and the potential
  ! temperature uniform; irun = 2: DENS = REF_dens, a noise in the potential temperature, w, u and v. The noise:
  ! a 2-grid wave and a smooth wave of the global indices (not periodic in the domain; the halos are exchanged, those
  ! at the lateral boundaries of a non-periodic domain copied from the inner values). flipx, flipy: the state of
  ! the mirror of the domain in x, y (one process), u (v) negated at the mirrored faces
  subroutine ndk_hstate(irun, flipx, flipy, st)
    use scale_prc_cartesC, only: PRC_2Drank
    integer, intent(in) :: irun
    logical, intent(in) :: flipx, flipy
    real(RP), intent(out) :: st(KA,IA,JA,5)
    real(RP) :: a(5), rd
    integer :: kk, ii, jj, nn, gi, gj, gu, gv
    rd = ref_dens(KS,IS,JS)
    st(:,:,:,1) = ref_dens(:,:,:)
    st(:,:,:,2) = 0.0_RP
    st(:,:,:,3) = 50.0_RP * ref_dens(:,:,:)
    st(:,:,:,4) = -20.0_RP * ref_dens(:,:,:)
    st(:,:,:,5) = ref_pott(:,:,:) * ref_dens(:,:,:)
    do jj = JS, JE
    do ii = IS, IE
    do kk = KS, KE
      gi = ii - IS + 1 + PRC_2Drank(PRC_myrank,1) * IMAX
      gj = jj - JS + 1 + PRC_2Drank(PRC_myrank,2) * JMAX
      gu = gi
      gv = gj
      if ( flipx ) then
        gi = IMAXG + 1 - gi
        gu = IMAXG - gu ! the face of u mirrored (the face IMAXG has no mirror: not compared)
      end if
      if ( flipy ) then
        gj = JMAXG + 1 - gj
        gv = JMAXG - gv
      end if
      a(1) = ndk_hval(1, kk, gi, gj)
      a(2) = ndk_hval(2, kk, gi, gj)
      a(3) = ndk_hval(3, kk, gu, gj)
      a(4) = ndk_hval(4, kk, gi, gv)
      a(5) = ndk_hval(5, kk, gi, gj)
      if ( flipx ) a(3) = - a(3)
      if ( flipy ) a(4) = - a(4)
      if ( irun == 1 ) then
        st(kk,ii,jj,1) = ref_dens(kk,ii,jj) + 0.01_RP * a(1)
        st(kk,ii,jj,5) = ref_pott(kk,ii,jj) * st(kk,ii,jj,1)
      else
        if ( kk < KE ) st(kk,ii,jj,2) = rd * a(2)
        st(kk,ii,jj,3) = ( 50.0_RP + a(3) ) * rd
        st(kk,ii,jj,4) = ( -20.0_RP + a(4) ) * rd
        st(kk,ii,jj,5) = ( ref_pott(kk,ii,jj) + a(5) ) * rd
      end if
    end do
    end do
    end do
    do nn = 1, 5
      call COMM_vars8(st(:,:,:,nn), nn)
      call COMM_wait(st(:,:,:,nn), nn)
    end do
  end subroutine ndk_hstate

  ! The noise of ndk_hstate of the variable n at the level k and the global indices gi, gj (gi or gj out of the
  ! domain for a face without a mirror: 0)
  function ndk_hval(n, k, gi, gj) result(a)
    integer, intent(in) :: n, k, gi, gj
    real(RP) :: a
    if ( gi < 1 .or. gj < 1 ) then
      a = 0.0_RP
      return
    end if
    a = real( (-1)**(gi+gj+k), RP ) * ( 1.0_RP + 0.1_RP * real(n,RP) ) &
      + 0.5_RP * sin( 0.7_RP * real(gi,RP) + 1.1_RP * real(gj,RP) + 0.3_RP * real(k+n,RP) ) &
      + 0.3_RP * real( (-1)**(gi+n), RP ) + 0.2_RP * real( (-1)**(gj+2*n), RP )
  end function ndk_hval

  ! The input of the kernel for the variable iv (1: DENS - REF_dens, 2: the potential temperature - REF_pott, 3: w,
  ! 4: u, 5: v), computed as the kernel does, on all the points
  subroutine ndk_hinput(iv, st, phi)
    integer, intent(in) :: iv
    real(RP), intent(in) :: st(KA,IA,JA,5)
    real(RP), intent(out) :: phi(KA,IA,JA)
    integer :: kk, ii, jj
    phi(:,:,:) = 0.0_RP
    do jj = 1, JA
    do ii = 1, IA
    do kk = KS, KE
      select case ( iv )
      case ( 1 )
        phi(kk,ii,jj) = st(kk,ii,jj,1) - ref_dens(kk,ii,jj)
      case ( 2 )
        phi(kk,ii,jj) = st(kk,ii,jj,5) / st(kk,ii,jj,1) - ref_pott(kk,ii,jj)
      case ( 3 )
        if ( kk < KE ) phi(kk,ii,jj) = 2.0_RP * st(kk,ii,jj,2) / ( st(kk+1,ii,jj,1) + st(kk,ii,jj,1) )
      case ( 4 )
        if ( ii < IA ) phi(kk,ii,jj) = 2.0_RP * st(kk,ii,jj,3) / ( st(kk,ii+1,jj,1) + st(kk,ii,jj,1) )
      case ( 5 )
        if ( jj < JA ) phi(kk,ii,jj) = 2.0_RP * st(kk,ii,jj,4) / ( st(kk,ii,jj+1,1) + st(kk,ii,jj,1) )
      end select
    end do
    end do
    end do
  end subroutine ndk_hinput

  ! The horizontal fluxes of the result of ndk_apply, by variable (DENS, RHOT, MOMZ, MOMX, MOMY) and direction, at
  ! the index of the point of the flux (the faces i+1/2 at i; MOMX in x and MOMY in y at the centre i)
  subroutine ndk_hflux(mf, tf, mom, flx)
    real(RP), intent(in) :: mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3)
    real(RP), intent(out) :: flx(KA,IA,JA,5,3)
    integer :: ii, jj
    flx(:,:,:,:,:) = 0.0_RP
    do jj = JS, JE
    do ii = IS, IE
      flx(:,ii,jj,1,XDIR) = mf(:,ii,jj,XDIR)
      flx(:,ii,jj,1,YDIR) = mf(:,ii,jj,YDIR)
      flx(:,ii,jj,2,XDIR) = tf(:,ii,jj,XDIR)
      flx(:,ii,jj,2,YDIR) = tf(:,ii,jj,YDIR)
      flx(:,ii,jj,3,XDIR) = mom(:,ii,jj,XDIR,ZDIR)
      flx(:,ii,jj,3,YDIR) = mom(:,ii,jj,YDIR,ZDIR)
      flx(:,ii,jj,4,XDIR) = mom(:,ii-1,jj,XDIR,XDIR)
      flx(:,ii,jj,4,YDIR) = mom(:,ii,jj,YDIR,XDIR)
      flx(:,ii,jj,5,XDIR) = mom(:,ii,jj,XDIR,YDIR)
      flx(:,ii,jj,5,YDIR) = mom(:,ii,jj-1,YDIR,YDIR)
    end do
    end do
  end subroutine ndk_hflux

  ! The derivative of order 2 lap - 1 in the direction idir (XDIR, YDIR) of phi (the offset io in that direction)
  ! of the numerical filter, from its definition (issue #4019), at the inner points: nested differences with the
  ! spacings of the grid divided by a power of two sc (d is the derivative times sc^(2 lap - 1)), one stage at a
  ! time (ndk_line_first, then ndk_line_d4), the halos of each stage exchanged (COMM_vars8, COMM_wait) as the kernel
  ! exchanges them. old = .true. (the control): the fourth derivatives of the operator of the other offset
  subroutine ndk_hdef(lap, idir, io, old, phi, d, sc)
    integer, intent(in) :: lap, idir, io
    logical, intent(in) :: old
    real(RP), intent(in) :: phi(KA,IA,JA)
    real(RP), intent(out) :: d(KA,IA,JA)
    real(RP), intent(out) :: sc
    real(RP), allocatable :: a(:,:,:), b(:,:,:), c(:), f(:)
    real(RP) :: smax(1)
    integer :: n, it, niter
    if ( idir == XDIR ) then
      n = IA
    else
      n = JA
    end if
    allocate(a(KA,IA,JA), b(KA,IA,JA), c(n), f(n))
    ! sc from the largest spacing of the domain, the same in all the processes
    if ( idir == XDIR ) then
      smax(1) = maxval(CDX(:))
    else
      smax(1) = maxval(CDY(:))
    end if
    call gmax(smax)
    sc = ndk_pow2(smax(1))
    if ( idir == XDIR ) then
      c(:) = CDX(:) / sc
      f(1:n-1) = FDX(:) / sc
    else
      c(:) = CDY(:) / sc
      f(1:n-1) = FDY(:) / sc
    end if
    f(n) = f(n-1)
    niter = ( lap - 1 ) / 2
    if ( mod(lap,2) == 0 ) niter = lap / 2 - 1
    a(:,:,:) = 0.0_RP
    call ndk_hlines(0, lap, idir, io, old, n, phi, a, b, c, f)
    do it = 1, niter
      call COMM_vars8(a, 1)
      call COMM_wait(a, 1)
      b(:,:,:) = 0.0_RP
      call ndk_hlines(it, lap, idir, io, old, n, phi, a, b, c, f)
      a(:,:,:) = b(:,:,:)
    end do
    d(:,:,:) = a(:,:,:)
    deallocate(a, b, c, f)
  end subroutine ndk_hdef

  ! ndk_hdef: one stage on all the lines of the direction idir: stage 0: the first stage from phi into a; else one
  ! fourth derivative from a into b
  subroutine ndk_hlines(stage, lap, idir, io, old, n, phi, a, b, c, f)
    integer, intent(in) :: stage, lap, idir, io, n
    logical, intent(in) :: old
    real(RP), intent(in) :: phi(KA,IA,JA), c(n), f(n)
    real(RP), intent(inout) :: a(KA,IA,JA), b(KA,IA,JA)
    real(RP) :: p(n), q(n)
    integer :: kk, ii, jj
    do jj = 1, JA
    do ii = 1, IA
      if ( idir == XDIR .and. ii > 1 ) cycle
      if ( idir == YDIR .and. jj > 1 ) cycle
      do kk = KS, KE
        if ( idir == XDIR ) then
          if ( stage == 0 ) then
            p(:) = phi(kk,:,jj)
          else
            p(:) = a(kk,:,jj)
          end if
        else
          if ( stage == 0 ) then
            p(:) = phi(kk,ii,:)
          else
            p(:) = a(kk,ii,:)
          end if
        end if
        q(:) = 0.0_RP
        if ( idir == XDIR ) then
          if ( stage == 0 ) then
            call ndk_line_first(lap, io, 1, n, p, c, f, IS, IE, q)
          else
            call ndk_line_d4(io, old, 1, n, p, c, f, IS, IE, q)
          end if
        else
          if ( stage == 0 ) then
            call ndk_line_first(lap, io, 1, n, p, c, f, JS, JE, q)
          else
            call ndk_line_d4(io, old, 1, n, p, c, f, JS, JE, q)
          end if
        end if
        if ( idir == XDIR ) then
          if ( stage == 0 ) then
            a(kk,IS:IE,jj) = q(IS:IE)
          else
            b(kk,IS:IE,jj) = q(IS:IE)
          end if
        else
          if ( stage == 0 ) then
            a(kk,ii,JS:JE) = q(JS:JE)
          else
            b(kk,ii,JS:JE) = q(JS:JE)
          end if
        end if
      end do
    end do
    end do
  end subroutine ndk_hlines

  ! check_ndk_buf on one process: the symmetry under the mirror of the domain in x (3-D) and in y (see check_ndk_buf)
  subroutine ndk_buf_mirror(lap, label)
    integer, intent(in) :: lap
    character(len=*), intent(in) :: label
    real(RP), parameter :: FLIP_TOL = 256.0_RP ! measured 92 at the order 6 (ifort, double precision)
    character(len=4), parameter :: vn(5) = [ 'DENS', 'RHOT', 'MOMZ', 'MOMX', 'MOMY' ]
    character(len=1), parameter :: dn(3) = [ 'z', 'x', 'y' ]
    real(RP), allocatable :: s(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:), f0(:,:,:,:,:), f1(:,:,:,:,:)
    real(RP) :: v(2), tol, sgn, dsym
    integer :: idir, irun, iv, kk, ii, jj, im, jm, mg, niter, n0, n1, io
    logical :: sym
    allocate(s(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    allocate(f0(KA,IA,JA,5,3), f1(KA,IA,JA,5,3))
    niter = ( lap - 1 ) / 2
    if ( mod(lap,2) == 0 ) niter = lap / 2 - 1
    mg = 2 * niter + 3
    do idir = XDIR, YDIR
      if ( idir == XDIR .and. PRC_TwoD ) cycle
      ! the grid is symmetric under the mirror
      if ( idir == XDIR ) then
        dsym = maxval(abs(CDX(IS:IE) - CDX(IE:IS:-1))) + maxval(abs(FDX(IS:IE-1) - FDX(IE-1:IS:-1)))
        sym = dsym <= 1.0E3_RP * epsilon(1.0_RP) * maxval(CDX(IS:IE))
      else
        dsym = maxval(abs(CDY(JS:JE) - CDY(JE:JS:-1))) + maxval(abs(FDY(JS:JE-1) - FDY(JE-1:JS:-1)))
        sym = dsym <= 1.0E3_RP * epsilon(1.0_RP) * maxval(CDY(JS:JE))
      end if
      call AssertEqual('filter buffer: the grid symmetric in '//dn(idir)//label, .true., sym)
      v(:) = 0.0_RP
      do irun = 1, 2
        call ndk_hstate(irun, .false., .false., s)
        call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
        call ndk_hflux(mf, tf, mom, f0)
        call ndk_hstate(irun, idir == XDIR, idir == YDIR, s)
        call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
        call ndk_finite(s, mf, tf, mom, 'buffer mirror'//label)
        call ndk_hflux(mf, tf, mom, f1)
        do iv = 1, 5
          if ( ( irun == 1 ) .neqv. ( iv == 1 ) ) cycle
          io = 0
          if ( ( iv == 4 .and. idir == XDIR ) .or. ( iv == 5 .and. idir == YDIR ) ) io = 1
          sgn = - 1.0_RP
          if ( io == 1 ) sgn = 1.0_RP
          if ( idir == XDIR ) then
            n0 = IS + mg
            n1 = IE - mg
          else
            n0 = JS + mg
            n1 = JE - mg
          end if
          do jj = JS, JE
          do ii = IS, IE
            if ( idir == XDIR ) then
              if ( ii < n0 .or. ii > n1 ) cycle
              im = IS + IE - 1 - ii + io
              jm = jj
            else
              if ( jj < n0 .or. jj > n1 ) cycle
              im = ii
              jm = JS + JE - jj - 1 + io
            end if
            do kk = KS, KE
              v(1) = max(v(1), abs(f1(kk,im,jm,iv,idir) - sgn * f0(kk,ii,jj,iv,idir)))
              v(2) = max(v(2), abs(f0(kk,ii,jj,iv,idir)))
            end do
          end do
          end do
        end do
      end do
      tol = FLIP_TOL * epsilon(1.0_RP) * v(2)
      LOG_INFO("check_ndk_buf",*) 'mirror in '//dn(idir)//label//': error / tolerance: ', ndk_ratio(v(1), tol)
      call AssertEqual('filter buffer: mirror symmetry in '//dn(idir)//label, .true., v(1) <= tol)
    end do
    deallocate(s, mf, tf, mom, f0, f1)
  end subroutine ndk_buf_mirror

  ! check_ndk_buf on one process: the matrices of the step of DENS in x and in y, of MOMX in x and of MOMY in y, from
  ! the states one at one column (uniform in z and in the other direction; MOMX, MOMY: u, v at one face, DENS =
  ! REF_dens): no growing mode (double precision only), the stability of the step and its control (I + 50 A)
  subroutine ndk_buf_eig(lap, label)
    integer, intent(in) :: lap
    character(len=*), intent(in) :: label
    real(RP), parameter :: DAMP_TOL = 64.0_RP
    real(DP), parameter :: EIG_TOL = 1.0E4_DP
    character(len=7), parameter :: cn(4) = [ 'DENS, x', 'DENS, y', 'MOMX, x', 'MOMY, y' ]
    real(RP), allocatable :: s(:,:,:,:), s0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(DP), allocatable :: amat(:,:), ad(:,:)
    real(DP) :: maxre, rad, rad_s, rad_x, tol_e, tol_s, dummy
    real(RP) :: rd
    integer :: ic, n, mm, kk, iv, ip
    logical :: ok, ok_all
    allocate(s(KA,IA,JA,5), s0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    rd = ref_dens(KS,IS,JS)
    do ic = 1, 4
      if ( PRC_TwoD .and. ( ic == 1 .or. ic == 3 ) ) cycle
      select case ( ic )
      case ( 1 )
        n = IE - IS + 1
        iv = 1
      case ( 2 )
        n = JE - JS + 1
        iv = 1
      case ( 3 )
        n = IE - IS ! the inner faces IS to IE-1
        iv = 3
      case ( 4 )
        n = JE - JS
        iv = 4
      end select
      allocate(amat(n,n), ad(n,n))
      do mm = 1, n
        s0(:,:,:,1) = ref_dens(:,:,:)
        s0(:,:,:,2) = 0.0_RP
        s0(:,:,:,3) = 0.0_RP
        s0(:,:,:,4) = 0.0_RP
        s0(:,:,:,5) = ref_pott(:,:,:) * ref_dens(:,:,:)
        select case ( ic )
        case ( 1, 3 )
          ip = IS + mm - 1
          s0(:,ip,:,iv) = s0(:,ip,:,iv) + rd
        case ( 2, 4 )
          ip = JS + mm - 1
          s0(:,:,ip,iv) = s0(:,:,ip,iv) + rd
        end select
        s0(:,:,:,5) = ref_pott(:,:,:) * s0(:,:,:,1)
        do kk = 1, 5
          call COMM_vars8(s0(:,:,:,kk), kk)
          call COMM_wait(s0(:,:,:,kk), kk)
        end do
        s = s0
        call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
        call ndk_finite(s, mf, tf, mom, 'buffer eigenvalues'//label)
        select case ( ic )
        case ( 1, 3 )
          amat(:,mm) = real( ( s(KS+1,IS:IS+n-1,JS,iv) - s0(KS+1,IS:IS+n-1,JS,iv) ) / rd, DP )
        case ( 2, 4 )
          amat(:,mm) = real( ( s(KS+1,IS,JS:JS+n-1,iv) - s0(KS+1,IS,JS:JS+n-1,iv) ) / rd, DP )
        end select
      end do
      ad(:,:) = amat(:,:)
      call ndk_eig(n, ad, maxre, rad, ok)
      ok_all = ok
      ad(:,:) = amat(:,:)
      do kk = 1, n
        ad(kk,kk) = ad(kk,kk) + 1.0_DP
      end do
      call ndk_eig(n, ad, dummy, rad_s, ok)
      ok_all = ok_all .and. ok
      ad(:,:) = 50.0_DP * amat(:,:)
      do kk = 1, n
        ad(kk,kk) = ad(kk,kk) + 1.0_DP
      end do
      call ndk_eig(n, ad, dummy, rad_x, ok)
      ok_all = ok_all .and. ok
      call AssertEqual('filter buffer: eigenvalues converged, '//cn(ic)//label, .true., ok_all)
      tol_e = EIG_TOL * epsilon(1.0_DP) * rad
      tol_s = DAMP_TOL * real(epsilon(1.0_RP), DP) * ( 1.0_DP + rad )
      LOG_INFO("check_ndk_buf",*) cn(ic)//label//': largest real part / tolerance, largest modulus, ', &
                                  '(largest modulus of I + A - 1) / tolerance, of I + 50 A: ', &
                                  maxre / max(tol_e, tiny(tol_e)), rad, ( rad_s - 1.0_DP ) / tol_s, &
                                  ( rad_x - 1.0_DP ) / tol_s
      if ( RP == DP ) &
        call AssertEqual('filter buffer: no growing mode, '//cn(ic)//label, .true., maxre <= tol_e)
      call AssertEqual('filter buffer: stable step, '//cn(ic)//label, .true., rad_s <= 1.0_DP + tol_s)
      call AssertEqual('filter buffer: unstable step of the control (ND_COEF x 50), '//cn(ic)//label, .true., &
                       rad_x > 1.0_DP + 1.0E3_DP * tol_s)
      deallocate(amat, ad)
    end do
    deallocate(s, s0, mf, tf, mom)
  end subroutine ndk_buf_eig

  ! The face heights of the stretched grid of NDK_STRETCH (KMAX layers)
  function ndk_stretch_fz() result(fz)
    real(RP) :: fz(KMAX)
    real(RP) :: dz
    integer :: kk
    do kk = 1, KMAX
      if ( test_ndk_stretch == 'GEOMETRIC' ) then
        dz = 100.0_RP * 1.2_RP**(kk-1)
      else if ( test_ndk_stretch == 'STEP' ) then
        if ( kk <= KMAX / 2 ) then
          dz = 200.0_RP
        else
          dz = ndk_dz_step
        end if
      else if ( test_ndk_stretch == 'SYMMETRIC' ) then
        dz = 20.0_RP * 1.2_RP**min(kk-1, KMAX-kk)
      else
        dz = min( 20.0_RP * ndk_grow**max(kk-ndk_nflat, 0), 400.0_RP )
      end if
      if ( kk == 1 ) then
        fz(kk) = dz
      else
        fz(kk) = fz(kk-1) + dz
      end if
    end do
  end function ndk_stretch_fz

  ! The cell centres of NDK_CZ_SHIFT (issue #4018): CZ moved from the midpoints of the layers (also in the halos) by
  ! NDK_CZ_SHIFT times their thickness CDZ, and FDZ and RFDZ from the moved centres; FZ and CDZ unchanged
  subroutine ndk_shift_centres
    integer :: kk
    do kk = 1, KA
      CZ(kk) = 0.5_RP * ( FZ(kk) + FZ(kk-1) ) + ndk_czs * CDZ(kk)
    end do
    do kk = 1, KA-1
      FDZ(kk) = CZ(kk+1) - CZ(kk)
      RFDZ(kk) = 1.0_RP / FDZ(kk)
    end do
    !$acc update device(CZ, FDZ, RFDZ)
    LOG_INFO("ndk_shift_centres",*) 'NDK_CZ_SHIFT: FDZ(KS:KE-1) = ', FDZ(KS:KE-1)
  end subroutine ndk_shift_centres

  ! The vertical filter of MOMZ of the order lap on the grid of the job (issue #3971; KMAX >= 3; also stretched),
  ! applied directly as in check_ndk (ND_COEF = 0.1, ND_SFC_FACT = 1, ND_USE_RS) to the KMAX - 1 states with MOMZ
  ! one at one face of KS to KE-1 and zero at the others, uniform in the horizontal, and DENS = REF_dens (uniform),
  ! so that only MOMZ changes, by A MOMZ (A: the matrix of the step, its columns from these states):
  ! - the flux of MOMZ in z at the levels KS+1 to KE-1 against its definition (ndk_dmom: the derivative of order
  !   2 lap - 1 of w, with w mirrored about its first and last levels and the data of the fourth derivatives at the
  !   full levels odd about them, all on the grid mirrored about them; issue #4056), the coefficient
  !   - (-1)^(lap+1) ND_COEF / (2^(2 lap) dt) times CDZ(k)^(2 lap) DENS(k) (the spacing at the level k), within
  !   DAMP_TOL epsilon times the largest flux.
  !   The controls on the stretched grids, the fourth derivatives with the spacings of data at the faces (the
  !   coefficients CNZ4(:,:,2) before issue #3971, with which the filter of the orders 3, 4 and 6 grew on stretched
  !   grids; lap >= 3) and the scaling with FDZ(k)^(2 lap) (before issue #3971, with which the explicit step was
  !   less stable; every order), must differ by more than 1E3 times the tolerance, and so must, for the even orders
  !   on the grids whose spacings next to the levels of w KS and KE-1 differ from those of the mirrored grid, the
  !   third derivative with the spacings of the real grid there (before issue #4056; double precision only: in single
  !   precision it is not above 1E3 times the tolerance on some grids, logged);
  ! - no growing mode: the largest real part of the eigenvalues of A (ndk_eig) is at most EIG_TOL epsilon(DP) times
  !   their largest modulus (a uniform w is not changed: the eigenvalue 0). The control: the matrix of the step with
  !   the fluxes of the control above must have a larger real part than 1E3 times the tolerance for the orders of
  !   NDK_AMP_CONTROL. Asserted in double precision only: in single precision the rounding of A moves the
  !   eigenvalues near zero (those of the smooth modes) by more than the real parts of the control (logged);
  ! - stability of the step: the eigenvalues of I + A (the step with the ND_COEF of the test) in the unit disk, their
  !   largest modulus at most 1 + DAMP_TOL epsilon (1 + the largest modulus of A). The control: the step with the
  !   scaling FDZ(k)^(2 lap) of the fluxes (the oracle above with FDZ instead of CDZ) must exceed it by more than
  !   1E3 times the tolerance for the orders of NDK_STAB_CONTROL (the STEP grid: the order 6).
  ! - the largest modulus of the eigenvalues per unit coefficient eig_w of ATMOS_DYN_fvm_numfilter_eigmax_z (issue
  !   #4018; ndk_eig_check): against that of A divided by ND_COEF, and the step stable if and only if ND_COEF eig_w < 2.
  ! The checksums of A and of the fluxes are written in the log (ndk_cksum): a manual diagnostic for comparing two
  ! builds, not asserted.
  subroutine check_ndk_damp(lap, eig_ref)
    integer, intent(in) :: lap
    real(RP), intent(in) :: eig_ref ! NDK_EIG_W of the order (0: not checked)
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: DAMP_TOL = 64.0_RP
    real(DP), parameter :: EIG_TOL = 1.0E4_DP
    real(RP), allocatable :: s(:,:,:,:), s0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP) :: amat(KE-KS,KE-KS), fmat(KE-KS,KE-KS), cmat(KE-KS,KE-KS), smat(KE-KS,KE-KS)
    real(DP) :: ad(KE-KS,KE-KS)
    real(RP) :: col(KA), dn(KA), dc(KA), d1(KA), fx(KA), fc(KA), fs(KA)
    real(RP) :: dtf, cf, v(5), tol, dzr
    real(DP) :: maxre, rad, maxre_c, rad_c, tol_e, maxre_s, rad_s, rad_sc, tol_s
    real(RP) :: eig_c, eig_w
    logical :: ok, ok_c, ok_s, ok_sc, ctl, ctl1
    integer :: n, mm, kk, ii, jj
    character(len=64) :: label

    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    n = KE - KS
    call ATMOS_DYN_fvm_numfilter_eigmax_z( KA, KS, KE, CDZ, FDZ, CZ, FZ, lap, eig_c, eig_w )
    allocate(s(KA,IA,JA,5), s0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    dtf = real(small_dt, RP)
    cf = - real( (-1)**mod(lap+1,2), RP ) * ndk_coef / ( 2.0_RP**(2*lap) * dtf )
    call initialize(.false.) ! ref_dens = 1.25 (uniform), ref_pott = 240

    ! v: the errors of 1: the flux of MOMZ in z, 2: its control of CNZ4, 4: its control of the scaling, 5: its control
    ! of the first stage; 3: the largest flux
    v(:) = 0.0_RP
    do mm = 1, n
      s0(:,:,:,1) = ref_dens(:,:,:)
      s0(:,:,:,2) = 0.0_RP
      s0(KS+mm-1,:,:,2) = 1.0_RP
      s0(:,:,:,3) = 62.5_RP
      s0(:,:,:,4) = -25.0_RP
      s0(:,:,:,5) = 300.0_RP * ref_dens(:,:,:)
      s = s0
      call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'damp'//trim(label))
      amat(:,mm) = s(KS:KE-1,IS,JS,2) - s0(KS:KE-1,IS,JS,2)
      fmat(:,mm) = mom(KS-1:KE-2,IS,JS,ZDIR,ZDIR)
      do jj = JS, JE
      do ii = IS, IE
        col(:) = 0.0_RP
        do kk = KS, KE-1
          col(kk) = 2.0_RP * s0(kk,ii,jj,2) / ( s0(kk+1,ii,jj,1) + s0(kk,ii,jj,1) )
        end do
        call ndk_dmom(lap, col, 0, dn)
        call ndk_dmom(lap, col, 1, dc)
        call ndk_dmom(lap, col, 2, d1)
        fx(:) = 0.0_RP
        fc(:) = 0.0_RP
        fs(:) = 0.0_RP
        ! in double precision: the powers of the spacings overflow in single precision with the order 8 on layers of
        ! 400 m (run_numfilter_k26g.conf; issue #4018); unchanged in double precision
        do kk = KS+1, KE-1
          fx(kk) = real( real(cf, DP) * real(CDZ(kk), DP)**(2*lap) * real(s0(kk,ii,jj,1), DP) * real(dn(kk), DP), RP )
          fc(kk) = real( real(cf, DP) * real(CDZ(kk), DP)**(2*lap) * real(s0(kk,ii,jj,1), DP) * real(dc(kk), DP), RP )
          fs(kk) = real( real(cf, DP) * real(FDZ(kk), DP)**(2*lap) * real(s0(kk,ii,jj,1), DP) * real(dn(kk), DP), RP )
          v(1) = max(v(1), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - fx(kk)))
          v(2) = max(v(2), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - fc(kk)))
          v(3) = max(v(3), abs(mom(kk-1,ii,jj,ZDIR,ZDIR)))
          v(4) = max(v(4), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) - fs(kk)))
          v(5) = max(v(5), abs(mom(kk-1,ii,jj,ZDIR,ZDIR) &
               - real( real(cf, DP) * real(CDZ(kk), DP)**(2*lap) * real(s0(kk,ii,jj,1), DP) * real(d1(kk), DP), RP )))
        end do
        ! the steps with the fluxes of the controls (zero at KS and KE)
        if ( ii == IS .and. jj == JS ) then
          do kk = KS, KE-1
            cmat(kk-KS+1,mm) = - dtf * ( fc(kk+1) - fc(kk) ) / FDZ(kk)
            smat(kk-KS+1,mm) = - dtf * ( fs(kk+1) - fs(kk) ) / FDZ(kk)
          end do
        end if
      end do
      end do
    end do
    call gmax(v)
    tol = DAMP_TOL * epsilon(1.0_RP) * v(3)
    ctl = lap >= 3 .and. .not. test_ndk_uniform
    ! the control of the first stage (issue #4056): the even orders, where the spacings of the real grid next to the
    ! levels of w KS and KE-1 differ from those of the grid mirrored about them (not on the grids uniform there)
    dzr = max( abs( CDZ(KS) - CDZ(KS+1) ), abs( CDZ(KE) - CDZ(KE-1) ), &
               abs( FDZ(KS  ) - 2.0_RP * ( CZ(KS+1) - FZ(KS  ) ) ), &
               abs( FDZ(KE-1) - 2.0_RP * ( FZ(KE-1) - CZ(KE-1) ) ) ) / maxval(CDZ(KS:KE))
    ctl1 = mod(lap,2) == 0 .and. dzr > 1.0E3_RP * epsilon(1.0_RP)
    LOG_INFO("check_ndk_damp",*) 'MOMZ in z'//trim(label)//': error / tolerance, controls (CNZ4, scaling, first ', &
                                 'stage) / tolerance: ', ndk_ratio(v(1), tol), ndk_ratio(v(2), tol), &
                                 ndk_ratio(v(4), tol), ndk_ratio(v(5), tol)
    call ndk_cksum('damp: matrix of the step of MOMZ'//trim(label), pack(amat, .true.))
    call ndk_cksum('damp: fluxes of MOMZ in z'//trim(label), pack(fmat, .true.))
    call AssertEqual('filter damp: MOMZ in z against its definition'//trim(label), .true., v(1) <= tol)
    if ( ctl ) &
      call AssertEqual('filter damp: MOMZ in z, control'//trim(label), .true., v(2) > 1.0E3_RP * tol)
    if ( .not. test_ndk_uniform ) &
      call AssertEqual('filter damp: MOMZ in z, control of the scaling'//trim(label), .true., v(4) > 1.0E3_RP * tol)
    ! in double precision only: not above 1E3 times the tolerance in single precision on some grids (logged)
    if ( ctl1 .and. RP == DP ) &
      call AssertEqual('filter damp: MOMZ in z, control of the first stage'//trim(label), .true., &
                       v(5) > 1.0E3_RP * tol)

    ! the eigenvalues of A and of the control
    ad(:,:) = real(amat(:,:), DP)
    call ndk_eig(n, ad, maxre, rad, ok)
    ad(:,:) = real(cmat(:,:), DP)
    call ndk_eig(n, ad, maxre_c, rad_c, ok_c)
    tol_e = EIG_TOL * epsilon(1.0_DP) * rad
    LOG_INFO("check_ndk_damp",*) 'growing modes'//trim(label)//': largest real part / tolerance, of the control, ', &
                                 'largest modulus: ', maxre / max(tol_e, tiny(tol_e)), &
                                 maxre_c / max(tol_e, tiny(tol_e)), rad
    call AssertEqual('filter damp: eigenvalues converged'//trim(label), .true., ok .and. ok_c)
    if ( RP == DP ) then
      call AssertEqual('filter damp: no growing mode'//trim(label), .true., maxre <= tol_e)
      if ( any( ndk_amp_ctl(:) == lap ) ) &
        call AssertEqual('filter damp: growing mode of the control'//trim(label), .true., maxre_c > 1.0E3_DP * tol_e)
    end if

    ! the stability of the step I + A and of the control
    ad(:,:) = real(amat(:,:), DP)
    do kk = 1, n
      ad(kk,kk) = ad(kk,kk) + 1.0_DP
    end do
    call ndk_eig(n, ad, maxre_s, rad_s, ok_s)
    ad(:,:) = real(smat(:,:), DP)
    do kk = 1, n
      ad(kk,kk) = ad(kk,kk) + 1.0_DP
    end do
    call ndk_eig(n, ad, maxre_s, rad_sc, ok_sc)
    tol_s = DAMP_TOL * real(epsilon(1.0_RP), DP) * ( 1.0_DP + rad )
    LOG_INFO("check_ndk_damp",*) 'stability'//trim(label)//': (largest modulus of I + A - 1) / tolerance, ', &
                                 'of the control, largest modulus of A: ', ( rad_s - 1.0_DP ) / tol_s, &
                                 ( rad_sc - 1.0_DP ) / tol_s, rad
    call AssertEqual('filter damp: eigenvalues of the step converged'//trim(label), .true., ok_s .and. ok_sc)
    if ( any( ndk_stab_ctl(:) == lap ) ) &
      call AssertEqual('filter damp: unstable step of the control'//trim(label), .true., &
                       rad_sc > 1.0_DP + 1.0E3_DP * tol_s)

    ! the largest modulus per unit coefficient of ATMOS_DYN_fvm_numfilter_eigmax_z (issue #4018), and the stability of
    ! the step with it
    call ndk_eig_check('damp: MOMZ'//trim(label), amat, n, ndk_coef, eig_w, eig_ref, rad, rad_s, &
                       real(DAMP_TOL, DP) * real(epsilon(1.0_RP), DP), 1.0_DP)

    deallocate(s, s0, mf, tf, mom)
  end subroutine check_ndk_damp

  ! The largest modulus of the eigenvalues of the vertical filter per unit coefficient, eig, of
  ! ATMOS_DYN_fvm_numfilter_eigmax_z (issue #4018), against the matrix of the step of the kernel a (n x n, the step with
  ! ND_COEF = coef; rad: the largest modulus of its eigenvalues, rad_s: that of I + a), and the stability of the step:
  ! - eig within EIG_REL_REF of eig_ref (NDK_EIG_C or NDK_EIG_W of the configuration: an independent emulation) if
  !   given (both precisions: the routine is in double precision);
  ! - rad / coef within EIG_REL of eig (double precision only, as the checks of the growing modes: in single precision
  !   the rounding of a moves the largest modulus on the non-normal steps of the higher orders by up to some per cent);
  ! - the step with coef stable (rad_s at most 1 + the tolerance tol_unit (1 + rad) smag of the caller) if
  !   coef eig < 2 (1 - MARGIN), unstable (beyond 1E3 times the tolerance; double precision only) if coef eig > 2 (1 +
  !   MARGIN): the forward step of the filter is stable for coef eig < 2;
  ! - double precision only: the step with the coefficient 0.9 x 2 / eig stable and that with 1.1 x 2 / eig unstable
  !   (the tolerance with 1 + the largest modulus of the step), and the control on the grids with eig >= 1.01 (the
  !   jumps or the stretching of the jobs): the step with the limit of a uniform grid, coefficient 2, unstable.
  subroutine ndk_eig_check(name, a, n, coef, eig, eig_ref, rad, rad_s, tol_unit, smag)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(RP), intent(in) :: a(n,n)
    real(RP), intent(in) :: coef, eig, eig_ref
    real(DP), intent(in) :: rad, rad_s, tol_unit, smag
    real(DP), parameter :: EIG_REL_REF = 0.02_DP
    real(DP), parameter :: EIG_REL = 0.01_DP
    real(DP), parameter :: MARGIN = 0.05_DP
    real(DP) :: ad(n,n), gam, fac(3), rads(3), tols(3), tol, dummy
    logical :: ok
    integer :: kk, ib

    gam = real(coef, DP) * real(eig, DP)
    LOG_INFO("ndk_eig_check",*) trim(name)//': eigmax_z, NDK_EIG, largest modulus of the kernel / ND_COEF: ', &
                                eig, eig_ref, rad / real(coef, DP)
    call AssertEqual('filter eig: eigmax_z positive, '//trim(name), .true., eig > 0.0_RP)
    if ( eig_ref > 0.0_RP ) &
      call AssertEqual('filter eig: eigmax_z against NDK_EIG, '//trim(name), .true., &
                       abs( real(eig, DP) / real(eig_ref, DP) - 1.0_DP ) <= EIG_REL_REF)
    if ( RP == DP ) &
      call AssertEqual('filter eig: eigmax_z against the kernel, '//trim(name), .true., &
                       abs( rad / gam - 1.0_DP ) <= EIG_REL)

    ! the step with coef
    tol = tol_unit * ( 1.0_DP + rad ) * smag
    LOG_INFO("ndk_eig_check",*) trim(name)//': ND_COEF x eigmax_z, (largest modulus of I + A - 1) / tolerance: ', &
                                gam, ( rad_s - 1.0_DP ) / tol
    if ( gam < 2.0_DP * ( 1.0_DP - MARGIN ) ) then
      call AssertEqual('filter eig: stable step, '//trim(name), .true., rad_s <= 1.0_DP + tol)
    else if ( gam > 2.0_DP * ( 1.0_DP + MARGIN ) ) then
      if ( RP == DP ) &
        call AssertEqual('filter eig: unstable step, '//trim(name), .true., rad_s > 1.0_DP + 1.0E3_DP * tol)
    else
      LOG_INFO("ndk_eig_check",*) trim(name)//': the stability of the step is not checked (near the limit)'
    end if
    if ( RP /= DP ) return

    ! the steps with 0.9 and 1.1 times the limit 2 / eig, and the control with the limit of a uniform grid
    fac(1) = 0.9_DP * 2.0_DP / gam
    fac(2) = 1.1_DP * 2.0_DP / gam
    fac(3) = 2.0_DP / real(coef, DP)
    do ib = 1, 3
      ad(:,:) = fac(ib) * real(a(:,:), DP)
      do kk = 1, n
        ad(kk,kk) = ad(kk,kk) + 1.0_DP
      end do
      call ndk_eig(n, ad, dummy, rads(ib), ok)
      call AssertEqual('filter eig: eigenvalues of the steps converged, '//trim(name), .true., ok)
      tols(ib) = tol_unit * ( 1.0_DP + fac(ib) * rad ) * smag
    end do
    LOG_INFO("ndk_eig_check",*) trim(name)//': (largest modulus - 1) / tolerance of the steps with 0.9 and 1.1 ', &
                                'times the limit and with the limit of a uniform grid: ', ( rads(:) - 1.0_DP ) / tols(:)
    call AssertEqual('filter eig: stable step at 0.9 times the limit, '//trim(name), .true., rads(1) <= 1.0_DP + tols(1))
    call AssertEqual('filter eig: unstable step at 1.1 times the limit, '//trim(name), .true., &
                     rads(2) > 1.0_DP + 1.0E3_DP * tols(2))
    if ( eig >= 1.01_RP ) &
      call AssertEqual('filter eig: unstable step at the limit of a uniform grid (control), '//trim(name), .true., &
                       rads(3) > 1.0_DP + 1.0E3_DP * tols(3))
  end subroutine ndk_eig_check

  ! The function of the stability of the numerical filter, ATMOS_DYN_fvm_numfilter_stab_ratio (issue #4018): ND_COEF
  ! (eig + nh max(1, ND_SFC_FACT)), nh = 2 in 3-D and 1 in 2-D (exact with these values)
  subroutine check_ndk_stab_ratio
    call AssertEqual('filter eig: stab_ratio in 3-D', 0.5_RP * 3.5_RP, &
                     ATMOS_DYN_fvm_numfilter_stab_ratio(0.5_RP, 1.5_RP, .false., 1.0_RP))
    call AssertEqual('filter eig: stab_ratio in 2-D', 0.5_RP * 2.5_RP, &
                     ATMOS_DYN_fvm_numfilter_stab_ratio(0.5_RP, 1.5_RP, .true., 1.0_RP))
    call AssertEqual('filter eig: stab_ratio in 3-D, ND_SFC_FACT = 3', 0.5_RP * 7.5_RP, &
                     ATMOS_DYN_fvm_numfilter_stab_ratio(0.5_RP, 1.5_RP, .false., 3.0_RP))
    call AssertEqual('filter eig: stab_ratio in 2-D, ND_SFC_FACT = 3', 0.5_RP * 4.5_RP, &
                     ATMOS_DYN_fvm_numfilter_stab_ratio(0.5_RP, 1.5_RP, .true., 3.0_RP))
    call AssertEqual('filter eig: stab_ratio in 3-D, ND_SFC_FACT = 0.5', 0.5_RP * 3.5_RP, &
                     ATMOS_DYN_fvm_numfilter_stab_ratio(0.5_RP, 1.5_RP, .false., 0.5_RP))
  end subroutine check_ndk_stab_ratio

  ! The vertical filter of DENS with KMAX = 2 (issue #4018): one face, no inner level of MOMZ. The matrix of the step
  ! of DENS (2 x 2, from the states with DENS - REF_dens one at one level, applied directly as in check_ndk_full)
  ! against eig_c of ATMOS_DYN_fvm_numfilter_eigmax_z (ndk_eig_check), and eig_w = 0
  subroutine check_ndk_eig_k2(lap, eig_ref)
    integer, intent(in) :: lap
    real(RP), intent(in) :: eig_ref ! NDK_EIG_C of the order (0: not checked)
    real(RP), parameter :: ndk_coef = 0.1_RP ! ND_COEF of ndk_apply
    real(RP), parameter :: DAMP_TOL = 64.0_RP
    real(RP), allocatable :: s(:,:,:,:), s0(:,:,:,:), mf(:,:,:,:), tf(:,:,:,:), mom(:,:,:,:,:)
    real(RP) :: amat(2,2), eig_c, eig_w
    real(DP) :: ad(2,2), maxre, rad, rad_s
    logical :: ok, ok_s
    integer :: mm, kk
    character(len=64) :: label

    write(label,'(a,i0,a,i0,a)') ' (KMAX = ', KMAX, ', order ', lap, ')'
    call AssertEqual('KMAX = 2 in check_ndk_eig_k2', 2, KMAX)
    allocate(s(KA,IA,JA,5), s0(KA,IA,JA,5), mf(KA,IA,JA,3), tf(KA,IA,JA,3), mom(KA,IA,JA,3,3))
    call ATMOS_DYN_fvm_numfilter_eigmax_z( KA, KS, KE, CDZ, FDZ, CZ, FZ, lap, eig_c, eig_w )
    call AssertEqual('filter eig: eig_w zero with KMAX = 2'//trim(label), 0.0_RP, eig_w)
    call initialize(.false.) ! ref_dens = 1.25 (uniform), ref_pott = 240
    do mm = 1, 2
      s0(:,:,:,1) = ref_dens(:,:,:)
      s0(KS+mm-1,:,:,1) = ref_dens(KS+mm-1,:,:) + 1.0_RP
      s0(:,:,:,2) = 0.0_RP
      s0(:,:,:,3) = 50.0_RP * ref_dens(:,:,:)
      s0(:,:,:,4) = -20.0_RP * ref_dens(:,:,:)
      s0(:,:,:,5) = ref_pott(:,:,:) * s0(:,:,:,1)
      s = s0
      call ndk_apply(lap, s, ref_dens, .true., mf, tf, mom)
      call ndk_finite(s, mf, tf, mom, 'eig k2'//trim(label))
      amat(:,mm) = s(KS:KE,IS,JS,1) - s0(KS:KE,IS,JS,1)
    end do
    ad(:,:) = real(amat(:,:), DP)
    call ndk_eig(2, ad, maxre, rad, ok)
    ad(:,:) = real(amat(:,:), DP)
    do kk = 1, 2
      ad(kk,kk) = ad(kk,kk) + 1.0_DP
    end do
    call ndk_eig(2, ad, maxre, rad_s, ok_s)
    call AssertEqual('filter eig: eigenvalues converged'//trim(label), .true., ok .and. ok_s)
    call ndk_eig_check('k2: DENS'//trim(label), amat, 2, ndk_coef, eig_c, eig_ref, rad, rad_s, &
                       real(DAMP_TOL, DP) * real(epsilon(1.0_RP), DP), real( maxval(ref_dens(KS:KE,IS,JS)) + 1.0_RP, DP ))
    deallocate(s, s0, mf, tf, mom)
  end subroutine check_ndk_eig_k2

  ! The derivative of order 2 lap - 1 of w (given at the faces KS to KE-1, KMAX >= 3) of the vertical filter of MOMZ,
  ! from its definition (issue #3971), at the levels KS+1 to KE-1: the first derivative (lap = 1) or the third
  ! derivative (even lap) of w mirrored about its first and last levels, then (lap - 1) / 2 or lap / 2 - 1 times the
  ! fourth derivative of these data at the full levels, odd about the levels of w KS and KE-1, all by nested
  ! differences on the grid mirrored about these levels (the spacings CDZ(KS+1) to CDZ(KE-1) between the levels of w
  ! reflected about them, and the spacings of the full levels FDZ(KS+1) to FDZ(KE-2) inside and, across the levels of
  ! w KS and KE-1, twice the distances of the full levels KS+1 and KE-1 from them, 2 (CZ(KS+1) - FZ(KS)) and
  ! 2 (FZ(KE-1) - CZ(KE-1)), reflected; issue #4018: before, the means of the CDZ, equal only with the centres at the
  ! midpoints; issue #4049: before, CDZ(KS+1) and CDZ(KE-1), equal only with the centres at the midpoints; issue #4056:
  ! before, the third derivative with the spacings of the real grid CDZ(KS), FDZ(KS), CDZ(KE) and FDZ(KE-1)). The
  ! spacings across the levels of w are taken from the positions directly, not in the form of the kernel (CDZ plus
  ! twice the offset of the centre from the midpoint; the two differ by the rounding of the stored positions): do not
  ! copy the form of the kernel here. The controls: ctl = 1, the fourth derivatives with the spacings of data at the
  ! faces, CDZ(k+1) and FDZ(k) for the level k (before issue #3971); ctl = 2, the third derivative (even lap) with the
  ! spacings of the real grid (before issue #4056); ctl = 0: the definition
  subroutine ndk_dmom(lap, w, ctl, d)
    integer, intent(in) :: lap
    real(RP), intent(in) :: w(KA)
    integer, intent(in) :: ctl
    real(RP), intent(out) :: d(KA)
    real(RP) :: we(KS-1:KE), g1(KS:KE), g2(KS-1:KE)
    real(RP) :: e(KS-2:KE+2), h1(KS-1:KE), h2(KS:KE), h3(KS:KE-1), dd(KS+1:KE-1)
    real(RP) :: cm(KS-1:KE+1), fm(KS-1:KE)
    logical :: old
    integer :: nw, np, kk, r, it, niter

    old = ( ctl == 1 )
    nw = KE - KS     ! the levels of w
    np = nw - 1      ! the levels of the inner data, KS+1 to KE-1, and the spacings between the levels of w
    ! w mirrored about its first and last levels
    do kk = KS-1, KE
      r = modulo( kk - KS, 2*np )
      if ( r > np ) r = 2*np - r
      we(kk) = w(KS+r)
    end do
    ! the spacings of the mirrored grid: cm(k) between the levels of w k-1 and k, fm(k) between the full levels k and k+1
    do kk = KS-1, KE+1
      r = modulo( kk - (KS+1), 2*np )
      if ( r >= np ) r = 2*np - 1 - r
      cm(kk) = CDZ(KS+1+r)
    end do
    ! fm (issue #4018, #4049): FDZ inside, and the distances across the levels of w KS and KE-1 of the grid mirrored
    ! about them, mirrored
    do kk = KS+1, KE-2
      fm(kk) = FDZ(kk)
    end do
    fm(KS  ) = 2.0_RP * ( CZ(KS+1) - FZ(KS  ) )
    fm(KE-1) = 2.0_RP * ( FZ(KE-1) - CZ(KE-1) )
    fm(KS-1) = fm(KS+1)
    fm(KE  ) = fm(KE-2)
    if ( mod(lap,2) == 1 ) then
      do kk = KS+1, KE-1
        dd(kk) = ( we(kk) - we(kk-1) ) / CDZ(kk)
      end do
      niter = lap / 2
    else
      do kk = KS, KE
        if ( ctl == 2 ) then
          g1(kk) = ( we(kk) - we(kk-1) ) / CDZ(kk)
        else
          g1(kk) = ( we(kk) - we(kk-1) ) / cm(kk)
        end if
      end do
      do kk = KS, KE-1
        if ( ctl == 2 ) then
          g2(kk) = ( g1(kk+1) - g1(kk) ) / FDZ(kk)
        else
          g2(kk) = ( g1(kk+1) - g1(kk) ) / fm(kk)
        end if
      end do
      do kk = KS+1, KE-1
        dd(kk) = ( g2(kk) - g2(kk-1) ) / CDZ(kk)
      end do
      niter = lap / 2 - 1
    end if
    do it = 1, niter
      ! the data odd about the levels of w KS and KE-1
      do kk = KS-2, KE+2
        r = modulo( kk - (KS+1), 2*np )
        if ( r < np ) then
          e(kk) = dd(KS+1+r)
        else
          e(kk) = - dd(KS+1+(2*np-1-r))
        end if
      end do
      do kk = KS-1, KE
        if ( old ) then
          h1(kk) = ( e(kk+1) - e(kk) ) / CDZ(kk+1)
        else
          h1(kk) = ( e(kk+1) - e(kk) ) / fm(kk)
        end if
      end do
      do kk = KS, KE
        if ( old ) then
          h2(kk) = ( h1(kk) - h1(kk-1) ) / FDZ(kk)
        else
          h2(kk) = ( h1(kk) - h1(kk-1) ) / cm(kk)
        end if
      end do
      do kk = KS, KE-1
        if ( old ) then
          h3(kk) = ( h2(kk+1) - h2(kk) ) / CDZ(kk+1)
        else
          h3(kk) = ( h2(kk+1) - h2(kk) ) / fm(kk)
        end if
      end do
      do kk = KS+1, KE-1
        if ( old ) then
          dd(kk) = ( h3(kk) - h3(kk-1) ) / FDZ(kk)
        else
          dd(kk) = ( h3(kk) - h3(kk-1) ) / cm(kk)
        end if
      end do
    end do
    d(:) = 0.0_RP
    d(KS+1:KE-1) = dd(KS+1:KE-1)
  end subroutine ndk_dmom

  ! The largest real part and the largest modulus of the eigenvalues of the real matrix a(n,n) (destroyed): balanced,
  ! reduced to the Hessenberg form by elimination and solved by the QR iteration with double shifts (as balanc,
  ! elmhes and hqr of Numerical Recipes), in double precision; ok = .false. if the iteration does not converge
  subroutine ndk_eig(n, a, maxre, rad, ok)
    integer, intent(in) :: n
    real(DP), intent(inout) :: a(n,n)
    real(DP), intent(out) :: maxre, rad
    logical, intent(out) :: ok
    real(DP) :: wr(n), wi(n)
    real(DP) :: c, r, f, g, s, x, y, z, p, q, t, u, v, w, anorm
    logical :: done
    integer :: i, j, k, l, m, nn, its

    ! balance by powers of 2 (exact)
    done = .false.
    do while ( .not. done )
      done = .true.
      do i = 1, n
        c = 0.0_DP
        r = 0.0_DP
        do j = 1, n
          if ( j /= i ) then
            c = c + abs(a(j,i))
            r = r + abs(a(i,j))
          end if
        end do
        if ( c /= 0.0_DP .and. r /= 0.0_DP ) then
          g = r / 2.0_DP
          f = 1.0_DP
          s = c + r
          do while ( c < g )
            f = f * 2.0_DP
            c = c * 4.0_DP
          end do
          g = r * 2.0_DP
          do while ( c > g )
            f = f / 2.0_DP
            c = c / 4.0_DP
          end do
          if ( ( c + r ) / f < 0.95_DP * s ) then
            done = .false.
            a(i,:) = a(i,:) / f
            a(:,i) = a(:,i) * f
          end if
        end if
      end do
    end do

    ! the Hessenberg form by elimination with pivoting
    do m = 2, n-1
      x = 0.0_DP
      i = m
      do j = m, n
        if ( abs(a(j,m-1)) > abs(x) ) then
          x = a(j,m-1)
          i = j
        end if
      end do
      if ( i /= m ) then
        do j = m-1, n
          y = a(i,j)
          a(i,j) = a(m,j)
          a(m,j) = y
        end do
        do j = 1, n
          y = a(j,i)
          a(j,i) = a(j,m)
          a(j,m) = y
        end do
      end if
      if ( x /= 0.0_DP ) then
        do i = m+1, n
          y = a(i,m-1)
          if ( y /= 0.0_DP ) then
            y = y / x
            a(i,m-1) = y
            do j = m, n
              a(i,j) = a(i,j) - y * a(m,j)
            end do
            do j = 1, n
              a(j,m) = a(j,m) + y * a(j,i)
            end do
          end if
        end do
      end if
    end do
    do j = 1, n
      do i = j+2, n
        a(i,j) = 0.0_DP
      end do
    end do

    ! the QR iteration
    ok = .true.
    anorm = 0.0_DP
    do i = 1, n
      do j = max(i-1,1), n
        anorm = anorm + abs(a(i,j))
      end do
    end do
    nn = n
    t = 0.0_DP
    its = 0
    do while ( nn >= 1 )
      ! a small subdiagonal element
      l = 1
      do k = nn, 2, -1
        s = abs(a(k-1,k-1)) + abs(a(k,k))
        if ( s == 0.0_DP ) s = anorm
        if ( abs(a(k,k-1)) + s == s ) then
          a(k,k-1) = 0.0_DP
          l = k
          exit
        end if
      end do
      x = a(nn,nn)
      if ( l == nn ) then
        ! one root
        wr(nn) = x + t
        wi(nn) = 0.0_DP
        nn = nn - 1
        its = 0
        cycle
      end if
      y = a(nn-1,nn-1)
      w = a(nn,nn-1) * a(nn-1,nn)
      if ( l == nn-1 ) then
        ! two roots
        p = 0.5_DP * ( y - x )
        q = p**2 + w
        z = sqrt(abs(q))
        x = x + t
        if ( q >= 0.0_DP ) then
          z = p + sign(z,p)
          wr(nn) = x + z
          wr(nn-1) = wr(nn)
          if ( z /= 0.0_DP ) wr(nn) = x - w / z
          wi(nn) = 0.0_DP
          wi(nn-1) = 0.0_DP
        else
          wr(nn) = x + p
          wr(nn-1) = wr(nn)
          wi(nn) = z
          wi(nn-1) = -z
        end if
        nn = nn - 2
        its = 0
        cycle
      end if
      if ( its == 60 ) then
        ok = .false.
        exit
      end if
      if ( its == 10 .or. its == 20 ) then
        ! exceptional shift
        t = t + x
        do i = 1, nn
          a(i,i) = a(i,i) - x
        end do
        s = abs(a(nn,nn-1)) + abs(a(nn-1,nn-2))
        x = 0.75_DP * s
        y = x
        w = -0.4375_DP * s**2
      end if
      its = its + 1
      ! two consecutive small subdiagonal elements
      do m = nn-2, l, -1
        z = a(m,m)
        r = x - z
        s = y - z
        p = ( r * s - w ) / a(m+1,m) + a(m,m+1)
        q = a(m+1,m+1) - z - r - s
        r = a(m+2,m+1)
        s = abs(p) + abs(q) + abs(r)
        p = p / s
        q = q / s
        r = r / s
        if ( m == l ) exit
        u = abs(a(m,m-1)) * ( abs(q) + abs(r) )
        v = abs(p) * ( abs(a(m-1,m-1)) + abs(z) + abs(a(m+1,m+1)) )
        if ( u + v == v ) exit
      end do
      do i = m+2, nn
        a(i,i-2) = 0.0_DP
        if ( i /= m+2 ) a(i,i-3) = 0.0_DP
      end do
      ! the double QR step on the rows l to nn and the columns m to nn
      do k = m, nn-1
        if ( k /= m ) then
          p = a(k,k-1)
          q = a(k+1,k-1)
          r = 0.0_DP
          if ( k /= nn-1 ) r = a(k+2,k-1)
          x = abs(p) + abs(q) + abs(r)
          if ( x /= 0.0_DP ) then
            p = p / x
            q = q / x
            r = r / x
          end if
        end if
        s = sign(sqrt(p**2+q**2+r**2), p)
        if ( s /= 0.0_DP ) then
          if ( k == m ) then
            if ( l /= m ) a(k,k-1) = - a(k,k-1)
          else
            a(k,k-1) = - s * x
          end if
          p = p + s
          x = p / s
          y = q / s
          z = r / s
          q = q / p
          r = r / p
          do j = k, nn
            p = a(k,j) + q * a(k+1,j)
            if ( k /= nn-1 ) then
              p = p + r * a(k+2,j)
              a(k+2,j) = a(k+2,j) - p * z
            end if
            a(k+1,j) = a(k+1,j) - p * y
            a(k,j) = a(k,j) - p * x
          end do
          do i = l, min(nn,k+3)
            p = x * a(i,k) + y * a(i,k+1)
            if ( k /= nn-1 ) then
              p = p + z * a(i,k+2)
              a(i,k+2) = a(i,k+2) - p * r
            end if
            a(i,k+1) = a(i,k+1) - p * q
            a(i,k) = a(i,k) - p
          end do
        end if
      end do
    end do

    maxre = -huge(1.0_DP)
    rad = 0.0_DP
    if ( ok ) then
      do i = 1, n
        maxre = max(maxre, wr(i))
        rad = max(rad, sqrt(wr(i)**2 + wi(i)**2))
      end do
    end if
  end subroutine ndk_eig

  ! The density nudging of the column-mass anomaly (scale_atmos_dyn_denscol) on synthetic fields
  ! (thickness and volume of the cells varying in i and j, a reference density varying in k, i and j,
  ! a coefficient with a non-uniform lateral part and, if sponge, an upper sponge above it), compared
  ! cell by cell with a direct calculation in double precision with plain sums; its total over the
  ! domain is zero. The halos outside the domain (not periodic) are not filled, as those of the
  ! reference density in the model.
  subroutine check_denscol_operator(sponge)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    logical, intent(in) :: sponge
    real(RP), parameter :: fact = 0.2_RP
    real(RP), allocatable :: a(:,:,:), fz3(:,:,:), vol3(:,:,:), rd(:,:,:), e(:,:,:), dz3(:,:,:)
    real(RP), allocatable :: nt(:,:,:), wk(:,:,:)
    real(DP), allocatable :: ac(:,:), wd(:,:,:), gc(:,:,:), ge(:,:,:), rt(:,:,:), r2d(:,:,:), nref(:,:,:)
    real(DP) :: sbuf(4), rbuf(4), dbar, dbar_ref, wsum, dsum, tol, tol0
    real(DP) :: almax
    integer :: i0, i1, ierr
    character(len=64) :: label

    write(label,'(a,l1,a)') ' (sponge=', sponge, ')'
    allocate(a(KA,IA,JA), fz3(0:KA,IA,JA), vol3(KA,IA,JA), rd(KA,IA,JA), e(KA,IA,JA), dz3(KA,IA,JA))
    allocate(nt(KA,IA,JA), wk(KA,IA,JA))
    allocate(ac(IA,JA), wd(KA,IA,JA), gc(KA,IA,JA), ge(KA,IA,JA), rt(KA,IA,JA), r2d(KA,IA,JA), nref(KA,IA,JA))
    a = 0.0_RP; dz3 = 0.0_RP; rd = 0.0_RP; e = 0.0_RP; vol3 = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      dz3(k,i,j) = 100.0_RP + 20.0_RP * real(k-KS,RP) + 10.0_RP * sin(real(i+2*j+PRC_myrank,RP))
      vol3(k,i,j) = dz3(k,i,j) * 2.5E5_RP * ( 1.0_RP + 0.1_RP * cos(real(3*i+j+PRC_myrank,RP)) )
      rd(k,i,j) = 1.2_RP - 0.05_RP * real(k-KS,RP) + 0.01_RP * sin(real(i+j+k+PRC_myrank,RP))
      e(k,i,j) = 0.01_RP * ( sin(0.9_RP*real(i,RP) + 1.7_RP*real(j,RP) + 0.3_RP*real(k,RP) + real(PRC_myrank,RP)) + 0.3_RP )
      ! lateral part: zero in some columns
      a(k,i,j) = max( 0.0_RP, 1.0E-2_RP * sin(1.3_RP*real(i,RP) + 0.7_RP*real(j,RP) + real(PRC_myrank,RP)) )
      if ( sponge .and. k > KE-3 ) a(k,i,j) = max( a(k,i,j), 2.0E-2_RP * real(k-KE+3,RP) / 3.0_RP )
    end do
    end do
    end do
    call COMM_vars8(dz3, 1)
    call COMM_vars8(rd, 2)
    call COMM_vars8(e, 3)
    call COMM_vars8(a, 4)
    call COMM_wait(dz3, 1, .false.)
    call COMM_wait(rd, 2, .false.)
    call COMM_wait(e, 3, .false.)
    call COMM_wait(a, 4, .false.)
    fz3 = 0.0_RP
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
      fz3(k,i,j) = fz3(k-1,i,j) + dz3(k,i,j)
    end do
    end do
    end do

    call ATMOS_DYN_denscol_setup(a, fz3, vol3)
    call ATMOS_DYN_denscol_weight(rd, fact, PRC_TwoD)
    call ATMOS_DYN_denscol_tend(nt, e, a, fact, PRC_TwoD, wk, dbar)
    call ATMOS_DYN_denscol_finalize

    ! the direct calculation
    i0 = max(IS-1,1)
    i1 = min(IE+1,IA)
    wd = 0.0_DP; gc = 0.0_DP; ge = 0.0_DP; rt = 0.0_DP; r2d = 0.0_DP; nref = 0.0_DP
    do j = 1, JA
    do i = 1, IA
      ac(i,j) = minval( real(a(KS:KE,i,j),DP) )
    end do
    end do
    ! the weights where the reference density is defined (not in the halo outside the domain,
    ! where those of the adjacent inner columns are used)
    do j = merge(JS-1, JS, PRC_HAS_S), merge(JE+1, JE, PRC_HAS_N)
    do i = merge(i0, IS, PRC_HAS_W .or. PRC_TwoD), merge(i1, IE, PRC_HAS_E .or. PRC_TwoD)
      wsum = 0.0_DP
      do k = KS, KE
        wsum = wsum + real(rd(k,i,j),DP) * real(dz3(k,i,j),DP)
      end do
      do k = KS, KE
        wd(k,i,j) = real(rd(k,i,j),DP) / wsum
      end do
    end do
    end do
    if ( .not. PRC_TwoD .and. .not. PRC_HAS_W ) wd(:,IS-1,JS:JE) = wd(:,IS,JS:JE)
    if ( .not. PRC_TwoD .and. .not. PRC_HAS_E ) wd(:,IE+1,JS:JE) = wd(:,IE,JS:JE)
    if ( .not. PRC_HAS_S ) wd(:,IS:IE,JS-1) = wd(:,IS:IE,JS)
    if ( .not. PRC_HAS_N ) wd(:,IS:IE,JE+1) = wd(:,IS:IE,JE)
    do j = JS-1, JE+1
    do i = i0, i1
      dsum = 0.0_DP
      do k = KS, KE
        dsum = dsum + real(e(k,i,j),DP) * real(dz3(k,i,j),DP)
      end do
      do k = KS, KE
        gc(k,i,j) = wd(k,i,j) * dsum
        ge(k,i,j) = real(e(k,i,j),DP)
      end do
    end do
    end do
    sbuf = 0.0_DP
    almax = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      rt(k,i,j) = ac(i,j) * smoother(gc, k, i, j) + ( real(a(k,i,j),DP) - ac(i,j) ) * smoother(ge, k, i, j)
      r2d(k,i,j) = ac(i,j) * smoother(wd, k, i, j)
      sbuf(1) = sbuf(1) + real(vol3(k,i,j),DP) * rt(k,i,j)
      sbuf(2) = sbuf(2) + real(vol3(k,i,j),DP) * r2d(k,i,j)
      almax = max( almax, real(a(k,i,j),DP) - ac(i,j) )
    end do
    end do
    end do
    call MPI_Allreduce(sbuf, rbuf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    dbar_ref = rbuf(1) / rbuf(2)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      nref(k,i,j) = - ( rt(k,i,j) - dbar_ref * r2d(k,i,j) )
    end do
    end do
    end do

    ! the level-wise part is present only with the sponge
    sbuf(1) = almax
    call MPI_Allreduce(sbuf, rbuf, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    call AssertEqual('Column-mass anomaly: level-wise part'//trim(label), sponge, rbuf(1) > 0.0_DP)

    tol  = merge(1.0E-10_DP, 1.0E-4_DP, RP == DP)
    tol0 = merge(1.0E-12_DP, 1.0E-5_DP, RP == DP)
    sbuf(1) = maxval( abs( real(nt(KS:KE,IS:IE,JS:JE),DP) - nref(KS:KE,IS:IE,JS:JE) ) )
    sbuf(2) = maxval( abs( nref(KS:KE,IS:IE,JS:JE) ) )
    call MPI_Allreduce(sbuf, rbuf, 2, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    LOG_INFO("check_denscol_operator",*) 'sponge: ', sponge, ', max error: ', rbuf(1), ', max |N|: ', rbuf(2), &
                                         ', Dbar: ', dbar, dbar_ref
    call AssertEqual('Column-mass anomaly: tendency'//trim(label), .true., rbuf(1) <= tol * rbuf(2))
    call AssertEqual('Column-mass anomaly: Dbar'//trim(label), .true., abs(dbar - dbar_ref) <= tol * abs(dbar_ref))
    sbuf(1) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * real(nt(KS:KE,IS:IE,JS:JE),DP) )
    sbuf(2) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * abs(real(nt(KS:KE,IS:IE,JS:JE),DP)) )
    call MPI_Allreduce(sbuf, rbuf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    LOG_INFO("check_denscol_operator",*) 'sum(V N): ', rbuf(1), ', sum(V |N|): ', rbuf(2)
    call AssertEqual('Column-mass anomaly: active'//trim(label), .true., rbuf(2) > 0.0_DP)
    call AssertEqual('Column-mass anomaly: zero total'//trim(label), .true., abs(rbuf(1)) <= tol0 * rbuf(2))

    deallocate(a, fz3, vol3, rd, e, dz3, nt, wk, ac, wd, gc, ge, rt, r2d, nref)
  end subroutine check_denscol_operator

  ! S[g] = g - smoother(g) of the density nudging, in double precision
  real(DP) function smoother(g, k, i, j)
    real(DP), intent(in) :: g(KA,IA,JA)
    integer, intent(in) :: k, i, j
    real(DP), parameter :: fact = 0.2_DP
    if ( PRC_TwoD ) then
      smoother = g(k,i,j) - ( g(k,i,j-1) + g(k,i,j+1) - g(k,i,j)*2.0_DP ) * 0.25_DP * fact
    else
      smoother = g(k,i,j) - ( g(k,i-1,j) + g(k,i+1,j) + g(k,i,j-1) + g(k,i,j+1) - g(k,i,j)*4.0_DP ) * 0.125_DP * fact
    end if
  end function smoother

  ! The density nudging of the column-mass anomaly in the dynamics (one EULER large step from rest,
  ! BND_SMOOTHER_FACT = 0.2): A with the option, B without the density nudging, and C with the
  ! level-wise nudging of the same coefficient. A changes the density (alpha dt e / DENS ~ 1e-2), and
  ! not the total mass (the mass flux at the boundaries does not depend on the nudging), unlike C.
  subroutine check_denscol_dyn
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    real(RP), allocatable :: dens_b(:,:,:), dens_c(:,:,:), dens_a(:,:,:), alpha_d(:,:,:)
    real(RP), allocatable :: fz3(:,:,:), vol3(:,:,:)
    real(DP) :: sbuf(4), rbuf(4), tol, xbuf(1), x_max(1)
    integer :: ierr

    allocate(dens_b(KA,IA,JA), dens_c(KA,IA,JA), dens_a(KA,IA,JA), alpha_d(KA,IA,JA))
    allocate(fz3(0:KA,IA,JA), vol3(KA,IA,JA))
    alpha_d = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      alpha_d(k,i,j) = 0.1_RP * ( 0.5_RP + 0.5_RP * sin(1.3_RP*real(i,RP) + 0.7_RP*real(j,RP) + real(PRC_myrank,RP)) )
      if ( k > KE-3 ) alpha_d(k,i,j) = max( alpha_d(k,i,j), 0.2_RP )
    end do
    end do
    end do
    call COMM_vars8(alpha_d, 1)
    call COMM_wait(alpha_d, 1, .false.)
    do j = 1, JA
    do i = 1, IA
      fz3(:,i,j) = FZ(:)
      do k = 1, KA
        vol3(k,i,j) = CDZ(k) * CDX(i) * CDY(j)
      end do
    end do
    end do

    call ATMOS_DYN_Tinteg_large_setup('EULER')
    averaging = .false.
    bnd_fact = 0.2_RP

    call initialize_denscol(alpha_d, 0.0_RP)
    call advance(.false., .false., 0.0_RP, 0.0_RP)
    dens_b = state(:,:,:,1)

    call initialize_denscol(alpha_d, 1.0_RP)
    call advance(.false., .false., 0.0_RP, 0.0_RP)
    dens_c = state(:,:,:,1)

    call initialize_denscol(alpha_d, 1.0_RP)
    call ATMOS_DYN_denscol_setup(alpha(:,:,:,1), fz3, vol3)
    call advance(.false., .false., 0.0_RP, 0.0_RP)
    call ATMOS_DYN_denscol_finalize
    dens_a = state(:,:,:,1)

    tol = merge(1.0E-10_DP, 1.0E-4_DP, RP == DP)
    sbuf(1) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * real(dens_a(KS:KE,IS:IE,JS:JE) - dens_b(KS:KE,IS:IE,JS:JE),DP) )
    sbuf(2) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * abs(real(dens_a(KS:KE,IS:IE,JS:JE) - dens_b(KS:KE,IS:IE,JS:JE),DP)) )
    sbuf(3) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * real(dens_c(KS:KE,IS:IE,JS:JE) - dens_b(KS:KE,IS:IE,JS:JE),DP) )
    sbuf(4) = sum( real(vol3(KS:KE,IS:IE,JS:JE),DP) * abs(real(dens_c(KS:KE,IS:IE,JS:JE) - dens_b(KS:KE,IS:IE,JS:JE),DP)) )
    call MPI_Allreduce(sbuf, rbuf, 4, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
    xbuf(1) = maxval( abs( dens_a(KS:KE,IS:IE,JS:JE) - dens_b(KS:KE,IS:IE,JS:JE) ) )
    call MPI_Allreduce(xbuf, x_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    LOG_INFO("check_denscol_dyn",*) 'sum(V (A-B)): ', rbuf(1), ', sum(V |A-B|): ', rbuf(2), &
                                    ', sum(V (C-B)): ', rbuf(3), ', sum(V |C-B|): ', rbuf(4), ', max |A-B|: ', x_max(1)
    call AssertEqual('Column-mass anomaly in the dynamics: active', .true., x_max(1) > 1.0E-4_DP)
    call AssertEqual('Column-mass anomaly in the dynamics: total mass', .true., abs(rbuf(1)) <= tol * rbuf(2))
    call AssertEqual('Level-wise nudging in the dynamics: total mass changed', .true., abs(rbuf(3)) > tol * rbuf(4))

    ! the state of the other checks
    alpha(:,:,:,1) = 0.0_RP
    damp(:,:,:,1) = 0.0_RP
    bnd_fact = 0.0_RP
    deallocate(dens_b, dens_c, dens_a, alpha_d, fz3, vol3)
  end subroutine check_denscol_dyn

  ! rest, with the density of the boundary data DENS - e (e / DENS ~ 0.1, varying in k, i and j)
  ! and the coefficient of the density nudging alpha_d * fa
  subroutine initialize_denscol(alpha_d, fa)
    real(RP), intent(in) :: alpha_d(KA,IA,JA)
    real(RP), intent(in) :: fa
    call initialize(.false.)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      damp(k,i,j,1) = state(k,i,j,1) &
                    * ( 1.0_RP - 0.1_RP * ( 0.5_RP + 0.5_RP * cos(0.8_RP*real(i,RP) + 1.1_RP*real(j,RP) &
                                                                + 0.2_RP*real(k,RP) + real(PRC_myrank,RP)) ) )
    end do
    end do
    end do
    call COMM_vars8(damp(:,:,:,1), 1)
    call COMM_wait(damp(:,:,:,1), 1, .false.)
    alpha(:,:,:,1) = alpha_d(:,:,:) * fa
  end subroutine initialize_denscol

  ! The initial state of the checks of the map factors in 2-D (#3796): smooth functions of k and of
  ! the global y, periodic in y (the halos have the values of the neighbouring process); MOMZ is zero
  ! at the bottom and top boundaries. All the variables and the advected tracers vary in y and z.
  subroutine initialize_mapf
    real(RP) :: ay, ayv, zc, zf
    integer :: jg
    call initialize(.false.)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      jg = JS_inG + j - JS
      ay  = 2.0_RP * acos(-1.0_RP) * real(jg,RP) / real(JMAXG,RP)
      ayv = 2.0_RP * acos(-1.0_RP) * ( real(jg,RP) + 0.5_RP ) / real(JMAXG,RP)
      zc  = acos(-1.0_RP) * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP)
      zf  = acos(-1.0_RP) * real(k-KS+1,RP) / real(KMAX,RP)
      state(k,i,j,1) = 1.25_RP * ( 1.0_RP + 0.01_RP * sin(ay) * cos(zc) )
      if ( k >= KS .and. k < KE ) then
        state(k,i,j,2) = 0.2_RP * sin(ay + 0.4_RP) * sin(zf)
      else
        state(k,i,j,2) = 0.0_RP
      end if
      state(k,i,j,3) = state(k,i,j,1) * ( 5.0_RP + 3.0_RP * sin(ay + 0.3_RP) * cos(zc) )
      state(k,i,j,4) = 1.25_RP * ( 8.0_RP * cos(ayv) + 2.0_RP * sin(zc) )
      state(k,i,j,5) = state(k,i,j,1) * ( 300.0_RP + 2.0_RP * cos(ay + 0.5_RP) + 3.0_RP * real(k-KS,RP) )
      do iq = 1, QA
        q(k,i,j,iq) = ( 0.01_RP + 0.002_RP * real(iq,RP) ) &
                    * ( 1.0_RP + 0.3_RP * sin(ay + 0.7_RP * real(iq,RP)) * cos(zc + 0.2_RP * real(iq,RP)) )
      end do
    end do
    end do
    end do
    ref_dens(:,:,:) = state(:,:,:,1)
    ref_pott(:,:,:) = state(:,:,:,5) / state(:,:,:,1)
  end subroutine initialize_mapf

  ! The map factors of the checks in 2-D: uniform (m1u in x, m2u in y) or, with varying, smooth
  ! periodic functions of the global y between 0.9 and 1.6 (m1 between 0.8 and 1.8 with amp1 = 0.5,
  ! the amplitude of m1, 0.3 if not present), the values at XV half a cell north of those at XY
  ! (UY and UV are XY and XV in 2-D). The metric module is set up again with them and coriolis, as in
  ! ATMOS_DYN_setup, and the metric of the mass-flux form (the new variables of the large step).
  subroutine set_mapf(varying, m1u, m2u, amp1)
    use scale_atmos_dyn_fvm_metric, only: ATMOS_DYN_FVM_metric_setup, ATMOS_DYN_FVM_metric_finalize
    use scale_atmos_dyn_fvm_metric_massflux, only: ATMOS_DYN_FVM_metric_massflux_setup, &
       ATMOS_DYN_FVM_metric_massflux_finalize
    logical, intent(in) :: varying
    real(RP), intent(in) :: m1u, m2u
    real(RP), intent(in), optional :: amp1
    real(RP) :: ay, a1
    integer :: jg, n
    a1 = 0.3_RP
    if ( present(amp1) ) a1 = amp1
    do n = 1, I_XY_MAX
    do j = 1, JA
    do i = 1, IA
      if ( varying ) then
        jg = JS_inG + j - JS
        ay = 2.0_RP * acos(-1.0_RP) * ( real(jg,RP) + merge(0.5_RP, 0.0_RP, n == I_XV) ) / real(JMAXG,RP)
        mapf(i,j,1,n) = 1.3_RP + a1 * sin(ay + 0.2_RP)
        mapf(i,j,2,n) = 1.1_RP + 0.2_RP * cos(ay - 0.4_RP)
      else
        mapf(i,j,1,n) = m1u
        mapf(i,j,2,n) = m2u
      end if
    end do
    end do
    end do
    call ATMOS_DYN_FVM_metric_finalize
    ! the metric of the mass-flux form for the schemes that integrate the new variables (the FVM dynamical cores;
    ! issue #3869), as in ATMOS_DYN_setup
    call ATMOS_DYN_FVM_metric_setup(coriolis, mapf, gsqrt, CDZ, RCDX, RCDY, RFDX, RFDY)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_massflux_setup(gsqrt, mapf, CDZ, CDX, CDY, FDZ, FDX, FDY, PRC_TwoD, &
         J33G=1.0_RP, J13G=j13g, J23G=j23g)
  end subroutine set_mapf

  ! The map factors in 2-D (#3796) under a uniform m1: in 2-D there is no derivative in x, so that a
  ! uniform m1 cancels (the fluxes in y and z are divided by m1, and their divergence multiplied by
  ! m1 m2). One EULER large step from the state of initialize_mapf with (m1, m2) = (2, 1) must be that
  ! with the map factors of 1, for DENS, MOMZ, MOMX, MOMY, RHOT and the advected tracers, to the
  ! round-off (relative to the change in the step); the factor 2 is a power of two.
  ! fct: FCT of the tracers and, in FVM-HEVE, of the momentum and RHOT (HEVI and HEVI-SplitExplicit
  ! ignore FLAG_FCT_MOMENTUM and FLAG_FCT_T). The numerical diffusion is off (ND_COEF = ND_COEF_Q = 0):
  ! that of the momentum and RHOT enters their fluxes without the factor 1 / MAPF.
  subroutine check_mapf_uniform(fct)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    logical, intent(in) :: fct
    real(RP), parameter :: TOL = 1.0E3_RP * epsilon(1.0_RP)
    character(len=4), parameter :: VNAME(5) = [ character(len=4) :: 'DENS', 'MOMZ', 'MOMX', 'MOMY', 'RHOT' ]
    real(RP), allocatable :: state0(:,:,:,:), q0s(:,:,:,:), state1(:,:,:,:), q1(:,:,:,:)
    real(DP) :: sbuf(2*(5+QA)), rbuf(2*(5+QA))
    integer :: n, kee, ierr
    character(len=64) :: label
    allocate(state0(KA,IA,JA,5), q0s(KA,IA,JA,QA), state1(KA,IA,JA,5), q1(KA,IA,JA,QA))
    write(label,'(a,l1,a)') ' (2-D, uniform map factors, FCT=', fct, ')'
    call ATMOS_DYN_Tinteg_large_setup('EULER')
    averaging = .false.

    ! with the map factors of 1
    call set_mapf(.false., 1.0_RP, 1.0_RP)
    call initialize_mapf
    state0 = state
    q0s = q
    call advance(.false., fct, 0.0_RP, 0.0_RP, fct)
    state1 = state
    q1 = q
    ! with (m1, m2) = (2, 1)
    call set_mapf(.false., 2.0_RP, 1.0_RP)
    call initialize_mapf
    call advance(.false., fct, 0.0_RP, 0.0_RP, fct)
    call set_mapf(.false., 1.0_RP, 1.0_RP)

    sbuf(:) = 0.0_DP
    do n = 1, 5
      kee = merge(KE-1, KE, n == 2)
      sbuf(n)   = maxval(abs(real(state(KS:kee,IS:IE,JS:JE,n),DP) - real(state1(KS:kee,IS:IE,JS:JE,n),DP)))
      sbuf(5+QA+n) = maxval(abs(real(state1(KS:kee,IS:IE,JS:JE,n),DP) - real(state0(KS:kee,IS:IE,JS:JE,n),DP)))
    end do
    do iq = 1, QA
      if ( .not. TRACER_ADVC(iq) ) cycle
      sbuf(5+iq)      = maxval(abs(real(q(KS:KE,IS:IE,JS:JE,iq),DP) - real(q1(KS:KE,IS:IE,JS:JE,iq),DP)))
      sbuf(10+QA+iq)  = maxval(abs(real(q1(KS:KE,IS:IE,JS:JE,iq),DP) - real(q0s(KS:KE,IS:IE,JS:JE,iq),DP)))
    end do
    call MPI_Allreduce(sbuf, rbuf, 2*(5+QA), MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
    LOG_INFO("check_mapf_uniform",*) trim(label), ' difference / change in the step of DENS, MOMZ, MOMX, MOMY, RHOT: ', &
                                     rbuf(1:5) / rbuf(5+QA+1:10+QA)
    do n = 1, 5
      call AssertEqual('Map factors: active step of '//trim(VNAME(n))//trim(label), .true., rbuf(5+QA+n) > 0.0_DP)
      call AssertEqual('Map factors: uniform m1 cancels in '//trim(VNAME(n))//trim(label), .true., &
           rbuf(n) <= real(TOL,DP) * rbuf(5+QA+n))
    end do
    do iq = 1, QA
      if ( .not. TRACER_ADVC(iq) ) cycle
      LOG_INFO("check_mapf_uniform",*) trim(label), ' difference / change in the step of ', trim(TRACER_NAME(iq)), &
                                       ': ', rbuf(5+iq) / rbuf(10+QA+iq)
      call AssertEqual('Map factors: active step of '//trim(TRACER_NAME(iq))//trim(label), .true., rbuf(10+QA+iq) > 0.0_DP)
      call AssertEqual('Map factors: uniform m1 cancels in '//trim(TRACER_NAME(iq))//trim(label), .true., &
           rbuf(5+iq) <= real(TOL,DP) * rbuf(10+QA+iq))
    end do
    deallocate(state0, q0s, state1, q1)
  end subroutine check_mapf_uniform

  ! The map factors in 2-D (#3796) varying in y (set_mapf): one EULER large step from the state of
  ! initialize_mapf (periodic in y, no flux at the bottom and top) must conserve the totals of DENS,
  ! RHOT and DENS * QTRC of the advected tracers over the volume of the cells,
  ! GSQRT / ( m1 m2 ) CDZ CDX CDY, to the round-off (relative to the total of the absolute values).
  ! Only a varying m1 checks the weight of the divergence in y. With m1 varying, the total of MOMX
  ! (weight at UY, XY in 2-D) is not conserved: in 2-D its equation has the metric term with d(1/m1)/dy
  ! (#3805), whose total is checked by check_mapf_metric. A second step with m1 uniform (amp1 = 0, so that
  ! d(1/m1)/dy and the metric terms are exactly 0) and m2 varying checks the conservation of MOMX by the
  ! advection over the large step (several short steps), with the others. fct as in check_mapf_uniform.
  subroutine check_mapf_conserve(fct)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    use scale_atmos_dyn_fvm_metric, only: COEF_CF_U, COEF_CF_V
    logical, intent(in) :: fct
    real(DP), parameter :: TOL = 1.0E3_DP * real(epsilon(1.0_RP),DP)
    integer, parameter :: NV = 3 ! DENS, RHOT, MOMX
    real(DP) :: tot0(NV+QA), tot1(NV+QA), totabs(NV+QA), sbuf(NV+QA)
    character(len=H_SHORT) :: name(NV+QA)
    logical :: checked(NV+QA)
    integer :: n, pass, ierr
    character(len=64) :: label
    call ATMOS_DYN_Tinteg_large_setup('EULER')
    averaging = .false.

    do pass = 1, 2
      if ( pass == 1 ) then
        write(label,'(a,l1,a)') ' (2-D, map factors varying in y, FCT=', fct, ')'
        call set_mapf(.true., 1.0_RP, 1.0_RP)
      else
        write(label,'(a,l1,a)') ' (2-D, m1 uniform, m2 varying in y, FCT=', fct, ')'
        call set_mapf(.true., 1.0_RP, 1.0_RP, amp1 = 0.0_RP)
        call AssertEqual('Map factors: no metric term with m1 uniform'//trim(label), .true., &
             all(COEF_CF_U(4,IS,JS:JE) == 0.0_RP) .and. all(COEF_CF_V(4,IS,JS:JE) == 0.0_RP))
      end if
      call initialize_mapf
      call totals(tot0, totabs)
      call advance(.false., fct, 0.0_RP, 0.0_RP, fct)
      call totals(tot1, sbuf)
      call set_mapf(.false., 1.0_RP, 1.0_RP)

      sbuf(:) = tot0(:)
      call MPI_Allreduce(sbuf, tot0, NV+QA, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
      sbuf(:) = tot1(:)
      call MPI_Allreduce(sbuf, tot1, NV+QA, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
      sbuf(:) = totabs(:)
      call MPI_Allreduce(sbuf, totabs, NV+QA, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
      name(1) = 'DENS'
      name(2) = 'RHOT'
      name(3) = 'MOMX'
      checked(1:NV) = .true.
      checked(3) = pass == 2 ! with m1 varying, the metric term (check_mapf_metric)
      do iq = 1, QA
        name(NV+iq) = 'DENS*'//trim(TRACER_NAME(iq))
        checked(NV+iq) = TRACER_ADVC(iq)
      end do
      do n = 1, NV+QA
        if ( .not. checked(n) ) cycle
        LOG_INFO("check_mapf_conserve",*) trim(label), ' ', trim(name(n)), ': relative change of the total: ', &
                                          ( tot1(n) - tot0(n) ) / totabs(n)
        call AssertEqual('Map factors: conservation of '//trim(name(n))//trim(label), .true., &
             abs(tot1(n) - tot0(n)) <= TOL * totabs(n))
      end do
    end do
  end subroutine check_mapf_conserve

  ! The coefficients of the Coriolis and metric terms (COEF_CF_U, COEF_CF_V of the metric module) in 2-D
  ! (#3805), with the map factors and the Coriolis parameter varying in y: m1 m2, d(1/m1)/dy and the
  ! Coriolis parameter at (u,y) and (x,v) must be set on the column, and d(1/m2)/dx must be 0 (no
  ! derivative in x), as computed here: the copies and the zeros exactly, the others to the round-off
  ! (the metric module is another compilation unit, whose contraction or reciprocal may differ in the last
  ! bit; d(1/m1)/dy relative to the sum of the reciprocals); d(1/m1)/dy must not be zero, and must be
  ! exactly zero with the uniform map factors. coriolis and the map factors are restored (0 and 1).
  subroutine check_mapf_coef
    use scale_atmos_dyn_fvm_metric, only: COEF_CF_U, COEF_CF_V
    real(RP), parameter :: TOL = 10.0_RP * epsilon(1.0_RP)
    real(RP) :: ay, b
    integer :: jg
    logical :: ok(10)
    do j = 1, JA
    do i = 1, IA
      jg = JS_inG + j - JS
      ay = 2.0_RP * acos(-1.0_RP) * real(jg,RP) / real(JMAXG,RP)
      coriolis(i,j) = 1.0E-4_RP * ( 1.0_RP + 0.5_RP * sin(ay) )
    end do
    end do
    call set_mapf(.true., 1.0_RP, 1.0_RP)
    ok(:) = .true.
    do j = JS, JE
      ok(1) = ok(1) .and. COEF_CF_U(1,IS,j) == coriolis(IS,j)
      b = mapf(IS,j,1,I_UY) * mapf(IS,j,2,I_UY)
      ok(2) = ok(2) .and. abs(COEF_CF_U(2,IS,j) - b) <= TOL * abs(b)
      ok(3) = ok(3) .and. COEF_CF_U(3,IS,j) == 0.0_RP
      b = ( 1.0_RP/mapf(IS,j,1,I_UV) - 1.0_RP/mapf(IS,j-1,1,I_UV) ) * RCDY(j)
      ok(4) = ok(4) .and. abs(COEF_CF_U(4,IS,j) - b) &
                          <= TOL * ( 1.0_RP/mapf(IS,j,1,I_UV) + 1.0_RP/mapf(IS,j-1,1,I_UV) ) * RCDY(j)
      b = 0.5_RP * ( coriolis(IS,j+1) + coriolis(IS,j) )
      ok(5) = ok(5) .and. abs(COEF_CF_V(1,IS,j) - b) <= TOL * abs(b)
      b = mapf(IS,j,1,I_XV) * mapf(IS,j,2,I_XV)
      ok(6) = ok(6) .and. abs(COEF_CF_V(2,IS,j) - b) <= TOL * abs(b)
      ok(7) = ok(7) .and. COEF_CF_V(3,IS,j) == 0.0_RP
      b = ( 1.0_RP/mapf(IS,j+1,1,I_XY) - 1.0_RP/mapf(IS,j,1,I_XY) ) * RFDY(j)
      ok(8) = ok(8) .and. abs(COEF_CF_V(4,IS,j) - b) &
                          <= TOL * ( 1.0_RP/mapf(IS,j+1,1,I_XY) + 1.0_RP/mapf(IS,j,1,I_XY) ) * RFDY(j)
    end do
    ok(9)  = maxval(abs(COEF_CF_U(4,IS,JS:JE))) > 0.0_RP
    ok(10) = maxval(abs(COEF_CF_V(4,IS,JS:JE))) > 0.0_RP
    call AssertEqual('Map factors in 2-D: COEF_CF_U(1), f at (u,y)', .true., ok(1))
    call AssertEqual('Map factors in 2-D: COEF_CF_U(2), m1 m2 at (u,y)', .true., ok(2))
    call AssertEqual('Map factors in 2-D: COEF_CF_U(3), no d(1/m2)/dx', .true., ok(3))
    call AssertEqual('Map factors in 2-D: COEF_CF_U(4), d(1/m1)/dy at (u,y)', .true., ok(4))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(1), f at (x,v)', .true., ok(5))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(2), m1 m2 at (x,v)', .true., ok(6))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(3), no d(1/m2)/dx', .true., ok(7))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(4), d(1/m1)/dy at (x,v)', .true., ok(8))
    call AssertEqual('Map factors in 2-D: COEF_CF_U(4) not zero', .true., ok(9))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(4) not zero', .true., ok(10))
    call set_mapf(.false., 1.0_RP, 1.0_RP)
    call AssertEqual('Map factors in 2-D: COEF_CF_U(4) zero with uniform map factors', .true., &
         all(COEF_CF_U(4,IS,JS:JE) == 0.0_RP))
    call AssertEqual('Map factors in 2-D: COEF_CF_V(4) zero with uniform map factors', .true., &
         all(COEF_CF_V(4,IS,JS:JE) == 0.0_RP))
    coriolis(:,:) = 0.0_RP
    call set_mapf(.false., 1.0_RP, 1.0_RP)
  end subroutine check_mapf_coef

  ! The initial state of check_mapf_metric: that of initialize_mapf with MOMX = DENS ( 2 + 10 cos(y) (...) ),
  ! whose product with d(1/m1)/dy of set_mapf has a non-zero total, and MOMY = DENS ( 25 + 5 sin(z) ); with
  ! uonly, DENS and RHOT depend only on k, MOMZ = MOMY = 0, and the tracers are uniform.
  subroutine initialize_metric(uonly)
    logical, intent(in) :: uonly
    real(RP) :: ay, zc
    integer :: jg
    call initialize_mapf
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      jg = JS_inG + j - JS
      ay = 2.0_RP * acos(-1.0_RP) * real(jg,RP) / real(JMAXG,RP)
      zc = acos(-1.0_RP) * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP)
      if ( uonly ) then
        state(k,i,j,1) = 1.25_RP * ( 1.0_RP - 0.02_RP * real(k-KS,RP) )
        state(k,i,j,2) = 0.0_RP
        state(k,i,j,4) = 0.0_RP
        state(k,i,j,5) = state(k,i,j,1) * ( 300.0_RP + 3.0_RP * real(k-KS,RP) )
        ! the tracers uniform: the pressure depends on the water vapour
        do iq = 1, QA
          q(k,i,j,iq) = 0.01_RP + 0.002_RP * real(iq,RP)
        end do
      else
        state(k,i,j,4) = state(k,i,j,1) * ( 25.0_RP + 5.0_RP * sin(zc) )
      end if
      state(k,i,j,3) = state(k,i,j,1) * ( 2.0_RP + 10.0_RP * cos(ay + 0.2_RP) * ( 1.0_RP + 0.2_RP * cos(zc) ) )
    end do
    end do
    end do
    ref_dens(:,:,:) = state(:,:,:,1)
    ref_pott(:,:,:) = state(:,:,:,5) / state(:,:,:,1)
  end subroutine initialize_metric

  ! The metric terms of the momentum with d(1/m1)/dy in 2-D (#3805), which have only y derivatives:
  !   MOMX: M_u = - m1 m2 MOMX v d(1/m1)/dy,  MOMY: M_v = + m1 m2 rho u u d(1/m1)/dy,
  ! with the map factors varying in y (set_mapf, amp1 = 0.5) and no Coriolis force. One short EULER step
  ! (large_dt = small_dt) from the state of initialize_metric.
  ! FVM-HEVI (the momenta advected by the mass fluxes, in the new variables of the large step) discretizes them as
  ! its short step does (ATMOS_DYN_FVM_helper_momx_2d, _momy_2d): the mean of the other momentum is that of the new
  ! variables, Y = AREAY_XVZ MOMY (X = AREAX_UYZ MOMX), and the velocity is MOMX / DENS in 2-D, with the
  ! coefficients COEF_CF_U and COEF_CF_V; the expected values below are those of this discretization, and those of
  ! the present form above, which differ from them at the level of the truncation error, are checked loosely
  ! (the same sign, and a relative difference below LOOSE, from the values measured on this grid).
  ! Not uonly: the advection conserves the total of MOMX over the volume of the cells (check_mapf_conserve),
  ! so that its change must be dt times the total of M_u at the initial state, to the round-off (relative to
  ! the total of the absolute values); the change must be larger than 100 times the round-off (10 times in
  ! single precision). fct as in check_mapf_uniform (HIVI ignores the FCT of the momentum).
  ! uonly: with MOMY = MOMZ = 0 and DENS and RHOT depending only on k, MOMX must not change (FVM-HEVI: within 1
  ! ulp, the round trip of the conversion to the new variable), and MOMY must be dt M_v; in HIVI, MOMY has also the implicit pressure gradient force of the change of RHOT in the step,
  ! whose sum weighted by CDZ FDY / m2 vanishes (periodic in y, GSQRT = 1 and J23G = 0), and that sum is
  ! checked instead. fct is not used.
  subroutine check_mapf_metric(fct, uonly)
    use scale_prc, only: PRC_LOCAL_COMM_WORLD
    use scale_atmos_dyn_fvm_metric, only: COEF_CF_U, COEF_CF_V
    use scale_atmos_dyn_fvm_metric_massflux, only: AREAX_UYZ, AREAY_XVZ
    logical, intent(in) :: fct, uonly
    real(DP), parameter :: TOL = 1.0E3_DP * real(epsilon(1.0_RP),DP)
    real(DP), parameter :: MARGIN = merge(100.0_DP, 10.0_DP, RP == DP)
    ! FVM-HEVI: the bound of the relative difference between the expected values of the present form and those of
    ! the discretization of FVM-HEVI, about 5 times the values measured on the grid of run_dyn_2d_mapf.conf (double
    ! precision): 9.6E-3 (the total of MOMX) and 7.6E-3 (the largest difference of MOMY relative to the largest value)
    real(DP), parameter :: LOOSE = 0.05_DP
    integer, parameter :: NV = 3 ! DENS, RHOT, MOMX of totals
    real(RP), allocatable :: state0(:,:,:,:), mv(:,:,:), mvh(:,:,:)
    real(DP) :: tot0(NV+QA), tot1(NV+QA), totabs(NV+QA), wtmp(NV+QA)
    real(DP) :: sbuf(4), rbuf(4)
    real(DP) :: dtd, wu, w, ex, exh, err, scl, ybar, xbar, ubar, rel
    integer :: ierr
    logical :: hivi
    character(len=64) :: label
    write(label,'(a,l1,a,l1,a)') ' (2-D, metric terms, FCT=', fct, ', u only=', uonly, ')'
    call AssertEqual('MAPF metric: EULER short step', 'EULER', trim(short_type))
    call ATMOS_DYN_Tinteg_large_setup('EULER')
    averaging = .false.
    hivi = ( trim(dynamics_type) == 'FVM-HIVI' )
    dtd = small_dt
    allocate(state0(KA,IA,JA,5), mv(KA,IA,JA), mvh(KA,IA,JA))

    call set_mapf(.true., 1.0_RP, 1.0_RP, amp1=0.5_RP)
    call initialize_metric(uonly)
    state0 = state
    call totals(tot0, totabs)
    ! the metric terms at the initial state
    sbuf(:) = 0.0_DP
    mv(:,:,:) = 0.0_RP
    mvh(:,:,:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      wu = real(gsqrt(k,i,j,I_UYZ),DP) / ( real(mapf(i,j,1,I_UY),DP) * real(mapf(i,j,2,I_UY),DP) ) &
         * real(CDZ(k),DP) * real(CDX(i),DP) * real(CDY(j),DP)
      ex = - real(mapf(i,j,1,I_UY),DP) * real(mapf(i,j,2,I_UY),DP) * real(state0(k,i,j,3),DP) &
         * ( 1.0_DP / real(mapf(i,j,1,I_UV),DP) - 1.0_DP / real(mapf(i,j-1,1,I_UV),DP) ) * real(RCDY(j),DP) &
         * 0.5_DP * ( real(state0(k,i,j,4),DP) + real(state0(k,i,j-1,4),DP) ) / real(state0(k,i,j,1),DP)
      sbuf(1) = sbuf(1) + wu * ex
      mv(k,i,j) = real( dtd * real(mapf(i,j,1,I_XV),DP) * real(mapf(i,j,2,I_XV),DP) &
                * ( 0.5_DP * ( real(state0(k,i,j,3),DP) + real(state0(k,i,j+1,3),DP) ) )**2 &
                * ( 1.0_DP / real(mapf(i,j+1,1,I_XY),DP) - 1.0_DP / real(mapf(i,j,1,I_XY),DP) ) * real(RFDY(j),DP) &
                * 2.0_DP / ( real(state0(k,i,j,1),DP) + real(state0(k,i,j+1,1),DP) ), RP )
      ! the volume of the cell of MOMX (that of DENS in 2-D) times the tendency of MOMX by the metric term of
      ! ATMOS_DYN_FVM_helper_momx_2d: CDY / m2(u,y) COEF_CF_U(2) ( - VELX COEF_CF_U(4) ) times the mean of Y
      ybar = 0.5_DP * ( real(AREAY_XVZ(k,i,j),DP) * real(state0(k,i,j,4),DP) &
                      + real(AREAY_XVZ(k,i,j-1),DP) * real(state0(k,i,j-1,4),DP) )
      exh = real(CDY(j),DP) / real(mapf(i,j,2,I_UY),DP) * real(COEF_CF_U(2,i,j),DP) &
          * ( - real(state0(k,i,j,3),DP) / real(state0(k,i,j,1),DP) * real(COEF_CF_U(4,i,j),DP) ) * ybar
      sbuf(4) = sbuf(4) + exh
      ! the change of MOMY by the metric term of ATMOS_DYN_FVM_helper_momy_2d (in Y), divided by AREAY_XVZ
      if ( j <= JEH ) then
        xbar = 0.5_DP * ( real(AREAX_UYZ(k,i,j),DP) * real(state0(k,i,j,3),DP) &
                        + real(AREAX_UYZ(k,i,j+1),DP) * real(state0(k,i,j+1,3),DP) )
        ubar = 0.5_DP * ( real(state0(k,i,j,3),DP) / real(state0(k,i,j,1),DP) &
                        + real(state0(k,i,j+1,3),DP) / real(state0(k,i,j+1,1),DP) )
        mvh(k,i,j) = real( dtd * xbar * real(CDX(i),DP) / real(mapf(i,j,1,I_XV),DP) &
                   * ( real(mapf(i,j,2,I_XV),DP) * real(RFDY(j),DP) ) * real(COEF_CF_V(2,i,j),DP) &
                   * ubar * real(COEF_CF_V(4,i,j),DP) / real(AREAY_XVZ(k,i,j),DP), RP )
      end if
    end do
    end do
    end do

    large_dt = small_dt
    call advance(.false., fct .and. .not. uonly, 0.0_RP, 0.0_RP, fct .and. .not. uonly)
    large_dt = real(dt,DP)
    call totals(tot1, wtmp)

    if ( .not. uonly ) then
      sbuf(2) = tot1(3) - tot0(3)
      sbuf(3) = totabs(3)
      call MPI_Allreduce(sbuf, rbuf, 4, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
      ex = dtd * rbuf(1)
      ! the present form, loosely: the same sign and a relative difference below LOOSE
      exh = dtd * rbuf(4)
      rel = abs(ex - exh) / abs(exh)
      LOG_INFO("check_mapf_metric",*) trim(label), ' MOMX: dt * total of the metric term of FVM-HEVI, of the ', &
           'present form, relative difference: ', exh, ex, rel
      if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'check_mapf_metric:', trim(label), &
           ' MOMX: relative difference of the present form from FVM-HEVI = ', rel
      call AssertEqual('Map factors: metric term of MOMX of the present form, sign'//trim(label), .true., ex * exh > 0.0_DP)
      call AssertEqual('Map factors: metric term of MOMX of the present form, loosely'//trim(label), .true., rel <= LOOSE)
      ex = exh
      LOG_INFO("check_mapf_metric",*) trim(label), ' MOMX: change of the total, dt * total of the metric term, ', &
           'difference / total of abs, expected / (TOL * total of abs): ', rbuf(2), ex, abs(rbuf(2) - ex) / rbuf(3), &
           abs(ex) / ( TOL * rbuf(3) )
      call AssertEqual('Map factors: metric term in the total of MOMX'//trim(label), .true., &
           abs(rbuf(2) - ex) <= TOL * rbuf(3))
      call AssertEqual('Map factors: metric term of MOMX active'//trim(label), .true., &
           abs(ex) >= MARGIN * TOL * rbuf(3))
    else
      ! MOMX does not change (FVM-HEVI: within 1 ulp, the round trip of the conversion to X)
      call AssertEqual('Map factors: MOMX without v (1 ulp)'//trim(label), .true., &
           all(abs(state(KS:KE,IS:IE,JS:JE,3) - state0(KS:KE,IS:IE,JS:JE,3)) <= spacing(abs(state0(KS:KE,IS:IE,JS:JE,3)))))
      ! the present form, loosely: a relative difference below LOOSE (relative to the largest value), and the same
      ! sign at the points whose value is larger than LOOSE times the largest (the others may differ in sign
      ! within the bound, near the zeros of d(1/m1)/dy)
      sbuf(1) = maxval(abs(real(mv(KS:KE,IS:IE,JS:JEH),DP) - real(mvh(KS:KE,IS:IE,JS:JEH),DP)))
      sbuf(2) = maxval(abs(real(mvh(KS:KE,IS:IE,JS:JEH),DP)))
      call MPI_Allreduce(sbuf, rbuf, 2, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
      rel = rbuf(1) / rbuf(2)
      sbuf(3) = count(real(mv(KS:KE,IS:IE,JS:JEH),DP) * real(mvh(KS:KE,IS:IE,JS:JEH),DP) < 0.0_DP &
                .and. abs(real(mvh(KS:KE,IS:IE,JS:JEH),DP)) > LOOSE * rbuf(2))
      call MPI_Allreduce(sbuf(3), rbuf(3), 1, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
      LOG_INFO("check_mapf_metric",*) trim(label), ' MOMY: max relative difference of dt M_v of the present form ', &
           'from that of FVM-HEVI, points of the other sign above LOOSE times the largest: ', rel, nint(rbuf(3))
      if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,ES10.3)') 'check_mapf_metric:', trim(label), &
           ' MOMY: max relative difference of the present form from FVM-HEVI = ', rel
      call AssertEqual('Map factors: metric term of MOMY of the present form, sign'//trim(label), .true., rbuf(3) == 0.0_DP)
      call AssertEqual('Map factors: metric term of MOMY of the present form, loosely'//trim(label), .true., rel <= LOOSE)
      mv(:,:,:) = mvh(:,:,:)
      if ( hivi ) then
        sbuf(:) = 0.0_DP
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
          w = real(CDZ(k),DP) * real(FDY(j),DP) / real(mapf(i,j,2,I_XV),DP)
          sbuf(1) = sbuf(1) + w * ( real(state(k,i,j,4),DP) - real(state0(k,i,j,4),DP) )
          sbuf(2) = sbuf(2) + w * real(mv(k,i,j),DP)
          sbuf(3) = sbuf(3) + w * abs( real(state(k,i,j,4),DP) - real(state0(k,i,j,4),DP) )
          sbuf(4) = sbuf(4) + w * abs( real(mv(k,i,j),DP) )
        end do
        end do
        end do
        call MPI_Allreduce(sbuf, rbuf, 4, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
        scl = rbuf(3) + rbuf(4)
        LOG_INFO("check_mapf_metric",*) trim(label), ' MOMY: weighted sum of the change, of dt M_v, ', &
             'difference / scale, sum of dt M_v / (TOL * scale): ', rbuf(1), rbuf(2), abs(rbuf(1) - rbuf(2)) / scl, &
             abs(rbuf(2)) / ( TOL * scl )
        call AssertEqual('Map factors: metric term in the weighted sum of MOMY'//trim(label), .true., &
             abs(rbuf(1) - rbuf(2)) <= TOL * scl)
        call AssertEqual('Map factors: metric term of MOMY active'//trim(label), .true., &
             abs(rbuf(2)) >= MARGIN * TOL * scl)
      else
        sbuf(1) = maxval(abs(real(state(KS:KE,IS:IE,JS:JEH,4),DP) - real(mv(KS:KE,IS:IE,JS:JEH),DP)))
        sbuf(2) = maxval(abs(real(mv(KS:KE,IS:IE,JS:JEH),DP)))
        call MPI_Allreduce(sbuf, rbuf, 2, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
        err = rbuf(1)
        scl = rbuf(2)
        LOG_INFO("check_mapf_metric",*) trim(label), ' MOMY: max difference from dt M_v / max of dt M_v: ', err / scl
        call AssertEqual('Map factors: metric term of MOMY active'//trim(label), .true., scl > 0.0_DP)
        call AssertEqual('Map factors: metric term of MOMY'//trim(label), .true., err <= TOL * scl)
      end if
    end if
    call set_mapf(.false., 1.0_RP, 1.0_RP)
    deallocate(state0, mv, mvh)
  end subroutine check_mapf_metric

  ! the totals over the domain of this process (see check_mapf_conserve) and those of the absolute values
  subroutine totals(tot, totabs)
    real(DP), intent(out) :: tot(:), totabs(:)
    real(DP) :: w, wu, x(size(tot))
    tot(:) = 0.0_DP
    totabs(:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      w  = real(gsqrt(k,i,j,I_XYZ),DP) / ( real(mapf(i,j,1,I_XY),DP) * real(mapf(i,j,2,I_XY),DP) ) &
         * real(CDZ(k),DP) * real(CDX(i),DP) * real(CDY(j),DP)
      wu = real(gsqrt(k,i,j,I_UYZ),DP) / ( real(mapf(i,j,1,I_UY),DP) * real(mapf(i,j,2,I_UY),DP) ) &
         * real(CDZ(k),DP) * real(CDX(i),DP) * real(CDY(j),DP)
      x(1) = real(state(k,i,j,1),DP) * w
      x(2) = real(state(k,i,j,5),DP) * w
      x(3) = real(state(k,i,j,3),DP) * wu
      do iq = 1, QA
        x(3+iq) = real(state(k,i,j,1),DP) * real(q(k,i,j,iq),DP) * w
      end do
      tot(:) = tot(:) + x(:)
      totabs(:) = totabs(:) + abs(x(:))
    end do
    end do
    end do
  end subroutine totals

  subroutine exchange_tracers
    integer :: n
    do n = 1, QA
      call COMM_vars8(q(:,:,:,n), n)
      call COMM_wait(q(:,:,:,n), n, .false.)
    end do
  end subroutine exchange_tracers

  ! limit_flux: FLAG_FCT_TRACER; fct_dyn: FLAG_FCT_MOMENTUM and FLAG_FCT_T (.false. if not present)
  subroutine advance(split_source, limit_flux, nd_coef, nd_coef_q, fct_dyn)
    logical, intent(in) :: split_source, limit_flux
    real(RP), intent(in) :: nd_coef, nd_coef_q
    logical, intent(in), optional :: fct_dyn
    logical :: fct_mt
    fct_mt = .false.
    if ( present(fct_dyn) ) fct_mt = fct_dyn
    call ATMOS_DYN(state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, prog, &
         state_av(:,:,:,1), state_av(:,:,:,2), state_av(:,:,:,3), state_av(:,:,:,4), state_av(:,:,:,5), q_av, &
         tend(:,:,:,1), tend(:,:,:,2), tend(:,:,:,3), tend(:,:,:,4), tend(:,:,:,5), source, &
         coriolis, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         phi, gsqrt, j13g, j23g, 1.0_RP, mapf, aq_r, aq_cv, aq_cp, aq_mass, &
         ref_dens, ref_pott, ref_qv, ref_pres, nd_coef, nd_coef_q, nd_lap, 1.0_RP, .true., &
         0, bnd_iq, bnd_fact, damp(:,:,:,1), damp(:,:,:,2), damp(:,:,:,3), damp(:,:,:,4), damp(:,:,:,5), &
         damp(:,:,:,6:), alpha(:,:,:,1), alpha(:,:,:,2), alpha(:,:,:,3), alpha(:,:,:,4), alpha(:,:,:,5), &
         alpha(:,:,:,6:), offset_x, offset_y, 0.0_RP, split_source, fct_mt, fct_mt, limit_flux, .true., &
         averaging, I_QV, large_dt, small_dt)
  end subroutine advance

end program test_atmos_dyn_average
