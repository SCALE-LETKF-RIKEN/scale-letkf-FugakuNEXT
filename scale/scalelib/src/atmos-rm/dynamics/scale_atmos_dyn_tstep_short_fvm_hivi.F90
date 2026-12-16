!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics RK
!!
!! @par Description
!!          HIVI FVM scheme for Atmospheric dynamical process (FVM-HIVI), in the new variables of the large step,
!!          with the momenta advected by the mass fluxes of the continuity equation (issue #3869)
!!
!!          - The state is in the new variables of the large step (issue #3869
!!            stage 5; scale_atmos_dyn_fvm_metric_massflux), integrated over the cells and the faces:
!!            D = VOL_XYZ DENS, Theta = VOL_XYZ RHOT [kg, K kg], X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY,
!!            Z = J33G AREAZ_XY MOMZ [kg/s], as in FVM-HEVI. The arguments DENS to RHOT, their *_RK, *0 and *_t are
!!            these (the tendencies per second); RT2P is RT2P RVOL_XYZ; REF_dens and REF_rhot are VOL_XYZ REF_dens
!!            and VOL_XYZ REF_rhot; num_diff is integrated over the faces; mflx_hi is in [kg/s] and tflx_hi in
!!            [K kg/s].
!!          - The explicit part is that of FVM-HEVI (Sw by the kernels of scale_atmos_dyn_fvm_helper, synchronous;
!!            the others are copies of its kernels, private to this module): the momenta are
!!            advected by the mass fluxes of the continuity equation of the stage (mfX, mfY, mfZ of
!!            scale_atmos_dyn_fvm_velocity: the momenta of the stage, the parts of J13G and J23G in z, the numerical
!!            diffusion of the density and the mass fluxes held at the lateral boundaries), not by those of the
!!            implicit solver; the Coriolis force and the metric terms of the map factors are those of FVM-HEVI. It
!!            gives the tendencies of X and Y without the pressure gradient (SX, SY), of Z without the pressure
!!            gradient and the buoyancy (Sw), and of D and Theta by the numerical diffusion (Sr, St).
!!          - The implicit part: the new pressure DPRES_N [Pa] at the cell centres is the solution of M DPRES_N = B,
!!            the Schur complement of the update (the acoustic and the buoyancy terms at the implicit time level, see
!!            below). Each row is the equation of Theta of the cell, the fluxes integrated over the faces, divided by
!!            CDX CDY CDZ (RV0 = RCDZ RCAREAZ_XY): since VOL_XYZ M12 / GSQRT = CDX CDY CDZ, the matrix, the
!!            right-hand side and the preconditioner are those of the former form (rows scaled by GSQRT / M12) in
!!            exact arithmetic, so that the residual norm, EPSILON and the constants of the verdict (SOLVER_C, ...)
!!            keep their meaning. The response of the momenta to the pressure, the vertical mass flux of the metric
!!            terms and the divergence are in the face-integrated fluxes: GSQRT(I_UYZ) and the map factors of the
!!            faces cancel between the response and the divergence.
!!          - The implicit time level (PARAM_ATMOS_DYN_TSTEP_FVM_HIVI, issue #3904). Each stage of the short time
!!            integrator gives the state of the step start y0 (DENS0 to RHOT0), the state of the stage Y (DENS to
!!            RHOT), its time step dtrk and the short time step dt; its output is y0 + dtrk k with the tendency
!!            k = S(Y) + L(y0 + dti k): the explicit part S at the stage (with the Rayleigh damping of MOMZ,
!!            minus wdamp_coef times MOMZ of the stage, issue #4112), the implicit part L (the pressure gradient,
!!            the buoyancy and the divergence of the mass flux) at the implicit level y0 + dti k, with
!!            dti = gamma dt, gamma = ( 1 + IMPLICIT_OFFCENTER ) / 2, in every stage. With IMPLICIT_OFFCENTER = 0 the
!!            implicit terms are centred on the short step (second order with RK4, RK3WS2002 and the RK3 of Heun; the
!!            trapezoidal rule for the implicit part alone); a small off-centring (default 0.02) damps the acoustic
!!            modes, which grow slowly with a strong flow when they are exactly centred (the advection of the density
!!            is in L, that of the momenta in S), and makes the scheme first order in IMPLICIT_OFFCENTER dt.
!!          - The entropy correction of the mass flux: the change of the density at constant pressure (its entropy
!!            part) is advected at the stage, like the potential temperature in the flux of Theta, not at the
!!            implicit level. The mass flux of the continuity equation and of the flux of Theta is F* = F_N + E,
!!            E = F(Y) QTH at the face, with the relative change of the potential temperature from the stage to the
!!            implicit level QTH = theta_N / theta(Y) - 1, theta_N = Theta0 / D0 + dti k_theta(Y); the momenta are not
!!            changed by E. Without it the two parts of the density are advected at different time levels, which lets
!!            the gravity modes grow with a strong flow.
!!          - The density in the buoyancy is the deviation of the stage moved by its tendency at constant pressure to
!!            the middle of the short step, rho'(Y) + ( dt / 2 - dti ) k_rho_e(Y), plus RHOH ( P_N - P(Y) ), so that
!!            IMPLICIT_OFFCENTER acts on the acoustic modes only.
!!            With RK4, Doppler-shifted gravity modes grow slowly (independent of IMPLICIT_OFFCENTER) with a strong
!!            flow or a large dt; RK3WS2002 is recommended then (see the users guide).
!!
!!          The momentum fluxes (the history [ZXY]FLX_MOM[ZXY]) are those of the explicit part, integrated over the
!!          faces [N] (ATMOS_DYN_store_momflx_nv).
!!          The tendency history (a build with -DHIST_TEND; ATMOS_DYN_hist_tend_put) is put at the last stage of the
!!          short time integrator: the advection of the momenta, the divergence damping, the Rayleigh damping and the
!!          Coriolis and metric terms of the explicit part, the advection of D and Theta from the final fluxes (F* =
!!          F_N + E of the implicit level), and as MOM*_t_pg the pressure gradient (and the buoyancy for Z) of the
!!          implicit time level, the change of the momentum not in the explicit part, ( MOM_RK - MOM0 ) / dtrk - S (the
!!          solver is not changed), in the units of the model.
!!          The momentum form of develop before #3869 (the present variables) was removed in its stage 5; it is
!!          called "the former form" below.
!!
!!          The setup must be reached only through ATMOS_DYN_setup after ATMOS_DYN_finalize.
!!
!! @author Team SCALE
!!
!! @par History
!! @li      2014-04-15 (S.Nishizawa) [new] newly impremented
!!
!<
!-------------------------------------------------------------------------------
#define HIVI_BICGSTAB 1
#include "scalelib.h"
module scale_atmos_dyn_tstep_short_fvm_hivi
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use mpi
  use, intrinsic :: iso_fortran_env, only: &
     int64
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
  use scale_tracer
  use scale_atmos_dyn_fvm_metric, only: &
     RMAPF,     &
     COEF_CF_U, &
     COEF_CF_V, &
     F2H_UYZ,   &
     F2H_XVZ
  use scale_atmos_dyn_fvm_velocity, only: &
     VELX, &
     VELY, &
     VELZ, &
     mfX,  &
     mfY,  &
     mfZ
  use scale_atmos_dyn_fvm_helper, only: &
     ATMOS_DYN_FVM_helper_SYNC,  &
     ATMOS_DYN_FVM_helper_sw,    &
     ATMOS_DYN_FVM_helper_sw_2d
#if defined DEBUG || defined QUICKDEBUG
  use scale_debug, only: &
     CHECK
  use scale_const, only: &
     EPS    => CONST_EPS,   &
     UNDEF  => CONST_UNDEF, &
     IUNDEF => CONST_UNDEF2
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_Tstep_short_fvm_hivi_regist
  public :: ATMOS_DYN_Tstep_short_fvm_hivi_setup
  public :: ATMOS_DYN_Tstep_short_fvm_hivi
  public :: ATMOS_DYN_Tstep_short_fvm_hivi_finalize
  public :: ATMOS_DYN_Tstep_short_fvm_hivi_get_stats
  public :: ATMOS_DYN_Tstep_short_fvm_hivi_test_precond

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer,  private, parameter :: VA_FVM_HIVI = 0

  integer,  private            :: ITMAX
  real(RP), private            :: epsilon

  ! the implicit time level (PARAM_ATMOS_DYN_TSTEP_FVM_HIVI; see the description of the module)
  real(RP), private            :: IMPLICIT_GAMMA = 0.5_RP ! ( 1 + IMPLICIT_OFFCENTER ) / 2
  real(RP), private, parameter :: IMPLICIT_OFFCENTER_DEFAULT = 0.02_RP ! default of IMPLICIT_OFFCENTER

  integer,  private            :: mtype ! MPI DATATYPE

  ! zero numerical diffusion, for the flux routines that give the potential temperature at the faces (PTX, PTY)
  real(RP), private, allocatable :: ZERO_DIFF(:,:,:) ! (KA,IA,JA)

  ! the scheme is set up (the statistics are logged at the finalize only then)
  logical,  private            :: HIVI_setup_done = .false.

  ! exit path of the last call of the linear solver
  integer,  private, parameter :: SOLVER_EXIT_TOLERANCE = 1 ! recursive relative residual < epsilon
  integer,  private, parameter :: SOLVER_EXIT_EXACT     = 2 ! exact solution (zero residual, zero B, or s = 0)
  integer,  private, parameter :: SOLVER_EXIT_BREAKDOWN = 3 ! breakdown ((r0,Mp) = 0, w = 0 or (r0,r) = 0)
  integer,  private, parameter :: SOLVER_EXIT_ITMAX     = 4 ! ITMAX reached
  integer,  private            :: SOLVER_exit
  integer,  private            :: SOLVER_nwarn = 0 ! number of solutions accepted with a warning

  ! statistics of the linear solver since the last setup, logged at the finalize
  ! (host scalars, updated once per call of the solver from values that are on the host anyway;
  ! all the processes have the same values, as the quantities they are computed from are reduced over the processes)
  integer(int64), private :: SOLVER_ncall       = 0_int64 ! number of calls
  integer(int64), private :: SOLVER_niter_total = 0_int64 ! total number of iterations
  integer,        private :: SOLVER_niter_max   = 0       ! largest number of iterations in a call
  real(DP),       private :: SOLVER_tres_max    = 0.0_DP  ! largest true relative residual of a returned solution (B /= 0)
  ! values of the last call (for the tests)
  integer,        private :: SOLVER_niter_last  = 0       ! number of iterations
  real(DP),       private :: SOLVER_tres_last   = 0.0_DP  ! true relative residual |B - M x| / |B| (0 if B = 0)
  real(DP),       private :: SOLVER_rho_last    = 0.0_DP  ! precision floor rho of the verdict (0 if B = 0)

  ! Verdict on the solution x returned by the linear solver, from its true relative residual t = |B - M x| / |B|
  ! and the precision floor rho = u |PM(1) x| / |B| (u = spacing(1.0_RP); PM(1) is the diagonal of the local operator):
  ! - t <= max( SOLVER_ACCEPT * epsilon, min( SOLVER_C * rho, SOLVER_RHO_CAP ) ): accepted
  ! - t <= max( SOLVER_RES_ABORT, SOLVER_ACCEPT * epsilon ): accepted with a warning
  ! - otherwise (also if t is not finite): abort
  ! The iteration itself stops when the recursive relative residual is below epsilon (or at a breakdown or ITMAX).
  ! Calibrated with the former form (the present variables) with the HIVI test cases (warmbubble/500m_hivi,
  ! mountainwave/500m_2D_hivi and 500m_hivi, hydrostatic/500m with HIVI, the 2-D mountain wave with a 100 m and a
  ! 20 m lowest layer, dt = 1-6 s, and offset cases with a uniform reference state; DP and SP; with the
  ! preconditioner):
  ! - the true residual cannot be reduced below a floor A, which grows with (cs dt / dz)^2 like rho:
  !   A / rho <= 8.3 over (cs dt / dz)^2 = 0.46-1E4 (A up to 2.6E-13 in DP and 2.3E-4 in SP).
  !   SOLVER_C = 50 (3 times the maximum of A / rho, rounded up).
  !   With the operator applied by composition (#3497), the true residual of every solve was <= 1.08 epsilon
  !   in the DEBUG runs of the three cases (18 s) and the unit tests, DP and SP (t / rho <= 6.2 in SP);
  !   the constants are kept.
  !   With the new variables (#3869), the same cases (DEBUG, 18 s) gave A / rho <= 3.3 in DP and 2.3 in SP
  !   (the former form in the same runs: 3.7 and 2.2), A up to 2.8E-13 in DP and 8.6E-5 in SP, the margin
  !   of SOLVER_ACCEPT unchanged and no warning; the constants are kept.
  ! - the true residual at the first recursive residual below epsilon was <= 5 max( epsilon, SOLVER_C * rho )
  !   in every solve; SOLVER_ACCEPT = 10 leaves a margin of 2.
  ! - SOLVER_RES_ABORT = 1E-2 is >= 100 times the largest floor in SP outside thin layers (1.9E-5)
  !   and 100 times the default epsilon in SP. It is chosen for robustness, not accuracy: a tolerance of 1E-2
  !   changed the solution by <= 0.03 times the difference between HIVI and HEVE in the base cases,
  !   but by 0.1-0.7 times in the rest and offset cases. Such solutions are therefore reported with a warning.
  ! - the rho term of the silent bound is capped at SOLVER_RHO_CAP (the floors measured are <= 2.3E-4),
  !   so that rho, which is computed from the returned x, cannot accept a diverged solution silently.
  !   SOLVER_RHO_CAP <= SOLVER_RES_ABORT keeps the silent bound within the abort bound.
  ! In the new variables (issue #3869) the matrix, the right-hand side and the preconditioner are those of the former
  ! form in exact arithmetic (see the description of the module); the frozen references of the former form in the
  ! unit tests (test_atmos_dyn_hevi_massflux.f90, scheme=FVM-HIVI) check the iterations, the true residuals and the
  ! floors of the same states.
  real(RP), private, parameter :: SOLVER_ACCEPT    = 10.0_RP
  real(RP), private, parameter :: SOLVER_C         = 50.0_RP
  real(RP), private, parameter :: SOLVER_RES_ABORT = 1.0E-2_RP
  real(RP), private, parameter :: SOLVER_RHO_CAP   = 1.0E-2_RP

  ! the check of the preconditioner (check_precond), requested by the unit tests only
  ! (ATMOS_DYN_Tstep_short_fvm_hivi_test_precond; cleared by the setup)
  logical,  private :: PRECOND_request = .false.
  real(DP), private :: PRECOND_err     = -1.0_DP ! the largest error found, in units of u times the scale of the row
  integer,  private :: PRECOND_nprobe  = 0       ! the number of the cells checked

#ifdef DEBUG
  ! bound of the identities checked by check_pres and check_momz, in units of spacing(1.0_RP) times the scale
  ! of the terms: about 10 times the largest error measured with the entropy correction and the buoyancy of the
  ! stage (issue #3904). In the unit tests of FVM-HIVI (IMPLICIT_OFFCENTER = 0 to 0.3, dti / dtrk = 0.5 to 1.5,
  ! also with map factors and prescribed lateral boundaries): 0.66 (check_pres, test_atmos_dyn with KMAX = 3) and
  ! 0.62 (check_momz, run-dyn-hivi-massflux with IHALO = JHALO = 3 and CD6) in DP, 0.51 and 0.38 in SP. In 18 s
  ! of warmbubble/500m_hivi, mountainwave/500m_2D_hivi and mountainwave/500m_hivi, also with the map projections
  ! MER and EC: 0.72 (check_pres, EC; 0.67 with MER) and 0.052 (check_momz)
  real(RP), private, parameter :: CHECK_ROUND = 6.0_RP
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi_regist( &
       ATMOS_DYN_TYPE, &
       VA_out,         &
       VAR_NAME,       &
       VAR_DESC,       &
       VAR_UNIT        )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*),       intent(in)  :: ATMOS_DYN_TYPE
    integer,                intent(out) :: VA_out         !< number of prognostic variables
    character(len=H_SHORT), intent(out) :: VAR_NAME(:)    !< name   of the variables
    character(len=H_MID),   intent(out) :: VAR_DESC(:)    !< desc.  of the variables
    character(len=H_SHORT), intent(out) :: VAR_UNIT(:)    !< unit   of the variables
    !---------------------------------------------------------------------------

    if ( ATMOS_DYN_TYPE /= 'FVM-HIVI' .AND. ATMOS_DYN_TYPE /= 'HIVI' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_regist",*) 'ATMOS_DYN_TYPE is not FVM-HIVI. Check!'
       call PRC_abort
    endif

    VA_out      = VA_FVM_HIVI
    VAR_NAME(:) = ""
    VAR_DESC(:) = ""
    VAR_UNIT(:) = ""

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_regist",*) 'Register additional prognostic variables (HIVI)'
    if ( VA_out < 1 ) then
       LOG_INFO_CONT(*) '=> nothing.'
    endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi_regist

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi_setup
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_setup
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RAREAX_UYZ
    implicit none

    ! IMPLICIT_OFFCENTER: the off-centring of the implicit terms, 0 <= IMPLICIT_OFFCENTER < 1
    !                     (see the description of the module)
    real(RP) :: IMPLICIT_OFFCENTER

    namelist / PARAM_ATMOS_DYN_TSTEP_FVM_HIVI / &
         ITMAX, &
         EPSILON, &
         IMPLICIT_OFFCENTER

    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'HIVI Setup'
    LOG_INFO_CONT(*) 'The momenta are advected by the mass fluxes; the new variables of the large step are integrated'

    ! the coefficients of the new variables must be set up (ATMOS_DYN_setup with the selection of this scheme)
    if ( .not. allocated(RAREAX_UYZ) ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'FVM-HIVI integrates the new variables of the large step:', &
                                                           ' the metric of the new variables is not set up', &
                                                           ' (reach this setup only through ATMOS_DYN_setup)'
       call PRC_abort
    end if

    ! the arrays of a previous setup (e.g., in the bulk jobs)
    call ATMOS_DYN_Tstep_short_fvm_hivi_finalize

#ifdef HIVI_BICGSTAB
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'USING Bi-CGSTAB'
#else
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'USING Multi-Grid'
    LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'Not Implemented yet'
    call PRC_abort
#endif

    ! tolerance of the relative residual of the linear solver and the maximum number of iterations.
    ! The pressure error is about epsilon |DPRES| (1E-7 Pa in DP for |DPRES| <= 1E3 Pa).
    ! In the test cases listed at SOLVER_C, a tolerance of 1E-10 (DP) changed the solution by <= 1E-6 times the
    ! difference between HIVI and HEVE and by <= 3E-7 times the difference between SP and DP;
    ! 1E-6 (SP) is the smallest decade not below the floor of SP at dt = 1 s (3E-7-8E-7); the larger floors
    ! at larger (cs dt / dz)^2 (up to 6E-5) are covered by the bounds of the verdict (SOLVER_C).
    ! With tolerances of 1E-6 (DP) or 1E-5 (SP) and above, the initial guess already satisfied the test in many solves
    ! when DPRES had a large offset from the reference state (uniform reference state), i.e. it was not updated.
    ! The largest number of iterations at these tolerances was 61 (DP) and 37 (SP).
    ITMAX = 150
    epsilon = merge( 1.E-10_RP, 1.E-6_RP, RP==DP )
    ! the defaults are set before every read (the setup is repeated in the bulk jobs and the unit tests)
    IMPLICIT_OFFCENTER = IMPLICIT_OFFCENTER_DEFAULT

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_TSTEP_FVM_HIVI,iostat=ierr)

    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_TSTEP_FVM_HIVI. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN_TSTEP_FVM_HIVI)

    ! the implicit time level
    if ( .not. ( IMPLICIT_OFFCENTER >= 0.0_RP .and. IMPLICIT_OFFCENTER < 1.0_RP ) ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'IMPLICIT_OFFCENTER must be >= 0 and < 1: ', &
                                                           IMPLICIT_OFFCENTER
       call PRC_abort
    end if
    IMPLICIT_GAMMA = 0.5_RP * ( 1.0_RP + IMPLICIT_OFFCENTER )
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'Time level of the implicit terms: from the state of the', &
                                                       ' step start, at gamma times the short time step'
    LOG_INFO_CONT(*) 'IMPLICIT_OFFCENTER                : ', IMPLICIT_OFFCENTER
    LOG_INFO_CONT(*) 'gamma = (1 + IMPLICIT_OFFCENTER)/2 : ', IMPLICIT_GAMMA
    if ( IMPLICIT_OFFCENTER == 0.0_RP ) then
       LOG_WARN("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'IMPLICIT_OFFCENTER = 0: the acoustic modes are not', &
                                                          ' damped and can grow slowly with a strong flow'
    end if

    if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'IHALO must be >= ', 2
       call PRC_abort
    end if
    if ( JHALO < 2 ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'JHALO must be >= ', 2
       call PRC_abort
    end if

    if ( KMAX < 2 ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'KMAX must be >= 2 for HIVI'
       call PRC_abort
    end if

    if ( RP == DP ) then
       mtype = MPI_DOUBLE_PRECISION
    elseif( RP == SP ) then
       mtype = MPI_REAL
    else
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hivi_setup",*) 'Unsupported precision'
       call PRC_abort
    endif

    SOLVER_nwarn       = 0
    SOLVER_ncall       = 0_int64
    SOLVER_niter_total = 0_int64
    SOLVER_niter_max   = 0
    SOLVER_tres_max    = 0.0_DP
    SOLVER_niter_last  = 0
    SOLVER_tres_last   = 0.0_DP
    SOLVER_rho_last    = 0.0_DP

    PRECOND_request = .false.
    PRECOND_err     = -1.0_DP
    PRECOND_nprobe  = 0

    allocate( ZERO_DIFF(KA,IA,JA) )
    !$acc enter data create(ZERO_DIFF)
    !$acc kernels
    ZERO_DIFF(:,:,:) = 0.0_RP
    !$acc end kernels

    ! the velocities, their exchanges and the mass fluxes advecting the momenta
    call ATMOS_DYN_FVM_velocity_setup

    HIVI_setup_done = .true.

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the scheme is not set up, so it can be called more than once; the statistics of the linear solver are logged once per setup.
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi_finalize
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_finalize
    implicit none

    real(DP) :: niter_mean
    !---------------------------------------------------------------------------

    if ( HIVI_setup_done ) then
       niter_mean = 0.0_DP
       if ( SOLVER_ncall > 0_int64 ) niter_mean = real(SOLVER_niter_total,DP) / real(SOLVER_ncall,DP)
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hivi_finalize",*) 'Statistics of the linear solver (Bi-CGSTAB) of HIVI'
       LOG_INFO_CONT('(1x,A,I12)')            'number of calls                                 : ', SOLVER_ncall
       LOG_INFO_CONT('(1x,A,I12,F10.3,I8)')   'number of iterations (total, mean, max)         : ', &
                                               SOLVER_niter_total, niter_mean, SOLVER_niter_max
       LOG_INFO_CONT('(1x,A,I12)')            'number of solutions accepted with a warning     : ', SOLVER_nwarn
       LOG_INFO_CONT('(1x,A,ES12.4)')         'largest true relative residual of the solutions : ', SOLVER_tres_max
       HIVI_setup_done = .false.

       call ATMOS_DYN_FVM_velocity_finalize
    end if

    if ( allocated( ZERO_DIFF ) ) then
       !$acc exit data delete(ZERO_DIFF)
       deallocate( ZERO_DIFF )
    end if

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi_finalize

  !-----------------------------------------------------------------------------
  !> Statistics of the linear solver since the last setup, and the values of its last call (for the tests)
  !> niter is the number of iterations in which the operator was applied (0 if the initial guess is accepted).
  !> All the values are host values that the solver has anyway; nothing is computed for them.
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( &
       ncall, niter_total, niter_max, nwarn, &
       tres_max,                             &
       niter_last, tres_last, rho_last       )
    implicit none
    integer(int64), intent(out) :: ncall       ! number of calls of the solver
    integer(int64), intent(out) :: niter_total ! total number of iterations
    integer,        intent(out) :: niter_max   ! largest number of iterations in a call
    integer,        intent(out) :: nwarn       ! number of solutions accepted with a warning
    real(DP),       intent(out), optional :: tres_max   ! largest true relative residual of a returned solution
    integer,        intent(out), optional :: niter_last ! number of iterations of the last call
    real(DP),       intent(out), optional :: tres_last  ! true relative residual |B - M x|_2 / |B|_2 of the last call (0 if B = 0)
    real(DP),       intent(out), optional :: rho_last   ! precision floor of the verdict of the last call (see SOLVER_C; 0 if B = 0)
    !---------------------------------------------------------------------------

    ncall       = SOLVER_ncall
    niter_total = SOLVER_niter_total
    niter_max   = SOLVER_niter_max
    nwarn       = SOLVER_nwarn
    if ( present(tres_max) )   tres_max   = SOLVER_tres_max
    if ( present(niter_last) ) niter_last = SOLVER_niter_last
    if ( present(tres_last) )  tres_last  = SOLVER_tres_last
    if ( present(rho_last) )   rho_last   = SOLVER_rho_last

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi_get_stats

  !-----------------------------------------------------------------------------
  !> The check of the preconditioner (the unit tests only; check_precond): with request, every following call of the
  !> short step checks the preconditioner PM against the operator without the metric terms applied to probe vectors,
  !> before the solve, and keeps the largest error (in units of u = spacing(1.0_RP) times the scale of the row,
  !> |PM(1)| + |PM(2)| + |PM(3)|) and the number of the cells checked, summed over the processes; err_max and nprobe
  !> return them (err_max < 0 if nothing was checked). A call without request stops the checks and clears the result
  !> after returning it; one with request clears it before the checks. The setup clears the request and the result.
  !> The model never requests it.
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi_test_precond( &
       request, err_max, nprobe )
    implicit none
    logical,  intent(in)            :: request
    real(DP), intent(out), optional :: err_max
    integer,  intent(out), optional :: nprobe
    !---------------------------------------------------------------------------

    if ( present(err_max) ) err_max = PRECOND_err
    if ( present(nprobe) )  nprobe  = PRECOND_nprobe
    PRECOND_request = request
    PRECOND_err     = -1.0_DP
    PRECOND_nprobe  = 0

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi_test_precond

  !-----------------------------------------------------------------------------
  !> The short step of FVM-HIVI: the implicit terms at the implicit time level, from the state of the step start
  !> with the increment gamma dt (see the description of the module)
  subroutine ATMOS_DYN_Tstep_short_fvm_hivi( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, &
       PROG_RK,                                     &
       mflx_hi, tflx_hi, momflx_hi,                 &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,   &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,  &
       PROG0, PROG,                                 &
       DPRES0, RT2P, CORIOLI,                       &
       num_diff, wdamp_coef, divdmp_coef, DDIV,     &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T,               &
       FLAG_FCT_ALONG_STREAM,                       &
       CDZ, FDZ, FDX, FDY,                          &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,          &
       REF_dens, REF_rhot,                          &
       BND_W, BND_E, BND_S, BND_N, TwoD,            &
       dtrk, dt, last, hist_momflx                  )
    use scale_atmos_grid_cartesC_index
    use scale_const, only: &
       GRAV   => CONST_GRAV
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_flux_valueW_Z, &
       ATMOS_DYN_FVM_fluxMFZ_XYZ,   &
       ATMOS_DYN_FVM_fluxMFX_XYZ,   &
       ATMOS_DYN_FVM_fluxMFY_XYZ,   &
       ATMOS_DYN_FVM_fluxMFZ_XYW,   &
       ATMOS_DYN_FVM_fluxMFX_XYW,   &
       ATMOS_DYN_FVM_fluxMFY_XYW,   &
       ATMOS_DYN_FVM_fluxMFZ_UYZ,   &
       ATMOS_DYN_FVM_fluxMFX_UYZ,   &
       ATMOS_DYN_FVM_fluxMFY_UYZ,   &
       ATMOS_DYN_FVM_fluxMFZ_XVZ,   &
       ATMOS_DYN_FVM_fluxMFX_XVZ,   &
       ATMOS_DYN_FVM_fluxMFY_XVZ
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAX_UYZ,  &
       AREAZJ_XY,  &
       VOL_UYZ,    &
       VOL_XVZ,    &
       VOL_XYW,    &
       RVOL_XYZ,   &
       RVOL_UYZ,   &
       RVOL_XYW,   &
       CAREAX_ZY,  &
       CAREAY_ZX,  &
       CAREAZ_XY,  &
       RCAREAZ_XY, &
       C13A_UYW,   &
       C13B_UYW,   &
       C23A_XVW,   &
       C23B_XVW,   &
       CDX => MF_CDX, & ! the widths of the cells, which are not arguments of the short step
       CDY => MF_CDY
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_calc, &
       ATMOS_DYN_FVM_velocity_post, &
       ATMOS_DYN_FVM_velocity_wait
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_store_momflx_nv
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux,  &
       ATMOS_DYN_hist_tend_scale, &
       ATMOS_DYN_hist_tend_put
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XVZ,   &
       RAREAX_UYZ, &
       RAREAY_XVZ, &
       RAREAZ_XY
#endif
    implicit none

    real(RP), intent(out) :: DENS_RK(KA,IA,JA)   ! prognostic variables (the new variables, see the description)
    real(RP), intent(out) :: MOMZ_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMX_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMY_RK(KA,IA,JA)   !
    real(RP), intent(out) :: RHOT_RK(KA,IA,JA)   !

    real(RP), intent(out) :: PROG_RK(KA,IA,JA,VA)  !

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux [kg/s]; input: the prescribed mass flux at the lateral
                                                   ! boundary faces (BND_*), which is returned unchanged, and that of
                                                   ! the neighbour process in the halo toward it (in 3-D)
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! flux of Theta [K kg/s]
    real(RP), intent(out)   :: momflx_hi(KA,IA,JA,3,3) ! momentum flux (direction, MOMZ/MOMX/MOMY); set only if hist_momflx

    real(RP), intent(in),target :: DENS0(KA,IA,JA) ! prognostic variables
    real(RP), intent(in),target :: MOMZ0(KA,IA,JA) ! at previous dynamical time step
    real(RP), intent(in),target :: MOMX0(KA,IA,JA) !
    real(RP), intent(in),target :: MOMY0(KA,IA,JA) !
    real(RP), intent(in),target :: RHOT0(KA,IA,JA) !

    real(RP), intent(in) :: DENS(KA,IA,JA)   ! prognostic variables
    real(RP), intent(in) :: MOMZ(KA,IA,JA)   ! at previous RK step
    real(RP), intent(in) :: MOMX(KA,IA,JA)   !
    real(RP), intent(in) :: MOMY(KA,IA,JA)   !
    real(RP), intent(in) :: RHOT(KA,IA,JA)   !

    real(RP), intent(in) :: DENS_t(KA,IA,JA)
    real(RP), intent(in) :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in) :: MOMX_t(KA,IA,JA)
    real(RP), intent(in) :: MOMY_t(KA,IA,JA)
    real(RP), intent(in) :: RHOT_t(KA,IA,JA)

    real(RP), intent(in)  :: PROG0(KA,IA,JA,VA)
    real(RP), intent(in)  :: PROG (KA,IA,JA,VA)

    real(RP), intent(in) :: DPRES0(KA,IA,JA)
    real(RP), intent(in) :: RT2P(KA,IA,JA)
    real(RP), intent(in) :: CORIOLI(IA,JA)
    real(RP), intent(in) :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in) :: wdamp_coef(KA)
    real(RP), intent(in) :: divdmp_coef
    real(RP), intent(in) :: DDIV(KA,IA,JA)

    ! not used: FCT of the momentum and rho*theta is not implemented in this scheme (rejected by ATMOS_DYN_driver_setup of SCALE-RM); the FCT of the tracers is applied in the tracer advection
    logical,  intent(in) :: FLAG_FCT_MOMENTUM
    logical,  intent(in) :: FLAG_FCT_T
    logical,  intent(in) :: FLAG_FCT_ALONG_STREAM

    real(RP), intent(in) :: CDZ(KA)
    real(RP), intent(in) :: FDZ(KA-1)
    real(RP), intent(in) :: FDX(IA-1)
    real(RP), intent(in) :: FDY(JA-1)
    real(RP), intent(in) :: RCDZ(KA)
    real(RP), intent(in) :: RCDX(IA)
    real(RP), intent(in) :: RCDY(JA)
    real(RP), intent(in) :: RFDZ(KA-1)
    real(RP), intent(in) :: RFDX(IA-1)
    real(RP), intent(in) :: RFDY(JA-1)

    real(RP), intent(in)  :: PHI     (KA,IA,JA)           !< geopotential
    real(RP), intent(in)  :: GSQRT   (KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)  :: J13G    (KA,IA,JA,I_XYZ_MAX) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)  :: J23G    (KA,IA,JA,I_XYZ_MAX) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)  :: J33G                         !< (3,3) element of Jacobian matrix
    real(RP), intent(in)  :: MAPF    (IA,JA,2,I_XY_MAX)   !< map factor
    real(RP), intent(in)  :: REF_dens(KA,IA,JA)           !< reference density (VOL_XYZ REF_dens)
    real(RP), intent(in)  :: REF_rhot(KA,IA,JA)           !< VOL_XYZ REF_rhot

    logical,  intent(in)  :: BND_W ! the western  face IS-1 is a prescribed lateral boundary (not referenced if TwoD)
    logical,  intent(in)  :: BND_E ! the eastern  face IE   is a prescribed lateral boundary (not referenced if TwoD)
    logical,  intent(in)  :: BND_S ! the southern face JS-1 is a prescribed lateral boundary
    logical,  intent(in)  :: BND_N ! the northern face JE   is a prescribed lateral boundary
    logical,  intent(in)  :: TwoD

    real(RP), intent(in)  :: dtrk ! time step of the stage (the output is the step start plus dtrk times the tendency)
    real(RP), intent(in)  :: dt   ! the short time step
    logical,  intent(in)  :: last
    logical,  intent(in)  :: hist_momflx

    ! diagnostic variables (work space)
    real(RP) :: POTT(KA,IA,JA)  ! potential temperature [K]
    real(RP) :: DDENS(KA,IA,JA) ! density deviation from reference of the stage [kg/m3]
    real(RP) :: DPRES(KA,IA,JA) ! pressure deviation from reference of the step start [Pa] (interior)
    real(RP) :: DPRES_S(KA,IA,JA) ! that of the stage [Pa] (with a halo of one): the initial guess of the solver
    real(RP) :: DPRES_N(KA,IA,JA) ! pressure deviation at t=n+1 [Pa]
    real(RP) :: DPGB(IA,JA)       ! offset of the pressure below the domain (KS-1) from the mirrored level KS+1 [Pa]
    real(RP) :: DPGT(IA,JA)       ! offset of the pressure above the domain (KE+1) from the mirrored level KE-1 [Pa]

    real(RP) :: Sr(KA,IA,JA)    ! explicit tendency of D [kg/s]
    real(RP) :: Sw(KA,IA,JA)    ! explicit tendency of Z without the pressure gradient and the buoyancy [kg/s2]
    real(RP) :: SX(KA,IA,JA)    ! explicit tendency of X without the pressure gradient [kg/s2]
    real(RP) :: SY(KA,IA,JA)    ! explicit tendency of Y without the pressure gradient [kg/s2]
    real(RP) :: St(KA,IA,JA)    ! explicit tendency of Theta [K kg/s]
    real(RP) :: B(KA,IA,JA)

    real(RP) :: duvw

    real(RP) :: qflx_hi (KA,IA,JA,3)
    real(RP) :: mflx_hi2(KA,IA,JA,3) ! explicit part of the mass flux (the numerical diffusion of the density) [kg/s]
    real(RP) :: tflx_ex (KA,IA,JA,3) ! explicit part of the flux of Theta [K kg/s]

    ! for implicit solver
    real(RP) :: PTX(KA,IA,JA)   ! potential temperature at the (u,y,z) faces in the implicit flux of Theta
    real(RP) :: PTY(KA,IA,JA)   ! potential temperature at the (x,v,z) faces
    real(RP) :: PTZ(KA,IA,JA)   ! potential temperature at the (x,y,w) faces (zero at KS-1 and KE)
    real(RP) :: RHOH(KA,IA,JA)  ! RVOL_XYZ / ( RT2P * POTT ): change of the density with the pressure at constant theta
    real(RP) :: DIAG0(KA,IA,JA) ! RV0 / ( RT2P * dti**2 ), RV0 = RCDZ * RCAREAZ_XY
    real(RP) :: Re(KA,IA,JA)    ! part of the density deviation of the buoyancy independent of the new pressure [kg/m3]
    real(RP) :: SwE(KA,IA,JA)   ! part of the tendency of Z independent of the new pressure [kg/s2]
    real(RP) :: PM(3,KA,IA,JA)  ! vertical tridiagonal part of the local operator (1: k, 2: k-1, 3: k+1)
#ifdef DEBUG
    real(RP) :: res(KA,IA,JA)   ! true residual of the solution of the linear solver (for check_pres)
#endif
    real(RP) :: LX(KA,IA,JA)    ! work: response of X to the pressure [kg/s2]
    real(RP) :: LY(KA,IA,JA)    ! work: (Y)
    real(RP) :: LZ(KA,IA,JA)    ! work: (Z)
    real(RP) :: FM(KA,IA,JA)    ! work: metric part of the vertical mass flux [kg/s]
    real(RP) :: FMS(KA,IA,JA)   ! metric part of the vertical mass flux of MOM0 + dti * S
    real(RP) :: QTH(KA,IA,JA)   ! relative change of the potential temperature from the stage to the implicit level
    real(RP) :: EX(KA,IA,JA)    ! entropy correction of the mass flux at the (u,y,z) faces [kg/s]
    real(RP) :: EY(KA,IA,JA)    ! (x,v,z) faces
    real(RP) :: EZ(KA,IA,JA)    ! (x,y,w) faces
    logical  :: metric          ! J13G or J23G is not zero in this process (the metric terms of the implicit part)

    real(RP) :: dti   ! increment of the implicit time level from the step start, gamma dt
    real(RP) :: dtb   ! shift of the predictor of the density in the buoyancy from the stage, dt / 2 - gamma dt
    real(RP) :: rdti  ! 1 / dti
#ifdef HIST_TEND
    real(RP) :: rdtrk ! 1 / dtrk
#endif

    ! range of the faces at which the horizontal momentum responds to the new pressure (implicit faces):
    ! i = ifs..ife (x), j = jfs..jfe (y); a prescribed lateral boundary face (BND_*) is excluded
    integer :: ifs, ife, jfs, jfe

    integer :: IIS, IIE, JJS, JJE
    integer :: iee, iee1, jee
    integer :: k, i, j
    logical :: vel_wait ! the exchange of the velocities is to be waited for
#ifdef HIST_TEND
    integer  :: ie_hist ! the last i of the items of the advection (IS in 2-D)
    ! the tendency history (ATMOS_DYN_hist_tend_put): the advection (I_DENS to I_RHOT), pg, wdmp, ddiv (Z, X, Y),
    ! cf (X, Y). The changes of MOMZ, MOMX, MOMY and RHOT carried by the damping of the density (DENS_damp of the
    ! large step, with the damping or the nudging of the density) are in the tendencies MOM*_t, RHOT_t given to the
    ! short step but in no item, nor in *_t_damp of the large step
    real(RP) :: advcv_t(KA,IA,JA,5)
    real(RP) :: advch_t(KA,IA,JA,5)
    real(RP) :: pg_t   (KA,IA,JA,3)
    real(RP) :: wdmp_t (KA,IA,JA)
    real(RP) :: ddiv_t (KA,IA,JA,3)
    real(RP) :: cf_t   (KA,IA,JA,2)
#endif

    ! the momentum fluxes of the explicit part for the history (ATMOS_DYN_store_momflx_nv): the fluxes integrated
    ! over the faces [N] (the implicit solver has no momentum flux)
    !$acc data copyout(momflx_hi) if(hist_momflx)
    if ( hist_momflx ) then
       !$acc kernels async
       momflx_hi(:,:,:,:,:) = 0.0_RP
       !$acc end kernels
    end if

    !$acc data &
    !$acc copy(mflx_hi) &
    !$acc copyout(DENS_RK,MOMZ_RK,MOMX_RK,MOMY_RK,RHOT_RK,PROG_RK, &
    !$acc         tflx_hi) &
    !$acc copyin(DENS0,MOMZ0,MOMX0,MOMY0,RHOT0, &
    !$acc        DENS,MOMZ,MOMX,MOMY,RHOT,DENS_t,MOMZ_t,MOMX_t,MOMY_t,RHOT_t, &
    !$acc        DPRES0,RT2P,CORIOLI,num_diff,wdamp_coef,DDIV, &
    !$acc        CDZ,CDX,CDY,FDZ,FDX,FDY,RCDZ,RCDX,RCDY,RFDZ,RFDX,RFDY, &
    !$acc        PHI,GSQRT,J13G,J23G,MAPF,REF_dens,REF_rhot) &
    !$acc create(POTT,DDENS,DPRES,DPRES_S,DPRES_N,DPGB,DPGT, &
    !$acc        Sr,Sw,SX,SY,St,B, &
    !$acc        qflx_hi,mflx_hi2,tflx_ex, &
#ifdef DEBUG
    !$acc        res, &
#endif
    !$acc        PTX,PTY,PTZ,RHOH,DIAG0,Re,SwE,PM,LX,LY,LZ,FM,FMS,QTH,EX,EY,EZ)

#ifdef HIST_TEND
    !$acc data create(advcv_t,advch_t,pg_t,wdmp_t,ddiv_t,cf_t)
    if ( last ) then
       !$acc kernels
       advcv_t(:,:,:,:) = 0.0_RP
       advch_t(:,:,:,:) = 0.0_RP
       pg_t   (:,:,:,:) = 0.0_RP
       wdmp_t (:,:,:)   = 0.0_RP
       ddiv_t (:,:,:,:) = 0.0_RP
       cf_t   (:,:,:,:) = 0.0_RP
       !$acc end kernels
    end if
#endif

#ifdef DEBUG
    !$acc kernels
    DPRES(:,:,:) = UNDEF
    DPRES_S(:,:,:) = UNDEF
    POTT(:,:,:) = UNDEF
    DDENS(:,:,:) = UNDEF

    qflx_hi(:,:,:,:) = UNDEF
    mflx_hi2(:,:,:,:) = UNDEF
    tflx_ex(:,:,:,:) = UNDEF

    Sr(:,:,:) = UNDEF
    Sw(:,:,:) = UNDEF
    SX(:,:,:) = UNDEF
    SY(:,:,:) = UNDEF
    St(:,:,:) = UNDEF

    B(:,:,:) = UNDEF

    PTX(:,:,:) = UNDEF
    PTY(:,:,:) = UNDEF
    PTZ(:,:,:) = UNDEF
    RHOH(:,:,:) = UNDEF
    DIAG0(:,:,:) = UNDEF
    Re(:,:,:) = UNDEF
    SwE(:,:,:) = UNDEF
    PM(:,:,:,:) = UNDEF
    res(:,:,:) = UNDEF
    LX(:,:,:) = UNDEF
    LY(:,:,:) = UNDEF
    LZ(:,:,:) = UNDEF
    FM(:,:,:) = UNDEF
    FMS(:,:,:) = UNDEF
    QTH(:,:,:) = UNDEF
    EX(:,:,:) = UNDEF
    EY(:,:,:) = UNDEF
    EZ(:,:,:) = UNDEF
    DPGB(:,:) = UNDEF
    DPGT(:,:) = UNDEF
    !$acc end kernels
#endif

#if defined DEBUG || defined QUICKDEBUG
    !$acc kernels
    DENS_RK(   1:KS-1,:,:)   = UNDEF
    DENS_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMZ_RK(   1:KS-1,:,:)   = UNDEF
    MOMZ_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMX_RK(   1:KS-1,:,:)   = UNDEF
    MOMX_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMY_RK(   1:KS-1,:,:)   = UNDEF
    MOMY_RK(KE+1:KA  ,:,:)   = UNDEF
    RHOT_RK(   1:KS-1,:,:)   = UNDEF
    RHOT_RK(KE+1:KA  ,:,:)   = UNDEF
    PROG_RK(   1:KS-1,:,:,:) = UNDEF
    PROG_RK(KE+1:KA  ,:,:,:) = UNDEF
    !$acc end kernels
#endif

    dti   = IMPLICIT_GAMMA * dt
    dtb   = ( 0.5_RP - IMPLICIT_GAMMA ) * dt
    rdti  = 1.0_RP / dti
#ifdef HIST_TEND
    rdtrk = 1.0_RP / dtrk
#endif

    ! Lateral boundaries: at a prescribed boundary face (BND_*; on the edge ranks of a non-periodic domain) the normal
    ! momentum is prescribed and the mass flux is the incoming mflx_hi (boundary value plus the offset of the mass
    ! adjustment), as in FVM-HEVE. The momentum there does not respond to the new pressure (L = 0) and is not updated,
    ! the mass flux is not changed (no numerical diffusion of the density through the face), and it enters the
    ! right-hand side B only; the operator M does not couple the cells across the face. See the comments below.
    ifs = IS-1
    ife = IE
    jfs = JS-1
    jfe = JE
    if ( BND_W .and. .not. TwoD ) ifs = IS
    if ( BND_E .and. .not. TwoD ) ife = IE-1
    if ( BND_S ) jfs = JS
    if ( BND_N ) jfe = JE-1

    ! the metric terms of the implicit part are skipped in a process in which J13G and J23G are zero
    ! (in the operator, the right-hand side, the update and the offsets of the pressure below/above the domain alike;
    ! the terms are then exactly zero).
    ! J13G and J23G are arguments, so the flag is computed in every call (one pass over them, small compared with
    ! the solver).
    metric = .false.
    !$acc kernels
    !$acc loop collapse(3) reduction(.or.:metric)
    do j = JS-1, JE
    do i = IS, IE
    do k = KS-1, KE
       metric = metric .or. J23G(k,i,j,I_XVW) /= 0.0_RP
    enddo
    enddo
    enddo
    !$acc end kernels
    if ( .not. TwoD ) then
       !$acc kernels
       !$acc loop collapse(3) reduction(.or.:metric)
       do j = JS, JE
       do i = IS-1, IE
       do k = KS-1, KE
          metric = metric .or. J13G(k,i,j,I_UYW) /= 0.0_RP
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    ! potential temperature in the whole halo, which the flux schemes of the flux of Theta may read
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS-JHALO, JE+JHALO
    do i = max(IS-IHALO,1), min(IE+IHALO,IA)
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, RHOT(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !##### velocities at the points of the momenta #####
    ! as in FVM-HEVI: the momentum times the volume of its cell divided by the mass of the cell. The exchange of
    ! VELX at i = IA and VELY at j = JA is posted here and waited for before the momentum equation (x) of the first
    ! block. The kernels of the velocities are asynchronous: they are waited for before the kernels of this scheme,
    ! which are synchronous, read the velocities or the mass fluxes mf*
    call ATMOS_DYN_FVM_velocity_calc( MOMZ, MOMX, MOMY, DENS, & ! (in)
                                      FDX, FDY,               & ! (in)
                                      TwoD                    ) ! (in)
    call ATMOS_DYN_FVM_velocity_post( TwoD )
    !$acc wait
    vel_wait = .true.

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       ! the pressure of the stage (RT2P is RT2P RVOL_XYZ, RHOT and REF_rhot are Theta and VOL_XYZ REF_rhot), the
       ! initial guess of the solver, and the offsets of the pressure below and above the domain from the mirrored
       ! levels (with the density D RVOL_XYZ of the stage)
       call hivi_dpres_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, & ! (in)
                           DPRES_S, DPGB, DPGT,                    & ! (out)
                           DPRES0, RT2P, RHOT, REF_rhot, DENS, PHI, RVOL_XYZ ) ! (in)

       ! the pressure of the step start, the deviation of the density [kg/m3] of the stage (the difference of the two
       ! stored arrays, then per volume), the change of the density with the pressure, and the diagonal term of the
       ! operator
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, DENS(k,i,j) )
          call CHECK( __LINE__, RHOT0(k,i,j) )
          call CHECK( __LINE__, REF_dens(k,i,j) )
          call CHECK( __LINE__, RT2P(k,i,j) )
#endif
          DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT0(k,i,j) - REF_rhot(k,i,j) )
          DDENS(k,i,j) = ( DENS(k,i,j) - REF_dens(k,i,j) ) * RVOL_XYZ(k,i,j)
          RHOH (k,i,j) = RVOL_XYZ(k,i,j) / ( RT2P(k,i,j) * POTT(k,i,j) )
          DIAG0(k,i,j) = RCDZ(k) * RCAREAZ_XY(i,j) / ( RT2P(k,i,j) * dti * dti )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### continuity equation #####
       ! the mass fluxes advecting the momenta (mfX, mfY, mfZ: those of the continuity equation of the stage, as in
       ! FVM-HEVI), and the explicit part of the mass flux of the continuity equation, mflx_hi2 (the numerical
       ! diffusion of the density; the metric part of the vertical mass flux is in the implicit part, at the
       ! implicit level; zero at the held faces)
       if ( TwoD ) then
          call hivi_mflx_z_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mfZ, mflx_hi2, MOMY, MOMZ, &
                                  num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
       else
          call hivi_mflx_z_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mfZ, mflx_hi2, MOMX, MOMY, &
                               MOMZ, num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
          call hivi_mflx_x_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IS, IE, JE, BND_W, BND_E, BND_N, &
                               mfX, mflx_hi2, mflx_hi, MOMX, num_diff )
       end if
       iee1 = IIE + 1
       if ( TwoD ) iee1 = IS
       call hivi_mflx_y_nv( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, IE, JS, JE, BND_S, BND_N, BND_E, &
                            mfY, mflx_hi2, mflx_hi, MOMY, num_diff )
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### momentum equation (z) #####
       ! the fluxes of the momentum advected by the mass fluxes, integrated over the faces (as FVM-HEVI)
       call ATMOS_DYN_FVM_fluxMFZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELZ, num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELZ, num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELZ, num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,ZDIR), qflx_hi, ZDIR, 1.0_RP, .false., &
                                                         KE-1, TwoD, IIS, IIE, JJS, JJE )
       !$acc wait
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMZ), advch_t(:,:,:,I_MOMZ), qflx_hi, RVOL_XYW, &
                                         1.0_RP, .false., KS, KE-1, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif

       ! Sw: the convergence of the fluxes times J33G AREAZ_XY divided by the volume of the cell, the Rayleigh
       ! damping, the divergence damping and the tendency (no pressure gradient and no buoyancy: implicit)
       if ( TwoD ) then
          call ATMOS_DYN_FVM_helper_sw_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, ATMOS_DYN_FVM_helper_SYNC, dtrk, &
                                           divdmp_coef, Sw, qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, &
                                           VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
                                           , last, wdmp_t, ddiv_t(:,:,:,1) &
#endif
                                           )
       else
          call ATMOS_DYN_FVM_helper_sw( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, ATMOS_DYN_FVM_helper_SYNC, &
                                        dtrk, divdmp_coef, Sw, qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, &
                                        AREAZJ_XY, VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
                                        , last, wdmp_t, ddiv_t(:,:,:,1) &
#endif
                                        )
       end if
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
          Sw(KS-1,i,j) = 0.0_RP
          Sw(KE  ,i,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### momentum equation (x) #####

       if ( vel_wait ) then
          ! the exchange of the velocities posted before the blocks (first block only), and VELX at i = IA and
          ! VELY at j = JA at the lateral boundaries of the domain
          call ATMOS_DYN_FVM_velocity_wait( MOMX, MOMY, DENS, & ! (in)
                                            BND_E, BND_N,     & ! (in)
                                            TwoD              ) ! (in)
          !$acc wait
          vel_wait = .false.
       end if

       call ATMOS_DYN_FVM_fluxMFZ_UYZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELX, num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_UYZ( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELX, num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_UYZ( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELX, num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,XDIR), qflx_hi, XDIR, 1.0_RP, .false., &
                                                         KE, TwoD, IIS, IIE, JJS, JJE )
       !$acc wait
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = min(IIE,IEH)
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMX), advch_t(:,:,:,I_MOMX), qflx_hi, RVOL_UYZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif

       ! SX: the advection, the Coriolis force and the metric terms of the map factors, the divergence damping and
       ! the tendency, as FVM-HEVI (no pressure gradient: implicit, except the offsets of the pressure below and
       ! above the domain of its metric term); zero at a held face
       if ( TwoD ) then
          call hivi_sx_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, SX, MOMY, MOMX_t, VELX, AREAX_UYZ, &
                              RVOL_UYZ, qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
                              , last, cf_t(:,:,:,1) &
#endif
                              )
       else
          iee = min(IIE,IEH)
          call hivi_sx_nv( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, dtrk, divdmp_coef, SX, MOMY, DDIV, &
                           MOMX_t, VELX, VELY, VOL_UYZ, qflx_hi, RFDX, CDY, MAPF, COEF_CF_U, RMAPF &
#ifdef HIST_TEND
                           , last, cf_t(:,:,:,1), ddiv_t(:,:,:,2) &
#endif
                           )
          if ( iee < IIE ) then
             ! the held face IE at the eastern boundary
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                SX(k,IE,j) = 0.0_RP
             enddo
             enddo
             !$acc end kernels
          end if
          if ( metric ) then
             ! pressure gradient force (metric term): offsets of the pressure below/above the domain from the mirrored
             ! levels, which are read only at the faces KS-1 and KE (the levels KS and KE); the face integral
             ! (AREAX_UYZ times the term of the former form)
             !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
             !$acc kernels
             do j = JJS, JJE
             do i = IIS, iee
#ifdef DEBUG
                call CHECK( __LINE__, DPGB(i+1,j) )
                call CHECK( __LINE__, DPGB(i  ,j) )
                call CHECK( __LINE__, DPGT(i+1,j) )
                call CHECK( __LINE__, DPGT(i  ,j) )
#endif
                SX(KS,i,j) = SX(KS,i,j) &
                           + J13G(KS-1,i,j,I_UYW) * ( 1.0_RP - F2H_UYZ(KS-1,i,j) ) * ( DPGB(i+1,j)+DPGB(i,j) ) &
                           * 0.5_RP * RCDZ(KS) * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(KS,j) * RMAPF(i,j,2,I_UY) )
                SX(KE,i,j) = SX(KE,i,j) &
                           - J13G(KE,i,j,I_UYW) * F2H_UYZ(KE,i,j) * ( DPGT(i+1,j)+DPGT(i,j) ) &
                           * 0.5_RP * RCDZ(KE) * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(KE,j) * RMAPF(i,j,2,I_UY) )
#ifdef HIST_TEND
                ! a part of the pressure gradient (MOMX_t_pg); the residual of the update adds the implicit part
                if ( last ) then
                   pg_t(KS,i,j,2) = J13G(KS-1,i,j,I_UYW) * ( 1.0_RP - F2H_UYZ(KS-1,i,j) ) * ( DPGB(i+1,j)+DPGB(i,j) ) &
                                  * 0.5_RP * RCDZ(KS) * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(KS,j) * RMAPF(i,j,2,I_UY) )
                   pg_t(KE,i,j,2) = pg_t(KE,i,j,2) - J13G(KE,i,j,I_UYW) * F2H_UYZ(KE,i,j) * ( DPGT(i+1,j)+DPGT(i,j) ) &
                                  * 0.5_RP * RCDZ(KE) * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(KE,j) * RMAPF(i,j,2,I_UY) )
                end if
#endif
             enddo
             enddo
             !$acc end kernels
          end if
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### momentum equation (y) #####

       call ATMOS_DYN_FVM_fluxMFZ_XVZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELY, num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XVZ( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELY, num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_XVZ( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELY, num_diff(:,:,:,I_MOMY,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,YDIR), qflx_hi, YDIR, 1.0_RP, .false., &
                                                         KE, TwoD, IIS, IIE, JJS, JJE )
       !$acc wait
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMY), advch_t(:,:,:,I_MOMY), qflx_hi, RVOL_XVZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, min(JJE,JEH) )
       end if
#endif

       jee = min(JJE,JEH)
       if ( TwoD ) then
          call hivi_sy_2d_nv( KA, KS, KE, IA, IS, JA, JJS, jee, dtrk, divdmp_coef, SY, MOMX, DDIV, MOMY_t, &
                              VELX, VOL_XVZ, qflx_hi, RFDY, CDX, MAPF, RMAPF, COEF_CF_V &
#ifdef HIST_TEND
                              , last, cf_t(:,:,:,2), ddiv_t(:,:,:,3) &
#endif
                              )
       else
          call hivi_sy_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, jee, dtrk, divdmp_coef, SY, MOMX, DDIV, &
                           MOMY_t, VELX, VELY, VOL_XVZ, qflx_hi, RFDY, CDX, MAPF, COEF_CF_V, RMAPF &
#ifdef HIST_TEND
                           , last, cf_t(:,:,:,2), ddiv_t(:,:,:,3) &
#endif
                           )
       end if
       if ( jee < JJE ) then
          ! the held face JE at the northern boundary
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = IIS, IIE
          do k = KS, KE
             SY(k,i,JE) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
       end if
       if ( metric ) then
          ! pressure gradient force (metric term): offsets of the pressure below/above the domain, as in x;
          ! i = IS if TwoD
          !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, jee
          do i = IIS, IIE
#ifdef DEBUG
             call CHECK( __LINE__, DPGB(i,j+1) )
             call CHECK( __LINE__, DPGB(i,j  ) )
             call CHECK( __LINE__, DPGT(i,j+1) )
             call CHECK( __LINE__, DPGT(i,j  ) )
#endif
             SY(KS,i,j) = SY(KS,i,j) &
                        + J23G(KS-1,i,j,I_XVW) * ( 1.0_RP - F2H_XVZ(KS-1,i,j) ) * ( DPGB(i,j+1)+DPGB(i,j) ) &
                        * 0.5_RP * RCDZ(KS) * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(KS,i) * RMAPF(i,j,1,I_XV) )
             SY(KE,i,j) = SY(KE,i,j) &
                        - J23G(KE,i,j,I_XVW) * F2H_XVZ(KE,i,j) * ( DPGT(i,j+1)+DPGT(i,j) ) &
                        * 0.5_RP * RCDZ(KE) * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(KE,i) * RMAPF(i,j,1,I_XV) )
#ifdef HIST_TEND
             ! a part of the pressure gradient (MOMY_t_pg); the residual of the update adds the implicit part
             if ( last ) then
                pg_t(KS,i,j,3) = J23G(KS-1,i,j,I_XVW) * ( 1.0_RP - F2H_XVZ(KS-1,i,j) ) * ( DPGB(i,j+1)+DPGB(i,j) ) &
                               * 0.5_RP * RCDZ(KS) * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(KS,i) * RMAPF(i,j,1,I_XV) )
                pg_t(KE,i,j,3) = pg_t(KE,i,j,3) - J23G(KE,i,j,I_XVW) * F2H_XVZ(KE,i,j) * ( DPGT(i,j+1)+DPGT(i,j) ) &
                               * 0.5_RP * RCDZ(KE) * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(KE,i) * RMAPF(i,j,1,I_XV) )
             end if
#endif
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### Thermodynamic Equation #####

       ! the explicit part of the flux of Theta: that of the explicit mass flux mflx_hi2 [K kg/s]
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( tflx_ex(:,:,:,ZDIR), & ! (out)
            mflx_hi2(:,:,:,ZDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ( tflx_ex(:,:,:,XDIR), & ! (out)
            mflx_hi2(:,:,:,XDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       call ATMOS_DYN_FVM_fluxMFY_XYZ( tflx_ex(:,:,:,YDIR), & ! (out)
            mflx_hi2(:,:,:,YDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       !$acc wait

       ! the explicit tendencies of Theta and D: the convergences of the fluxes (no metric) and the tendencies
       call hivi_srst_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi2, tflx_ex, DENS_t, RHOT_t, &
                          Sr, St, TwoD )
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### potential temperature at the faces in the implicit flux of Theta #####
       ! The values of the flux scheme (ATMOS_DYN_FVM_FLUX_TYPE) with the upwind direction of the momentum at the
       ! stage, so that the implicit flux is linear in the new momentum. The flux routines return the flux of the mass
       ! flux sgn (+1 or -1, in LX and LY), i.e., sgn times the value at the faces; the product with sgn is exact.

       ! at (u, y, z)
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = IIS-1, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMX(k,i,j) )
#endif
             LX(k,i,j) = sign( 1.0_RP, MOMX(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          ! at a prescribed lateral boundary face, the upwind direction of the prescribed mass flux (as in FVM-HEVE)
          if ( ifs == IS .and. IIS == IS ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                LX(k,IS-1,j) = sign( 1.0_RP, mflx_hi(k,IS-1,j,XDIR) )
             enddo
             enddo
             !$acc end kernels
          end if
          if ( ife == IE-1 .and. IIE == IE ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                LX(k,IE,j) = sign( 1.0_RP, mflx_hi(k,IE,j,XDIR) )
             enddo
             enddo
             !$acc end kernels
          end if
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
          call ATMOS_DYN_FVM_fluxMFX_XYZ( PTX, & ! (out)
               LX, POTT, & ! (in)
               ZERO_DIFF, & ! (in)
               CDZ, & ! (in)
               IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
          !$acc wait
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = IIS-1, IIE
          do k = KS, KE
             PTX(k,i,j) = PTX(k,i,j) * LX(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if

       ! at (x, v, z)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k,i,j) )
#endif
          LY(k,i,j) = sign( 1.0_RP, MOMY(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       if ( jfs == JS .and. JJS == JS ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = IIS, IIE
          do k = KS, KE
             LY(k,i,JS-1) = sign( 1.0_RP, mflx_hi(k,i,JS-1,YDIR) )
          enddo
          enddo
          !$acc end kernels
       end if
       if ( jfe == JE-1 .and. JJE == JE ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = IIS, IIE
          do k = KS, KE
             LY(k,i,JE) = sign( 1.0_RP, mflx_hi(k,i,JE,YDIR) )
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       call ATMOS_DYN_FVM_fluxMFY_XYZ( PTY, & ! (out)
            LY, POTT, & ! (in)
            ZERO_DIFF, & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       !$acc wait
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KS, KE
          PTY(k,i,j) = PTY(k,i,j) * LY(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels

       ! at (x, y, w): see below (after the exchange of the halo of SX and SY)

    enddo
    enddo

    ! implicit solver
    !
    ! The pressure DPRES_N at the implicit time level is the solution of M DPRES_N = B, where M is the Schur
    ! complement of the update that is actually performed below (the acoustic and buoyancy terms at the implicit
    ! time level: from the state of the step start, DENS0 to RHOT0, with the increment dti; see the description of
    ! the module; X, Y, Z, Theta and the fluxes integrated over the faces):
    !   F_N   = F0 + dti * ( S + L(DPRES_N) )           (F: X, Y, Z; S: explicit part (at the stage); L: response)
    !   F*    = F_N + E                                 (E: the entropy correction of the mass flux, below)
    !   Theta_N = Theta0 + dti * ( - Dth[F*] + St )       (Dth: the difference of the flux PT * F*)
    !   DPRES_N - DPRES = RT2P * ( Theta_N - Theta0 )     (DPRES: the pressure of the step start)
    ! and the output is the state of the step start plus dtrk times the same tendency:
    !   F_RK  = F0 + dtrk * ( S + L(DPRES_N) ),   Theta_RK = Theta0 + dtrk * ( - Dth[F*] + St ),
    ! the mass flux of the continuity equation and of the flux of Theta being F* (plus the numerical diffusion).
    ! Each row is the equation of Theta of the cell divided by CDX CDY CDZ (RV0 = RCDZ RCAREAZ_XY), which equals the
    ! row of the former form (the momentum form, scaled by GSQRT / M12) in exact arithmetic:
    !   M X = - RV0 Dth[ L(X) ] - DIAG0 X,                    DIAG0 = RV0 / ( RT2P dti**2 )
    !   B   = RV0 ( Dth[ F0 + dti S + E ] - St ) / dti - DIAG0 DPRES
    ! M is not assembled; it is applied by composition of the update operators (mul_matrix).
    ! L includes the metric term of the horizontal pressure gradient force (hivi_response; the pressure below/above
    ! the domain is that of the level KS+1/KE-1 plus pressure-independent offsets, DPGB/DPGT, which are in S),
    ! and the vertical mass flux of F_N includes the metric part Fm[ X_N, Y_N ] (hivi_fm).
    ! With the residual res = B - M DPRES_N of the returned solution,
    !   ( DPRES_N - DPRES ) - RT2P * ( dti / dtrk ) * ( RHOT_RK - RHOT0 ) = RT2P * dti**2 * res / RV0
    ! (exactly; see check_pres).
    !
    ! Entropy correction: E is the mass flux of the stage F (X, Y and Z + Fm[ X, Y ]) times the face average of
    !   QTH = theta_N / POTT - 1,  theta_N = Theta0 / D0 - dti * POTT / rho * ( ( Sr - St / POTT ) RVOL_XYZ + Ath[ F ] )
    ! (rho = DENS RVOL_XYZ of the stage, Ath below): the density increment at constant pressure carried by the
    ! velocity of the stage, so that the entropy part of the density is advected at the stage as theta (the
    ! potential temperature at the faces is that of the stage). E is in B and in the returned mass flux, not in
    ! the momenta; E = 0 at a prescribed lateral boundary face.
    !
    ! Buoyancy: the density deviation at the implicit level [kg/m3] is
    !   rho'_N = Re + DPRES_N * RHOH,
    !   Re = DDENS - DPRES_S * RHOH + dtb * ( ( Sr - St / POTT ) RVOL_XYZ + Ath[ F ] ),   dtb = dt / 2 - dti,
    ! with DDENS and DPRES_S the density deviation and the pressure of the stage, RHOH = RVOL_XYZ / ( RT2P * POTT )
    ! and Ath (hivi_ath) the rate of change of the density at constant rho*theta, evaluated with the momenta at the
    ! stage, F: the entropy part of the density of the stage, moved by its tendency to the middle of the short step
    ! (dtb = - IMPLICIT_OFFCENTER dt / 2), plus the response to the pressure at the implicit level, so that
    ! IMPLICIT_OFFCENTER does not act on the gravity modes.
    ! The Z update uses the face average of rho'_N times J33G AREAZ_XY.
    ! The potential temperature POTT, RHOH and the potential temperature at the faces are those of the stage.
    !
    ! Lateral boundaries (BND_*): at a prescribed boundary face b, the momentum is that of the stage and the mass flux
    ! is the prescribed one, F_b = mflx_hi(b) [kg/s] (boundary value plus the offset of the mass adjustment), during
    ! the step (S = 0, L = 0 and E = 0 at b; the momentum and mflx_hi at b are not updated). Hence
    ! - L(X) is zero at b (hivi_response): M does not couple the cells across b and no X outside the domain is read;
    ! - F_b enters only B (in Dth[ F0 + dti * S + E ], through LX and LY at b);
    ! - the potential temperature at b is that of the upwind direction of F_b, and Ath uses F_b at b (hivi_ath_bnd);
    ! - the metric part of the vertical mass flux of the cells next to b uses the momentum of the step start at b
    !   (in FMS) and that of the stage (in Ath and E; the same in the model, where both are the momentum held at b);
    ! - there is no numerical diffusion of the density through b (mflx_hi2 = 0 there), while the flux of Theta at b
    !   is F_b times the potential temperature at b plus its numerical diffusion, as in FVM-HEVE.

#ifdef HIVI_BICGSTAB

    ! SX and SY of the faces between the processes (non-persistent exchanges; the persistent exchange of the
    ! velocities is complete)
    call COMM_vars8( SX, 1 )
    call COMM_vars8( SY, 2 )

    !--- potential temperature at the (x, y, w) faces in the implicit flux of Theta
    ! with the upwind direction of the vertical mass flux at the stage, Z + Fm[ X, Y ] (in LZ; see hivi_fm for Fm)
    call hivi_fm( FM,                                   & ! (out)
                  MOMX, MOMY,                           & ! (in)
                  CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, & ! (in)
                  metric, TwoD                          ) ! (in)
    ! (the flux routine is an acc routine vector, called for each column by a gang)
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel
    !$acc loop gang collapse(2)
    do j = JS, JE
    do i = IS, IE
       !$acc loop vector
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, MOMZ(k,i,j) )
          call CHECK( __LINE__, FM(k,i,j) )
#endif
          LZ(k,i,j) = MOMZ(k,i,j) + FM(k,i,j)
       enddo
       call ATMOS_DYN_FVM_flux_valueW_Z( PTZ(:,i,j), & ! (out)
            LZ(:,i,j), POTT(:,i,j), GSQRT(:,i,j,I_XYZ), & ! (in)
            CDZ ) ! (in)
       PTZ(KS-1,i,j) = 0.0_RP
       PTZ(KE  ,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end parallel
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !--- part of the density deviation of the buoyancy independent of the new pressure
    ! Re = DDENS - DPRES_S * RHOH + dtb * ( ( Sr - St / POTT ) * RVOL_XYZ + Ath[ X, Y, Z ] )
    ! (the vertical mass flux in Ath includes the metric part Fm[ X, Y ], in FM); Ath also gives QTH below
    call hivi_ath( Re,                                  & ! (out)
                   MOMX, MOMY, MOMZ, FM,                & ! (in)
                   POTT, PTX, PTY, PTZ, RVOL_XYZ, TwoD  ) ! (in)
    ! at a prescribed lateral boundary face, the mass flux at the implicit level is the prescribed one (exact)
    call hivi_ath_bnd( Re,                     & ! (inout)
                       mflx_hi, MOMX, MOMY,    & ! (in)
                       POTT, PTX, PTY,         & ! (in)
                       RVOL_XYZ,               & ! (in)
                       ifs, ife, jfs, jfe      ) ! (in)

    !--- relative change of the potential temperature from the stage to the implicit level (interior; its halo is
    ! exchanged with SX and SY): theta_N = Theta0 / D0 + dti k_theta with the tendency of the potential temperature of
    ! the stage, k_theta = - theta / rho ( ( Sr - St / theta ) RVOL_XYZ + Ath[ X, Y, Z ] ) (Ath in Re),
    !   QTH = theta_N / theta - 1
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, RHOT0(k,i,j) )
       call CHECK( __LINE__, DENS0(k,i,j) )
       call CHECK( __LINE__, POTT(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, Sr(k,i,j) )
       call CHECK( __LINE__, St(k,i,j) )
       call CHECK( __LINE__, Re(k,i,j) )
#endif
       QTH(k,i,j) = RHOT0(k,i,j) / ( DENS0(k,i,j) * POTT(k,i,j) ) - 1.0_RP &
                  - dti / ( DENS(k,i,j) * RVOL_XYZ(k,i,j) ) &
                  * ( ( Sr(k,i,j) - St(k,i,j) / POTT(k,i,j) ) * RVOL_XYZ(k,i,j) + Re(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    call COMM_vars8( QTH, 3 )

    !--- entropy correction of the vertical mass flux: the vertical mass flux of the stage, Z + Fm[ X, Y ], times
    ! QTH at the face (zero at KS-1 and KE, where it is not used)
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, MOMZ(k,i,j) )
       call CHECK( __LINE__, FM(k,i,j) )
       call CHECK( __LINE__, QTH(k,i,j) )
       call CHECK( __LINE__, QTH(k+1,i,j) )
#endif
       EZ(k,i,j) = ( MOMZ(k,i,j) + FM(k,i,j) ) * 0.5_RP * ( QTH(k,i,j) + QTH(k+1,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, DDENS(k,i,j) )
          call CHECK( __LINE__, DPRES_S(k,i,j) )
          call CHECK( __LINE__, RHOH(k,i,j) )
          call CHECK( __LINE__, Sr(k,i,j) )
          call CHECK( __LINE__, St(k,i,j) )
          call CHECK( __LINE__, Re(k,i,j) )
#endif
          Re(k,i,j) = DDENS(k,i,j) - DPRES_S(k,i,j) * RHOH(k,i,j) &
                    + dtb * ( ( Sr(k,i,j) - St(k,i,j) / POTT(k,i,j) ) * RVOL_XYZ(k,i,j) + Re(k,i,j) )
       enddo
       !--- part of the tendency of Z independent of the new pressure (face average of Re, as in the update)
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, Sw(k,i,j) )
#endif
          SwE(k,i,j) = Sw(k,i,j) - 0.5_RP * GRAV * AREAZJ_XY(i,j) * ( Re(k+1,i,j) + Re(k,i,j) )
       enddo
       SwE(KS-1,i,j) = 0.0_RP
       SwE(KE  ,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    call COMM_wait ( SX, 1 )
    call COMM_wait ( SY, 2 )
    call COMM_wait ( QTH, 3, .false. )

    !--- entropy correction of the horizontal mass fluxes: the momentum of the stage times QTH at the face, at the
    ! implicit faces only (zero at a prescribed lateral boundary face, where it is not computed nor used)
    if ( .not. TwoD ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = ifs, ife
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMX(k,i,j) )
          call CHECK( __LINE__, QTH(k,i,j) )
          call CHECK( __LINE__, QTH(k,i+1,j) )
#endif
          EX(k,i,j) = MOMX(k,i,j) * 0.5_RP * ( QTH(k,i,j) + QTH(k,i+1,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = jfs, jfe
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, MOMY(k,i,j) )
       call CHECK( __LINE__, QTH(k,i,j) )
       call CHECK( __LINE__, QTH(k,i,j+1) )
#endif
       EY(k,i,j) = MOMY(k,i,j) * 0.5_RP * ( QTH(k,i,j) + QTH(k,i,j+1) )
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    ! the momentum at a prescribed lateral boundary face is not changed in the step (as in FVM-HEVE):
    ! zero explicit tendency there, so that LX, LY below are the momentum of the step start (used for the metric
    ! part of the vertical mass flux of the cells next to the face, FMS)
    if ( ifs == IS ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          SX(k,IS-1,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( ife == IE-1 ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          SX(k,IE,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfs == JS ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          SY(k,i,JS-1) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfe == JE-1 ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          SY(k,i,JE) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if

    !--- momentum without the response to the new pressure: F0 + dti * S (in LX, LY, LZ)
    if ( .not. TwoD ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS  , JE
       do i = IS-1, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMX0(k,i,j) )
          call CHECK( __LINE__, SX(k,i,j) )
#endif
          LX(k,i,j) = MOMX0(k,i,j) + dti * SX(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS-1, JE
    do i = IS  , IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, MOMY0(k,i,j) )
       call CHECK( __LINE__, SY(k,i,j) )
#endif
       LY(k,i,j) = MOMY0(k,i,j) + dti * SY(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, MOMZ0(k,i,j) )
       call CHECK( __LINE__, SwE(k,i,j) )
#endif
       LZ(k,i,j) = MOMZ0(k,i,j) + dti * SwE(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    ! the metric part of its vertical mass flux (kept for the mass flux of the new momentum, see below)
    call hivi_fm( FMS,                                  & ! (out)
                  LX, LY,                               & ! (in)
                  CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, & ! (in)
                  metric, TwoD                          ) ! (in)

    ! at a prescribed lateral boundary face, the mass flux in B is the prescribed one [kg/s]
    if ( ifs == IS ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          LX(k,IS-1,j) = mflx_hi(k,IS-1,j,XDIR)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( ife == IE-1 ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          LX(k,IE,j) = mflx_hi(k,IE,j,XDIR)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfs == JS ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          LY(k,i,JS-1) = mflx_hi(k,i,JS-1,YDIR)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfe == JE-1 ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          LY(k,i,JE) = mflx_hi(k,i,JE,YDIR)
       enddo
       enddo
       !$acc end kernels
    end if

    !--- the entropy correction E, which is not in the momentum (FMS is that of MOM0 + dti * S)
    if ( .not. TwoD ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = ifs, ife
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, LX(k,i,j) )
          call CHECK( __LINE__, EX(k,i,j) )
#endif
          LX(k,i,j) = LX(k,i,j) + EX(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = jfs, jfe
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, LY(k,i,j) )
       call CHECK( __LINE__, EY(k,i,j) )
#endif
       LY(k,i,j) = LY(k,i,j) + EY(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, LZ(k,i,j) )
       call CHECK( __LINE__, EZ(k,i,j) )
#endif
       LZ(k,i,j) = LZ(k,i,j) + EZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !--- right-hand side: B = ( RV0 Dth[ F0 + dti * S + E ] - RV0 St ) / dti - DIAG0 * DPRES (hivi_divt includes RV0)
    call hivi_divt( B,                                  & ! (out)
                    LX, LY, LZ, FMS,                    & ! (in)
                    PTX, PTY, PTZ,                      & ! (in)
                    RCDZ, RCAREAZ_XY, TwoD              ) ! (in)
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, B(k,i,j) )
       call CHECK( __LINE__, St(k,i,j) )
       call CHECK( __LINE__, DIAG0(k,i,j) )
       call CHECK( __LINE__, DPRES(k,i,j) )
#endif
       B(k,i,j) = ( B(k,i,j) - RCDZ(k) * RCAREAZ_XY(i,j) * St(k,i,j) ) * rdti - DIAG0(k,i,j) * DPRES(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !--- preconditioner
    call make_precond( PM,                                     & ! (out)
                       PTX, PTY, PTZ, RHOH, DIAG0,             & ! (in)
                       GSQRT, MAPF,                            & ! (in)
                       RCDZ, RFDX, RFDY,                       & ! (in)
                       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, & ! (in)
                       ifs, ife, jfs, jfe,                     & ! (in)
                       TwoD                                    ) ! (in)

    ! the check of the preconditioner, requested by the unit tests only (it overwrites LX, LY, LZ, which the
    ! first application of the operator in the solver sets again; FM is not changed without the metric terms)
    if ( PRECOND_request ) then
       call check_precond( PM,                                     & ! (in)
                           LX, LY, LZ, FM,                         & ! (work)
                           RHOH, DIAG0, PTX, PTY, PTZ,             & ! (in)
                           GSQRT, J13G, J23G, MAPF,                & ! (in)
                           RCDZ, RFDX, RFDY,                       & ! (in)
                           AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, & ! (in)
                           C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, & ! (in)
                           ifs, ife, jfs, jfe, TwoD                ) ! (in)
    end if

    !--- solution, from the pressure of the stage; LX, LY, LZ return the response of the momentum to the new pressure,
    !    L(DPRES_N), and FM (with metric) the metric part of its vertical mass flux, Fm[ L(DPRES_N) ]
    call PROF_rapstart("DYN_HIVI_solver", 3)
    call solve_bicgstab( &
       DPRES_N,                             & ! (out)
       LX, LY, LZ, FM,                      & ! (out, work)
       DPRES_S, B, PM,                      & ! (in)
       RHOH, DIAG0, PTX, PTY, PTZ,          & ! (in)
       GSQRT, J13G, J23G, MAPF,             & ! (in)
       RCDZ, RFDX, RFDY,                    & ! (in)
       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, & ! (in)
       C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, & ! (in)
       ifs, ife, jfs, jfe,                  & ! (in)
#ifdef DEBUG
       res,                                 & ! (out)
#endif
       metric, TwoD                         ) ! (in)
    call PROF_rapend  ("DYN_HIVI_solver", 3)

    !--- metric part of the vertical mass flux of the momentum at the implicit level F0 + dti * ( S + L(DPRES_N) ),
    ! in FM: Fm is linear, so it is Fm[ F0 + dti * S ] + dti * Fm[ L(DPRES_N) ]
    ! (without metric, FM is zero: it is set by hivi_fm above and not changed by mul_matrix)
    if ( metric ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, FMS(k,i,j) )
          call CHECK( __LINE__, FM(k,i,j) )
#endif
          FM(k,i,j) = FMS(k,i,j) + dti * FM(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if

#else

    call solve_multigrid

#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### momentum equation (z) #####

       !--- update of Z, and the vertical mass flux of the momentum at the implicit level [kg/s]
       !$omp parallel do private(i,j,k,duvw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, SwE(k,i,j) )
          call CHECK( __LINE__, LZ(k,i,j) )
          call CHECK( __LINE__, FM(k,i,j) )
          call CHECK( __LINE__, MOMZ0(k,i,j) )
          call CHECK( __LINE__, EZ(k,i,j) )
#endif
          duvw = dtrk * ( SwE(k,i,j) + LZ(k,i,j) )
          MOMZ_RK(k,i,j) = MOMZ0(k,i,j) + duvw
          mflx_hi(k,i,j,ZDIR) = ( MOMZ0(k,i,j) + dti * ( SwE(k,i,j) + LZ(k,i,j) ) ) + FM(k,i,j) + EZ(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
          MOMZ_RK(KS-1,i,j) = 0.0_RP
          MOMZ_RK(KE  ,i,j) = 0.0_RP
          mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
          mflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels

       !##### momentum equation (x) #####

       !--- update of X
       if ( TwoD ) then
          !$omp parallel do private(j,k,duvw) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS  , JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, SX(k,IS,j) )
             call CHECK( __LINE__, MOMX0(k,IS,j) )
#endif
             duvw = dtrk * SX(k,IS,j)

             MOMX_RK(k,IS,j) = MOMX0(k,IS,j) + duvw
          enddo
          enddo
          !$acc end kernels
       else
          ! the momentum and the mass flux at a prescribed lateral boundary face are not changed
          !$omp parallel do private(i,j,k,duvw) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = max(IIS-1,ifs), min(IIE,ife)
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, LX(k,i,j) )
             call CHECK( __LINE__, SX(k,i,j) )
             call CHECK( __LINE__, MOMX0(k,i,j) )
             call CHECK( __LINE__, EX(k,i,j) )
#endif
             duvw = dtrk * ( SX(k,i,j) + LX(k,i,j) )

             MOMX_RK(k,i,j) = MOMX0(k,i,j) + duvw
             mflx_hi(k,i,j,XDIR) = MOMX0(k,i,j) + dti * ( SX(k,i,j) + LX(k,i,j) ) + EX(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
          ! the output (intent(out)) at a prescribed lateral boundary face is the input momentum
          if ( ifs == IS .and. IIS == IS ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                MOMX_RK(k,IS-1,j) = MOMX0(k,IS-1,j)
             enddo
             enddo
             !$acc end kernels
          end if
          if ( ife == IE-1 .and. IIE == IE ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                MOMX_RK(k,IE,j) = MOMX0(k,IE,j)
             enddo
             enddo
             !$acc end kernels
          end if
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### momentum equation (y) #####

       !--- update of Y
       !$omp parallel do private(i,j,k,duvw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = max(JJS-1,jfs), min(JJE,jfe)
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, LY(k,i,j) )
          call CHECK( __LINE__, SY(k,i,j) )
          call CHECK( __LINE__, MOMY0(k,i,j) )
          call CHECK( __LINE__, EY(k,i,j) )
#endif
          duvw = dtrk * ( SY(k,i,j) + LY(k,i,j) )
          MOMY_RK(k,i,j) = MOMY0(k,i,j) + duvw
          mflx_hi(k,i,j,YDIR) = MOMY0(k,i,j) + dti * ( SY(k,i,j) + LY(k,i,j) ) + EY(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       ! the output (intent(out)) at a prescribed lateral boundary face is the input momentum
       if ( jfs == JS .and. JJS == JS ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = IIS, IIE
          do k = KS, KE
             MOMY_RK(k,i,JS-1) = MOMY0(k,i,JS-1)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( jfe == JE-1 .and. JJE == JE ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = IIS, IIE
          do k = KS, KE
             MOMY_RK(k,i,JE) = MOMY0(k,i,JE)
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### Thermodynamic Equation #####

       ! implicit part of the flux of Theta: the mass flux at the implicit level times the potential temperature at
       ! the faces; at (x, y, w)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
          do k = KS, KE-1
#ifdef DEBUG
             call CHECK( __LINE__, mflx_hi(k,i,j,ZDIR) )
             call CHECK( __LINE__, PTZ(k,i,j) )
#endif
             tflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) * PTZ(k,i,j)
          enddo
          tflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
          tflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       ! at (u, y, z)
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS,   JJE
          do i = IIS-1, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, mflx_hi(k,i,j,XDIR) )
             call CHECK( __LINE__, PTX(k,i,j) )
#endif
             tflx_hi(k,i,j,XDIR) = mflx_hi(k,i,j,XDIR) * PTX(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       ! at (x, v, z)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS,   IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,i,j,YDIR) )
          call CHECK( __LINE__, PTY(k,i,j) )
#endif
          tflx_hi(k,i,j,YDIR) = mflx_hi(k,i,j,YDIR) * PTY(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       ! Theta: the differences of the fluxes (no metric)
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS, JJE
          do k = KS, KE
             RHOT_RK(k,IS,j) = RHOT0(k,IS,j) &
                  + dtrk * ( - ( ( tflx_hi(k,IS,j,ZDIR) - tflx_hi(k-1,IS,j  ,ZDIR) ) &
                               + ( tflx_hi(k,IS,j,YDIR) - tflx_hi(k  ,IS,j-1,YDIR) ) ) &
                             + St(k,IS,j) )
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             RHOT_RK(k,i,j) = RHOT0(k,i,j) &
                  + dtrk * ( - ( ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) &
                               + ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) &
                               + ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                             + St(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
       end if

       ! total flux of Theta: add the explicit part (included in St)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS-1, KE
          tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + tflx_ex(k,i,j,ZDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = IIS-1, IIE
          do k = KS, KE
             tflx_hi(k,i,j,XDIR) = tflx_hi(k,i,j,XDIR) + tflx_ex(k,i,j,XDIR)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KS, KE
          tflx_hi(k,i,j,YDIR) = tflx_hi(k,i,j,YDIR) + tflx_ex(k,i,j,YDIR)
       enddo
       enddo
       enddo
       !$acc end kernels

       !##### continuity equation #####

       ! total mass flux
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE-1
          mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + mflx_hi2(k,i,j,ZDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = IIS-1, IIE
          do k = KS, KE
             mflx_hi(k,i,j,XDIR) = mflx_hi(k,i,j,XDIR) + mflx_hi2(k,i,j,XDIR)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KS, KE
          mflx_hi(k,i,j,YDIR) = mflx_hi(k,i,j,YDIR) + mflx_hi2(k,i,j,YDIR)
       enddo
       enddo
       enddo
       !$acc end kernels

       !--- update of D: the differences of the mass fluxes (no metric)
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, DENS0(k,IS,j) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, DENS_t(k,IS,j) )
#endif
             DENS_RK(k,IS,j) = DENS0(k,IS,j) &
                  + dtrk * ( - ( ( mflx_hi(k,IS,j,ZDIR)-mflx_hi(k-1,IS,j,  ZDIR) ) &
                               + ( mflx_hi(k,IS,j,YDIR)-mflx_hi(k  ,IS,j-1,YDIR) ) ) &
                             + DENS_t(k,IS,j) )
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, DENS0(k,i,j) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, DENS_t(k,i,j) )
#endif
             DENS_RK(k,i,j) = DENS0(k,i,j) &
                  + dtrk * ( - ( ( mflx_hi(k,i,j,ZDIR)-mflx_hi(k-1,i  ,j,  ZDIR) ) &
                               + ( mflx_hi(k,i,j,XDIR)-mflx_hi(k  ,i-1,j,  XDIR) ) &
                               + ( mflx_hi(k,i,j,YDIR)-mflx_hi(k  ,i,  j-1,YDIR) ) ) &
                             + DENS_t(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    enddo
    enddo

#ifdef DEBUG
    ! the checks run on the host (the helper routines called by check_momz run on the device): the results and
    ! the inputs read there are copied to the host, since the integrators may keep the inputs on the device only
    !$acc update host(DPRES_N,DPRES,DPRES_S,RHOT_RK,res,PM,MOMZ_RK,Sw,DDENS,Sr,St,RHOH,POTT, &
    !$acc             RHOT0,RT2P,MOMZ0,DENS,REF_dens,RFDZ,RCDZ)
    call check_pres( &
         DPRES_N, DPRES, RHOT_RK, RHOT0, &
         RT2P, res, PM, RCDZ, RCAREAZ_XY, dtrk, dti )
    call check_momz( &
         MOMZ_RK, MOMZ0, Sw,                 &
         DPRES_N, DPRES_S,                   &
         DDENS, DENS, REF_dens,              &
         Sr, St, RHOH, POTT,                 &
         MOMX, MOMY, MOMZ, PTX, PTY, PTZ,    &
         mflx_hi, ifs, ife, jfs, jfe,        &
         RVOL_XYZ, RVOL_XYW, AREAZJ_XY,      &
         CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
         dtrk, dtb, metric, TwoD             )
#endif

#ifdef HIST_TEND
    if ( last ) then
       ! MOM*_t_pg: the change of the momenta not in the explicit part S (the implicit pressure gradient and buoyancy
       ! of the implicit level), added to the explicit offsets of the metric terms of the pressure gradient above
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( k < KE ) pg_t(k,i,j,1) = ( MOMZ_RK(k,i,j) - MOMZ0(k,i,j) ) * rdtrk - Sw(k,i,j)
          pg_t(k,i,j,2) = pg_t(k,i,j,2) + ( ( MOMX_RK(k,i,j) - MOMX0(k,i,j) ) * rdtrk - SX(k,i,j) )
          pg_t(k,i,j,3) = pg_t(k,i,j,3) + ( ( MOMY_RK(k,i,j) - MOMY0(k,i,j) ) * rdtrk - SY(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       ! D and Theta from the final fluxes (F* = F_N + E and its flux of Theta); the other terms in the units of the
       ! model
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_DENS), advch_t(:,:,:,I_DENS), mflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_RHOT), advch_t(:,:,:,I_RHOT), tflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_scale( pg_t, wdmp_t, ddiv_t, cf_t, RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ )
       call ATMOS_DYN_hist_tend_put( advcv_t, advch_t, pg_t, wdmp_t, ddiv_t, cf_t, '', TwoD )
    end if
    !$acc end data
#endif

    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hivi

  !-----------------------------------------------------------------------------
  !> The pressure DPRES [Pa] at the levels KS to KE (the faces of the block and one beyond, as the initial guess of the
  !! solver needs a halo of one), and the offsets of the pressure below (above) the domain from the mirrored level
  !! KS+1 (KE-1), DPGB and DPGT, which do not depend on the pressure (the hydrostatic offset with the density of the
  !! stage D RVOL_XYZ, and DPRES0(KS-1) - DPRES0(KS+1)), as in the former form; in a routine with explicit-shape
  !! arguments
  subroutine hivi_dpres_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPGB, DPGT, DPRES0, RT2P, RHOT, &
       REF_rhot, DENS, PHI, RVOL_XYZ )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: DPRES(KA,IA,JA)
    real(RP), intent(inout) :: DPGB(IA,JA)
    real(RP), intent(inout) :: DPGT(IA,JA)
    real(RP), intent(in)    :: DPRES0(KA,IA,JA)
    real(RP), intent(in)    :: RT2P(KA,IA,JA)
    real(RP), intent(in)    :: RHOT(KA,IA,JA)
    real(RP), intent(in)    :: REF_rhot(KA,IA,JA)
    real(RP), intent(in)    :: DENS(KA,IA,JA)
    real(RP), intent(in)    :: PHI(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)

    real(RP) :: dpb, dpt
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k,dpb,dpt) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,DPRES0,RT2P,RHOT,REF_rhot,DPRES,DPGB,DPGT,DENS,PHI,RVOL_XYZ)
    !$acc kernels
    do j = JJS-1, JJE+1
    do i = max(IIS-1,1), min(IIE+1,IA)
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, DPRES0(k,i,j) )
          call CHECK( __LINE__, RT2P(k,i,j) )
          call CHECK( __LINE__, RHOT(k,i,j) )
          call CHECK( __LINE__, REF_rhot(k,i,j) )
#endif
          DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT(k,i,j) - REF_rhot(k,i,j) )
       enddo
       ! the pressure below (above) the domain at the implicit level is that of the level KS+1 (KE-1) plus this offset,
       ! which does not depend on the pressure (DPRES0(KS-1) is DPRES0(KS+1) plus the difference of
       ! the reference pressure; the density of the hydrostatic extrapolation is that of the stage)
       dpb = DPRES0(KS-1,i,j) - ( DENS(KS,i,j) * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       dpt = DPRES0(KE+1,i,j) - ( DENS(KE,i,j) * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
       DPGB(i,j) = dpb - DPRES0(KS+1,i,j)
       DPGT(i,j) = dpt - DPRES0(KE-1,i,j)
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_dpres_nv

  !-----------------------------------------------------------------------------
  !> The mass flux advecting the momenta mfX [kg/s] (X + num_diff, or the held mass flux mflx_hi at the lateral
  !! boundaries, also in the halo row toward a neighbour process) for i = IIS-1 to IIE+1, j = JJS to JJE+1, and the
  !! explicit part of the mass flux of the continuity equation mflx_hi2 (num_diff; zero at the held faces) for
  !! i = IIS-1 to IIE, j = JJS to JJE (3-D); as ATMOS_DYN_FVM_helper_mflx_x, but mflx_hi is not written
  subroutine hivi_mflx_x_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IS, IE, JE, BND_W, BND_E, BND_N, &
       mfX, mflx_hi2, mflx_hi, MOMX, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IS, IE, JE
    logical,  intent(in)    :: BND_W, BND_E, BND_N
    real(RP), intent(inout) :: mfX(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi2(KA,IA,JA,3)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k,held) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,IS,IE,JE,BND_W,BND_E,BND_N) &
    !$omp shared(mfX,mflx_hi2,mflx_hi,MOMX,num_diff)
    !$acc kernels
    !$acc loop independent collapse(3)
    do j = JJS, JJE+1
    do i = IIS-1, IIE+1
    do k = KS, KE
       held = ( ( BND_W .and. i == IS-1 ) .or. ( BND_E .and. i == IE ) ) &
            .and. ( j <= JE .or. ( .not. BND_N ) )
       if ( held ) then
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,i,j,XDIR) )
#endif
          mfX(k,i,j) = mflx_hi(k,i,j,XDIR)
       else
#ifdef DEBUG
          call CHECK( __LINE__, MOMX(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,XDIR) )
#endif
          mfX(k,i,j) = MOMX(k,i,j) + num_diff(k,i,j,I_DENS,XDIR)
       end if
       if ( i <= IIE .and. j <= JJE ) then
          if ( held ) then
             mflx_hi2(k,i,j,XDIR) = 0.0_RP
          else
             mflx_hi2(k,i,j,XDIR) = num_diff(k,i,j,I_DENS,XDIR)
          end if
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_mflx_x_nv

  !-----------------------------------------------------------------------------
  !> The mass flux advecting the momenta mfY [kg/s] for i = IIS to iee1 (IIE+1; IS in 2-D), j = JJS-1 to JJE+1, and
  !! mflx_hi2 (num_diff; zero at the held faces) for i = IIS to IIE, j = JJS-1 to JJE, as hivi_mflx_x_nv
  subroutine hivi_mflx_y_nv( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, IE, JS, JE, BND_S, BND_N, BND_E, &
       mfY, mflx_hi2, mflx_hi, MOMY, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, IE, JS, JE
    logical,  intent(in)    :: BND_S, BND_N, BND_E
    real(RP), intent(inout) :: mfY(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi2(KA,IA,JA,3)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k,held) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,iee1,KS,KE,IE,JS,JE,BND_S,BND_N,BND_E) &
    !$omp shared(mfY,mflx_hi2,mflx_hi,MOMY,num_diff)
    !$acc kernels
    !$acc loop independent collapse(3)
    do j = JJS-1, JJE+1
    do i = IIS, iee1
    do k = KS, KE
       held = ( ( BND_S .and. j == JS-1 ) .or. ( BND_N .and. j == JE ) ) &
            .and. ( i <= IE .or. ( .not. BND_E ) )
       if ( held ) then
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,i,j,YDIR) )
#endif
          mfY(k,i,j) = mflx_hi(k,i,j,YDIR)
       else
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,YDIR) )
#endif
          mfY(k,i,j) = MOMY(k,i,j) + num_diff(k,i,j,I_DENS,YDIR)
       end if
       if ( i <= IIE .and. j <= JJE ) then
          if ( held ) then
             mflx_hi2(k,i,j,YDIR) = 0.0_RP
          else
             mflx_hi2(k,i,j,YDIR) = num_diff(k,i,j,I_DENS,YDIR)
          end if
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_mflx_y_nv

  !-----------------------------------------------------------------------------
  !> The mass flux advecting the momenta mfZ [kg/s] for i = IIS to IIE+1, j = JJS to JJE+1: the vertical mass flux of
  !! the stage, Z, the parts of J13G and J23G (the fourth copy of this expression, with hivi_fm and its copy in
  !! mul_matrix; as calc_mflx_z_nv of FVM-HEVI) and num_diff, zero at KS-1 and KE; and the explicit part of the
  !! vertical mass flux of the continuity equation mflx_hi2 (num_diff only: the metric part is implicit) (3-D)
  subroutine hivi_mflx_z_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mfZ, mflx_hi2, MOMX, MOMY, &
       MOMZ, num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: mfZ(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi2(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

    integer  :: k, i, j
    real(RP) :: flx
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k,flx) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,MOMX,MOMY,MOMZ,mflx_hi2,mfZ,num_diff,CDX,CDY) &
    !$omp shared(C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW,RMAPF)
    !$acc kernels
    !$acc loop independent collapse(2)
    do j = JJS, JJE+1
    do i = IIS, IIE+1
       !$acc loop independent private(flx)
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, MOMX(k+1,i  ,j) )
          call CHECK( __LINE__, MOMX(k+1,i-1,j) )
          call CHECK( __LINE__, MOMX(k  ,i  ,j) )
          call CHECK( __LINE__, MOMX(k  ,i-1,j) )
          call CHECK( __LINE__, MOMY(k+1,i  ,j  ) )
          call CHECK( __LINE__, MOMY(k+1,i  ,j-1) )
          call CHECK( __LINE__, MOMY(k  ,i  ,j  ) )
          call CHECK( __LINE__, MOMY(k  ,i  ,j-1) )
#endif
          flx = CDX(i) * CDY(j) &
              * ( ( C13A_UYW(k,i  ,j) * MOMX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * MOMX(k,i  ,j) &
                  + C13A_UYW(k,i-1,j) * MOMX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * MOMX(k,i-1,j) ) &
                * RMAPF(i,j,2,I_XY) & ! [{u,y,z->x,y,w}]
                + ( C23A_XVW(k,i,j  ) * MOMY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * MOMY(k,i,j  ) &
                  + C23A_XVW(k,i,j-1) * MOMY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * MOMY(k,i,j-1) ) &
                * RMAPF(i,j,1,I_XY) ) & ! [{x,v,z->x,y,w}]
              + num_diff(k,i,j,I_DENS,ZDIR)
          mfZ(k,i,j) = flx + MOMZ(k,i,j)
          if ( i <= IIE .and. j <= JJE ) mflx_hi2(k,i,j,ZDIR) = num_diff(k,i,j,I_DENS,ZDIR)
       enddo
       if ( i <= IIE .and. j <= JJE ) then
          mflx_hi2(KS-1,i,j,ZDIR) = 0.0_RP
          mflx_hi2(KE  ,i,j,ZDIR) = 0.0_RP
       end if
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_mflx_z_nv

  !-----------------------------------------------------------------------------
  !> The mass flux advecting the momenta mfZ and mflx_hi2 (2-D), as hivi_mflx_z_nv (calc_mflx_z_2d_nv of FVM-HEVI)
  subroutine hivi_mflx_z_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mfZ, mflx_hi2, MOMY, MOMZ, &
       num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(inout) :: mfZ(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi2(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

    integer  :: k, j
    real(RP) :: flx
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(j,k,flx) OMP_SCHEDULE_ &
    !$omp shared(JJS,JJE,IS,KS,KE,MOMY,MOMZ,mflx_hi2,mfZ,num_diff,CDX,CDY,C23A_XVW,C23B_XVW) &
    !$omp shared(RMAPF)
    !$acc kernels
    !$acc loop independent
    do j = JJS, JJE+1
       !$acc loop independent private(flx)
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k+1,IS,j  ) )
          call CHECK( __LINE__, MOMY(k+1,IS,j-1) )
          call CHECK( __LINE__, MOMY(k  ,IS,j  ) )
          call CHECK( __LINE__, MOMY(k  ,IS,j-1) )
#endif
          flx = CDX(IS) * CDY(j) * RMAPF(IS,j,1,I_XY) & ! [{x,v,z->x,y,w}]
              * ( C23A_XVW(k,IS,j  ) * MOMY(k+1,IS,j  ) + C23B_XVW(k,IS,j  ) * MOMY(k,IS,j  ) &
                + C23A_XVW(k,IS,j-1) * MOMY(k+1,IS,j-1) + C23B_XVW(k,IS,j-1) * MOMY(k,IS,j-1) ) &
              + num_diff(k,IS,j,I_DENS,ZDIR)
          mfZ(k,IS,j) = flx + MOMZ(k,IS,j)
          if ( j <= JJE ) mflx_hi2(k,IS,j,ZDIR) = num_diff(k,IS,j,I_DENS,ZDIR)
       enddo
       if ( j <= JJE ) then
          mflx_hi2(KS-1,IS,j,ZDIR) = 0.0_RP
          mflx_hi2(KE  ,IS,j,ZDIR) = 0.0_RP
       end if
    enddo
    !$acc end kernels

    return
  end subroutine hivi_mflx_z_2d_nv

  !-----------------------------------------------------------------------------
  !> SX, the explicit tendency of X without the pressure gradient (3-D): the advection, the Coriolis force and the
  !! metric terms of the map factors, the divergence damping and the tendency; ATMOS_DYN_FVM_helper_momx without the
  !! pressure gradient and the update
  subroutine hivi_sx_nv( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, dtrk, divdmp_coef, SX, MOMY, DDIV, &
       MOMX_t, VELX, VELY, VOL_UYZ, qflx_hi, RFDX, CDY, MAPF, COEF_CF_U, RMAPF &
#ifdef HIST_TEND
       , lhist, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_UY, I_XY_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, iee, JJS, JJE
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: SX(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: VOL_UYZ(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: COEF_CF_U(4,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hcf(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, cf, ybar, vbar, div
    real(RP) :: ddmp
    !---------------------------------------------------------------------------

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hcf,hdiv) &
#endif
    !$omp private(i,j,k,advc,cf,ybar,vbar,div) &
    !$omp shared(JJS,JJE,IIS,iee,KS,KE) &
    !$omp shared(SX,MOMY,DDIV,MOMX_t,VELX,VELY,VOL_UYZ) &
    !$omp shared(qflx_hi,RFDX,CDY) &
    !$omp shared(MAPF,I_UY) &
    !$omp shared(dtrk,COEF_CF_U,RMAPF,ddmp)
    !$acc kernels
    do j = JJS, JJE
    do i = IIS, iee
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, MOMY(k,i  ,j  ) )
       call CHECK( __LINE__, MOMY(k,i+1,j  ) )
       call CHECK( __LINE__, MOMY(k,i  ,j-1) )
       call CHECK( __LINE__, MOMY(k,i+1,j-1) )
       call CHECK( __LINE__, VELY(k,i  ,j  ) )
       call CHECK( __LINE__, VELY(k,i+1,j  ) )
       call CHECK( __LINE__, VELY(k,i  ,j-1) )
       call CHECK( __LINE__, VELY(k,i+1,j-1) )
       call CHECK( __LINE__, VELX(k,i,j) )
       call CHECK( __LINE__, DDIV(k,i+1,j) )
       call CHECK( __LINE__, DDIV(k,i  ,j) )
       call CHECK( __LINE__, MOMX_t(k,i,j) )
#endif
       ybar = ( MOMY(k,i  ,j  ) + MOMY(k,i+1,j  ) &
              + MOMY(k,i  ,j-1) + MOMY(k,i+1,j-1) ) * 0.25_RP
       vbar = ( VELY(k,i,j) + VELY(k,i+1,j) + VELY(k,i,j-1) + VELY(k,i+1,j-1) ) * 0.25_RP
       cf = ybar * CDY(j) * RMAPF(i,j,2,I_UY) * ( MAPF(i,j,1,I_UY) * RFDX(i) ) &
          * ( COEF_CF_U(1,i,j) &
            + COEF_CF_U(2,i,j) * ( vbar * COEF_CF_U(3,i,j) - VELX(k,i,j) * COEF_CF_U(4,i,j) ) ) ! metric term
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( MAPF(i,j,1,I_UY) * RFDX(i) )
       div = ddmp * VOL_UYZ(k,i,j) * ( DDIV(k,i+1,j)-DDIV(k,i,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hcf(k,i,j) = cf
          hdiv(k,i,j) = div
       end if
#endif
       SX(k,i,j) = advc + cf + div + MOMX_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_sx_nv

  !-----------------------------------------------------------------------------
  !> SX, the explicit tendency of X (2-D): ATMOS_DYN_FVM_helper_momx_2d without the update (no pressure gradient
  !! and no divergence damping in x in 2-D)
  subroutine hivi_sx_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, SX, MOMY, MOMX_t, VELX, AREAX_UYZ, RVOL_UYZ, &
       qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
       , lhist, hcf &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_UY, I_XY_MAX, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(inout) :: SX(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: AREAX_UYZ(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_UYZ(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: COEF_CF_U(4,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hcf(KA,IA,JA)
#endif

    integer  :: k, j
    real(RP) :: advc, cf, ybar, tmp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ &
#ifdef HIST_TEND
    !$omp shared(lhist,hcf) &
#endif
    !$omp private(j,k,advc,cf,ybar,tmp) &
    !$omp shared(JJS,JJE,IS,KS,KE,I_UY) &
    !$omp shared(SX,MOMY,MOMX_t,VELX,AREAX_UYZ,RVOL_UYZ) &
    !$omp shared(qflx_hi,CDY,RMAPF,COEF_CF_U)
    !$acc kernels
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, MOMY(k,IS,j  ) )
       call CHECK( __LINE__, MOMY(k,IS,j-1) )
       call CHECK( __LINE__, VELX(k,IS,j) )
       call CHECK( __LINE__, MOMX_t(k,IS,j) )
#endif
       ! the area of the face divided by the volume of the cell (that of DENS in 2-D)
       tmp = AREAX_UYZ(k,IS,j) * RVOL_UYZ(k,IS,j)
       advc = - ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) &
                + qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) * tmp
       ybar = ( MOMY(k,IS,j) + MOMY(k,IS,j-1) ) * 0.5_RP
       cf = ybar * CDY(j) * RMAPF(IS,j,2,I_UY) * tmp &
          * ( COEF_CF_U(1,IS,j) &
            + COEF_CF_U(2,IS,j) * ( - VELX(k,IS,j) * COEF_CF_U(4,IS,j) ) ) ! no d(1/m2)/dx in 2-D
#ifdef HIST_TEND
       if ( lhist ) then
          hcf(k,IS,j) = cf
       end if
#endif
       SX(k,IS,j) = advc + cf + MOMX_t(k,IS,j)
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_sx_2d_nv

  !-----------------------------------------------------------------------------
  !> SY, the explicit tendency of Y without the pressure gradient (3-D), for j = JJS to jee: ATMOS_DYN_FVM_helper_momy
  !! without the pressure gradient and the update
  subroutine hivi_sy_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, jee, dtrk, divdmp_coef, SY, MOMX, DDIV, &
       MOMY_t, VELX, VELY, VOL_XVZ, qflx_hi, RFDY, CDX, MAPF, COEF_CF_V, RMAPF &
#ifdef HIST_TEND
       , lhist, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XV, I_XY_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, jee
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: SY(KA,IA,JA)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: VOL_XVZ(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: COEF_CF_V(4,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hcf(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, cf, xbar, ubar, div
    real(RP) :: ddmp
    !---------------------------------------------------------------------------

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hcf,hdiv) &
#endif
    !$omp private(i,j,k,advc,cf,xbar,ubar,div) &
    !$omp shared(JJS,jee,IIS,IIE,KS,KE) &
    !$omp shared(SY,MOMX,DDIV,MOMY_t,VELX,VELY,VOL_XVZ) &
    !$omp shared(qflx_hi,RFDY,CDX) &
    !$omp shared(MAPF) &
    !$omp shared(dtrk,COEF_CF_V,RMAPF,ddmp)
    !$acc kernels
    do j = JJS, jee
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, MOMX(k,i  ,j  ) )
       call CHECK( __LINE__, MOMX(k,i  ,j+1) )
       call CHECK( __LINE__, MOMX(k,i-1,j  ) )
       call CHECK( __LINE__, MOMX(k,i-1,j+1) )
       call CHECK( __LINE__, VELX(k,i  ,j  ) )
       call CHECK( __LINE__, VELX(k,i  ,j+1) )
       call CHECK( __LINE__, VELX(k,i-1,j  ) )
       call CHECK( __LINE__, VELX(k,i-1,j+1) )
       call CHECK( __LINE__, VELY(k,i,j) )
       call CHECK( __LINE__, DDIV(k,i,j+1) )
       call CHECK( __LINE__, DDIV(k,i,j  ) )
       call CHECK( __LINE__, MOMY_t(k,i,j) )
#endif
       xbar = ( MOMX(k,i  ,j  ) + MOMX(k,i-1,j  ) &
              + MOMX(k,i  ,j+1) + MOMX(k,i-1,j+1) ) * 0.25_RP
       ubar = ( VELX(k,i,j) + VELX(k,i-1,j) + VELX(k,i,j+1) + VELX(k,i-1,j+1) ) * 0.25_RP
       cf = - xbar * CDX(i) * RMAPF(i,j,1,I_XV) * ( MAPF(i,j,2,I_XV) * RFDY(j) ) &
            * ( COEF_CF_V(1,i,j) &
              + COEF_CF_V(2,i,j) * ( VELY(k,i,j) * COEF_CF_V(3,i,j) - ubar * COEF_CF_V(4,i,j) ) ) ! metric term
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( MAPF(i,j,2,I_XV) * RFDY(j) )
       div = ddmp * VOL_XVZ(k,i,j) * ( DDIV(k,i,j+1)-DDIV(k,i,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hcf(k,i,j) = cf
          hdiv(k,i,j) = div
       end if
#endif
       SY(k,i,j) = advc + cf + div + MOMY_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_sy_nv

  !-----------------------------------------------------------------------------
  !> SY, the explicit tendency of Y without the pressure gradient (2-D), for j = JJS to jee:
  !! ATMOS_DYN_FVM_helper_momy_2d without the pressure gradient and the update
  subroutine hivi_sy_2d_nv( KA, KS, KE, IA, IS, JA, JJS, jee, dtrk, divdmp_coef, SY, MOMX, DDIV, MOMY_t, &
       VELX, VOL_XVZ, qflx_hi, RFDY, CDX, MAPF, RMAPF, COEF_CF_V &
#ifdef HIST_TEND
       , lhist, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XV, I_XY_MAX, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, jee
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: SY(KA,IA,JA)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VOL_XVZ(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: COEF_CF_V(4,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hcf(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, j
    real(RP) :: advc, cf, xbar, ubar, div
    real(RP) :: ddmp
    !---------------------------------------------------------------------------

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ &
#ifdef HIST_TEND
    !$omp shared(lhist,hcf,hdiv) &
#endif
    !$omp private(j,k,advc,cf,xbar,ubar,div) &
    !$omp shared(JJS,jee,IS,KS,KE) &
    !$omp shared(SY,MOMX,DDIV,MOMY_t,VELX,VOL_XVZ) &
    !$omp shared(qflx_hi,RFDY,CDX) &
    !$omp shared(MAPF,RMAPF) &
    !$omp shared(dtrk,COEF_CF_V,ddmp)
    !$acc kernels
    do j = JJS, jee
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, MOMX(k,IS,j  ) )
       call CHECK( __LINE__, MOMX(k,IS,j+1) )
       call CHECK( __LINE__, VELX(k,IS,j  ) )
       call CHECK( __LINE__, VELX(k,IS,j+1) )
       call CHECK( __LINE__, DDIV(k,IS,j+1) )
       call CHECK( __LINE__, DDIV(k,IS,j  ) )
       call CHECK( __LINE__, MOMY_t(k,IS,j) )
#endif
       advc = - ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) &
                + qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) * ( MAPF(IS,j,2,I_XV) * RFDY(j) )
       xbar = ( MOMX(k,IS,j) + MOMX(k,IS,j+1) ) * 0.5_RP
       ubar = ( VELX(k,IS,j) + VELX(k,IS,j+1) ) * 0.5_RP
       cf = - xbar * CDX(IS) * RMAPF(IS,j,1,I_XV) * ( MAPF(IS,j,2,I_XV) * RFDY(j) ) &
            * ( COEF_CF_V(1,IS,j) &
              + COEF_CF_V(2,IS,j) * ( - ubar * COEF_CF_V(4,IS,j) ) ) ! no d(1/m2)/dx in 2-D
       div = ddmp * VOL_XVZ(k,IS,j) * ( DDIV(k,IS,j+1)-DDIV(k,IS,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hcf(k,IS,j) = cf
          hdiv(k,IS,j) = div
       end if
#endif
       SY(k,IS,j) = advc + cf + div + MOMY_t(k,IS,j)
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_sy_2d_nv

  !-----------------------------------------------------------------------------
  !> Sr and St, the explicit tendencies of D and Theta: the convergences of the explicit mass flux mflx_hi2 and of
  !! its flux of Theta tflx_ex (no metric), and the tendencies given; as calc_sr_nv and calc_st_nv of FVM-HEVI
  subroutine hivi_srst_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi2, tflx_ex, DENS_t, RHOT_t, &
       Sr, St, TwoD )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: mflx_hi2(KA,IA,JA,3)
    real(RP), intent(in)    :: tflx_ex(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: Sr(KA,IA,JA)
    real(RP), intent(inout) :: St(KA,IA,JA)
    logical,  intent(in)    :: TwoD

    integer :: k, i, j
    !---------------------------------------------------------------------------

    if ( TwoD ) then
       i = IIS
       !$omp parallel do default(none) OMP_SCHEDULE_ &
       !$omp private(j,k) &
       !$omp shared(JJS,JJE,i,KS,KE,mflx_hi2,tflx_ex,DENS_t,RHOT_t,Sr,St)
       !$acc kernels
       do j = JJS, JJE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi2(k  ,i,j  ,ZDIR) )
          call CHECK( __LINE__, mflx_hi2(k-1,i,j  ,ZDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i,j  ,YDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i,j-1,YDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_ex(k-1,i,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i,j  ,YDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i,j-1,YDIR) )
          call CHECK( __LINE__, DENS_t(k,i,j) )
          call CHECK( __LINE__, RHOT_t(k,i,j) )
#endif
          Sr(k,i,j) = - ( ( mflx_hi2(k,i,j,ZDIR) - mflx_hi2(k-1,i,j  ,ZDIR) ) &
                        + ( mflx_hi2(k,i,j,YDIR) - mflx_hi2(k  ,i,j-1,YDIR) ) ) &
                    + DENS_t(k,i,j)
          St(k,i,j) = - ( ( tflx_ex(k,i,j,ZDIR) - tflx_ex(k-1,i,j  ,ZDIR) ) &
                        + ( tflx_ex(k,i,j,YDIR) - tflx_ex(k  ,i,j-1,YDIR) ) ) &
                    + RHOT_t(k,i,j)
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,k) &
       !$omp shared(JJS,JJE,IIS,IIE,KS,KE,mflx_hi2,tflx_ex,DENS_t,RHOT_t,Sr,St)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi2(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, mflx_hi2(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, mflx_hi2(k  ,i  ,j-1,YDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_ex(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, tflx_ex(k  ,i  ,j-1,YDIR) )
          call CHECK( __LINE__, DENS_t(k,i,j) )
          call CHECK( __LINE__, RHOT_t(k,i,j) )
#endif
          Sr(k,i,j) = - ( ( mflx_hi2(k,i,j,ZDIR) - mflx_hi2(k-1,i  ,j  ,ZDIR) ) &
                        + ( mflx_hi2(k,i,j,XDIR) - mflx_hi2(k  ,i-1,j  ,XDIR) ) &
                        + ( mflx_hi2(k,i,j,YDIR) - mflx_hi2(k  ,i  ,j-1,YDIR) ) ) &
                    + DENS_t(k,i,j)
          St(k,i,j) = - ( ( tflx_ex(k,i,j,ZDIR) - tflx_ex(k-1,i  ,j  ,ZDIR) ) &
                        + ( tflx_ex(k,i,j,XDIR) - tflx_ex(k  ,i-1,j  ,XDIR) ) &
                        + ( tflx_ex(k,i,j,YDIR) - tflx_ex(k  ,i  ,j-1,YDIR) ) ) &
                    + RHOT_t(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    return
  end subroutine hivi_srst_nv

#ifdef HIVI_BICGSTAB
  subroutine solve_bicgstab( &
       DPRES_N,                            &
       LU, LV, LW, FM,                     &
       DPRES, B, PM,                       &
       RHOH, DIAG0, PTX, PTY, PTZ,         &
       GSQRT, J13G, J23G, MAPF,            &
       RCDZ, RFDX, RFDY,                   &
       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY,    &
       CAREAX_ZY, CAREAY_ZX, CAREAZ_XY,    &
       C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
       ifs, ife, jfs, jfe,                 &
#ifdef DEBUG
       res,                                &
#endif
       metric, TwoD                        )
    use scale_prc, only: &
       PRC_abort, &
       PRC_IsMaster
    use scale_comm_cartesC, only: &
       COMM_world, &
       COMM_vars8, &
       COMM_wait
    use, intrinsic :: ieee_arithmetic, only: &
       ieee_is_finite
    implicit none
    real(RP), intent(out)   :: DPRES_N(KA,IA,JA) ! solution (including the halo between the processes; the halo outside a non-periodic lateral boundary is not set)
    real(RP), intent(inout) :: LU(KA,IA,JA)      ! response of X, Y, Z to DPRES_N, L(DPRES_N) (see mul_matrix)
    real(RP), intent(inout) :: LV(KA,IA,JA)      !
    real(RP), intent(inout) :: LW(KA,IA,JA)      !
    real(RP), intent(inout) :: FM(KA,IA,JA)      ! with metric, Fm[ L(DPRES_N) ] (see mul_matrix); not changed without
    real(RP), intent(in)    :: DPRES(KA,IA,JA)   ! initial guess (including the halo)
    real(RP), intent(in)    :: B(KA,IA,JA)
    real(RP), intent(in)    :: PM(3,KA,IA,JA)    ! preconditioner (vertical tridiagonal part of the local operator)
    real(RP), intent(in)    :: RHOH(KA,IA,JA)
    real(RP), intent(in)    :: DIAG0(KA,IA,JA)
    real(RP), intent(in)    :: PTX(KA,IA,JA)
    real(RP), intent(in)    :: PTY(KA,IA,JA)
    real(RP), intent(in)    :: PTZ(KA,IA,JA)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J13G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: RCAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: CAREAX_ZY(KA,JA)
    real(RP), intent(in)    :: CAREAY_ZX(KA,IA)
    real(RP), intent(in)    :: CAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    integer,  intent(in)    :: ifs, ife, jfs, jfe ! range of the implicit faces
#ifdef DEBUG
    real(RP), intent(out)   :: res(KA,IA,JA)     ! true residual B - M DPRES_N (interior; for check_pres)
#endif
    logical,  intent(in)    :: metric
    logical,  intent(in)    :: TwoD

    real(RP) :: r0(KA,IA,JA)
    real(RP) :: r(KA,IA,JA)   ! residual
    real(RP) :: p(KA,IA,JA)
    real(RP) :: Mp(KA,IA,JA)
    real(RP) :: s(KA,IA,JA)
    real(RP) :: Ms(KA,IA,JA)
    real(RP) :: ph(KA,IA,JA)  ! P^-1 p
    real(RP) :: sh(KA,IA,JA)  ! P^-1 s
    real(RP) :: pc(KA,IA,JA)  ! factors of the preconditioner P
    real(RP) :: prw(KA,IA,JA)
    real(RP) :: al, be, w
    real(RP) :: rt ! true residual at a point

    logical  :: finished

    ! the inner products and norms are accumulated in double precision,
    ! so that they do not lose accuracy in single-precision builds with many grid points per process
    real(DP) :: r0r
    real(DP) :: norm, error
    real(DP) :: be_dp
    real(DP) :: iprod1, iprod2 ! sums of the inner products in this process (scalars, for the OpenACC reductions)
    real(DP) :: iprod(3)
    real(DP) :: buf(3)
    real(DP) :: tres ! true relative residual of the returned solution
    real(DP) :: rho  ! precision floor of the relative residual of the returned solution
    real(DP) :: bound_silent, bound_abort

    integer :: k, i, j
    integer :: iter
    integer :: niter ! number of iterations in which the operator was applied (for the statistics);
                     ! iter - 1 at an exit by the tests at the top of the loop, where the messages report iter
    integer :: ierror

    !$acc data &
    !$acc copy(DPRES_N,LU,LV,LW,FM) &
#ifdef DEBUG
    !$acc copy(res) &
#endif
    !$acc copyin(DPRES,B,PM,RHOH,DIAG0,PTX,PTY,PTZ,GSQRT,J13G,J23G,MAPF, &
    !$acc         RCDZ,RFDX,RFDY,AREAZJ_XY,RVOL_XYW,RCAREAZ_XY,CAREAX_ZY,CAREAY_ZX,CAREAZ_XY, &
    !$acc         C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW) &
    !$acc create(r0,r,p,Mp,s,Ms,ph,sh,pc,prw)

#ifdef DEBUG
    !$acc kernels
    r0(:,:,:) = UNDEF
    r (:,:,:) = UNDEF
    p (:,:,:) = UNDEF
    Mp(:,:,:) = UNDEF
    s (:,:,:) = UNDEF
    Ms(:,:,:) = UNDEF
    ph(:,:,:) = UNDEF
    sh(:,:,:) = UNDEF
    pc(:,:,:) = UNDEF
    prw(:,:,:) = UNDEF
    !$acc end kernels
#endif

    ! The residual r is updated in place: s = r - al M p is computed from r, which is then not read until
    ! the new residual s - w M s is stored in it.
    ! The inner products are sums over the process in the order of the loops on the host; with OpenACC, they are
    ! reductions on the device (their order is that of the reduction of the compiler).

    call mul_matrix( Mp, DPRES, & ! Mp = M x0
                     LU, LV, LW, FM, &
                     RHOH, DIAG0, PTX, PTY, PTZ, GSQRT, J13G, J23G, MAPF, RCDZ, RFDX, RFDY, &
                     AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
                     C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, ifs, ife, jfs, jfe, metric, TwoD )

    ! r = b - M x0, r0 = p = r, and the sums |B|^2, (r0,r) and |r|^2 in one loop
    norm  = 0.0_RP
    r0r   = 0.0_RP
    error = 0.0_RP
    !$acc kernels
    !$acc loop collapse(3) reduction(+:norm,r0r,error)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, B(k,i,j) )
       call CHECK( __LINE__, Mp(k,i,j) )
#endif
       r (k,i,j) = B(k,i,j) - Mp(k,i,j)
       r0(k,i,j) = r(k,i,j)
       p (k,i,j) = r(k,i,j)
       norm  = norm  + real(B(k,i,j),DP)**2
       r0r   = r0r   + real(r0(k,i,j),DP) * real(r(k,i,j),DP)
       error = error + real(r(k,i,j),DP)**2
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$acc kernels
    do j = JS-1, JE+1
    do i = max(IS-1,1), min(IE+1,IA)
    do k = KS, KE
       DPRES_N(k,i,j) = DPRES(k,i,j)
    end do
    end do
    end do
    !$acc end kernels


    iprod(1) = r0r
    iprod(2) = norm
    iprod(3) = error
    call MPI_AllReduce(iprod, buf, 3, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierror)
    r0r   = buf(1)
    norm  = buf(2)
    error = buf(3)

    if ( .not. ieee_is_finite(norm) ) then
       LOG_ERROR("solve_bicgstab",*) 'the right-hand side is not finite: |B|^2 = ', norm
       call PRC_abort
    end if

    ! right preconditioning with the vertical tridiagonal part P (PM) of the local operator:
    ! the iteration solves M P^-1 y = B for y = P x and updates x with P^-1 p and P^-1 s,
    ! so that the residual B - M x and the stopping test are those of the unpreconditioned system
    call precond_factor( pc, prw, & ! (out)
                         PM       ) ! (in)

    finished = .false.
    niter = 0

    do iter = 1, ITMAX

       ! error is |r|^2 of the current residual (summed where r was computed)

       if ( .not. ieee_is_finite(error) ) then
          LOG_ERROR("solve_bicgstab",*) 'the residual is not finite at iteration ', iter, ': |r|^2 = ', error, &
                                        ', |B|^2 = ', norm
          call PRC_abort
       end if

#ifdef DEBUG
       if ( norm > 0.0_RP ) then
          LOG_INFO("solve_bicgstab",*) iter, error/norm
       end if
#endif
       if ( error == 0.0_RP ) then
          ! the current iterate is the exact solution (e.g., a state at rest)
          SOLVER_exit = SOLVER_EXIT_EXACT
          finished = .true.
          exit
       else if ( norm == 0.0_RP ) then
          ! B = 0, so the solution is x = 0
          !$acc kernels
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             DPRES_N(k,i,j) = 0.0_RP
          enddo
          enddo
          enddo
          !$acc end kernels
          SOLVER_exit = SOLVER_EXIT_EXACT
          finished = .true.
          exit
       else if ( sqrt(error/norm) < epsilon ) then
#ifdef DEBUG
         LOG_INFO("solve_bicgstab",*) "Bi-CGSTAB converged:", iter
#endif
          SOLVER_exit = SOLVER_EXIT_TOLERANCE
          finished = .true.
          exit
       endif

       niter = iter

       call precond_apply( ph,              & ! (out)
                           p, PM, pc, prw   ) ! (in)
       ! the halo outside a prescribed lateral boundary is not read (hivi_response); it is not filled
       call COMM_vars8( ph, 1 )
       call COMM_wait ( ph, 1, .false. )
       call mul_matrix( Mp, ph, &
                        LU, LV, LW, FM, &
                        RHOH, DIAG0, PTX, PTY, PTZ, GSQRT, J13G, J23G, MAPF, RCDZ, RFDX, RFDY, &
                        AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
                        C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, ifs, ife, jfs, jfe, metric, TwoD )

       iprod1 = 0.0_RP
       !$acc kernels
       !$acc loop collapse(3) reduction(+:iprod1)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, r0(k,i,j) )
          call CHECK( __LINE__, Mp(k,i,j) )
#endif
          iprod1 = iprod1 + real(r0(k,i,j),DP) * real(Mp(k,i,j),DP)
       enddo
       enddo
       enddo
       !$acc end kernels
       iprod(1) = iprod1
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       call MPI_AllReduce(iprod, buf, 1, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierror)
       if ( buf(1) == 0.0_RP ) then
          ! breakdown: the current iterate is returned and judged by its true residual below
          SOLVER_exit = SOLVER_EXIT_BREAKDOWN
          finished = .true.
          exit
       end if
       al = real( r0r / buf(1), RP ) ! (r0,r) / (r0,Mp)

       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, r (k,i,j) )
          call CHECK( __LINE__, Mp(k,i,j) )
#endif
          s(k,i,j) = r(k,i,j) - al*Mp(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       call precond_apply( sh,              & ! (out)
                           s, PM, pc, prw   ) ! (in)
       call COMM_vars8( sh, 1 )
       call COMM_wait ( sh, 1, .false. )
       call mul_matrix( Ms, sh, &
                        LU, LV, LW, FM, &
                        RHOH, DIAG0, PTX, PTY, PTZ, GSQRT, J13G, J23G, MAPF, RCDZ, RFDX, RFDY, &
                        AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
                        C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, ifs, ife, jfs, jfe, metric, TwoD )
       iprod1 = 0.0_RP
       iprod2 = 0.0_RP
       !$acc kernels
       !$acc loop collapse(3) reduction(+:iprod1,iprod2)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, Ms(k,i,j) )
          call CHECK( __LINE__,  s(k,i,j) )
#endif
          iprod1 = iprod1 + real(Ms(k,i,j),DP) * real( s(k,i,j),DP)
          iprod2 = iprod2 + real(Ms(k,i,j),DP) * real(Ms(k,i,j),DP)
       enddo
       enddo
       enddo
       !$acc end kernels
       iprod(1) = iprod1
       iprod(2) = iprod2
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       call MPI_AllReduce(iprod, buf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierror)
       if ( buf(2) == 0.0_RP ) then
          ! M P^-1 s = 0, i.e., s = 0: x + al P^-1 p is the solution
          !$acc kernels
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             DPRES_N(k,i,j) = DPRES_N(k,i,j) + al*ph(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
          SOLVER_exit = SOLVER_EXIT_EXACT
          finished = .true.
          exit
       end if
       w = real( buf(1) / buf(2), RP ) ! (Ms,s) / (Ms,Ms)
       if ( w == 0.0_RP .or. r0r == 0.0_RP ) then
          ! breakdown: the current iterate is returned and judged by its true residual below
          ! ((r0,r) can be exactly zero when r0 is zero in most of the domain, e.g. at rest)
          if ( w == 0.0_RP ) then
             ! the half step x + al P^-1 p is available (with (r0,r) = 0, al = 0 and there is no half step)
             !$acc kernels
             do j = JS, JE
             do i = IS, IE
             do k = KS, KE
                DPRES_N(k,i,j) = DPRES_N(k,i,j) + al*ph(k,i,j)
             enddo
             enddo
             enddo
             !$acc end kernels
          end if
          SOLVER_exit = SOLVER_EXIT_BREAKDOWN
          finished = .true.
          exit
       end if

       ! update of the solution and the residual (in place of r, see above), and the sums (r0,r) and |r|^2
       ! of the new residual in one loop
       iprod1 = 0.0_RP
       iprod2 = 0.0_RP
       !$acc kernels
       !$acc loop collapse(3) reduction(+:iprod1,iprod2)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, DPRES_N(k,i,j) )
          call CHECK( __LINE__, ph(k,i,j) )
          call CHECK( __LINE__, sh(k,i,j) )
          call CHECK( __LINE__, s(k,i,j) )
          call CHECK( __LINE__, Ms(k,i,j) )
          call CHECK( __LINE__, r0(k,i,j) )
#endif
          DPRES_N(k,i,j) = DPRES_N(k,i,j) + al*ph(k,i,j) + w*sh(k,i,j)
          r(k,i,j) = s(k,i,j) - w*Ms(k,i,j)
          iprod1 = iprod1 + real(r0(k,i,j),DP) * real(r(k,i,j),DP)
          iprod2 = iprod2 + real(r(k,i,j),DP)**2
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       be_dp = real(al,DP)/real(w,DP) / r0r

       iprod(1) = iprod1
       iprod(2) = iprod2
       call MPI_AllReduce(iprod, buf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierror)
       r0r   = buf(1)
       error = buf(2)

       be = real( be_dp * r0r, RP ) ! al/w * (r0,rn)/(r0,r)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, r(k,i,j) )
          call CHECK( __LINE__, p(k,i,j) )
          call CHECK( __LINE__, Mp(k,i,j) )
#endif
          p(k,i,j) = r(k,i,j) + be * ( p(k,i,j) - w*Mp(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    enddo

    if ( .not. finished ) then
       SOLVER_exit = SOLVER_EXIT_ITMAX
       iter = ITMAX
    end if

    ! statistics (host scalars; this routine is not called in a parallel region)
    SOLVER_ncall       = SOLVER_ncall + 1_int64
    SOLVER_niter_total = SOLVER_niter_total + int( niter, kind=int64 )
    SOLVER_niter_max   = max( SOLVER_niter_max, niter )
    SOLVER_niter_last  = niter

    ! check of the returned solution with its true residual (every exit path);
    ! this application of the operator leaves L(DPRES_N) in LU, LV, LW
    call COMM_vars8( DPRES_N, 1 )
    call COMM_wait ( DPRES_N, 1, .false. )
    call mul_matrix( Mp, DPRES_N, &
                     LU, LV, LW, FM, &
                     RHOH, DIAG0, PTX, PTY, PTZ, GSQRT, J13G, J23G, MAPF, RCDZ, RFDX, RFDY, &
                     AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
                     C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, ifs, ife, jfs, jfe, metric, TwoD )
    iprod1 = 0.0_RP
    iprod2 = 0.0_RP
    !$acc kernels
    !$acc loop collapse(3) private(rt) reduction(+:iprod1,iprod2)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       rt = B(k,i,j) - Mp(k,i,j)
#ifdef DEBUG
       res(k,i,j) = rt
#endif
       iprod1 = iprod1 + real( rt, DP )**2
       iprod2 = iprod2 + real( PM(1,k,i,j) * DPRES_N(k,i,j), DP )**2
    enddo
    enddo
    enddo
    !$acc end kernels
    iprod(1) = iprod1
    iprod(2) = iprod2

    !$acc end data

    call MPI_AllReduce(iprod, buf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierror)

    if ( norm == 0.0_RP ) then
       ! B = 0: the returned solution (x = 0, or the initial guess with a zero residual) must be exact
       if ( buf(1) /= 0.0_RP ) then
          LOG_ERROR("solve_bicgstab",*) 'the residual is not zero for B = 0: |B - M x|^2 = ', buf(1)
          call PRC_abort
       end if
       SOLVER_tres_last = 0.0_DP
       SOLVER_rho_last  = 0.0_DP
#ifdef DEBUG
       LOG_INFO("solve_bicgstab",*) 'exit path (1:tolerance,2:exact,3:breakdown,4:ITMAX) = ', SOLVER_exit, &
                                    ', iteration = ', iter, ', B = 0'
#endif
       return
    end if

    tres = sqrt( buf(1) / norm )
    rho  = spacing(1.0_RP) * sqrt( buf(2) / norm )
    bound_silent = max( real(SOLVER_ACCEPT,DP) * real(epsilon,DP), &
                        min( real(SOLVER_C,DP) * rho, real(SOLVER_RHO_CAP,DP) ) )
    bound_abort  = max( real(SOLVER_RES_ABORT,DP), real(SOLVER_ACCEPT,DP) * real(epsilon,DP) )
    SOLVER_tres_max  = max( SOLVER_tres_max, tres )
    SOLVER_tres_last = tres
    SOLVER_rho_last  = rho
#ifdef DEBUG
    LOG_INFO("solve_bicgstab",*) 'exit path (1:tolerance,2:exact,3:breakdown,4:ITMAX) = ', SOLVER_exit, &
                                 ', iteration = ', iter, ', true relative residual = ', tres, ', floor = ', rho
#endif

    if ( tres <= bound_silent ) then
       ! accepted
    else if ( tres <= bound_abort ) then
       SOLVER_nwarn = SOLVER_nwarn + 1
       if ( PRC_IsMaster .and. ( SOLVER_nwarn <= 10 .or. mod(SOLVER_nwarn,1000) == 0 ) ) then
          LOG_WARN("solve_bicgstab",*) 'Bi-CGSTAB solution accepted with a large residual: exit path ', SOLVER_exit, &
                                       ' (1:tolerance,2:exact,3:breakdown,4:ITMAX), iteration ', iter, &
                                       ', relative residual (recursive) ', sqrt(error/norm), ', (true) ', tres, &
                                       ', precision floor ', rho, ', number of such solutions ', SOLVER_nwarn
       end if
    else ! also if tres is not finite
       LOG_ERROR("solve_bicgstab",*) 'Bi-CGSTAB did not converge: exit path ', SOLVER_exit, &
                                     ' (1:tolerance,2:exact,3:breakdown,4:ITMAX), iteration ', iter, &
                                     ', relative residual (recursive) ', sqrt(error/norm), ', (true) ', tres, &
                                     ', precision floor ', rho, ', limit ', bound_abort
       LOG_ERROR_CONT(*) 'Check ITMAX and EPSILON in PARAM_ATMOS_DYN_TSTEP_FVM_HIVI, or reduce the time step'
       call PRC_abort
    end if

    return
  end subroutine solve_bicgstab

  !-----------------------------------------------------------------------------
  !> Rate of change of the density [kg/(m3 s)] at constant rho*theta by the mass fluxes F (X, Y, Z [kg/s]; interior):
  !>   Ath[F] = RVOL_XYZ / POTT * ( Dth[F] - POTT * D1[F] ),
  !> where Dth[F] and D1[F] are the differences of the fluxes through the faces of the cell with and without the
  !> potential temperature at the faces (PTX, PTY, PTZ). It is computed in the difference form ( PT - POTT ) * F,
  !> which keeps the digits in single precision. It equals that of the former form (RVOL_XYZ = RV0 M12 / GSQRT).
  subroutine hivi_ath( &
       A,                         &
       FU, FV, FW, FM,            &
       POTT, PTX, PTY, PTZ,       &
       RVOL_XYZ, TwoD             )
    implicit none
    real(RP), intent(out) :: A(KA,IA,JA)
    real(RP), intent(in)  :: FU(KA,IA,JA)   ! X at (u,y,z) for i = IS-1..IE (not referenced if TwoD)
    real(RP), intent(in)  :: FV(KA,IA,JA)   ! Y at (x,v,z) for j = JS-1..JE
    real(RP), intent(in)  :: FW(KA,IA,JA)   ! Z at (x,y,w) for k = KS..KE-1
    real(RP), intent(in)  :: FM(KA,IA,JA)   ! metric part of the vertical mass flux, Fm[ FU, FV ] (hivi_fm)
    real(RP), intent(in)  :: POTT(KA,IA,JA)
    real(RP), intent(in)  :: PTX(KA,IA,JA)
    real(RP), intent(in)  :: PTY(KA,IA,JA)
    real(RP), intent(in)  :: PTZ(KA,IA,JA)
    real(RP), intent(in)  :: RVOL_XYZ(KA,IA,JA)
    logical,  intent(in)  :: TwoD

    integer :: k, i, j

    !$acc data copy(A) copyin(FU,FV,FW,FM,POTT,PTX,PTY,PTZ,RVOL_XYZ)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop gang collapse(2) independent
    do j = JS, JE
    do i = IS, IE
       !$acc loop vector
       do k = KS+1, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, PTZ(k  ,i,j) )
          call CHECK( __LINE__, PTZ(k-1,i,j) )
          call CHECK( __LINE__, POTT(k,i,j) )
          call CHECK( __LINE__, FW(k  ,i,j) )
          call CHECK( __LINE__, FW(k-1,i,j) )
#endif
          A(k,i,j) = ( PTZ(k  ,i,j) - POTT(k,i,j) ) * ( FW(k  ,i,j) + FM(k  ,i,j) ) &
                   - ( PTZ(k-1,i,j) - POTT(k,i,j) ) * ( FW(k-1,i,j) + FM(k-1,i,j) )
       enddo
       A(KS,i,j) =   ( PTZ(KS  ,i,j) - POTT(KS,i,j) ) * ( FW(KS  ,i,j) + FM(KS  ,i,j) )
       A(KE,i,j) = - ( PTZ(KE-1,i,j) - POTT(KE,i,j) ) * ( FW(KE-1,i,j) + FM(KE-1,i,j) )
       !$acc loop vector
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, PTY(k,i,j  ) )
          call CHECK( __LINE__, PTY(k,i,j-1) )
          call CHECK( __LINE__, FV(k,i,j  ) )
          call CHECK( __LINE__, FV(k,i,j-1) )
#endif
          A(k,i,j) = A(k,i,j) &
                   + ( ( PTY(k,i,j  ) - POTT(k,i,j) ) * FV(k,i,j  ) &
                     - ( PTY(k,i,j-1) - POTT(k,i,j) ) * FV(k,i,j-1) )
       enddo
       if ( .not. TwoD ) then
          !$acc loop vector
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, PTX(k,i  ,j) )
             call CHECK( __LINE__, PTX(k,i-1,j) )
             call CHECK( __LINE__, FU(k,i  ,j) )
             call CHECK( __LINE__, FU(k,i-1,j) )
#endif
             A(k,i,j) = A(k,i,j) &
                      + ( ( PTX(k,i  ,j) - POTT(k,i,j) ) * FU(k,i  ,j) &
                        - ( PTX(k,i-1,j) - POTT(k,i,j) ) * FU(k,i-1,j) )
          enddo
       end if
       !$acc loop vector
       do k = KS, KE
          A(k,i,j) = A(k,i,j) * RVOL_XYZ(k,i,j) / POTT(k,i,j)
       enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$acc end data
    return
  end subroutine hivi_ath

  !-----------------------------------------------------------------------------
  !> Correction of Ath (hivi_ath) in the cells next to a prescribed lateral boundary face (BND_*), at which the mass flux
  !> at the implicit level is the prescribed one, mflx_hi [kg/s], instead of the momentum FU (FV), e.g. at the western face
  !>   A(IS) += - ( PTX(IS-1) - POTT(IS) ) * ( mflx_hi(IS-1) - FU(IS-1) ) * RVOL_XYZ(IS) / POTT(IS)
  !> (with + at the eastern and northern faces).
  !> The faces are given by the range of the implicit faces, ifs..ife and jfs..jfe (a face is a boundary face
  !> if ifs = IS, ife = IE-1, jfs = JS or jfe = JE-1).
  subroutine hivi_ath_bnd( &
       A,                  &
       mflx_hi, FU, FV,    &
       POTT, PTX, PTY,     &
       RVOL_XYZ,           &
       ifs, ife, jfs, jfe  )
    implicit none
    real(RP), intent(inout) :: A(KA,IA,JA)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: FU(KA,IA,JA)   ! X at (u,y,z)
    real(RP), intent(in)    :: FV(KA,IA,JA)   ! Y at (x,v,z)
    real(RP), intent(in)    :: POTT(KA,IA,JA)
    real(RP), intent(in)    :: PTX(KA,IA,JA)
    real(RP), intent(in)    :: PTY(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)
    integer,  intent(in)    :: ifs, ife, jfs, jfe

    integer :: k, i, j

    !$acc data copy(A) copyin(mflx_hi,FU,FV,POTT,PTX,PTY,RVOL_XYZ)

    if ( ifs == IS ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,IS-1,j,XDIR) )
          call CHECK( __LINE__, FU(k,IS-1,j) )
          call CHECK( __LINE__, PTX(k,IS-1,j) )
          call CHECK( __LINE__, A(k,IS,j) )
#endif
          A(k,IS,j) = A(k,IS,j) &
                    - ( PTX(k,IS-1,j) - POTT(k,IS,j) ) * ( mflx_hi(k,IS-1,j,XDIR) - FU(k,IS-1,j) ) &
                    * RVOL_XYZ(k,IS,j) / POTT(k,IS,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( ife == IE-1 ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,IE,j,XDIR) )
          call CHECK( __LINE__, FU(k,IE,j) )
          call CHECK( __LINE__, PTX(k,IE,j) )
          call CHECK( __LINE__, A(k,IE,j) )
#endif
          A(k,IE,j) = A(k,IE,j) &
                    + ( PTX(k,IE,j) - POTT(k,IE,j) ) * ( mflx_hi(k,IE,j,XDIR) - FU(k,IE,j) ) &
                    * RVOL_XYZ(k,IE,j) / POTT(k,IE,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfs == JS ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,i,JS-1,YDIR) )
          call CHECK( __LINE__, FV(k,i,JS-1) )
          call CHECK( __LINE__, PTY(k,i,JS-1) )
          call CHECK( __LINE__, A(k,i,JS) )
#endif
          A(k,i,JS) = A(k,i,JS) &
                    - ( PTY(k,i,JS-1) - POTT(k,i,JS) ) * ( mflx_hi(k,i,JS-1,YDIR) - FV(k,i,JS-1) ) &
                    * RVOL_XYZ(k,i,JS) / POTT(k,i,JS)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfe == JE-1 ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, mflx_hi(k,i,JE,YDIR) )
          call CHECK( __LINE__, FV(k,i,JE) )
          call CHECK( __LINE__, PTY(k,i,JE) )
          call CHECK( __LINE__, A(k,i,JE) )
#endif
          A(k,i,JE) = A(k,i,JE) &
                    + ( PTY(k,i,JE) - POTT(k,i,JE) ) * ( mflx_hi(k,i,JE,YDIR) - FV(k,i,JE) ) &
                    * RVOL_XYZ(k,i,JE) / POTT(k,i,JE)
       enddo
       enddo
       !$acc end kernels
    end if
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$acc end data
    return
  end subroutine hivi_ath_bnd

  !-----------------------------------------------------------------------------
  !> Response of X and Y [kg/s2] to the pressure P: ( LX, LY ) of L(P) (LZ: see mul_matrix).
  !> The momentum at the implicit level is F_N = F0 + dti * ( S + L(DPRES_N) ); the output is
  !> F0 + dtrk * ( S + L(DPRES_N) ).
  !> With metric, LX and LY include the metric term of the pressure gradient force; the pressure below (above)
  !> the domain is that of the level KS+1 (KE-1) (mirrored), the remaining offsets being independent of the
  !> pressure (DPGB and DPGT in the main routine).
  !> The bracket is that of the pressure gradient force of the former form; it is multiplied by the area of the face
  !> times the map factor of its direction divided by GSQRT of the face, cx = MAPF(1) CAREAX_ZY / MAPF(2) (x) and
  !> cy = MAPF(2) CAREAY_ZX / MAPF(1) (y) (= AREAX_UYZ MAPF(1) / GSQRT(I_UYZ)).
  !> At a prescribed lateral boundary face (outside ifs..ife, jfs..jfe), LX (LY) is zero.
  !> P must be valid in a halo of one, except outside a prescribed lateral boundary, where it is not read;
  !> P is not changed.
  subroutine hivi_response( &
       LX, LY,                  &
       X,                       &
       GSQRT, J13G, J23G, MAPF, &
       RCDZ, RFDX, RFDY,        &
       CAREAX_ZY, CAREAY_ZX,    &
       ifs, ife, jfs, jfe,      &
       metric, TwoD             )
    implicit none
    real(RP), intent(out) :: LX(KA,IA,JA)   ! at (u,y,z) for i = IS-1..IE (not set if TwoD)
    real(RP), intent(out) :: LY(KA,IA,JA)   ! at (x,v,z) for j = JS-1..JE
    real(RP), intent(in)  :: X(KA,IA,JA)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)  :: J13G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)  :: J23G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)  :: MAPF (IA,JA,2,I_XY_MAX)
    real(RP), intent(in)  :: RCDZ(KA)
    real(RP), intent(in)  :: RFDX(IA-1)
    real(RP), intent(in)  :: RFDY(JA-1)
    real(RP), intent(in)  :: CAREAX_ZY(KA,JA)
    real(RP), intent(in)  :: CAREAY_ZX(KA,IA)
    integer,  intent(in)  :: ifs, ife, jfs, jfe ! range of the implicit faces
    logical,  intent(in)  :: metric
    logical,  intent(in)  :: TwoD

    real(RP) :: xw0, xw1 ! sums of X at the two cells, weighted to the w levels k-1 and k
    integer  :: ka0, kb0, ka1
    integer  :: k, i, j

    !$acc data copy(LX,LY) &
    !$acc      copyin(X,GSQRT,J13G,J23G,MAPF,RCDZ,RFDX,RFDY,CAREAX_ZY,CAREAY_ZX)

    if ( metric ) then

       ! horizontal pressure gradient force including the metric term, whose pressure below (above) the domain
       ! is that of the level KS+1 (KE-1) (the pressure-independent offsets are in SX and SY)
       ! Xw(m) = F2H(m) * ( X(ka) at the two cells ) + ( 1 - F2H(m) ) * ( X(kb) at the two cells ) at the w level m,
       ! with ka = m+1, kb = m in the interior, ka = KS, kb = KS+1 at KS-1 and ka = KE-1, kb = KE at KE
       ! (the levels KS+1 and KE-1 mirrored); the point k uses Xw(k) (xw1) and Xw(k-1) (xw0).
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k,ka0,kb0,ka1,xw0,xw1) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JS , JE
          do i = ifs, ife
          do k = KS, KE
             ka0 = merge( KS  , k  , k == KS )
             kb0 = merge( KS+1, k-1, k == KS )
             ka1 = merge( KE-1, k+1, k == KE )
             xw0 = F2H_UYZ(k-1,i,j) * ( X(ka0,i+1,j) + X(ka0,i,j) ) &
                 + ( 1.0_RP - F2H_UYZ(k-1,i,j) ) * ( X(kb0,i+1,j) + X(kb0,i,j) )
             xw1 = F2H_UYZ(k,i,j) * ( X(ka1,i+1,j) + X(ka1,i,j) ) &
                 + ( 1.0_RP - F2H_UYZ(k,i,j) ) * ( X(k,i+1,j) + X(k,i,j) )
#ifdef DEBUG
             call CHECK( __LINE__, X(k,i+1,j) )
             call CHECK( __LINE__, X(k,i  ,j) )
#endif
             LX(k,i,j) = - ( ( GSQRT(k,i+1,j,I_XYZ) * X(k,i+1,j) &
                             - GSQRT(k,i  ,j,I_XYZ) * X(k,i  ,j) ) * RFDX(i) &
                           + ( J13G(k  ,i,j,I_UYW) * xw1 &
                             - J13G(k-1,i,j,I_UYW) * xw0 ) * 0.5_RP * RCDZ(k) &
                           ) * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(i,j,2,I_UY) )
          enddo
          enddo
          enddo
          !$acc end kernels
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       end if

       !$omp parallel do private(i,j,k,ka0,kb0,ka1,xw0,xw1) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = jfs, jfe
       do i = IS , IE
       do k = KS, KE
          ka0 = merge( KS  , k  , k == KS )
          kb0 = merge( KS+1, k-1, k == KS )
          ka1 = merge( KE-1, k+1, k == KE )
          xw0 = F2H_XVZ(k-1,i,j) * ( X(ka0,i,j+1) + X(ka0,i,j) ) &
              + ( 1.0_RP - F2H_XVZ(k-1,i,j) ) * ( X(kb0,i,j+1) + X(kb0,i,j) )
          xw1 = F2H_XVZ(k,i,j) * ( X(ka1,i,j+1) + X(ka1,i,j) ) &
              + ( 1.0_RP - F2H_XVZ(k,i,j) ) * ( X(k,i,j+1) + X(k,i,j) )
#ifdef DEBUG
          call CHECK( __LINE__, X(k,i,j+1) )
          call CHECK( __LINE__, X(k,i,j  ) )
#endif
          LY(k,i,j) = - ( ( GSQRT(k,i,j+1,I_XYZ) * X(k,i,j+1) &
                          - GSQRT(k,i,j  ,I_XYZ) * X(k,i,j  ) ) * RFDY(j) &
                        + ( J23G(k  ,i,j,I_XVW) * xw1 &
                          - J23G(k-1,i,j,I_XVW) * xw0 ) * 0.5_RP * RCDZ(k) &
                        ) * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,j,1,I_XV) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    else

       ! without the metric term (J13G = J23G = 0)
       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JS , JE
          do i = ifs, ife
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, X(k,i+1,j) )
             call CHECK( __LINE__, X(k,i  ,j) )
#endif
             LX(k,i,j) = - ( GSQRT(k,i+1,j,I_XYZ) * X(k,i+1,j) &
                           - GSQRT(k,i  ,j,I_XYZ) * X(k,i  ,j) ) * RFDX(i) &
                         * ( MAPF(i,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(i,j,2,I_UY) )
          enddo
          enddo
          enddo
          !$acc end kernels
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       end if

       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = jfs, jfe
       do i = IS , IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, X(k,i,j+1) )
          call CHECK( __LINE__, X(k,i,j  ) )
#endif
          LY(k,i,j) = - ( GSQRT(k,i,j+1,I_XYZ) * X(k,i,j+1) &
                        - GSQRT(k,i,j  ,I_XYZ) * X(k,i,j  ) ) * RFDY(j) &
                      * ( MAPF(i,j,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,j,1,I_XV) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    end if

    ! no response at a prescribed lateral boundary face
    if ( ifs == IS ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          LX(k,IS-1,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( ife == IE-1 ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          LX(k,IE,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfs == JS ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          LY(k,i,JS-1) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfe == JE-1 ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          LY(k,i,JE) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data
    return
  end subroutine hivi_response

  !-----------------------------------------------------------------------------
  !> Metric part of the vertical mass flux [kg/s] of the horizontal momenta ( FX, FY ) at the w faces
  !> (interior; zero at KS-1 and KE; zero without metric):
  !>   Fm = CAREAZ_XY * ( ( C13A FX(k+1) + C13B FX(k) at the faces i and i-1 ) / MAPF(2)
  !>                    + ( C23A FY(k+1) + C23B FY(k) at the faces j and j-1 ) / MAPF(1) )
  !> (= CDX CDY times that of the former form; the expression of the vertical mass flux of FVM-HEVI).
  !> The same expression is fused into mul_matrix for speed, and it is in hivi_mflx_z_nv (the mass flux advecting
  !> the momenta); the copies must be kept identical. A mismatch of the copy in mul_matrix is caught by check_pres
  !> (DEBUG builds, all the unit tests) and by the unit tests check_hivi_identity (metric variants) and
  !> check_hivi_response (scalelib/test/unit/test_atmos_dyn.f90) in double precision; in single precision their
  !> tolerance (7E-3 of the increment) sees only large mismatches. The copy in hivi_mflx_z_nv is tested by T33
  !> (check_hivi_heve, double precision only).
  subroutine hivi_fm( &
       FM,                                           &
       FX, FY,                                       &
       CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
       metric, TwoD                                  )
    implicit none
    real(RP), intent(out) :: FM(KA,IA,JA)
    real(RP), intent(in)  :: FX(KA,IA,JA)   ! at (u,y,z) for i = IS-1..IE (not referenced if TwoD or without metric)
    real(RP), intent(in)  :: FY(KA,IA,JA)   ! at (x,v,z) for j = JS-1..JE (not referenced without metric)
    real(RP), intent(in)  :: CAREAZ_XY(IA,JA)
    real(RP), intent(in)  :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)  :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)  :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)  :: C23B_XVW(KA,IA,JA)
    logical,  intent(in)  :: metric
    logical,  intent(in)  :: TwoD

    integer :: k, i, j

    if ( .not. metric ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS-1, KE
          FM(k,i,j) = 0.0_RP
       enddo
       enddo
       enddo
       !$acc end kernels
       return
    end if

    ! loop over all the points (k innermost), as in mul_matrix
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, FY(k+1,i,j  ) )
       call CHECK( __LINE__, FY(k  ,i,j  ) )
       call CHECK( __LINE__, FY(k+1,i,j-1) )
       call CHECK( __LINE__, FY(k  ,i,j-1) )
#endif
       if ( TwoD ) then
          FM(k,i,j) = CAREAZ_XY(i,j) * RMAPF(i,j,1,I_XY) &
                    * ( C23A_XVW(k,i,j  ) * FY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * FY(k,i,j  ) &
                      + C23A_XVW(k,i,j-1) * FY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * FY(k,i,j-1) )
       else
#ifdef DEBUG
          call CHECK( __LINE__, FX(k+1,i  ,j) )
          call CHECK( __LINE__, FX(k  ,i  ,j) )
          call CHECK( __LINE__, FX(k+1,i-1,j) )
          call CHECK( __LINE__, FX(k  ,i-1,j) )
#endif
          FM(k,i,j) = CAREAZ_XY(i,j) &
                    * ( ( C13A_UYW(k,i  ,j) * FX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * FX(k,i  ,j) &
                        + C13A_UYW(k,i-1,j) * FX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * FX(k,i-1,j) ) &
                      * RMAPF(i,j,2,I_XY) &
                      + ( C23A_XVW(k,i,j  ) * FY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * FY(k,i,j  ) &
                        + C23A_XVW(k,i,j-1) * FY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * FY(k,i,j-1) ) &
                      * RMAPF(i,j,1,I_XY) )
       end if
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
       FM(KS-1,i,j) = 0.0_RP
       FM(KE  ,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine hivi_fm

  !-----------------------------------------------------------------------------
  !> Divergence of the flux of Theta of the mass fluxes F (X, Y, Z [kg/s]; interior), divided by CDX CDY CDZ:
  !>   D = RV0 * ( PTZ * ( FZ + FM ) at the faces k and k-1 + PTX * FX at the faces i and i-1 + PTY * FY at j and j-1 ),
  !> RV0 = RCDZ RCAREAZ_XY, with FM = Fm[ FX, FY ] the metric part of the vertical mass flux (hivi_fm).
  !> The tendency of Theta is - D / RV0. The mass flux is zero at the faces KS-1 and KE.
  !> It equals Dth of the former form (scaled by GSQRT / M12) in exact arithmetic.
  !> The same expression is fused into mul_matrix for speed; the two copies must be kept identical.
  !> A mismatch is caught by check_pres (DEBUG builds) and by the unit tests check_hivi_identity and
  !> check_hivi_response (scalelib/test/unit/test_atmos_dyn.f90) in double precision (in single precision only a
  !> large one).
  subroutine hivi_divt( &
       D,                                  &
       FX, FY, FZ, FM,                     &
       PTX, PTY, PTZ,                      &
       RCDZ, RCAREAZ_XY, TwoD              )
    implicit none
    real(RP), intent(out) :: D(KA,IA,JA)
    real(RP), intent(in)  :: FX(KA,IA,JA)   ! at (u,y,z) for i = IS-1..IE (not referenced if TwoD)
    real(RP), intent(in)  :: FY(KA,IA,JA)   ! at (x,v,z) for j = JS-1..JE
    real(RP), intent(in)  :: FZ(KA,IA,JA)   ! at (x,y,w) for k = KS..KE-1
    real(RP), intent(in)  :: FM(KA,IA,JA)   ! metric part of the vertical mass flux for k = KS..KE-1
    real(RP), intent(in)  :: PTX(KA,IA,JA)
    real(RP), intent(in)  :: PTY(KA,IA,JA)
    real(RP), intent(in)  :: PTZ(KA,IA,JA)
    real(RP), intent(in)  :: RCDZ(KA)
    real(RP), intent(in)  :: RCAREAZ_XY(IA,JA)
    logical,  intent(in)  :: TwoD

    real(RP) :: dz
    integer  :: k, i, j

    !$acc data copy(D) copyin(FX,FY,FZ,FM,PTX,PTY,PTZ,RCDZ,RCAREAZ_XY)

    ! loop over all the points (k innermost), as in mul_matrix
    !$omp parallel do private(i,j,k,dz) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
       if ( k > KS ) then
          call CHECK( __LINE__, PTZ(k-1,i,j) )
          call CHECK( __LINE__, FZ(k-1,i,j) )
          call CHECK( __LINE__, FM(k-1,i,j) )
       end if
       if ( k < KE ) then
          call CHECK( __LINE__, PTZ(k  ,i,j) )
          call CHECK( __LINE__, FZ(k  ,i,j) )
          call CHECK( __LINE__, FM(k  ,i,j) )
       end if
       call CHECK( __LINE__, PTY(k,i,j  ) )
       call CHECK( __LINE__, PTY(k,i,j-1) )
       call CHECK( __LINE__, FY(k,i,j  ) )
       call CHECK( __LINE__, FY(k,i,j-1) )
#endif
       if ( k == KS ) then
          dz =   PTZ(KS  ,i,j) * ( FZ(KS  ,i,j) + FM(KS  ,i,j) )
       else if ( k == KE ) then
          dz = - PTZ(KE-1,i,j) * ( FZ(KE-1,i,j) + FM(KE-1,i,j) )
       else
          dz = PTZ(k  ,i,j) * ( FZ(k  ,i,j) + FM(k  ,i,j) ) &
             - PTZ(k-1,i,j) * ( FZ(k-1,i,j) + FM(k-1,i,j) )
       end if
       dz = dz + ( PTY(k,i,j) * FY(k,i,j) - PTY(k,i,j-1) * FY(k,i,j-1) )
       if ( .not. TwoD ) then
#ifdef DEBUG
          call CHECK( __LINE__, PTX(k,i  ,j) )
          call CHECK( __LINE__, PTX(k,i-1,j) )
          call CHECK( __LINE__, FX(k,i  ,j) )
          call CHECK( __LINE__, FX(k,i-1,j) )
#endif
          dz = dz + ( PTX(k,i,j) * FX(k,i,j) - PTX(k,i-1,j) * FX(k,i-1,j) )
       end if
       D(k,i,j) = ( RCDZ(k) * RCAREAZ_XY(i,j) ) * dz
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$acc end data
    return
  end subroutine hivi_divt

  !-----------------------------------------------------------------------------
  !> V = M X = - RV0 Dth[ L(X) ] - DIAG0 * X (interior), applied by composition (see the main routine).
  !> On return, LX, LY, LZ hold the response of the momenta to X, L(X), and FM (with metric) the metric part
  !> of its vertical mass flux, Fm[ LX, LY ]:
  !>   LZ = - J33G AREAZ_XY * ( J33G AREAZ_XY RVOL_XYW * ( X(k+1) - X(k) )
  !>                          + GRAV * ( face average of X * RHOH ) )   (vertical pressure gradient force and
  !>                                                                     buoyancy of the density response)
  !> LZ, FM and Dth are computed in loops over all the points, with copies of the expressions of hivi_fm (FM)
  !> and hivi_divt (Dth), which are used for the right-hand side and the update; the copies must be kept identical
  !> to them. A mismatch is caught by check_pres (DEBUG builds) and by the unit tests check_hivi_identity (also its
  !> metric variants) and check_hivi_response (scalelib/test/unit/test_atmos_dyn.f90) in double precision (in single
  !> precision only a large one).
  !> X must be valid in a halo of one, except outside a prescribed lateral boundary (see hivi_response).
  subroutine mul_matrix( &
       V, X,                                &
       LX, LY, LZ, FM,                      &
       RHOH, DIAG0, PTX, PTY, PTZ,          &
       GSQRT, J13G, J23G, MAPF,             &
       RCDZ, RFDX, RFDY,                    &
       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY,     &
       CAREAX_ZY, CAREAY_ZX, CAREAZ_XY,     &
       C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
       ifs, ife, jfs, jfe,                  &
       metric, TwoD                         )
    use scale_const, only: &
       GRAV => CONST_GRAV
    implicit none
    real(RP), intent(out)   :: V(KA,IA,JA)
    real(RP), intent(in)    :: X(KA,IA,JA)
    real(RP), intent(inout) :: LX(KA,IA,JA)
    real(RP), intent(inout) :: LY(KA,IA,JA)
    real(RP), intent(inout) :: LZ(KA,IA,JA)
    real(RP), intent(inout) :: FM(KA,IA,JA)
    real(RP), intent(in)    :: RHOH(KA,IA,JA)
    real(RP), intent(in)    :: DIAG0(KA,IA,JA)
    real(RP), intent(in)    :: PTX(KA,IA,JA)
    real(RP), intent(in)    :: PTY(KA,IA,JA)
    real(RP), intent(in)    :: PTZ(KA,IA,JA)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J13G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: MAPF (IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: RCAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: CAREAX_ZY(KA,JA)
    real(RP), intent(in)    :: CAREAY_ZX(KA,IA)
    real(RP), intent(in)    :: CAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    integer,  intent(in)    :: ifs, ife, jfs, jfe ! range of the implicit faces
    logical,  intent(in)    :: metric
    logical,  intent(in)    :: TwoD

    real(RP) :: dz
    integer  :: k, i, j

    !$acc data copy(V,LX,LY,LZ,FM) &
    !$acc      copyin(X,RHOH,DIAG0,PTX,PTY,PTZ,GSQRT,J13G,J23G,MAPF,RCDZ,RFDX,RFDY, &
    !$acc         AREAZJ_XY,RVOL_XYW,RCAREAZ_XY,CAREAX_ZY,CAREAY_ZX,CAREAZ_XY,C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW, &
    !$acc         RMAPF)

#ifdef DEBUG
    !$acc kernels
    V(:,:,:) = UNDEF
    !$acc end kernels
#endif

    call hivi_response( LX, LY,                 & ! (out)
                        X,                      & ! (in)
                        GSQRT, J13G, J23G, MAPF, & ! (in)
                        RCDZ, RFDX, RFDY,       & ! (in)
                        CAREAX_ZY, CAREAY_ZX,   & ! (in)
                        ifs, ife, jfs, jfe,     & ! (in)
                        metric, TwoD            ) ! (in)

    ! The three parts are separate loops over all the points (k innermost), so that on the GPU the threads run along k
    ! for all the columns; the expressions at each point are those of the column form (hivi_divt, hivi_fm).

    ! response of Z: vertical pressure gradient force and buoyancy of the density response X * RHOH
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, X(k+1,i,j) )
       call CHECK( __LINE__, X(k  ,i,j) )
       call CHECK( __LINE__, RHOH(k+1,i,j) )
       call CHECK( __LINE__, RHOH(k  ,i,j) )
#endif
       LZ(k,i,j) = - AREAZJ_XY(i,j) * ( AREAZJ_XY(i,j) * RVOL_XYW(k,i,j) * ( X(k+1,i,j) - X(k,i,j) ) &
                                      + 0.5_RP * GRAV * ( RHOH(k+1,i,j) * X(k+1,i,j) + RHOH(k,i,j) * X(k,i,j) ) )
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    if ( metric ) then
       ! metric part of the vertical mass flux: copy of hivi_fm (keep identical)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, LY(k+1,i,j  ) )
          call CHECK( __LINE__, LY(k  ,i,j  ) )
          call CHECK( __LINE__, LY(k+1,i,j-1) )
          call CHECK( __LINE__, LY(k  ,i,j-1) )
#endif
          if ( TwoD ) then
             FM(k,i,j) = CAREAZ_XY(i,j) * RMAPF(i,j,1,I_XY) &
                       * ( C23A_XVW(k,i,j  ) * LY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * LY(k,i,j  ) &
                         + C23A_XVW(k,i,j-1) * LY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * LY(k,i,j-1) )
          else
#ifdef DEBUG
             call CHECK( __LINE__, LX(k+1,i  ,j) )
             call CHECK( __LINE__, LX(k  ,i  ,j) )
             call CHECK( __LINE__, LX(k+1,i-1,j) )
             call CHECK( __LINE__, LX(k  ,i-1,j) )
#endif
             FM(k,i,j) = CAREAZ_XY(i,j) &
                       * ( ( C13A_UYW(k,i  ,j) * LX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * LX(k,i  ,j) &
                           + C13A_UYW(k,i-1,j) * LX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * LX(k,i-1,j) ) &
                         * RMAPF(i,j,2,I_XY) &
                         + ( C23A_XVW(k,i,j  ) * LY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * LY(k,i,j  ) &
                           + C23A_XVW(k,i,j-1) * LY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * LY(k,i,j-1) ) &
                         * RMAPF(i,j,1,I_XY) )
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
          FM(KS-1,i,j) = 0.0_RP
          FM(KE  ,i,j) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if

    ! divergence of the flux of Theta: copy of hivi_divt (keep identical)
    !$omp parallel do private(i,j,k,dz) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       ! vertical part
#ifdef DEBUG
       if ( k > KS ) call CHECK( __LINE__, PTZ(k-1,i,j) )
       if ( k < KE ) call CHECK( __LINE__, PTZ(k  ,i,j) )
       call CHECK( __LINE__, PTY(k,i,j  ) )
       call CHECK( __LINE__, PTY(k,i,j-1) )
       call CHECK( __LINE__, LY(k,i,j  ) )
       call CHECK( __LINE__, LY(k,i,j-1) )
#endif
       if ( metric ) then
          if ( k == KS ) then
             dz =   PTZ(KS  ,i,j) * ( LZ(KS  ,i,j) + FM(KS  ,i,j) )
          else if ( k == KE ) then
             dz = - PTZ(KE-1,i,j) * ( LZ(KE-1,i,j) + FM(KE-1,i,j) )
          else
             dz = PTZ(k  ,i,j) * ( LZ(k  ,i,j) + FM(k  ,i,j) ) &
                - PTZ(k-1,i,j) * ( LZ(k-1,i,j) + FM(k-1,i,j) )
          end if
       else
          if ( k == KS ) then
             dz =   PTZ(KS  ,i,j) * LZ(KS  ,i,j)
          else if ( k == KE ) then
             dz = - PTZ(KE-1,i,j) * LZ(KE-1,i,j)
          else
             dz = PTZ(k  ,i,j) * LZ(k  ,i,j) &
                - PTZ(k-1,i,j) * LZ(k-1,i,j)
          end if
       end if
       ! horizontal part
       dz = dz + ( PTY(k,i,j) * LY(k,i,j) - PTY(k,i,j-1) * LY(k,i,j-1) )
       if ( .not. TwoD ) then
#ifdef DEBUG
          call CHECK( __LINE__, PTX(k,i  ,j) )
          call CHECK( __LINE__, PTX(k,i-1,j) )
          call CHECK( __LINE__, LX(k,i  ,j) )
          call CHECK( __LINE__, LX(k,i-1,j) )
#endif
          dz = dz + ( PTX(k,i,j) * LX(k,i,j) - PTX(k,i-1,j) * LX(k,i-1,j) )
       end if
       V(k,i,j) = - ( RCDZ(k) * RCAREAZ_XY(i,j) ) * dz - DIAG0(k,i,j) * X(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef DEBUG
    k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    !$acc end data
    return
  end subroutine mul_matrix

  !-----------------------------------------------------------------------------
  !> Preconditioner: the vertical tridiagonal part PM of the local operator
  !> (1: k, 2: k-1, 3: k+1), without the metric terms; PM(1) also contains the horizontal diagonal
  !> (without the coupling through a prescribed lateral boundary face). It is read off the rows of mul_matrix
  !> (hivi_response, LZ and the divergence) with the same factors, RV0 = RCDZ RCAREAZ_XY, azj = J33G AREAZ_XY,
  !> cw = azj RVOL_XYW, cx and cy (see hivi_response):
  !>   PM(1,k) = - RV0(k) GSQRT(k) ( PTY(j) cy(j) RFDY(j) + PTY(j-1) cy(j-1) RFDY(j-1) + the same in x ) - DIAG0(k)
  !>   through the face k, a = azj PTZ(k):
  !>     PM(3,k) = RV0(k) a ( cw(k) + g2 RHOH(k+1) ),  PM(1,k)   -= RV0(k)   a ( cw(k) - g2 RHOH(k) )
  !>     PM(2,k+1) = RV0(k+1) a ( cw(k) - g2 RHOH(k) ), PM(1,k+1) -= RV0(k+1) a ( cw(k) + g2 RHOH(k+1) )
  !> (g2 = GRAV / 2). It equals the preconditioner of the former form in exact arithmetic. A wrong PM changes the
  !> number of the iterations only (right preconditioning); check_precond (the unit tests) checks it.
  subroutine make_precond( &
       PM,                                 &
       PTX, PTY, PTZ, RHOH, DIAG0,         &
       GSQRT, MAPF,                        &
       RCDZ, RFDX, RFDY,                   &
       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY,    &
       CAREAX_ZY, CAREAY_ZX,               &
       ifs, ife, jfs, jfe,                 &
       TwoD                                )
    use scale_const, only: &
       GRAV => CONST_GRAV
    implicit none
    real(RP), intent(out) :: PM(3,KA,IA,JA)
    real(RP), intent(in)  :: PTX(KA,IA,JA)
    real(RP), intent(in)  :: PTY(KA,IA,JA)
    real(RP), intent(in)  :: PTZ(KA,IA,JA)
    real(RP), intent(in)  :: RHOH(KA,IA,JA)
    real(RP), intent(in)  :: DIAG0(KA,IA,JA)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)  :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)  :: RCDZ(KA)
    real(RP), intent(in)  :: RFDX(IA-1)
    real(RP), intent(in)  :: RFDY(JA-1)
    real(RP), intent(in)  :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)  :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)  :: RCAREAZ_XY(IA,JA)
    real(RP), intent(in)  :: CAREAX_ZY(KA,JA)
    real(RP), intent(in)  :: CAREAY_ZX(KA,IA)
    integer,  intent(in)  :: ifs, ife, jfs, jfe ! range of the implicit faces
    logical,  intent(in)  :: TwoD

    real(RP) :: cw, a
    integer  :: k, i, j

    !$acc data copy(PM) &
    !$acc      copyin(PTX,PTY,PTZ,RHOH,DIAG0,GSQRT,MAPF,RCDZ,RFDX,RFDY,AREAZJ_XY,RVOL_XYW,RCAREAZ_XY, &
    !$acc              CAREAX_ZY,CAREAY_ZX)

    !$omp parallel do private(i,j,k,cw,a) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop gang collapse(2) independent
    do j = JS, JE
    do i = IS, IE
       !$acc loop vector
       do k = KS, KE
          PM(1,k,i,j) = - ( RCDZ(k) * RCAREAZ_XY(i,j) ) * GSQRT(k,i,j,I_XYZ) &
                        * ( PTY(k,i,j  ) * ( MAPF(i,j  ,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,j  ,1,I_XV) ) * RFDY(j  ) &
                          + PTY(k,i,j-1) * ( MAPF(i,j-1,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,j-1,1,I_XV) ) * RFDY(j-1) ) &
                        - DIAG0(k,i,j)
       enddo
       if ( .not. TwoD ) then
          !$acc loop vector
          do k = KS, KE
             PM(1,k,i,j) = PM(1,k,i,j) &
                         - ( RCDZ(k) * RCAREAZ_XY(i,j) ) * GSQRT(k,i,j,I_XYZ) &
                         * ( PTX(k,i  ,j) * ( MAPF(i  ,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(i  ,j,2,I_UY) ) * RFDX(i  ) &
                           + PTX(k,i-1,j) * ( MAPF(i-1,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(i-1,j,2,I_UY) ) * RFDX(i-1) )
          enddo
       end if
       ! coupling through the face k (between the levels k and k+1)
       !$acc loop seq
       do k = KS, KE-1
          cw = AREAZJ_XY(i,j) * RVOL_XYW(k,i,j)
          a  = AREAZJ_XY(i,j) * PTZ(k,i,j)
          PM(3,k  ,i,j) =   ( RCDZ(k  ) * RCAREAZ_XY(i,j) ) * a * ( cw + 0.5_RP * GRAV * RHOH(k+1,i,j) )
          PM(1,k  ,i,j) = PM(1,k,i,j) &
                        - ( RCDZ(k  ) * RCAREAZ_XY(i,j) ) * a * ( cw - 0.5_RP * GRAV * RHOH(k  ,i,j) )
          PM(2,k+1,i,j) =   ( RCDZ(k+1) * RCAREAZ_XY(i,j) ) * a * ( cw - 0.5_RP * GRAV * RHOH(k  ,i,j) )
          PM(1,k+1,i,j) = PM(1,k+1,i,j) &
                        - ( RCDZ(k+1) * RCAREAZ_XY(i,j) ) * a * ( cw + 0.5_RP * GRAV * RHOH(k+1,i,j) )
       enddo
       PM(2,KS,i,j) = 0.0_RP
       PM(3,KE,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    ! remove the term of the coupling through a prescribed lateral boundary face, which the operator does not have
    ! (separate loops, so that the diagonal of the other cells is computed as without lateral boundaries)
    if ( ifs == IS ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          PM(1,k,IS,j) = PM(1,k,IS,j) &
                       + ( RCDZ(k) * RCAREAZ_XY(IS,j) ) * GSQRT(k,IS,j,I_XYZ) &
                       * PTX(k,IS-1,j) * ( MAPF(IS-1,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(IS-1,j,2,I_UY) ) * RFDX(IS-1)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( ife == IE-1 ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          PM(1,k,IE,j) = PM(1,k,IE,j) &
                       + ( RCDZ(k) * RCAREAZ_XY(IE,j) ) * GSQRT(k,IE,j,I_XYZ) &
                       * PTX(k,IE,j) * ( MAPF(IE,j,1,I_UY) * CAREAX_ZY(k,j) * RMAPF(IE,j,2,I_UY) ) * RFDX(IE)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfs == JS ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          PM(1,k,i,JS) = PM(1,k,i,JS) &
                       + ( RCDZ(k) * RCAREAZ_XY(i,JS) ) * GSQRT(k,i,JS,I_XYZ) &
                       * PTY(k,i,JS-1) * ( MAPF(i,JS-1,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,JS-1,1,I_XV) ) * RFDY(JS-1)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( jfe == JE-1 ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          PM(1,k,i,JE) = PM(1,k,i,JE) &
                       + ( RCDZ(k) * RCAREAZ_XY(i,JE) ) * GSQRT(k,i,JE,I_XYZ) &
                       * PTY(k,i,JE) * ( MAPF(i,JE,2,I_XV) * CAREAY_ZX(k,i) * RMAPF(i,JE,1,I_XV) ) * RFDY(JE)
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data
    return
  end subroutine make_precond

  !> LU factorization of the preconditioner PM, the vertical tridiagonal part of the local operator
  !> (PM(2): k-1, PM(1): k, PM(3): k+1) in each column, for the Thomas algorithm in precond_apply
  subroutine precond_factor( &
       pc, prw, &
       PM       )
    implicit none
    real(RP), intent(out) :: pc (KA,IA,JA) ! upper factor
    real(RP), intent(out) :: prw(KA,IA,JA) ! reciprocal of the pivot
    real(RP), intent(in)  :: PM(3,KA,IA,JA)

    integer :: k, i, j

    !$acc data copy(pc,prw) copyin(PM)

    !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop gang collapse(2) independent
    do j = JS, JE
    do i = IS, IE
       prw(KS,i,j) = 1.0_RP / PM(1,KS,i,j)
       pc (KS,i,j) = PM(3,KS,i,j) * prw(KS,i,j)
       !$acc loop seq
       do k = KS+1, KE-1
          prw(k,i,j) = 1.0_RP / ( PM(1,k,i,j) - PM(2,k,i,j) * pc(k-1,i,j) )
          pc (k,i,j) = PM(3,k,i,j) * prw(k,i,j)
       enddo
       prw(KE,i,j) = 1.0_RP / ( PM(1,KE,i,j) - PM(2,KE,i,j) * pc(KE-1,i,j) )
       pc (KE,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    !$acc end data
    return
  end subroutine precond_factor

  !> y = P^-1 x in the interior, with the factors of precond_factor (column-local; no halo is used)
  subroutine precond_apply( &
       y,                &
       x, PM, pc, prw    )
    implicit none
    real(RP), intent(inout) :: y(KA,IA,JA) ! the halo is not changed
    real(RP), intent(in)    :: x(KA,IA,JA)
    real(RP), intent(in)    :: PM(3,KA,IA,JA)
    real(RP), intent(in)    :: pc (KA,IA,JA)
    real(RP), intent(in)    :: prw(KA,IA,JA)

    integer :: k, i, j

    !$acc data copy(y) copyin(x,PM,pc,prw)

    !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop gang collapse(2) independent
    do j = JS, JE
    do i = IS, IE
       y(KS,i,j) = x(KS,i,j) * prw(KS,i,j)
       !$acc loop seq
       do k = KS+1, KE
          y(k,i,j) = ( x(k,i,j) - PM(2,k,i,j) * y(k-1,i,j) ) * prw(k,i,j)
       enddo
       !$acc loop seq
       do k = KE-1, KS, -1
          y(k,i,j) = y(k,i,j) - pc(k,i,j) * y(k+1,i,j)
       enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data
    return
  end subroutine precond_apply

  !-----------------------------------------------------------------------------
  !> The check of the preconditioner (requested by the unit tests only; ATMOS_DYN_Tstep_short_fvm_hivi_test_precond):
  !> PM (make_precond) is the operator without the metric terms (mul_matrix with metric = .false.), its vertical
  !> tridiagonal part plus the horizontal diagonal. The operator is applied to probe vectors that are 1 on the cells
  !> with mod(i,2) = a, mod(j,2) = b (the global indices; b only in 2-D) and mod(k,3) = c, and 0 elsewhere (the halo
  !> by the exchange): at a probed cell V(k) = PM(1,k), V(k-1) = PM(3,k-1) and V(k+1) = PM(2,k+1). A probed cell whose
  !> horizontal neighbour is probed too (an odd periodic size) is skipped. The largest difference, in units of
  !> u = spacing(1.0_RP) times |PM(1)| + |PM(2)| + |PM(3)| of the row, and the number of the probed cells are
  !> accumulated in PRECOND_err and PRECOND_nprobe (reduced over the processes).
  !> LX, LY, LZ are overwritten (the first application of the operator in the solver sets them again); FM is not
  !> changed (no metric terms).
  subroutine check_precond( &
       PM,                                 &
       LX, LY, LZ, FM,                     &
       RHOH, DIAG0, PTX, PTY, PTZ,         &
       GSQRT, J13G, J23G, MAPF,            &
       RCDZ, RFDX, RFDY,                   &
       AREAZJ_XY, RVOL_XYW, RCAREAZ_XY,    &
       CAREAX_ZY, CAREAY_ZX, CAREAZ_XY,    &
       C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
       ifs, ife, jfs, jfe, TwoD            )
    use scale_prc, only: &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_2Drank
    use scale_comm_cartesC, only: &
       COMM_world, &
       COMM_vars8, &
       COMM_wait
    implicit none
    real(RP), intent(in)    :: PM(3,KA,IA,JA)
    real(RP), intent(inout) :: LX(KA,IA,JA)
    real(RP), intent(inout) :: LY(KA,IA,JA)
    real(RP), intent(inout) :: LZ(KA,IA,JA)
    real(RP), intent(inout) :: FM(KA,IA,JA)
    real(RP), intent(in)    :: RHOH(KA,IA,JA)
    real(RP), intent(in)    :: DIAG0(KA,IA,JA)
    real(RP), intent(in)    :: PTX(KA,IA,JA)
    real(RP), intent(in)    :: PTY(KA,IA,JA)
    real(RP), intent(in)    :: PTZ(KA,IA,JA)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J13G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: MAPF (IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: RCAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: CAREAX_ZY(KA,JA)
    real(RP), intent(in)    :: CAREAY_ZX(KA,IA)
    real(RP), intent(in)    :: CAREAZ_XY(IA,JA)
    real(RP), intent(in)    :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    integer,  intent(in)    :: ifs, ife, jfs, jfe
    logical,  intent(in)    :: TwoD

    real(RP) :: Xp(KA,IA,JA) ! the probe vector
    real(RP) :: V (KA,IA,JA) ! the operator applied to it
    real(DP) :: emax, e, sc
    real(DP) :: buf(2), gbuf(2)
    integer  :: np
    integer  :: ioff, joff
    integer  :: a, b, c, na
    logical  :: skip
    integer  :: k, i, j
    integer  :: ierr

    ioff = PRC_2Drank(PRC_myrank,1) * IMAX - IS + 1
    joff = PRC_2Drank(PRC_myrank,2) * JMAX - JS + 1
    na = 2
    if ( TwoD ) na = 1
    emax = 0.0_DP
    np = 0

    !$acc data create(Xp,V)

    do c = 0, 2
    do b = 0, 1
    do a = 0, na-1

       !$acc kernels
       Xp(:,:,:) = 0.0_RP
       !$acc end kernels
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( ( TwoD .or. mod(i+ioff,2) == a ) .and. mod(j+joff,2) == b .and. mod(k,3) == c ) Xp(k,i,j) = 1.0_RP
       enddo
       enddo
       enddo
       !$acc end kernels
       call COMM_vars8( Xp, 1 )
       call COMM_wait ( Xp, 1, .false. )

       call mul_matrix( V, Xp, &
                        LX, LY, LZ, FM, &
                        RHOH, DIAG0, PTX, PTY, PTZ, GSQRT, J13G, J23G, MAPF, RCDZ, RFDX, RFDY, &
                        AREAZJ_XY, RVOL_XYW, RCAREAZ_XY, CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, &
                        C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, ifs, ife, jfs, jfe, .false., TwoD )

       !$acc kernels
       !$acc loop collapse(3) private(skip,e,sc) reduction(max:emax) reduction(+:np)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( Xp(k,i,j) == 1.0_RP ) then
             skip = Xp(k,i,j+1) == 1.0_RP .or. Xp(k,i,j-1) == 1.0_RP
             if ( .not. TwoD ) skip = skip .or. Xp(k,i+1,j) == 1.0_RP .or. Xp(k,i-1,j) == 1.0_RP
             if ( .not. skip ) then
                np = np + 1
                sc = abs( real(PM(1,k,i,j),DP) ) + abs( real(PM(2,k,i,j),DP) ) + abs( real(PM(3,k,i,j),DP) )
                e = abs( real(V(k,i,j),DP) - real(PM(1,k,i,j),DP) ) / ( real(spacing(1.0_RP),DP) * sc )
                if ( .not. ( e <= huge(1.0_DP) ) ) e = huge(1.0_DP) ! a NaN through max() may be lost
                emax = max( emax, e )
                if ( k > KS ) then
                   sc = abs( real(PM(1,k-1,i,j),DP) ) + abs( real(PM(2,k-1,i,j),DP) ) + abs( real(PM(3,k-1,i,j),DP) )
                   e = abs( real(V(k-1,i,j),DP) - real(PM(3,k-1,i,j),DP) ) / ( real(spacing(1.0_RP),DP) * sc )
                   if ( .not. ( e <= huge(1.0_DP) ) ) e = huge(1.0_DP) ! a NaN through max() may be lost
                   emax = max( emax, e )
                end if
                if ( k < KE ) then
                   sc = abs( real(PM(1,k+1,i,j),DP) ) + abs( real(PM(2,k+1,i,j),DP) ) + abs( real(PM(3,k+1,i,j),DP) )
                   e = abs( real(V(k+1,i,j),DP) - real(PM(2,k+1,i,j),DP) ) / ( real(spacing(1.0_RP),DP) * sc )
                   if ( .not. ( e <= huge(1.0_DP) ) ) e = huge(1.0_DP) ! a NaN through max() may be lost
                   emax = max( emax, e )
                end if
             end if
          end if
       enddo
       enddo
       enddo
       !$acc end kernels

    enddo
    enddo
    enddo

    !$acc end data

    ! a NaN must not pass: it is counted as huge (each e above, and here)
    if ( .not. ( emax <= huge(1.0_DP) ) ) emax = huge(1.0_DP)
    buf(1) = emax
    call MPI_AllReduce( buf, gbuf, 1, MPI_DOUBLE_PRECISION, MPI_MAX, COMM_world, ierr )
    emax = gbuf(1)
    buf(1) = real( np, DP )
    call MPI_AllReduce( buf, gbuf, 1, MPI_DOUBLE_PRECISION, MPI_SUM, COMM_world, ierr )
    np = nint( gbuf(1) )

    PRECOND_err    = max( PRECOND_err, emax )
    PRECOND_nprobe = PRECOND_nprobe + np
    LOG_INFO("check_precond",*) 'the preconditioner against the operator without the metric terms: ', &
                                'max |error| / ( u * scale ) = ', emax, ', cells checked = ', np

    return
  end subroutine check_precond

#else
  subroutine solve_multigrid
  end subroutine solve_multigrid
#endif

#ifdef DEBUG
  !> check of the pressure at the implicit level against the updated Theta with the residual of the linear solver:
  !>   ( DPRES_N - DPRES ) - RT2P * ( dti / dtrk ) * ( RHOT_RK - RHOT0 ) = RT2P * dti**2 * res / RV0
  !> (RV0 = RCDZ RCAREAZ_XY; DPRES: the pressure of the base state), which holds exactly because M is the Schur
  !> complement of the update (see ATMOS_DYN_Tstep_short_fvm_hivi); the difference must be at the round-off level
  subroutine check_pres( &
       DPRES_N, DPRES,   &
       RHOT_RK, RHOT0,   &
       RT2P, res, PM,    &
       RCDZ, RCAREAZ_XY, &
       dtrk, dti         )
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_world
    real(RP), intent(in) :: DPRES_N(KA,IA,JA)
    real(RP), intent(in) :: DPRES(KA,IA,JA)
    real(RP), intent(in) :: RHOT_RK(KA,IA,JA)
    real(RP), intent(in) :: RHOT0(KA,IA,JA)
    real(RP), intent(in) :: RT2P(KA,IA,JA)
    real(RP), intent(in) :: res(KA,IA,JA)
    real(RP), intent(in) :: PM(3,KA,IA,JA)
    real(RP), intent(in) :: RCDZ(KA)
    real(RP), intent(in) :: RCAREAZ_XY(IA,JA)
    real(RP), intent(in) :: dtrk
    real(RP), intent(in) :: dti

    real(RP) :: diff, scl, gscl, bound, rv0
    real(RP) :: ratio
    real(RP) :: lmax, gmax
    integer  :: k, i, j
    integer  :: ierror

    !$acc update host(RCAREAZ_XY)

    ! scale of the round-off error: the pressure from Theta (the change of Theta times dti / dtrk if it is above 1)
    ! and the largest term of the operator, pointwise, but not below 1E-3 of its global maximum
    ratio = dti / dtrk
    lmax = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       rv0 = RCDZ(k) * RCAREAZ_XY(i,j)
       scl = RT2P(k,i,j) * abs( RHOT0(k,i,j) ) * max( 1.0_RP, ratio ) &
           + RT2P(k,i,j) * dti**2 * abs( PM(1,k,i,j) * DPRES_N(k,i,j) ) / rv0
       lmax = max( lmax, scl )
    enddo
    enddo
    enddo
    call MPI_AllReduce(lmax, gscl, 1, mtype, MPI_MAX, COMM_world, ierror)

    lmax = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       rv0 = RCDZ(k) * RCAREAZ_XY(i,j)
       diff = ( DPRES_N(k,i,j) - DPRES(k,i,j) ) - RT2P(k,i,j) * ratio * ( RHOT_RK(k,i,j) - RHOT0(k,i,j) ) &
            - RT2P(k,i,j) * dti**2 * res(k,i,j) / rv0
       scl = RT2P(k,i,j) * abs( RHOT0(k,i,j) ) * max( 1.0_RP, ratio ) &
           + RT2P(k,i,j) * dti**2 * abs( PM(1,k,i,j) * DPRES_N(k,i,j) ) / rv0
       scl = max( scl, 1.E-3_RP * gscl ) * spacing(1.0_RP)
       bound = CHECK_ROUND * scl
       if ( .not. ( abs(diff) <= bound ) ) then
          LOG_ERROR("check_pres",*) "error is too large: ", k,i,j, diff, bound, &
               DPRES_N(k,i,j), DPRES(k,i,j), RHOT_RK(k,i,j), RHOT0(k,i,j), res(k,i,j)
          call PRC_abort
       endif
       lmax = max( lmax, abs(diff) / scl )
    enddo
    enddo
    enddo
    call MPI_AllReduce(lmax, gmax, 1, mtype, MPI_MAX, COMM_world, ierror)
    LOG_INFO("check_pres",*) "max |error| / ( u * scale ): ", gmax, ", limit: ", CHECK_ROUND

    return
  end subroutine check_pres

  !> check of the Z update: the equation of Z with the pressure and the density at the implicit level of the operator
  !>   ( MOMZ_RK - MOMZ0 ) / dtrk = Sw - azj * ( azj * RVOL_XYW(k) * ( DPRES_N(k+1) - DPRES_N(k) )
  !>                                             + 0.5 GRAV ( rhoc(k+1) + rhoc(k) ) ),        azj = J33G AREAZ_XY
  !>   rhoc = DDENS + ( DPRES_N - DPRES_S ) * RHOH + dtb * ( ( Sr - St / POTT ) * RVOL_XYZ + Ath[ X, Y, Z ] )
  !> (DDENS and DPRES_S of the stage, dtb = dt / 2 - dti; Ath evaluated with the momentum at the stage, and with the
  !> prescribed mass flux at a lateral boundary face; see ATMOS_DYN_Tstep_short_fvm_hivi), with Ath recomputed here;
  !> the difference must be at the round-off level
  subroutine check_momz( &
       MOMZ_RK, MOMZ0, Sw,              &
       DPRES_N, DPRES_S,                &
       DDENS, DENS, REF_dens,           &
       Sr, St, RHOH, POTT,              &
       MOMX, MOMY, MOMZ, PTX, PTY, PTZ, &
       mflx_hi, ifs, ife, jfs, jfe,     &
       RVOL_XYZ, RVOL_XYW, AREAZJ_XY,   &
       CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
       dtrk, dtb, metric, TwoD          )
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_world
    use scale_const, only: &
       GRAV => CONST_GRAV
    real(RP), intent(in) :: MOMZ_RK(KA,IA,JA)
    real(RP), intent(in) :: MOMZ0(KA,IA,JA)
    real(RP), intent(in) :: Sw(KA,IA,JA)
    real(RP), intent(in) :: DPRES_N(KA,IA,JA)
    real(RP), intent(in) :: DPRES_S(KA,IA,JA)  ! the pressure of the stage
    real(RP), intent(in) :: DDENS(KA,IA,JA)    ! the density deviation of the stage
    real(RP), intent(in) :: DENS(KA,IA,JA)     ! D of the stage
    real(RP), intent(in) :: REF_dens(KA,IA,JA) ! VOL_XYZ REF_dens
    real(RP), intent(in) :: Sr(KA,IA,JA)
    real(RP), intent(in) :: St(KA,IA,JA)
    real(RP), intent(in) :: RHOH(KA,IA,JA)
    real(RP), intent(in) :: POTT(KA,IA,JA)
    real(RP), intent(in) :: MOMX(KA,IA,JA)
    real(RP), intent(in) :: MOMY(KA,IA,JA)
    real(RP), intent(in) :: MOMZ(KA,IA,JA)
    real(RP), intent(in) :: PTX(KA,IA,JA)
    real(RP), intent(in) :: PTY(KA,IA,JA)
    real(RP), intent(in) :: PTZ(KA,IA,JA)
    real(RP), intent(in) :: mflx_hi(KA,IA,JA,3)  ! the prescribed mass flux at the lateral boundary faces
    integer,  intent(in) :: ifs, ife, jfs, jfe   ! range of the implicit faces
    real(RP), intent(in) :: RVOL_XYZ(KA,IA,JA)
    real(RP), intent(in) :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in) :: AREAZJ_XY(IA,JA)
    real(RP), intent(in) :: CAREAZ_XY(IA,JA)
    real(RP), intent(in) :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in) :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in) :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in) :: C23B_XVW(KA,IA,JA)
    real(RP), intent(in) :: dtrk
    real(RP), intent(in) :: dtb  ! shift of the predictor of the density in the buoyancy from the stage
    logical,  intent(in) :: metric
    logical,  intent(in) :: TwoD

    real(RP) :: FMs(KA,IA,JA), A0(KA,IA,JA)
    real(RP) :: rhoc(KA)
    real(RP) :: diff, scl(KA), gscl, bound, azj
    real(RP) :: lmax, gmax
    integer  :: k, i, j
    integer  :: ierror

    ! Ath with the momentum at the stage (on the device with OpenACC; the arguments are present there)
    !$acc data create(FMs, A0)
    call hivi_fm( FMs, MOMX, MOMY, CAREAZ_XY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, metric, TwoD )
    call hivi_ath( A0, MOMX, MOMY, MOMZ, FMs, POTT, PTX, PTY, PTZ, RVOL_XYZ, TwoD )
    call hivi_ath_bnd( A0, mflx_hi, MOMX, MOMY, POTT, PTX, PTY, RVOL_XYZ, ifs, ife, jfs, jfe )
    !$acc update host(A0)
    !$acc end data
    !$acc update host(RVOL_XYZ,RVOL_XYW,AREAZJ_XY)

    ! scale of the round-off error: the sum of the magnitudes of the terms,
    ! pointwise, but not below 1E-3 of its global maximum
    lmax = 0.0_RP
    do j = JS, JE
    do i = IS, IE
       call scale_w( scl, i, j )
       do k = KS, KE-1
          lmax = max( lmax, scl(k) )
       enddo
    enddo
    enddo
    call MPI_AllReduce(lmax, gscl, 1, mtype, MPI_MAX, COMM_world, ierror)

    lmax = 0.0_RP
    do j = JS, JE
    do i = IS, IE
       azj = AREAZJ_XY(i,j)
       do k = KS, KE
          rhoc(k) = DDENS(k,i,j) + ( DPRES_N(k,i,j) - DPRES_S(k,i,j) ) * RHOH(k,i,j) &
                  + dtb * ( ( Sr(k,i,j) - St(k,i,j) / POTT(k,i,j) ) * RVOL_XYZ(k,i,j) + A0(k,i,j) )
       enddo
       call scale_w( scl, i, j )
       do k = KS, KE-1
          diff = ( MOMZ_RK(k,i,j) - MOMZ0(k,i,j) ) / dtrk - Sw(k,i,j) &
               + azj * ( azj * RVOL_XYW(k,i,j) * ( DPRES_N(k+1,i,j) - DPRES_N(k,i,j) ) &
                       + 0.5_RP * GRAV * ( rhoc(k+1) + rhoc(k) ) )
          scl(k) = max( scl(k), 1.E-3_RP * gscl ) * spacing(1.0_RP)
          bound = CHECK_ROUND * scl(k)
          if ( .not. ( abs(diff) <= bound ) ) then
             LOG_ERROR("check_momz",*) "error is too large: ", k,i,j, diff, bound, &
                  MOMZ_RK(k,i,j), MOMZ0(k,i,j), Sw(k,i,j), DPRES_N(k:k+1,i,j), rhoc(k:k+1)
             call PRC_abort
          endif
          lmax = max( lmax, abs(diff) / scl(k) )
       enddo
    enddo
    enddo
    call MPI_AllReduce(lmax, gmax, 1, mtype, MPI_MAX, COMM_world, ierror)
    LOG_INFO("check_momz",*) "max |error| / ( u * scale ): ", gmax, ", limit: ", CHECK_ROUND

    return
  contains
    subroutine scale_w( sc, i, j )
      real(RP), intent(out) :: sc(KA)
      integer,  intent(in)  :: i, j
      real(RP) :: sd(KA) ! scale of the density
      real(RP) :: az
      integer  :: k
      az = AREAZJ_XY(i,j)
      do k = KS, KE
         ! (DDENS is the difference of D and REF_dens, per volume)
         sd(k) = ( abs( DENS(k,i,j) ) + abs( REF_dens(k,i,j) ) ) * RVOL_XYZ(k,i,j) &
               + ( abs( DPRES_N(k,i,j) ) + abs( DPRES_S(k,i,j) ) ) * RHOH(k,i,j) &
               + abs( dtb ) * ( ( abs( Sr(k,i,j) ) + abs( St(k,i,j) ) / POTT(k,i,j) ) * RVOL_XYZ(k,i,j) &
                              + abs( A0(k,i,j) ) )
      enddo
      do k = KS, KE-1
         sc(k) = ( abs( MOMZ_RK(k,i,j) ) + abs( MOMZ0(k,i,j) ) ) / dtrk + abs( Sw(k,i,j) ) &
               + az * ( az * RVOL_XYW(k,i,j) * ( abs( DPRES_N(k+1,i,j) ) + abs( DPRES_N(k,i,j) ) ) &
                      + 0.5_RP * GRAV * ( sd(k+1) + sd(k) ) )
      enddo
    end subroutine scale_w
  end subroutine check_momz
#endif

end module scale_atmos_dyn_tstep_short_fvm_hivi
