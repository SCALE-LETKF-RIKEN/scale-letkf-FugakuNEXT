!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics
!!
!! @par Description
!!          Dynamical step driver
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module mod_atmos_dyn_driver
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
  use scale_tracer
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_driver_setup
  public :: ATMOS_DYN_driver_check_short_step
  public :: ATMOS_DYN_driver_finalize
  public :: ATMOS_DYN_driver

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  character(len=H_SHORT), public :: ATMOS_DYN_TSTEP_LARGE_TYPE     = 'FVM-HEVE'
  character(len=H_SHORT), public :: ATMOS_DYN_TSTEP_TRACER_TYPE    = 'FVM-HEVE'

  ! the defaults of ATMOS_DYN_TINTEG_LARGE_TYPE, ATMOS_DYN_TINTEG_SHORT_TYPE and ATMOS_DYN_divdmp_coef are 'RK3WS2002',
  ! 'EULER' and 0.05 with FVM-HEVI-SplitExplicit, and that of ATMOS_DYN_TINTEG_TRACER_TYPE is 'EULER' with its
  ! large step RK3WS2002 (set in ATMOS_DYN_driver_setup)
  character(len=H_SHORT), public :: ATMOS_DYN_TINTEG_LARGE_TYPE    = 'EULER'        ! Type of time integration
                                                                   ! 'RK2'
                                                                   ! 'RK3WS2002'
  character(len=H_SHORT), public :: ATMOS_DYN_TINTEG_SHORT_TYPE    = 'RK4'
                                                                   ! 'RK3WS2002'
                                                                   ! 'RK3'
                                                                   ! 'RK7s6o' (only for FVM-HEVE)
  character(len=H_SHORT), public :: ATMOS_DYN_TINTEG_TRACER_TYPE   = 'RK3WS2002'
                                                                   ! 'EULER'

  character(len=H_SHORT), public :: ATMOS_DYN_FVM_FLUX_TYPE        = 'CD4'          ! Type of advective flux scheme (FVM)
  character(len=H_SHORT), public :: ATMOS_DYN_FVM_FLUX_TRACER_TYPE = 'UD3KOREN1993'
                                                                   ! 'CD2'
                                                                   ! 'UD3'
                                                                   ! 'CD4'
                                                                   ! 'UD5'
                                                                   ! 'CD6'

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer,  private, allocatable :: I_COMM_tp(:) !< IDs of the exchanges of the tendencies in ATMOS_DYN_driver (a group): RHOU_tp, RHOV_tp, MOMZ_tp, RHOT_tp, and RHOQ_tp

  ! Numerical filter
  integer,  private :: ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM
  real(RP), private :: ATMOS_DYN_NUMERICAL_DIFF_coef          ! nondimensional numerical diffusion
  real(RP), private :: ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER   ! nondimensional numerical diffusion for tracer
  real(RP), private :: ATMOS_DYN_NUMERICAL_DIFF_sfc_fact
  logical , private :: ATMOS_DYN_NUMERICAL_DIFF_use_refstate

  real(RP), private :: ATMOS_DYN_wdamp_tau                    ! maximum tau for Rayleigh damping of w [s]
  real(RP), private :: ATMOS_DYN_wdamp_height                 ! height       to start apply Rayleigh damping [m]
  integer,  private :: ATMOS_DYN_wdamp_layer                  ! layer number to start apply Rayleigh damping [num]

  ! Divergence damping
  real(RP), private :: ATMOS_DYN_divdmp_coef                  ! Divergence damping coef

  ! Flux-Corrected Transport limiter
  logical,  private :: ATMOS_DYN_FLAG_TRACER_SPLIT_TEND
  logical,  private :: ATMOS_DYN_FLAG_FCT_momentum
  logical,  private :: ATMOS_DYN_FLAG_FCT_T
  logical,  private :: ATMOS_DYN_FLAG_FCT_TRACER
  logical,  private :: ATMOS_DYN_FLAG_FCT_along_stream

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  ! nvfortran without OpenACC requires mpi to be read before mpi_f08 (scale_comm_cartesC) in a file: keep this procedure first (#4117)
  !> Warn about the acoustic stability of the configured short step at startup.
  subroutine ATMOS_DYN_driver_check_short_step
    use mpi, only: &
       MPI_DOUBLE_PRECISION, MPI_MAX
    use scale_prc, only: &
       PRC_IsMaster, PRC_masterrank, PRC_LOCAL_COMM_WORLD
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_time, only: &
       TIME_DTSEC_ATMOS_DYN
    use scale_atmos_grid_cartesC, only: &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_FZ => ATMOS_GRID_CARTESC_REAL_FZ
    use scale_atmos_grid_cartesC_metric, only: &
       MAPF => ATMOS_GRID_CARTESC_METRIC_MAPF
    use mod_atmos_admin, only: &
       ATMOS_DYN_TYPE
    use mod_atmos_vars, only: &
       CPtot, CVtot, Rtot, TEMP
    implicit none

    logical  :: explicit_x, explicit_z, split_explicit
    real(DP) :: interval_half, reciprocal_spacing_sq, sound_speed_sq
    real(DP) :: acoustic_rate_sq_l, acoustic_rate_sq, dt_limit
    integer  :: k, i, j, ierr
    !---------------------------------------------------------------------------

    select case ( ATMOS_DYN_TYPE )
    case ( 'FVM-HEVE', 'HEVE' )
       explicit_z = .true.
       split_explicit = .false.
    case ( 'FVM-HEVI', 'HEVI' )
       explicit_z = .false.
       split_explicit = .false.
    case ( 'FVM-HEVI-SplitExplicit', 'HEVI-SplitExplicit' )
       explicit_z = .false.
       split_explicit = .true.
    case default
       return
    end select
    explicit_x = .not. PRC_TwoD

    ! The largest angular frequency on a uniform staggered grid is
    ! 2*c*sqrt(sum(1/dx_dir**2)), so use half the imaginary-axis stability interval.
    select case ( ATMOS_DYN_TINTEG_SHORT_TYPE )
    case ( 'RK4' )
       interval_half = sqrt( 2.0_DP )
    case ( 'RK3', 'RK3WS2002' )
       interval_half = sqrt( 3.0_DP ) / 2.0_DP
    case ( 'RK7s6o', 'RK7s6oLawson1967' )
       ! Endpoint of the Lawson stability polynomial from the RK tableau.
       interval_half = 1.83427977873_DP / 2.0_DP
    case ( 'RK11s8o', 'RK11s8oCooperVerner1972' )
       ! Endpoint of the Cooper-Verner stability polynomial from the RK tableau.
       interval_half = 3.39616391286_DP / 2.0_DP
    case ( 'RK7s6oButcher1964' )
       interval_half = 0.0_DP
    case ( 'EULER' )
       if ( split_explicit ) then
          ! Forward-backward with divergence damping in one or two horizontal directions.
          interval_half = sqrt( 1.0_DP - merge( 4.0_DP, 2.0_DP, explicit_x ) * real(ATMOS_DYN_divdmp_coef,DP) )
       else
          interval_half = 0.0_DP
       end if
    case default
       return
    end select

    if ( interval_half == 0.0_DP ) then
       if ( PRC_IsMaster ) then
          LOG_WARN("ATMOS_DYN_driver_check_short_step",*) 'The short integrator ', trim(ATMOS_DYN_TINTEG_SHORT_TYPE), &
               ' with ', trim(ATMOS_DYN_TYPE), ' has no positive stability interval for undamped acoustic waves.'
          LOG_WARN_CONT(*) 'TIME_DT_ATMOS_DYN = ', TIME_DTSEC_ATMOS_DYN, ' s. Use an integrator with a positive acoustic stability interval.'
       end if
       return
    end if

    acoustic_rate_sq_l = 0.0_DP
    !$omp parallel do private(k,i,j,reciprocal_spacing_sq,sound_speed_sq) OMP_SCHEDULE_ collapse(2) reduction(max:acoustic_rate_sq_l)
    !$acc parallel loop collapse(3) private(reciprocal_spacing_sq,sound_speed_sq) reduction(max:acoustic_rate_sq_l) &
    !$acc    present(MAPF,RCDX,RCDY,REAL_FZ,CPtot,CVtot,Rtot,TEMP) firstprivate(explicit_x,explicit_z)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       reciprocal_spacing_sq = ( real(MAPF(i,j,2,I_XY),DP) * real(RCDY(j),DP) )**2
       if ( explicit_x ) reciprocal_spacing_sq = reciprocal_spacing_sq + ( real(MAPF(i,j,1,I_XY),DP) * real(RCDX(i),DP) )**2
       if ( explicit_z ) reciprocal_spacing_sq = reciprocal_spacing_sq + &
            1.0_DP / ( real(REAL_FZ(k,i,j),DP) - real(REAL_FZ(k-1,i,j),DP) )**2
       sound_speed_sq = real(CPtot(k,i,j),DP) / real(CVtot(k,i,j),DP) * real(Rtot(k,i,j),DP) * real(TEMP(k,i,j),DP)
       acoustic_rate_sq_l = max( acoustic_rate_sq_l, sound_speed_sq * reciprocal_spacing_sq )
    end do
    end do
    end do

    call MPI_Reduce( acoustic_rate_sq_l, acoustic_rate_sq, 1, MPI_DOUBLE_PRECISION, MPI_MAX, &
                     PRC_masterrank, PRC_LOCAL_COMM_WORLD, ierr )
    if ( PRC_IsMaster ) then
       dt_limit = interval_half / sqrt( acoustic_rate_sq )
       if ( TIME_DTSEC_ATMOS_DYN > dt_limit ) then
          LOG_WARN("ATMOS_DYN_driver_check_short_step",*) 'TIME_DT_ATMOS_DYN = ', TIME_DTSEC_ATMOS_DYN, &
               ' s exceeds the estimated acoustic stability limit of ', dt_limit, ' s for ', &
               trim(ATMOS_DYN_TINTEG_SHORT_TYPE), ' with ', trim(ATMOS_DYN_TYPE), '.'
          LOG_WARN_CONT(*) 'Shorten TIME_DT_ATMOS_DYN, or increase TIME_NSTEP_ATMOS_DYN if using the substep count.'
       end if
    end if

    return
  end subroutine ATMOS_DYN_driver_check_short_step

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_driver_setup
    use scale_prc, only: &
       PRC_abort, &
       PRC_IsMaster
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8_unbound_init, &
       COMM_get_pc_info,        &
       COMM_get_vsize_max,      &
       COMM_PC_GROUP_CHECK
    use scale_atmos_grid_cartesC, only: &
       DOMAIN_CENTER_Y => ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y, &
       CY  => ATMOS_GRID_CARTESC_CY,  &
       CZ  => ATMOS_GRID_CARTESC_CZ,  &
       FZ  => ATMOS_GRID_CARTESC_FZ,  &
       CDZ => ATMOS_GRID_CARTESC_CDZ, &
       CDX => ATMOS_GRID_CARTESC_CDX, &
       CDY => ATMOS_GRID_CARTESC_CDY, &
       FDZ => ATMOS_GRID_CARTESC_FDZ, &
       FDX => ATMOS_GRID_CARTESC_FDX, &
       FDY => ATMOS_GRID_CARTESC_FDY, &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_LAT => ATMOS_GRID_CARTESC_REAL_LAT
    use scale_atmos_grid_cartesC_metric, only: &
       MAPF  => ATMOS_GRID_CARTESC_METRIC_MAPF, &
       GSQRT => ATMOS_GRID_CARTESC_METRIC_GSQRT, &
       ATMOS_GRID_CARTESC_METRIC_J33G, &
       ATMOS_GRID_CARTESC_METRIC_J13G, &
       ATMOS_GRID_CARTESC_METRIC_J23G
    use mod_atmos_bnd_driver, only: &
       ATMOS_BOUNDARY_REF_VELX,    &
       ATMOS_BOUNDARY_REF_VELY,    &
       ATMOS_BOUNDARY_REF_POTT,    &
       ATMOS_BOUNDARY_REF_QV,      &
       BND_IQ
    use scale_atmos_hydrometeor, only: &
       I_QV
    use scale_spnudge, only: &
       SPNUDGE_uv, &
       SPNUDGE_pt, &
       SPNUDGE_qv
    use scale_coriolis, only: &
       CORIOLIS_f
    use scale_time, only: &
       TIME_DTSEC,           &
       TIME_DTSEC_ATMOS_DYN
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,   &
       ATMOS_DYN_TYPE
    use mod_atmos_vars, only: &
       DENS, &
       MOMZ, &
       MOMX, &
       MOMY, &
       RHOT, &
       QTRC
    use mod_atmos_dyn_vars, only: &
       PROG
    use scale_atmos_dyn, only: &
       ATMOS_DYN_setup
    use scale_atmos_dyn_tstep_short, only: &
       SplitExplicit_flag
    use scale_atmos_dyn_tstep_short_fvm_hevi, only: &
       HEVI_CENTERED => ATMOS_DYN_Tstep_short_fvm_hevi_centered
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_fvm_numfilter_eigmax_z,  &
       ATMOS_DYN_fvm_numfilter_stab_ratio
    implicit none

    namelist / PARAM_ATMOS_DYN / &
       ATMOS_DYN_TSTEP_LARGE_TYPE,             &
       ATMOS_DYN_TSTEP_TRACER_TYPE,            &
       ATMOS_DYN_TINTEG_SHORT_TYPE,            &
       ATMOS_DYN_TINTEG_TRACER_TYPE,           &
       ATMOS_DYN_TINTEG_LARGE_TYPE,            &
       ATMOS_DYN_FVM_FLUX_TYPE,                &
       ATMOS_DYN_FVM_FLUX_TRACER_TYPE,         &
       ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM, &
       ATMOS_DYN_NUMERICAL_DIFF_COEF,          &
       ATMOS_DYN_NUMERICAL_DIFF_COEF_TRACER,   &
       ATMOS_DYN_NUMERICAL_DIFF_sfc_fact,      &
       ATMOS_DYN_NUMERICAL_DIFF_use_refstate,  &
       ATMOS_DYN_wdamp_tau,                    &
       ATMOS_DYN_wdamp_height,                 &
       ATMOS_DYN_wdamp_layer,                  &
       ATMOS_DYN_divdmp_coef,                  &
       ATMOS_DYN_FLAG_TRACER_SPLIT_TEND,       &
       ATMOS_DYN_FLAG_FCT_momentum,            &
       ATMOS_DYN_FLAG_FCT_T,                   &
       ATMOS_DYN_FLAG_FCT_TRACER,              &
       ATMOS_DYN_FLAG_FCT_along_stream

    real(RP) :: DT
    real(RP) :: dmp_limit
    real(RP) :: nd_eig_c, nd_eig_w   ! the largest eigenvalues of the vertical numerical filter per unit coefficient
    real(RP) :: nd_ratio, nd_ratio_q ! the measures of the stability of the numerical filter
    real(RP) :: nd_fs                ! the response of 1 - S to the two-grid mode (S: the smoothing without the reference state)
    logical  :: nd_tracer            ! the numerical filter of the tracers is applied (not with UD1)
    integer  :: nmem, nreq, state
    integer  :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_driver_setup",*) 'Setup'

    ! reset the namelist items initialized in the declaration (which implies SAVE),
    ! because this routine is called repeatedly in the bulk-job iterations
    ! (the integrators of FVM-HEVI-SplitExplicit have other defaults, set below)
    ATMOS_DYN_TSTEP_LARGE_TYPE     = 'FVM-HEVE'
    ATMOS_DYN_TSTEP_TRACER_TYPE    = 'FVM-HEVE'
    ATMOS_DYN_TINTEG_LARGE_TYPE    = 'EULER'
    ATMOS_DYN_TINTEG_SHORT_TYPE    = 'RK4'
    ATMOS_DYN_TINTEG_TRACER_TYPE   = 'RK3WS2002'
    ATMOS_DYN_FVM_FLUX_TYPE        = 'CD4'
    ATMOS_DYN_FVM_FLUX_TRACER_TYPE = 'UD3KOREN1993'

    if ( ATMOS_sw_dyn ) then

       if ( ATMOS_DYN_TYPE /= 'NONE' .and. KMAX < 2 ) then
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'KMAX must be >= 2 for the dynamics (ATMOS_DYN_TYPE /= NONE): ', KMAX
          call PRC_abort
       end if

       ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM = 2
       ATMOS_DYN_NUMERICAL_DIFF_coef          = 1.0E-4_RP
       ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER   = 0.0_RP
       ATMOS_DYN_NUMERICAL_DIFF_sfc_fact      = 1.0_RP
       ATMOS_DYN_NUMERICAL_DIFF_use_refstate  = .true.

       ATMOS_DYN_wdamp_tau    = -1.0_RP
       ATMOS_DYN_wdamp_height = -1.0_RP
       ATMOS_DYN_wdamp_layer  = -1

       ATMOS_DYN_divdmp_coef = 0.0_RP

       ATMOS_DYN_FLAG_TRACER_SPLIT_TEND = .false.
       ATMOS_DYN_FLAG_FCT_momentum      = .false.
       ATMOS_DYN_FLAG_FCT_T             = .false.
       ATMOS_DYN_FLAG_FCT_TRACER        = .false.
       ATMOS_DYN_FLAG_FCT_along_stream  = .true.

       ! defaults that depend on the dynamical core (issue #3986): FVM-HEVI-SplitExplicit has only the
       ! forward-backward short step (EULER), is unstable with the large EULER step and needs the divergence
       ! damping except in weak flow (see the users guide); the namelist overrides them
       if ( SplitExplicit_flag ) then
          ATMOS_DYN_TINTEG_LARGE_TYPE = 'RK3WS2002'
          ATMOS_DYN_TINTEG_SHORT_TYPE = 'EULER'
          ATMOS_DYN_divdmp_coef       = 0.05_RP
          ATMOS_DYN_TINTEG_TRACER_TYPE = '' ! not given: set after reading the namelist, as it depends on the large step
       end if

       !--- read namelist
       rewind(IO_FID_CONF)
       read(IO_FID_CONF,nml=PARAM_ATMOS_DYN,iostat=ierr)
       if( ierr < 0 ) then !--- missing
          LOG_INFO("ATMOS_DYN_driver_setup",*) 'Not found namelist. Default used.'
       elseif( ierr > 0 ) then !--- fatal error
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN. Check!'
          call PRC_abort
       endif
       ! the tracers are updated once per stage of the large step with the fluxes of the previous stage: with the large
       ! RK3WS2002 of FVM-HEVI-SplitExplicit, EULER already gives the three-stage RK3WS2002 of the tracers (issue #4420)
       if ( SplitExplicit_flag .and. ATMOS_DYN_TINTEG_TRACER_TYPE == '' ) then
          if ( ATMOS_DYN_TINTEG_LARGE_TYPE == 'RK3WS2002' ) then
             ATMOS_DYN_TINTEG_TRACER_TYPE = 'EULER'
          else
             ATMOS_DYN_TINTEG_TRACER_TYPE = 'RK3WS2002'
          end if
       end if
       LOG_NML(PARAM_ATMOS_DYN)

       DT = real(TIME_DTSEC_ATMOS_DYN,kind=RP)

       if ( ATMOS_DYN_wdamp_layer > KMAX ) then
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_wdamp_layer should not be larger than total number of vertical layer(KMAX). Check!'
          call PRC_abort
       elseif( ATMOS_DYN_wdamp_layer > 0 ) then
          ATMOS_DYN_wdamp_height = FZ(ATMOS_DYN_wdamp_layer+KS-1)
       endif

       if ( ATMOS_DYN_wdamp_tau < 0.0_RP ) then
          ATMOS_DYN_wdamp_tau = DT * 10.0_RP
       elseif ( ATMOS_DYN_wdamp_tau < DT ) then
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_wdamp_tau should be larger than TIME_DT_ATMOS_DYN. Check!'
          call PRC_abort
       end if

       if ( ATMOS_DYN_FLAG_FCT_momentum .or. ATMOS_DYN_FLAG_FCT_T ) then
          select case ( ATMOS_DYN_TYPE )
          case ( 'FVM-HEVE', 'HEVE', 'NONE' )
             ! FCT for momentum and rho*theta is implemented only in FVM-HEVE
          case default
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_FLAG_FCT_MOMENTUM and ATMOS_DYN_FLAG_FCT_T are supported only with ATMOS_DYN_TYPE = HEVE: ', trim(ATMOS_DYN_TYPE)
             call PRC_abort
          end select
       end if

       ! the integrators RK7s6o and RK11s8o call the short step with the time step 1 from the state at the
       ! beginning of the step: their stages are not time steps that the FCT of the dynamics can limit
       if ( ( ATMOS_DYN_FLAG_FCT_momentum .or. ATMOS_DYN_FLAG_FCT_T ) .and. ATMOS_DYN_TYPE /= 'NONE' ) then
          select case ( ATMOS_DYN_TINTEG_SHORT_TYPE )
          case ( 'RK7s6o', 'RK7s6oLawson1967', 'RK7s6oButcher1964', 'RK11s8o', 'RK11s8oCooperVerner1972' )
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_FLAG_FCT_MOMENTUM and ATMOS_DYN_FLAG_FCT_T are not supported', &
                  ' with ATMOS_DYN_TINTEG_SHORT_TYPE = ', trim(ATMOS_DYN_TINTEG_SHORT_TYPE), &
                  ' (the stages are not time steps that the FCT can limit)'
             call PRC_abort
          end select
       end if

       ! a negative coefficient amplifies the divergence in every FVM dynamical core
       if ( ATMOS_DYN_divdmp_coef < 0.0_RP .and. ATMOS_DYN_TYPE /= 'NONE' ) then
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_DIVDMP_COEF must not be negative: ', ATMOS_DYN_divdmp_coef
          call PRC_abort
       end if

       ! in FVM-HEVI-SplitExplicit, the slow terms of the large Euler step are frozen over the short steps,
       ! and the acoustic waves carried by the flow grow at every step
       if ( SplitExplicit_flag ) then
          if ( ATMOS_DYN_TINTEG_LARGE_TYPE == 'EULER' ) then
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_TINTEG_LARGE_TYPE = EULER is unstable with ATMOS_DYN_TYPE = ', trim(ATMOS_DYN_TYPE)
             LOG_ERROR_CONT(*) 'Use RK3WS2002, the default with this scheme. The time steps and ATMOS_DYN_DIVDMP_COEF must satisfy the conditions in the users guide.'
             call PRC_abort
          end if
          ! the divergence damping of the fast step amplifies the checkerboard modes for Cd >= 1/4 (1/2 in 2-D,
          ! PRC_TwoD: one cell in x), independent of the time steps (issue #3986); a domain of one cell in y gets
          ! the 3-D bound
          dmp_limit = merge( 0.5_RP, 0.25_RP, PRC_TwoD )
          if ( ATMOS_DYN_divdmp_coef >= dmp_limit ) then
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_DIVDMP_COEF must be smaller than ', dmp_limit, &
                  ' with ATMOS_DYN_TYPE = ', trim(ATMOS_DYN_TYPE), ': ', ATMOS_DYN_divdmp_coef
             LOG_ERROR_CONT(*) 'The divergence damping amplifies the checkerboard modes for larger values. Use 0.05 to 0.1 (see the users guide).'
             call PRC_abort
          end if
          if ( ATMOS_DYN_divdmp_coef == 0.0_RP ) then
             LOG_WARN("ATMOS_DYN_driver_setup",*) 'FVM-HEVI-SplitExplicit without the divergence damping (ATMOS_DYN_DIVDMP_COEF = 0) is stable only with weak flow. See the users guide.'
          end if
          LOG_INFO("ATMOS_DYN_driver_setup",*) 'Coefficient of the divergence damping (ATMOS_DYN_DIVDMP_COEF): ', ATMOS_DYN_divdmp_coef
       elseif ( PRC_IsMaster ) then
          select case ( ATMOS_DYN_TYPE )
          case ( 'FVM-HEVE', 'HEVE', 'FVM-HEVI', 'HEVI', 'FVM-HIVI', 'HIVI' )
             ! DDIV is fixed during the short step. On a uniform grid the damping alone
             ! multiplies the two-grid-scale divergence by about 1 - 4*d*Cd (d = 2 or 3).
             ! The stability of the coupled dynamics also depends on the time step.
             dmp_limit = merge( 0.25_RP, 1.0_RP / 6.0_RP, PRC_TwoD )
             if ( ATMOS_DYN_divdmp_coef >= dmp_limit ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_DIVDMP_COEF = ', ATMOS_DYN_divdmp_coef, &
                     ' reaches or exceeds the uniform-grid damping limit ', dmp_limit, &
                     ' with ATMOS_DYN_TYPE = ', trim(ATMOS_DYN_TYPE)
                LOG_WARN_CONT(*) 'The damping may amplify two-grid-scale divergence. See the users guide.'
             end if
          end select
       end if

       if ( ATMOS_sw_dyn ) then
          LOG_NEWLINE
          LOG_INFO("ATMOS_DYN_driver_setup",*) 'Scheme for Large time step  : ', trim(ATMOS_DYN_TINTEG_LARGE_TYPE)
          LOG_INFO("ATMOS_DYN_driver_setup",*) 'Scheme for Short time step  : ', trim(ATMOS_DYN_TINTEG_SHORT_TYPE)
          LOG_INFO("ATMOS_DYN_driver_setup",*) 'Scheme for Tracer advection : ', trim(ATMOS_DYN_TINTEG_TRACER_TYPE)

          if (  ATMOS_DYN_TYPE /= 'NONE' .and. ATMOS_DYN_TSTEP_LARGE_TYPE(1:3) .ne. ATMOS_DYN_TYPE(1:3) ) then
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_TSTEP_LARGE_TYPE is inconsistent with ATMOS_DYN_TYPE: ', trim(ATMOS_DYN_TSTEP_LARGE_TYPE), ', ', trim(ATMOS_DYN_TYPE)
             call PRC_abort
          end if

       endif

       call ATMOS_DYN_setup( ATMOS_DYN_TINTEG_SHORT_TYPE,        & ! [IN]
                             ATMOS_DYN_TINTEG_TRACER_TYPE,       & ! [IN]
                             ATMOS_DYN_TINTEG_LARGE_TYPE,        & ! [IN]
                             ATMOS_DYN_TSTEP_TRACER_TYPE,        & ! [IN]
                             ATMOS_DYN_TSTEP_LARGE_TYPE,         & ! [IN]
                             ATMOS_DYN_TYPE,                     & ! [IN] Note that ATMOS_DYN_TYPE corresponds to ATMOS_DYN_TSTEP_SHORT_TYPE.
                             ATMOS_DYN_FVM_FLUX_TYPE,            & ! [IN]
                             ATMOS_DYN_FVM_FLUX_TRACER_TYPE,     & ! [IN]
                             DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, & ! [IN]
                             PROG,                               & ! [IN]
                             CDZ, CDX, CDY, FDZ, FDX, FDY,       & ! [IN]
                             RCDX, RCDY, RFDX, RFDY,             & ! [IN]
                             CORIOLIS_f, MAPF, GSQRT,            & ! [IN]
                             ATMOS_DYN_wdamp_tau,                & ! [IN]
                             ATMOS_DYN_wdamp_height,             & ! [IN]
                             CZ, FZ,                             & ! [IN]
                             real(TIME_DTSEC,kind=RP),           & ! [IN]
                             DT,                                 & ! [IN]
                             none = ATMOS_DYN_TYPE=='NONE',      & ! [IN]
                             J33G = ATMOS_GRID_CARTESC_METRIC_J33G,              & ! [IN]
                             J13G = ATMOS_GRID_CARTESC_METRIC_J13G,              & ! [IN]
                             J23G = ATMOS_GRID_CARTESC_METRIC_J23G               ) ! [IN]

       ! the divergence damping makes the slow modes of FVM-HEVI with IMPLICIT_SCHEME = "CENTERED" grow in a flow
       ! (issue #4111); the scheme is known after ATMOS_DYN_setup
       if ( PRC_IsMaster ) then
          select case ( ATMOS_DYN_TYPE )
          case ( 'FVM-HEVI', 'HEVI' )
             if ( HEVI_CENTERED .and. ATMOS_DYN_divdmp_coef >= 0.01_RP ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_DIVDMP_COEF = ', ATMOS_DYN_divdmp_coef, &
                     ' is 0.01 or more with IMPLICIT_SCHEME = CENTERED of ATMOS_DYN_TYPE = ', trim(ATMOS_DYN_TYPE)
                LOG_WARN_CONT(*) 'The slow modes may grow in a flow. See the users guide.'
             end if
          end select
       end if

       ! the spectral nudging (PARAM_SPNUDGE, read in ATMOS_DYN_setup) nudges toward the reference
       ! of ATMOS_BOUNDARY in the whole domain: the reference must be set (not UNDEF)
       if ( ATMOS_DYN_TYPE /= 'NONE' ) then
          if ( SPNUDGE_uv .and. .not. ( ATMOS_BOUNDARY_REF_VELX .and. ATMOS_BOUNDARY_REF_VELY ) ) then
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'SPNUDGE_UV requires the reference of VELX and VELY of ATMOS_BOUNDARY'
             LOG_ERROR_CONT(*) 'Use ATMOS_BOUNDARY_TYPE = "REAL", "INIT" or "CONST", the child domain of the online nesting, ', &
                               'or "OFFLINE" with ATMOS_BOUNDARY_USE_VELX = .true. and ATMOS_BOUNDARY_USE_VELY = .true.'
             LOG_ERROR_CONT(*) '(to set the reference in mod_user, use "INIT" or "CONST" and overwrite it in USER_update, ', &
                               'and also in ADMIN_restart_USER_resume of mod_admin_restart for the first step)'
             call PRC_abort
          end if
          if ( SPNUDGE_pt .and. .not. ATMOS_BOUNDARY_REF_POTT ) then
             LOG_ERROR("ATMOS_DYN_driver_setup",*) 'SPNUDGE_PT requires the reference of PT of ATMOS_BOUNDARY'
             LOG_ERROR_CONT(*) 'Use ATMOS_BOUNDARY_TYPE = "REAL", "INIT" or "CONST", the child domain of the online nesting, ', &
                               'or "OFFLINE" with ATMOS_BOUNDARY_USE_PT = .true.'
             LOG_ERROR_CONT(*) '(to set the reference in mod_user, use "INIT" or "CONST" and overwrite it in USER_update, ', &
                               'and also in ADMIN_restart_USER_resume of mod_admin_restart for the first step)'
             call PRC_abort
          end if
          if ( SPNUDGE_qv ) then
             if ( I_QV <= 0 ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'SPNUDGE_QV is not applied: there is no QV tracer'
             elseif ( BND_IQ(I_QV) <= 0 ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'SPNUDGE_QV is not applied: QV is not a tracer of ATMOS_BOUNDARY'
             elseif ( .not. ATMOS_BOUNDARY_REF_QV ) then
                LOG_ERROR("ATMOS_DYN_driver_setup",*) 'SPNUDGE_QV requires the reference of QV of ATMOS_BOUNDARY'
                LOG_ERROR_CONT(*) 'Use ATMOS_BOUNDARY_TYPE = "REAL", "INIT", "CONST" or "OFFLINE", or the child domain of the online nesting'
                LOG_ERROR_CONT(*) '(to set the reference in mod_user, use "INIT" or "CONST" and overwrite it in USER_update, ', &
                                  'and also in ADMIN_restart_USER_resume of mod_admin_restart for the first step)'
                call PRC_abort
             end if
          end if
       end if

       ! the stability of the explicit step of the numerical filter on the vertical grid (issue #4018): on a uniform
       ! grid the conditions of the description (ND_COEF < 1/3 in 3-D); where the thickness of the layers changes
       ! within the stencil, the largest eigenvalue of the vertical filter grows with the order. An estimate for a flat
       ! column of uniform density with uniform horizontal grids (the same column in every process).
       ! Without the reference state, the filter of DENS, RHOT and QV acts on X - S(X), and the eigenvalues include the
       ! response of 1 - S to the two-grid mode, where the product with the filter is largest, 24/19 (16/13 in 2-D;
       ! issue #4048).
       ! The tracer fluxes of UD1 do not add the numerical filter
       nd_tracer = ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER > 0.0_RP .and. ATMOS_DYN_FVM_FLUX_TRACER_TYPE /= 'UD1'
       if ( PRC_IsMaster .and. ATMOS_DYN_TYPE /= 'NONE' .and. ATMOS_DYN_TSTEP_LARGE_TYPE(1:3) == 'FVM' .and. &
            ( ATMOS_DYN_NUMERICAL_DIFF_coef > 0.0_RP .or. nd_tracer ) ) then
          call ATMOS_DYN_fvm_numfilter_eigmax_z( KA, KS, KE, CDZ, FDZ, CZ, FZ,            & ! [IN]
                                                 ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM,  & ! [IN]
                                                 nd_eig_c, nd_eig_w                       ) ! [OUT]
          ! negative for the orders that the filter does not support (it stops at the first step)
          if ( nd_eig_c >= 0.0_RP ) then
             nd_ratio   = ATMOS_DYN_fvm_numfilter_stab_ratio( 1.0_RP, max( nd_eig_c, nd_eig_w ), PRC_TwoD, &
                                                              ATMOS_DYN_NUMERICAL_DIFF_sfc_fact )
             nd_ratio_q = ATMOS_DYN_fvm_numfilter_stab_ratio( 1.0_RP, nd_eig_c, PRC_TwoD, &
                                                              ATMOS_DYN_NUMERICAL_DIFF_sfc_fact )
             if ( .not. ATMOS_DYN_NUMERICAL_DIFF_use_refstate ) then
                nd_fs = merge( 16.0_RP / 13.0_RP, 24.0_RP / 19.0_RP, PRC_TwoD )
                nd_ratio = max( nd_ratio, nd_fs * ATMOS_DYN_fvm_numfilter_stab_ratio( 1.0_RP, nd_eig_c, PRC_TwoD, &
                                                                                      ATMOS_DYN_NUMERICAL_DIFF_sfc_fact ) )
                if ( I_QV > 0 ) nd_ratio_q = nd_fs * nd_ratio_q
             end if
             LOG_NEWLINE
             LOG_INFO("ATMOS_DYN_driver_setup",*) 'Largest eigenvalue of the vertical numerical filter per unit coefficient', &
                  ' (about 1 on a uniform grid of many layers): ', nd_eig_c, ' (DENS, RHOT, MOMX, MOMY, tracers), ', nd_eig_w, ' (MOMZ)'
             LOG_INFO_CONT(*) 'Damping limit of ATMOS_DYN_NUMERICAL_DIFF_COEF       : ', 1.0_RP / nd_ratio, &
                  ' (above it the two-grid noise reverses its sign each step; the forward step of the filter alone is estimated to be unstable above ', &
                  2.0_RP / nd_ratio, ')'
             if ( nd_tracer ) then
                LOG_INFO_CONT(*) 'Damping limit of ATMOS_DYN_NUMERICAL_DIFF_COEF_TRACER: ', 1.0_RP / nd_ratio_q, &
                     ' (the forward step of the filter alone is estimated to be unstable above ', 2.0_RP / nd_ratio_q, ')'
             end if
             LOG_INFO_CONT(*) '(an estimate for a flat column of uniform density with uniform horizontal grids;', &
                  ' stretched horizontal buffers lower the limits for higher orders;', &
                  ' with ATMOS_DYN_NUMERICAL_DIFF_SFC_FACT > 1 they are conservative)'
             if ( .not. ATMOS_DYN_NUMERICAL_DIFF_use_refstate ) then
                LOG_INFO_CONT(*) 'With ATMOS_DYN_NUMERICAL_DIFF_USE_REFSTATE = .false. the filter of DENS, RHOT and QV acts', &
                     ' on the deviation from a smoothed field, and the limit of ATMOS_DYN_NUMERICAL_DIFF_COEF includes the factor ', &
                     nd_fs, ' for the term of DENS and RHOT (that of MOMZ may set the limit;', &
                     ' where the thickness of the layers changes within the stencil, higher orders lower these limits further)'
                if ( nd_tracer .and. I_QV > 0 ) then
                   LOG_INFO_CONT(*) 'The limit of ATMOS_DYN_NUMERICAL_DIFF_COEF_TRACER includes the same factor for QV', &
                        ' (conservative for the other tracers)'
                end if
             end if
             nd_ratio   = ATMOS_DYN_NUMERICAL_DIFF_coef        * nd_ratio
             nd_ratio_q = ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER * nd_ratio_q
             if ( .not. nd_tracer ) nd_ratio_q = 0.0_RP
             if ( nd_ratio >= 1.0_RP ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_NUMERICAL_DIFF_COEF = ', ATMOS_DYN_NUMERICAL_DIFF_coef, &
                     ' reaches or exceeds the estimated damping limit ', ATMOS_DYN_NUMERICAL_DIFF_coef / nd_ratio, &
                     ' of the numerical filter of the order ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM = ', &
                     ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM, ' on this vertical grid'
                LOG_WARN_CONT(*) 'Use a smaller coefficient or order, or a smoother vertical grid. See the description of the dynamics.'
             end if
             if ( nd_ratio_q >= 1.0_RP ) then
                LOG_WARN("ATMOS_DYN_driver_setup",*) 'ATMOS_DYN_NUMERICAL_DIFF_COEF_TRACER = ', ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER, &
                     ' reaches or exceeds the estimated damping limit ', ATMOS_DYN_NUMERICAL_DIFF_coef_TRACER / nd_ratio_q, &
                     ' of the numerical filter of the order ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM = ', &
                     ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM, ' on this vertical grid'
                LOG_WARN_CONT(*) 'Use a smaller coefficient or order, or a smoother vertical grid. See the description of the dynamics.'
             end if
          end if
       end if

       ! the tendencies are posted consecutively in ATMOS_DYN_driver: a group of IDs that are not
       ! bound to the arrays. RHOU_tp is not exchanged in 2-D: its ID is invalid (0), and not in the group
       if ( allocated( I_COMM_tp ) ) deallocate( I_COMM_tp )
       allocate( I_COMM_tp(4+QA) )
       if ( PRC_TwoD ) then
          I_COMM_tp(1) = 0
          nmem = 3+QA
          call COMM_vars8_unbound_init( 'ATMOS_DYN_tp', nmem, I_COMM_tp(2:) )
       else
          nmem = 4+QA
          call COMM_vars8_unbound_init( 'ATMOS_DYN_tp', nmem, I_COMM_tp(:) )
       end if
       ! exchanged alone (checked), the members take the packing buffers from COMM_vsize_max down,
       ! and MOMX_tp and MOMY_tp are exchanged with the vids 1 and 2 before all the members are waited
       call COMM_get_pc_info( I_COMM_tp(2), nreq, state )
       if ( state == COMM_PC_GROUP_CHECK .and. COMM_get_vsize_max() < nmem + 2 ) then
          LOG_ERROR("ATMOS_DYN_driver_setup",*) 'COMM_vsize_max is too small for the exchange of the tendencies: ', &
                                                COMM_get_vsize_max()
          LOG_ERROR_CONT(*) '(the ', nmem, ' members of the group ATMOS_DYN_tp, exchanged alone, and the vids 1 and 2 ', &
                            'are in progress at the same time)'
          LOG_ERROR_CONT(*) 'set COMM_vsize_max of PARAM_COMM_CARTESC to ', nmem + 2, ' or more'
          call PRC_abort
       end if
    endif

    return
  end subroutine ATMOS_DYN_driver_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_driver_finalize
    use scale_atmos_dyn, only: &
       ATMOS_DYN_finalize
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn

    if ( ATMOS_sw_dyn ) then
       call ATMOS_DYN_finalize
    end if

    if ( allocated( I_COMM_tp ) ) deallocate( I_COMM_tp )

    return
  end subroutine ATMOS_DYN_driver_finalize
  !-----------------------------------------------------------------------------
  !> Dynamical Process (Wrapper)
  subroutine ATMOS_DYN_driver( do_flag )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_atmos_grid_cartesC, only: &
       CDZ  => ATMOS_GRID_CARTESC_CDZ,  &
       CDX  => ATMOS_GRID_CARTESC_CDX,  &
       CDY  => ATMOS_GRID_CARTESC_CDY,  &
       FDZ  => ATMOS_GRID_CARTESC_FDZ,  &
       FDX  => ATMOS_GRID_CARTESC_FDX,  &
       FDY  => ATMOS_GRID_CARTESC_FDY,  &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ, &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_PHI => ATMOS_GRID_CARTESC_REAL_PHI
    use scale_atmos_grid_cartesC_metric, only: &
       GSQRT => ATMOS_GRID_CARTESC_METRIC_GSQRT, &
       J13G  => ATMOS_GRID_CARTESC_METRIC_J13G,  &
       J23G  => ATMOS_GRID_CARTESC_METRIC_J23G,  &
       J33G  => ATMOS_GRID_CARTESC_METRIC_J33G,  &
       MAPF  => ATMOS_GRID_CARTESC_METRIC_MAPF
    use scale_time, only: &
       TIME_DTSEC,           &
       TIME_DTSEC_ATMOS_DYN
    use mod_atmos_admin, only: &
       ATMOS_USE_AVERAGE
    use scale_atmos_hydrometeor, only: &
       I_QV
    use mod_atmos_vars, only: &
       ATMOS_vars_check,  &
       DENS,    &
       MOMZ,    &
       MOMX,    &
       MOMY,    &
       RHOT,    &
       QTRC,    &
       DENS_av, &
       MOMZ_av, &
       MOMX_av, &
       MOMY_av, &
       RHOT_av, &
       QTRC_av, &
       DENS_tp, &
       RHOU_tp, &
       RHOV_tp, &
       RHOT_tp, &
       RHOQ_tp, &
       RHOH_p,  &
       MOMZ_tp, &
       MOMX_tp, &
       MOMY_tp, &
       CPtot,   &
       EXNER
    use mod_atmos_dyn_vars, only: &
       PROG
    use scale_coriolis, only: &
       CORIOLIS_f
    use scale_atmos_refstate, only: &
       ATMOS_REFSTATE_dens, &
       ATMOS_REFSTATE_pott, &
       ATMOS_REFSTATE_qv,   &
       ATMOS_REFSTATE_pres
    use mod_atmos_bnd_driver, only: &
       ATMOS_BOUNDARY_DENS,       &
       ATMOS_BOUNDARY_VELZ,       &
       ATMOS_BOUNDARY_VELX,       &
       ATMOS_BOUNDARY_VELY,       &
       ATMOS_BOUNDARY_POTT,       &
       ATMOS_BOUNDARY_QTRC,       &
       ATMOS_BOUNDARY_alpha_DENS, &
       ATMOS_BOUNDARY_alpha_VELZ, &
       ATMOS_BOUNDARY_alpha_VELX, &
       ATMOS_BOUNDARY_alpha_VELY, &
       ATMOS_BOUNDARY_alpha_POTT, &
       ATMOS_BOUNDARY_alpha_QTRC, &
       ATMOS_BOUNDARY_MFLUX_OFFSET_X, &
       ATMOS_BOUNDARY_MFLUX_OFFSET_Y, &
       BND_QA, &
       BND_IQ, &
       ATMOS_BOUNDARY_SMOOTHER_FACT
    use scale_atmos_dyn, only: &
       ATMOS_DYN
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    implicit none

    logical, intent(in) :: do_flag

    integer :: k, i, j, iq
    !---------------------------------------------------------------------------

#if defined DEBUG || defined QUICKDEBUG
    RHOT_tp(   1:KS-1,:,:) = 0.0_RP
    RHOT_tp(KE+1:KA,  :,:) = 0.0_RP
    MOMX_tp(   1:KS-1,:,:) = 0.0_RP
    MOMX_tp(KE+1:KA,  :,:) = 0.0_RP
    MOMY_tp(   1:KS-1,:,:) = 0.0_RP
    MOMY_tp(KE+1:KA,  :,:) = 0.0_RP
#endif

    if ( do_flag ) then

       !$acc data &
       !$acc copy(DENS,MOMZ,MOMX,MOMY,RHOT,QTRC) &
       !$acc copyin(DENS_tp,RHOU_tp,RHOV_tp,RHOT_tp,RHOQ_tp,RHOH_p,MOMZ_tp,MOMX_tp,MOMY_tp, &
       !$acc        coriolis_f, &
       !$acc        atmos_boundary_dens,atmos_boundary_velz,atmos_boundary_velx,atmos_boundary_vely,atmos_boundary_pott,atmos_boundary_qtrc, &
       !$acc        atmos_boundary_alpha_dens,atmos_boundary_alpha_velz,atmos_boundary_alpha_velx,atmos_boundary_alpha_vely,atmos_boundary_alpha_pott,atmos_boundary_alpha_qtrc, &
       !$acc        atmos_boundary_mflux_offset_x,atmos_boundary_mflux_offset_y)


       ! the members of the group: no exchange is waited before RHOT_tp, the last one, is posted
       if ( .not. PRC_TwoD ) &
       call COMM_vars8( RHOU_tp, I_COMM_tp(1) )
       call COMM_vars8( RHOV_tp, I_COMM_tp(2) )
       call COMM_vars8( MOMZ_tp, I_COMM_tp(3) )
       do iq = 1, QA
          call COMM_vars8( RHOQ_tp(:,:,:,iq), I_COMM_tp(4+iq) )
       end do

       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(k,i,j) &
       !$omp shared (KA,KS,KE,IS,IE,JS,JE, &
       !$omp         RHOT_tp,RHOH_p,CPtot,EXNER)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOT_tp(k,i,j) = RHOT_tp(k,i,j) &
                         + RHOH_p (k,i,j) / ( CPtot(k,i,j) * EXNER(k,i,j) )
       end do
       end do
       end do
       !$acc end kernels
       call COMM_vars8( RHOT_tp, I_COMM_tp(4) )

       if ( PRC_TwoD ) then
          !$omp parallel do default(none) OMP_SCHEDULE_ &
          !$omp private(k,j) &
          !$omp shared (KA,KS,KE,IS,JS,JE, &
          !$omp         MOMX_tp,RHOU_tp)
          !$acc kernels
          do j = JS, JE
          do k = KS, KE
             MOMX_tp(k,IS,j) = MOMX_tp(k,IS,j) + RHOU_tp(k,IS,j)
          end do
          end do
          !$acc end kernels
       else
          call COMM_wait ( RHOU_tp, I_COMM_tp(1) )
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(k,i,j) &
          !$omp shared (KA,KS,KE,IS,IE,JS,JE, &
          !$omp         MOMX_tp,RHOU_tp)
          !$acc kernels
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             MOMX_tp(k,i,j) = MOMX_tp(k,i,j) &
                            + 0.5_RP * ( RHOU_tp(k,i,j) + RHOU_tp(k,i+1,j) )
          end do
          end do
          end do
          !$acc end kernels
          call COMM_vars8( MOMX_tp, 1 )
       end if

       call COMM_wait ( RHOV_tp, I_COMM_tp(2) )
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(k,i,j) &
       !$omp shared (KA,KS,KE,IS,IE,JS,JE, &
       !$omp         MOMY_tp,RHOV_tp)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMY_tp(k,i,j) = MOMY_tp(k,i,j) &
                         + 0.5_RP * ( RHOV_tp(k,i,j) + RHOV_tp(k,i,j+1) )
       end do
       end do
       end do
       !$acc end kernels
       call COMM_vars8( MOMY_tp, 2 )

       call COMM_wait ( MOMZ_tp, I_COMM_tp(3) )
       call COMM_wait ( RHOT_tp, I_COMM_tp(4), .false. )
       do iq = 1, QA
          call COMM_wait ( RHOQ_tp(:,:,:,iq), I_COMM_tp(4+iq), .false. )
       end do
       if ( .not. PRC_TwoD ) &
       call COMM_wait ( MOMX_tp, 1 )
       call COMM_wait ( MOMY_tp, 2 )

       call ATMOS_DYN( DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,                   & ! [INOUT]
                       PROG,                                                 & ! [IN]
                       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! [INOUT]
                       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, & ! [IN]
                       CORIOLIS_f,                                           & ! [IN]
                       CDZ,  CDX,  CDY,  FDZ,  FDX,  FDY,                    & ! [IN]
                       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   & ! [IN]
                       REAL_PHI,                                             & ! [IN]
                       GSQRT, J13G, J23G, J33G, MAPF,                        & ! [IN]
                       TRACER_R, TRACER_CV, TRACER_CP, TRACER_MASS,          & ! [IN]
                       ATMOS_REFSTATE_dens,                                  & ! [IN]
                       ATMOS_REFSTATE_pott,                                  & ! [IN]
                       ATMOS_REFSTATE_qv,                                    & ! [IN]
                       ATMOS_REFSTATE_pres,                                  & ! [IN]
                       ATMOS_DYN_NUMERICAL_DIFF_coef,                        & ! [IN]
                       ATMOS_DYN_NUMERICAL_DIFF_COEF_TRACER,                 & ! [IN]
                       ATMOS_DYN_NUMERICAL_DIFF_LAPLACIAN_NUM,               & ! [IN]
                       ATMOS_DYN_NUMERICAL_DIFF_sfc_fact,                    & ! [IN]
                       ATMOS_DYN_NUMERICAL_DIFF_use_refstate,                & ! [IN]
                       BND_QA, BND_IQ, ATMOS_BOUNDARY_SMOOTHER_FACT,         & ! [IN]
                       ATMOS_BOUNDARY_DENS,                                  & ! [IN]
                       ATMOS_BOUNDARY_VELZ,                                  & ! [IN]
                       ATMOS_BOUNDARY_VELX,                                  & ! [IN]
                       ATMOS_BOUNDARY_VELY,                                  & ! [IN]
                       ATMOS_BOUNDARY_POTT,                                  & ! [IN]
                       ATMOS_BOUNDARY_QTRC,                                  & ! [IN]
                       ATMOS_BOUNDARY_alpha_DENS,                            & ! [IN]
                       ATMOS_BOUNDARY_alpha_VELZ,                            & ! [IN]
                       ATMOS_BOUNDARY_alpha_VELX,                            & ! [IN]
                       ATMOS_BOUNDARY_alpha_VELY,                            & ! [IN]
                       ATMOS_BOUNDARY_alpha_POTT,                            & ! [IN]
                       ATMOS_BOUNDARY_alpha_QTRC,                            & ! [IN]
                       ATMOS_BOUNDARY_MFLUX_OFFSET_X,                        & ! [IN]
                       ATMOS_BOUNDARY_MFLUX_OFFSET_Y,                        & ! [IN]
                       ATMOS_DYN_divdmp_coef,                                & ! [IN]
                       ATMOS_DYN_FLAG_TRACER_SPLIT_TEND,                     & ! [IN]
                       ATMOS_DYN_FLAG_FCT_momentum,                          & ! [IN]
                       ATMOS_DYN_FLAG_FCT_T,                                 & ! [IN]
                       ATMOS_DYN_FLAG_FCT_TRACER,                            & ! [IN]
                       ATMOS_DYN_FLAG_FCT_along_stream,                      & ! [IN]
                       ATMOS_USE_AVERAGE,                                    & ! [IN]
                       I_QV,                                                 & ! [IN]
                       TIME_DTSEC,                                           & ! [IN]
                       TIME_DTSEC_ATMOS_DYN                                  ) ! [IN]

       call ATMOS_vars_check

       !$acc end data
    endif

    return
  end subroutine ATMOS_DYN_driver

end module mod_atmos_dyn_driver
