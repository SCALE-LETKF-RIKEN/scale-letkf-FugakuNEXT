!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics RK
!!
!! @par Description
!!          HEVI FVM scheme for Atmospheric dynamical process (FVM-HEVI),
!!          with the momenta advected by the mass fluxes of the continuity equation and the
!!          interpolated velocities (ATMOS_DYN_FVM_fluxMF*, issue #3869)
!!
!!          - The state is in the new variables of the large step (issue #3869
!!            stage 5; scale_atmos_dyn_fvm_metric_massflux), integrated over the cells and the faces:
!!            D = VOL_XYZ DENS, Theta = VOL_XYZ RHOT [kg, K kg], X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY,
!!            Z = J33G AREAZ_XY MOMZ [kg/s]. The arguments DENS to RHOT, their *_RK, *0 and *_t are these
!!            (the tendencies per second); RT2P is RT2P RVOL_XYZ, the factor of Theta to the pressure; REF_dens
!!            and REF_rhot are VOL_XYZ REF_dens and VOL_XYZ REF_rhot; num_diff of all the variables is integrated
!!            over the faces; the mass flux mflx_hi is in [kg/s] and tflx_hi in [K kg/s] (the fluxes through the
!!            faces). The continuity and the thermodynamic equations are then the differences of the fluxes
!!            without metric, and the equations of the momenta are those integrated over the faces.
!!            The deviations from the references are the differences of two stored arrays (D - REF_dens,
!!            Theta - REF_rhot), not formed from the products with the volumes in the kernels.
!!          - The velocities VELX, VELY and VELZ at the points of the momenta are the momenta times
!!            the volumes of their cells divided by the masses of the cells (the means of the masses of
!!            the two cells at XYZ that a cell of a momentum spans; VELX = MOMX / DENS in 2-D). They
!!            are computed once per call.
!!          - The advecting mass fluxes through the faces of the cells at XYZ (mfX, mfY, mfZ [kg/s])
!!            are those of the continuity equation of the stage: the numerical diffusion of the
!!            density and the mass fluxes held at the lateral boundaries (with their offset) included.
!!            The vertical one is that of the explicit part (the parts of J13G, J23G, the numerical
!!            diffusion and Z), not the implicit one. In 3-D they are computed in the kernels
!!            of mflx_hi; in 2-D mfY there and mfZ in its own kernel.
!!          - The kernels of the potential temperature, the horizontal mass fluxes, Sw and the updates of X and Y
!!            are shared with FVM-HEVE (scale_atmos_dyn_fvm_helper, on the default asynchronous queue). With
!!            HEVI_FISSION (OpenACC) Sr is computed in the kernel of St (3-D), and the pressure of the ghost levels
!!            and the vertical mass fluxes at KS-1 and KE run on the queue 1, joined before Sr.
!!          - num_diff of the momenta is given in the form of the velocities, integrated over the faces
!!            [kg m/s2], as the numerical filter writes it for the new variables (ATMOS_DYN_fvm_numfilter_flux
!!            with GSQRT).
!!          - The tendencies of the advection of the momenta are the convergences of their fluxes (integrated
!!            over the faces) times the areas of the faces of the momenta divided by the volumes of their cells
!!            (m1 / FDX, m2 / FDY, and J33G AREAZ_XY / VOL_XYW).
!!          - The Coriolis force and the metric terms use the new variables X and Y (no numerical diffusion
!!            and no offset), averaged to the point of the other momentum, and the velocities.
!!          - The implicit solver of HEVI has the unknown Z (the coefficients of the tridiagonal system are those
!!            of MOMZ, J33G AREAZ_XY being constant in a column).
!!          - VELX at i = IA and VELY at j = JA, which are not computed locally, are exchanged with the
!!            neighbour processes once per call (persistent exchanges of the group
!!            'DYN_vel'; VELY only in 2-D), posted before the blocks and waited for before
!!            the momentum equation (x) of the first block, so that the exchange proceeds while the
!!            device computes the other equations. At the lateral boundaries of the domain they are
!!            given by the momentum and the density there.
!!          - The time level of the vertically implicit terms (PARAM_ATMOS_DYN_TSTEP_FVM_HEVI, issue #4088). Each
!!            stage of the short time integrator gives the state of the step start y0 (DENS0 to RHOT0), the state of
!!            the stage Y (DENS to RHOT), its time step dtrk and the short time step dt; its output is y0 + dtrk k with
!!            the tendency k = S(Y) + L(Z): the explicit part S at the stage (with the Rayleigh damping of Z,
!!            minus wdamp_coef times Z of the stage, issue #4112), the implicit part L (the vertical
!!            pressure gradient, the buoyancy and the vertical mass flux in D and Theta) at the implicit level Z.
!!            IMPLICIT_SCHEME = "BACKWARD": Z = Y + dtrk k, which makes the scheme first order in time
!!            (it damps the acoustic and gravity modes, and the slow modes grow with a strong flow).
!!            IMPLICIT_SCHEME = "CENTERED" (the default): Z = y0 + theta ( Y - y0 ) + dti k, dti = ( 1 - theta ) gamma dt,
!!            gamma = ( 1 + IMPLICIT_OFFCENTER ) / 2, the same in every stage (theta = IMPLICIT_STAGE_WEIGHT, by
!!            default 1/3 with RK4 and 1/4 with RK3 and RK3WS2002); the momenta X and Y use the pressure of Z
!!            (exchanged once per call, so that the blocks are passed twice: first the equations of D, Z and Theta,
!!            then those of X and Y). With IMPLICIT_OFFCENTER = 0 the scheme is of the second order in time with RK4,
!!            RK3 and RK3WS2002 (sum of b_s c_s = 1/2), and keeps the resolved acoustic waves; IMPLICIT_OFFCENTER > 0
!!            (beta; 0.1 by default, which is also the maximum) damps them and makes it first order with the small
!!            coefficient ( 1 - theta ) beta / 2.
!!            The vertical fluxes of X and Y keep the vertical mass flux of the stage.
!!
!!          The momentum fluxes (the history [ZXY]FLX_MOM[ZXY]) are the fluxes integrated over the faces [N]
!!          (ATMOS_DYN_store_momflx_nv).
!!
!!          The tendency history (a build with -DHIST_TEND; ATMOS_DYN_hist_tend_put) is put at the last stage of the
!!          short time integrator: the advection from the final fluxes (the vertical fluxes of D and Theta with the
!!          new Z), the divergence damping, the Rayleigh damping and the Coriolis and metric terms of the equations,
!!          and as MOMZ_t_pg the change of Z by the implicit solver, the pressure gradient and the buoyancy of the new
!!          level (BACKWARD) or of the implicit level (CENTERED) ( Z_RK - Z0 ) / dt - Sw, in the units of the model;
!!          MOMX_t_pg and MOMY_t_pg are with the pressure of the stage (BACKWARD) or of the implicit level (CENTERED).
!!
!!          The setup must be reached only through ATMOS_DYN_setup after ATMOS_DYN_finalize.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
! HEVI_FISSION (OpenACC builds): Sr in the kernel of St (3-D) and the work of the queue 1 (see the header)
! (the name is historical: the per-term kernels of the updates of X, Y and Sw were removed in #3870)
#ifdef _OPENACC
#define HEVI_FISSION 1
#endif

#ifdef PROFILE_FAPP
#define PROFILE_START(name) call fapp_start(name, 1, 1)
#define PROFILE_STOP(name)  call fapp_stop (name, 1, 1)
#else
#define PROFILE_START(name)
#define PROFILE_STOP(name)
#endif

#include "scalelib.h"

! the vector length macro is defined in scalelib.h,
! so this check must come after the include
#if defined(HEVI_FISSION) && LSIZE > 1
#error "HEVI_FISSION is not supported with LSIZE > 1"
#endif

! upper limit of KA for the column work arrays of fixed size in the implicit
! solver, which can be placed in the shared memory.
! KA larger than this is rejected at the setup; rebuild with -DKAMAX=<n> (n >= KA).
! An odd number avoids the bank conflicts when the vector lanes access
! the different columns of a work array (KAMAX,n) at the same k.
#ifdef _OPENACC
#ifndef KAMAX
#define KAMAX 129
#endif
#endif

! number of the columns handled together in the implicit solver
#ifdef KAMAX
! With KAMAX (i.e., with OpenACC), a gang solves HEVI_NCOL columns with the
! column work arrays in the shared memory. More columns use more shared memory
! per gang and lower the occupancy: 2 is the fastest of 1, 2, 4, and 8 on GB200
! with KMAX = 90.
#ifndef HEVI_NCOL
#define HEVI_NCOL 2
#endif
#else
#define HEVI_NCOL LSIZE
#endif

#ifdef KAMAX
! upper limit of the number of the chunks into which each tridiagonal system is
! partitioned in the implicit solver; a lane handles a chunk. With HEVI_NCOL = 2
! and KMAX = 90, 8 chunks per column (16 of the 32 lanes) are faster than 4 and 16
! on GB200.
#ifndef HEVI_NPART
#define HEVI_NPART (16/HEVI_NCOL)
#endif
#endif

module scale_atmos_dyn_tstep_short_fvm_hevi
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
  use scale_atmos_dyn_fvm_metric, only: &
     RMAPF, &
     F2H_UYZ, &
     F2H_XVZ, &
     COEF_CF_U, &
     COEF_CF_V
  use scale_atmos_dyn_fvm_velocity, only: &
     VELX, &
     VELY, &
     VELZ, &
     mfX,  &
     mfY,  &
     mfZ
  use scale_atmos_dyn_fvm_helper, only: &
     ATMOS_DYN_FVM_helper_ASYNC,   &
     ATMOS_DYN_FVM_helper_pott,    &
     ATMOS_DYN_FVM_helper_mflx_x,  &
     ATMOS_DYN_FVM_helper_mflx_y,  &
     ATMOS_DYN_FVM_helper_sw,      &
     ATMOS_DYN_FVM_helper_sw_2d,   &
     ATMOS_DYN_FVM_helper_momx,    &
     ATMOS_DYN_FVM_helper_momx_2d, &
     ATMOS_DYN_FVM_helper_momy,    &
     ATMOS_DYN_FVM_helper_momy_2d
#if defined DEBUG || defined QUICKDEBUG
  use scale_debug, only: &
     CHECK
  use scale_const, only: &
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
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_regist
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_setup
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_finalize
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg
  public :: ATMOS_DYN_Tstep_short_fvm_hevi

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !> IMPLICIT_SCHEME = "CENTERED"; it has a meaning only after the setup of this scheme (ATMOS_DYN_TYPE = FVM-HEVI or HEVI)
  logical, public, protected :: ATMOS_DYN_Tstep_short_fvm_hevi_centered = .false.

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer,  private, parameter :: NB = 1
  integer,  private, parameter :: VA_FVM_HEVI = 0
  integer                      :: IFS_OFF
  integer                      :: JFS_OFF

  ! the velocities at the points of the momenta (VELX, VELY, VELZ), their exchange and the mass fluxes advecting
  ! the momenta (mfX, mfY, mfZ) are those of scale_atmos_dyn_fvm_velocity

  ! the time level of the vertically implicit terms (PARAM_ATMOS_DYN_TSTEP_FVM_HEVI; see the description of the module)
  ! (ATMOS_DYN_Tstep_short_fvm_hevi_centered above: IMPLICIT_SCHEME = "CENTERED")
  real(RP), private :: IMPLICIT_THETA    = -1.0_RP ! theta of CENTERED; < 0: not resolved yet (set_tinteg)
  real(RP), private :: IMPLICIT_THETA_NML = -1.0_RP ! IMPLICIT_STAGE_WEIGHT as given (< 0: by the integrator)
  real(RP), private :: IMPLICIT_GAMMA    = 0.5_RP  ! ( 1 + IMPLICIT_OFFCENTER ) / 2
  real(RP), private, parameter :: IMPLICIT_OFFCENTER_DEF = 0.1_RP ! the default of IMPLICIT_OFFCENTER
  real(RP), private, parameter :: IMPLICIT_OFFCENTER_MAX = 0.1_RP

  ! the pressure deviation of the implicit level Z (CENTERED), read by the momenta X and Y; allocated in the setup
  ! (size 1 with BACKWARD), exchanged in each call with CENTERED (TARGET: registered for the persistent communication)
  real(RP), private, allocatable, target :: DPRES_N(:,:,:) ! (KA,IA,JA) with CENTERED
  integer,  private :: I_COMM_DPRES_N = 1

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_regist( &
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

    if ( ATMOS_DYN_TYPE /= 'FVM-HEVI' .AND. ATMOS_DYN_TYPE /= 'HEVI' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_regist",*) 'ATMOS_DYN_TYPE is not FVM-HEVI. Check!'
       call PRC_abort
    endif

    VA_out      = VA_FVM_HEVI
    VAR_NAME(:) = ""
    VAR_DESC(:) = ""
    VAR_UNIT(:) = ""

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_regist",*) 'Register additional prognostic variables (HEVI)'
    if ( VA_out < 1 ) then
       LOG_INFO_CONT(*) '=> nothing.'
    endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_regist

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_setup
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_setup
    use scale_comm_cartesC, only: &
       COMM_vars_EN_init
    implicit none

    ! the time level of the vertically implicit terms (see the description of the module)
    ! IMPLICIT_SCHEME      : "CENTERED" (the default) or "BACKWARD"
    ! IMPLICIT_STAGE_WEIGHT: theta of CENTERED (< 0: the default of the short time integrator, 1/3 with RK4,
    !                        1/4 with RK3 and RK3WS2002)
    ! IMPLICIT_OFFCENTER   : beta of CENTERED, 0 <= beta <= 0.1, by default 0.1 (dti = ( 1 - theta ) ( 1 + beta ) / 2 dt)
    character(len=H_SHORT) :: IMPLICIT_SCHEME
    real(RP)               :: IMPLICIT_STAGE_WEIGHT
    real(RP)               :: IMPLICIT_OFFCENTER

    namelist / PARAM_ATMOS_DYN_TSTEP_FVM_HEVI / &
         IMPLICIT_SCHEME,       &
         IMPLICIT_STAGE_WEIGHT, &
         IMPLICIT_OFFCENTER

    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'HEVI Setup'

    ! the defaults are set before every read (the setup is repeated in the bulk jobs and the unit tests)
    IMPLICIT_SCHEME       = 'CENTERED'
    IMPLICIT_STAGE_WEIGHT = -1.0_RP
    IMPLICIT_OFFCENTER    = IMPLICIT_OFFCENTER_DEF

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_TSTEP_FVM_HEVI,iostat=ierr)

    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN_TSTEP_FVM_HEVI)

    select case ( IMPLICIT_SCHEME )
    case ( 'BACKWARD' )
       ATMOS_DYN_Tstep_short_fvm_hevi_centered = .false.
    case ( 'CENTERED' )
       ATMOS_DYN_Tstep_short_fvm_hevi_centered = .true.
    case default
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'IMPLICIT_SCHEME must be BACKWARD or CENTERED: ', &
                                                           trim(IMPLICIT_SCHEME)
       call PRC_abort
    end select
    ! theta is resolved with the short time integrator (ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg)
    IMPLICIT_THETA_NML = IMPLICIT_STAGE_WEIGHT
    IMPLICIT_THETA     = -1.0_RP
    IMPLICIT_GAMMA     = 0.5_RP * ( 1.0_RP + IMPLICIT_OFFCENTER )
    if ( ATMOS_DYN_Tstep_short_fvm_hevi_centered ) then
#ifdef DEBUG_HEVI2HEVE
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'DEBUG_HEVI2HEVE is not supported with IMPLICIT_SCHEME = CENTERED (the default)'
       LOG_ERROR_CONT(*) 'Set IMPLICIT_SCHEME = "BACKWARD" in PARAM_ATMOS_DYN_TSTEP_FVM_HEVI'
       call PRC_abort
#endif
       if ( .not. ( IMPLICIT_OFFCENTER >= 0.0_RP .and. IMPLICIT_OFFCENTER <= IMPLICIT_OFFCENTER_MAX ) ) then
          LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'IMPLICIT_OFFCENTER must be >= 0 and <= ', &
                                                              IMPLICIT_OFFCENTER_MAX, ': ', IMPLICIT_OFFCENTER
          call PRC_abort
       end if
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'Time level of the vertically implicit terms: CENTERED'
       LOG_INFO_CONT(*) 'IMPLICIT_OFFCENTER                 : ', IMPLICIT_OFFCENTER
       LOG_INFO_CONT(*) 'gamma = (1 + IMPLICIT_OFFCENTER)/2 : ', IMPLICIT_GAMMA
    else
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'Time level of the vertically implicit terms: BACKWARD', &
                                                          ' (first order in time)'
       if ( IMPLICIT_STAGE_WEIGHT >= 0.0_RP .or. IMPLICIT_OFFCENTER /= IMPLICIT_OFFCENTER_DEF ) then
          LOG_WARN("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'IMPLICIT_STAGE_WEIGHT and IMPLICIT_OFFCENTER are', &
                                                             ' not used with IMPLICIT_SCHEME = BACKWARD'
       end if
    end if


#ifdef KAMAX
    if ( KA > KAMAX ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_setup",*) 'KA exceeds KAMAX, the size of the column work arrays fixed at the compilation! ', KA, KAMAX
       LOG_ERROR_CONT(*) 'Rebuild with a larger KAMAX, e.g. -DKAMAX=', KA
       call PRC_abort
    endif
#endif

    ! the arrays of a previous setup (e.g., in the bulk jobs)
    call ATMOS_DYN_Tstep_short_fvm_hevi_finalize

    ! the velocities, their exchanges and the mass fluxes advecting the momenta
    call ATMOS_DYN_FVM_velocity_setup

    ! the pressure of the implicit level (only with CENTERED; a placeholder of size 1 with BACKWARD, in which it is
    ! not read nor written). The compute regions name it in a create clause (a no-op after the enter data below),
    ! so that no section of the placeholder is mapped implicitly (#4116)
    if ( ATMOS_DYN_Tstep_short_fvm_hevi_centered ) then
       allocate( DPRES_N(KA,IA,JA) )
    else
       allocate( DPRES_N(1,1,1) )
    end if
    DPRES_N(:,:,:) = 0.0_RP
    !$acc enter data copyin(DPRES_N)
    if ( ATMOS_DYN_Tstep_short_fvm_hevi_centered ) then
       ! only the halos i = IE+1 and j = JE+1 are read (the momentum equations X and Y)
       ! COMM_vars_EN_init overwrites the ID, so set it again at each setup (e.g., in the bulk jobs)
       I_COMM_DPRES_N = 1
       call COMM_vars_EN_init( 'DPRES_N', DPRES_N, I_COMM_DPRES_N )
    end if

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_setup

  !-----------------------------------------------------------------------------
  !> Set the short time integrator: resolve and check theta of IMPLICIT_SCHEME = "CENTERED"
  !! (called by ATMOS_DYN_Tinteg_short_setup after the setup of this scheme)
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg( &
       ATMOS_DYN_Tinteg_short_TYPE )
    use scale_prc, only: &
       PRC_abort
    implicit none
    character(len=*), intent(in) :: ATMOS_DYN_Tinteg_short_TYPE

    real(RP) :: theta_def, theta_min, theta_max
    !---------------------------------------------------------------------------

    if ( .not. ATMOS_DYN_Tstep_short_fvm_hevi_centered ) return

    ! theta: the default and the range of the stable and accurate weights of each integrator (linear analysis of
    ! issue #4088; with theta = 0 the users-guide time steps are at the limit of stability)
    select case ( ATMOS_DYN_Tinteg_short_TYPE )
    case ( 'RK4' )
       theta_def = 1.0_RP / 3.0_RP
       theta_min = 0.2_RP
       theta_max = 0.4_RP
    case ( 'RK3', 'RK3WS2002' )
       theta_def = 0.25_RP
       theta_min = 0.2_RP
       theta_max = 0.3_RP
    case default
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg",*) 'IMPLICIT_SCHEME = CENTERED of FVM-HEVI is', &
            ' supported only with ATMOS_DYN_TINTEG_SHORT_TYPE = RK4, RK3 or RK3WS2002: ', trim(ATMOS_DYN_Tinteg_short_TYPE)
       LOG_ERROR_CONT(*) 'CENTERED is the default. Use one of them, or set IMPLICIT_SCHEME = "BACKWARD" in', &
            ' PARAM_ATMOS_DYN_TSTEP_FVM_HEVI to use EULER'
       call PRC_abort
    end select

    if ( IMPLICIT_THETA_NML < 0.0_RP ) then
       IMPLICIT_THETA = theta_def
    else
       if ( IMPLICIT_THETA_NML < theta_min .or. IMPLICIT_THETA_NML > theta_max ) then
          LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg",*) 'IMPLICIT_STAGE_WEIGHT must be >= ', theta_min, &
               ' and <= ', theta_max, ' with ', trim(ATMOS_DYN_Tinteg_short_TYPE), ': ', IMPLICIT_THETA_NML
          call PRC_abort
       end if
       IMPLICIT_THETA = IMPLICIT_THETA_NML
    end if
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg",*) 'IMPLICIT_STAGE_WEIGHT (theta) with ', &
                                                            trim(ATMOS_DYN_Tinteg_short_TYPE), ': ', IMPLICIT_THETA

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_set_tinteg

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the arrays are not allocated, so it can be called more than once.
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_finalize
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_finalize
    implicit none
    !---------------------------------------------------------------------------

    call ATMOS_DYN_FVM_velocity_finalize

    if ( allocated(DPRES_N) ) then
       !$acc exit data delete(DPRES_N)
       deallocate( DPRES_N )
    end if

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_finalize

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi( &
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
#ifdef DRY
       Rdry   => CONST_Rdry,  &
       CVdry  => CONST_CVdry, &
       CPdry  => CONST_CPdry, &
#endif
       GRAV   => CONST_GRAV,  &
       P00    => CONST_PRE00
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
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_store_momflx_nv
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux,  &
       ATMOS_DYN_hist_tend_scale, &
       ATMOS_DYN_hist_tend_put
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XVZ,   &
       RAREAZ_XY
#endif
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAX_UYZ,  &
       AREAZ_XY,   &
       AREAZJ_XY,  &
       VOL_UYZ,    &
       VOL_XVZ,    &
       VOL_XYW,    &
       RVOL_XYZ,   &
       RVOL_UYZ,   &
       RVOL_XYW,   &
       RAREAX_UYZ, &
       RAREAY_XVZ, &
       C13A_UYW,   &
       C13B_UYW,   &
       C23A_XVW,   &
       C23B_XVW,   &
       DZW_XYW,    &
       CDX => MF_CDX, & ! the widths of the cells, which are not arguments of the short step
       CDY => MF_CDY
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_calc, &
       ATMOS_DYN_FVM_velocity_post, &
       ATMOS_DYN_FVM_velocity_wait
    use scale_comm_cartesC, only: &
       COMM_vars_EN, &
       COMM_wait
    use scale_matrix, only: &
       MATRIX_SOLVER_TRIDIAGONAL, &
       MATRIX_SOLVER_TRIDIAGONAL_1D_CR
#if defined(_OPENACC) && defined(HEVI_FISSION)
    use openacc, only: &
       acc_async_noval
#endif
    implicit none

    real(RP), intent(out) :: DENS_RK(KA,IA,JA)   ! prognostic variables
    real(RP), intent(out) :: MOMZ_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMX_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMY_RK(KA,IA,JA)   !
    real(RP), intent(out) :: RHOT_RK(KA,IA,JA)   !

    real(RP), intent(out) :: PROG_RK(KA,IA,JA,VA)  !

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! rho * vel(x,y,z)
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! rho * theta * vel(x,y,z)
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
    real(RP), intent(in)  :: REF_dens(KA,IA,JA)           !< reference density
    real(RP), intent(in)  :: REF_rhot(KA,IA,JA)

    logical,  intent(in)  :: BND_W
    logical,  intent(in)  :: BND_E
    logical,  intent(in)  :: BND_S
    logical,  intent(in)  :: BND_N
    logical,  intent(in)  :: TwoD

    real(RP), intent(in)  :: dtrk
    real(RP), intent(in)  :: dt   ! the short time step (the implicit level of CENTERED)
    logical,  intent(in)  :: last
    logical,  intent(in)  :: hist_momflx


    ! diagnostic variables (work space)
    real(RP) :: POTT(KA,IA,JA) ! potential temperature [K]
    real(RP) :: DPRES(KA,IA,JA) ! pressure deviation from reference pressure

    real(RP) :: qflx_hi (KA,IA,JA,3)

    real(RP) :: advcv ! vertical advection
    real(RP) :: pg    ! pressure gradient force
    integer  :: iee1   ! IIE+1 in 3-D, IS in 2-D
    integer  :: jss, jee ! the range in j of mflx_hi(:,:,:,YDIR) computed in this block
    logical  :: vel_wait ! the exchange of the velocities is to be waited for
    logical  :: fuse_srst ! Sr is computed in the kernel of St (3-D, with HEVI_FISSION)

    ! for implicit solver
#ifdef KAMAX
    real(RP) :: A0, A1
#else
    real(RP) :: A(KA)
#endif
    real(RP) :: B0, B1
    real(RP) :: fact
    real(RP) :: gfact
    real(RP) :: az, azj ! AREAZ_XY and J33G AREAZ_XY of the column
    real(RP) :: Sr(KA,IA,JA)
    real(RP) :: Sw(KA,IA,JA)
    real(RP) :: St(KA,IA,JA)

    ! column work arrays of the implicit solver
#ifdef KAMAX
    ! private to each gang and placed in the shared memory.
    ! The tridiagonal systems are solved in place: the right hand side Ci shares
    ! the array with the solution Co, and F1 is overwritten.
    real(RP) :: PT(KAMAX,HEVI_NCOL)
    real(RP) :: Co(KAMAX,HEVI_NCOL)
    real(RP) :: F1(KAMAX,HEVI_NCOL)
    real(RP) :: F2(KAMAX,HEVI_NCOL)
    real(RP) :: F3(KAMAX,HEVI_NCOL)
#define Ci Co
    integer  :: nc ! the number of the columns of the gang
    real(RP) :: vD, vT, vP, vM, vF, vZ ! the results, stored after all the loads
    ! for the partition method
#include "matrix_solver_tridiagonal_pm_decl.h"
#else
    real(RP) :: PT(KA,LSIZE)
    real(RP) :: Ci(KS:KE-1,LSIZE)
    real(RP) :: Co(KS:KE-1,LSIZE)
    real(RP) :: F1(KS:KE-1,LSIZE)
    real(RP) :: F2(KS:KE-1,LSIZE)
    real(RP) :: F3(KS:KE-1,LSIZE)
#endif

    ! for temporary variables
    real(RP) :: tmp

    ! the implicit level of CENTERED: Z = y0 + ths ( Y - y0 ) + dti k (see the description of the module)
    logical  :: centered ! IMPLICIT_SCHEME = "CENTERED"
    real(RP) :: ths      ! theta, the weight of the stage
    real(RP) :: omt      ! 1 - theta
    real(RP) :: dti      ! the time step of the implicit terms
    real(RP) :: rdti     ! dtrk / dti
    real(RP) :: dRT, dRD ! the changes of Theta and D from the stage to the implicit level
    integer  :: ipass, npass ! the passes over the blocks: 1 the equations of D, Z and Theta, 2 those of X and Y
    integer  :: ie1      ! IE+1 in 3-D, IS in 2-D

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

    integer :: IIS, IIE, JJS, JJE
    integer :: k, i, j, ii
    integer :: iss, iee
#if LSIZE == 1 && !defined(KAMAX)
    integer, parameter :: l = 1
#else
    integer  :: l
#endif


#if defined DEBUG || defined QUICKDEBUG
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
#endif


#ifdef PROFILE_FIPP
    call fipp_start()
#endif

#ifdef HEVI_FISSION
    ! only with HEVI_FISSION (OpenACC builds): faster on the GPU (GB200: 388 -> 266 us per call
    ! at 320x640x90); it was slower when tried on the CPU (Intel)
    fuse_srst = .not. TwoD
#else
    fuse_srst = .false.
#endif

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    ! the time level of the implicit terms (the same in every stage)
    centered = ATMOS_DYN_Tstep_short_fvm_hevi_centered
    if ( centered ) then
       if ( IMPLICIT_THETA < 0.0_RP ) then
          LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi",*) 'IMPLICIT_STAGE_WEIGHT of IMPLICIT_SCHEME = CENTERED is not', &
                                                        ' resolved: set the short time integrator up (ATMOS_DYN_setup)'
          call PRC_abort
       end if
       ths  = IMPLICIT_THETA
       omt  = 1.0_RP - ths
       dti  = omt * IMPLICIT_GAMMA * dt
       rdti = dtrk / dti
       npass = 2
    else
       ths  = 1.0_RP
       omt  = 0.0_RP
       dti  = dtrk
       rdti = 1.0_RP
       npass = 1
    end if

    ! the momentum fluxes for the history (ATMOS_DYN_store_momflx_nv): the fluxes integrated over the faces [N]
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
    !$acc        PROG0,PROG, &
    !$acc        DPRES0,RT2P,CORIOLI,num_diff,wdamp_coef,DDIV, &
    !$acc        CDZ,CDX,CDY,FDZ,FDX,FDY,RCDZ,RCDX,RCDY,RFDZ,RFDX,RFDY, &
    !$acc        PHI,GSQRT,J13G,J23G,MAPF,REF_dens,REF_rhot) &
    !$acc create(POTT,DPRES, &
    !$acc        qflx_hi, &
    !$acc        Sr,Sw,St)

#ifdef HIST_TEND
    !$acc data create(advcv_t,advch_t,pg_t,wdmp_t,ddiv_t,cf_t)
    if ( last ) then
       !$acc kernels async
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
    !$acc kernels async
    POTT(:,:,:) = UNDEF
    DPRES(:,:,:) = UNDEF

    qflx_hi (:,:,:,:) = UNDEF
    !$acc end kernels
#endif

    !##### velocities at the points of the momenta #####
    ! the momentum times the volume of its cell divided by the mass of the cell, the mean of the masses
    ! of the two cells at XYZ that it spans: in the new variables, X FDX / m1(I_UY), Y FDY / m2(I_XV) and Z DZW_XYW
    ! divided by the mean of the two D
    PROFILE_START("hevi_vel")
    call ATMOS_DYN_FVM_velocity_calc( MOMZ, MOMX, MOMY, DENS, & ! (in)
                                      FDX, FDY,               & ! (in)
                                      TwoD                    ) ! (in)

    ! VELX at i = IA and VELY at j = JA from the neighbour processes (also through the periodic boundaries).
    ! The exchange is posted here and waited for before the momentum equation (x) of the first block
    ! (vel_wait), so that it proceeds while the device computes the pressure, the continuity equation, the
    ! momentum equation (z), the thermodynamic equation and the implicit solver, which do not read VELX or VELY.
    call ATMOS_DYN_FVM_velocity_post( TwoD )
    vel_wait = .true.
    PROFILE_STOP("hevi_vel")

    ! BACKWARD: one pass over the blocks. CENTERED: two passes, the equations of D, Z and Theta (the implicit solver)
    ! of all the blocks, then the exchange of the pressure of the implicit level DPRES_N (the halos i = IE+1 and
    ! j = JE+1 only, which the equations of X and Y read), then the equations of X and Y of all the blocks with it
    do ipass = 1, npass

    if ( ipass == 2 ) then
       !$acc wait
       ! the exchange of the velocities first (it is waited for before any other exchange is posted)
       if ( vel_wait ) then
          call ATMOS_DYN_FVM_velocity_wait( MOMX, MOMY, DENS, & ! (in)
                                            BND_E, BND_N,     & ! (in)
                                            TwoD              ) ! (in)
          vel_wait = .false.
       end if

       ! the halos i = IE+1 (3-D only; IA = 1 in 2-D) and j = JE+1 are set to the pressure of the stage before the
       ! exchange, so that it is kept outside the non-periodic lateral boundaries (COMM_wait with FILL_BND = .false.)
       if ( .not. TwoD ) then
          !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ &
          !$omp shared(JS,JE,IE,KS,KE,DPRES_N,DPRES)
          !$acc kernels create(DPRES_N)
          do j = JS, JE+1
          do k = KS-1, KE+1
             DPRES_N(k,IE+1,j) = DPRES(k,IE+1,j)
          enddo
          enddo
          !$acc end kernels
       end if
       !$omp parallel do default(none) private(i,k) OMP_SCHEDULE_ &
       !$omp shared(IS,IE,JE,KS,KE,DPRES_N,DPRES)
       !$acc kernels create(DPRES_N)
       do i = IS, IE
       do k = KS-1, KE+1
          DPRES_N(k,i,JE+1) = DPRES(k,i,JE+1)
       enddo
       enddo
       !$acc end kernels

       call PROF_rapstart("DYN_HEVI_dpres_comm", 3)
       call COMM_vars_EN( DPRES_N(:,:,:), I_COMM_DPRES_N )
       call COMM_wait ( DPRES_N(:,:,:), I_COMM_DPRES_N, .false. )
       call PROF_rapend  ("DYN_HEVI_dpres_comm", 3)

       ! the momenta X and Y read the pressure of the implicit level (DPRES is not read by the first pass after this)
       ie1 = IE + 1
       if ( TwoD ) ie1 = IS
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JS,JE,IS,ie1,KS,KE,DPRES_N,DPRES)
       !$acc kernels create(DPRES_N)
       do j = JS, JE+1
       do i = IS, ie1
       do k = KS-1, KE+1
          DPRES(k,i,j) = DPRES_N(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

    if ( ipass == 1 ) then

       PROFILE_START("hevi_pres")
#ifdef HEVI_FISSION
       ! queue 1 starts after the work already queued on the default queue
       !$acc wait(acc_async_noval) async(1)
#endif
       ! RT2P is RT2P RVOL_XYZ, RHOT and REF_rhot are Theta and VOL_XYZ REF_rhot, and DENS is D
       ! (the density of the ghost levels below is D RVOL_XYZ)
       call calc_dpres_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPRES0, RT2P, RHOT, &
                           REF_rhot, DENS, PHI, RVOL_XYZ )
       PROFILE_STOP("hevi_pres")

       !##### continuity equation #####

       PROFILE_START("hevi_mflx_z")
       ! at (x, y, w)
       if ( TwoD ) then
          ! 2-D: the part of J23G from Y [kg/s] (C23A_XVW, C23B_XVW) and num_diff integrated over
          ! the face, and in the same kernel the mass flux advecting the momenta, mfZ, for j = JJS to JJE+1
          ! (0 at KS-1 and KE): the explicit part of the vertical mass flux of the stage, Z included
          call calc_mflx_z_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, mfZ, MOMY, MOMZ, &
                                  num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
       else
          ! the parts of J13G and J23G from X and Y [kg/s] (C13A_UYW, ..., C23B_XVW) and num_diff
          ! integrated over the face, and in the same kernel the mass flux advecting the momenta, mfZ, for
          ! i = IIS to IIE+1, j = JJS to JJE+1 (0 at KS-1 and KE): the explicit part of the vertical mass flux
          ! of the stage, Z included, as for the faces of the next block or process
          call calc_mflx_z_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, mfZ, MOMX, MOMY, &
                               MOMZ, num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
                               RMAPF )

          !$omp parallel do default(shared) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j)
#ifdef HEVI_FISSION
          !$acc kernels async(1)
#else
          !$acc kernels async
#endif
          do j = JJS, JJE
          do i = IIS, IIE
             mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
             mflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       PROFILE_STOP("hevi_mflx_z")

       if ( .not. TwoD ) then
          PROFILE_START("hevi_mflx_x")
          iss = max(IIS-1,IS-IFS_OFF)
          iee = min(IIE,IEH)
          ! at (u, y, z): X + num_diff [kg/s], and in the same kernel the mass flux advecting the momenta, mfX,
          ! for i = IIS-1 to IIE+1, j = JJS to JJE+1 (0 at KS-1 and KE+1, set at the setup): mflx_hi where it
          ! is computed here (iss to iee, JJS to JJE) or held at the lateral boundary (in any block; the rows and
          ! the columns toward a neighbour process are given by the large step), and the same expression
          ! elsewhere (the faces of the next block or process), so that a face has the same value in all the
          ! blocks and the processes. The held faces are outside iss to iee.
          call ATMOS_DYN_FVM_helper_mflx_x( KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE, &
                                            BND_W, BND_E, BND_N, ATMOS_DYN_FVM_helper_ASYNC, mfX, mflx_hi, &
                                            MOMX, num_diff )
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
          PROFILE_STOP("hevi_mflx_x")
       end if

       ! at (x, v, z)
       ! Y + num_diff [kg/s], and in the same kernel mfY, for i = IIS to IIE+1 (IS in 2-D), j = JJS-1 to JJE+1,
       ! as mfX above
       jss = max(JJS-1,JS-JFS_OFF)
       jee = min(JJE,JEH)
       iee1 = IIE + 1
       if ( TwoD ) iee1 = IS
       call ATMOS_DYN_FVM_helper_mflx_y( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, JE, &
                                         BND_S, BND_N, BND_E, ATMOS_DYN_FVM_helper_ASYNC, mfY, mflx_hi, MOMY, &
                                         num_diff )
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       ! The mass fluxes advecting the momenta, through the faces of the cells at XYZ [kg/s]: mfX and
       ! mfY are computed with mflx_hi above, and mfZ with the vertical mass flux (also in 2-D).

       !--- update density
       PROFILE_START("hevi_sr")
#ifdef HEVI_FISSION
       ! DPRES and mflx_hi(:,:,:,ZDIR) boundaries are computed on queue 1
       !$acc wait(1) async
#endif
       if ( TwoD ) then
          ! the convergence of the mass fluxes [kg/s] (no metric)
          call calc_sr_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, DENS_t, Sr )
       else if ( .not. fuse_srst ) then
          call calc_sr_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DENS_t, Sr )
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       PROFILE_STOP("hevi_sr")

       !##### momentum equation (z) #####


       ! at (x, y, z)
       ! note that z-index is added by -1
       PROFILE_START("hevi_momz_qflxzj")
       call ATMOS_DYN_FVM_fluxMFZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELZ, num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       PROFILE_STOP("hevi_momz_qflxzj")

       ! at (u, y, w)
       if ( .not. TwoD ) then
       PROFILE_START("hevi_momz_qflxhi_x")
       call ATMOS_DYN_FVM_fluxMFX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELZ, num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       PROFILE_STOP("hevi_momz_qflxhi_x")
       end if

       ! at (x, v, w)
       PROFILE_START("hevi_momz_qflxhi_y")
       call ATMOS_DYN_FVM_fluxMFY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELZ, num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       PROFILE_STOP("hevi_momz_qflxhi_y")
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,ZDIR), qflx_hi, ZDIR, 1.0_RP, .false., &
                                                         KE-1, TwoD, IIS, IIE, JJS, JJE )
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMZ), advch_t(:,:,:,I_MOMZ), qflx_hi, RVOL_XYW, &
                                         1.0_RP, .false., KS, KE-1, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif


       !--- update momentum(z)
       PROFILE_START("hevi_sw")
       ! the fluxes are integrated over the faces: the convergence times J33G AREAZ_XY divided by the volume of
       ! the cell (the equation of Z); the divergence damping times J33G AREAZ_XY is VOL_XYW times the difference
       if ( TwoD ) then
          call ATMOS_DYN_FVM_helper_sw_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, ATMOS_DYN_FVM_helper_ASYNC, dtrk, &
                                           divdmp_coef, Sw, qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, &
                                           VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
                                           , last, wdmp_t, ddiv_t(:,:,:,1) &
#endif
                                           )
       else
          call ATMOS_DYN_FVM_helper_sw( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, ATMOS_DYN_FVM_helper_ASYNC, &
                                        dtrk, divdmp_coef, Sw, qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, &
                                        AREAZJ_XY, VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
                                        , last, wdmp_t, ddiv_t(:,:,:,1) &
#endif
                                        )
       end if
       PROFILE_STOP("hevi_sw")
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif


       !##### Thermodynamic Equation #####

       call ATMOS_DYN_FVM_helper_pott( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO, &
                                       ATMOS_DYN_FVM_helper_ASYNC, RHOT, DENS, POTT )
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       ! the fluxes of Theta [K kg/s]: the mass fluxes and num_diff are integrated over the faces (no GSQRT)

       ! at (x, y, w)
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( tflx_hi(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added

       ! at (u, y, z)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ( tflx_hi(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added

       ! at (x, v, z)
       call ATMOS_DYN_FVM_fluxMFY_XYZ( tflx_hi(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added


       PROFILE_START("hevi_st")
       if ( TwoD ) then
          ! the convergence of the fluxes [K kg/s] (no metric)
          call calc_st_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, tflx_hi, RHOT_t, St )
       else if ( fuse_srst ) then
          ! Sr (skipped above) and St in one kernel (the convergences of the fluxes, no metric)
          call calc_srst_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DENS_t, Sr, tflx_hi, &
                             RHOT_t, St )
       else
          call calc_st_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, tflx_hi, RHOT_t, St )
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       PROFILE_STOP("hevi_st")

       ! implicit solver

       PROFILE_START("hevi_solver")

       call PROF_rapstart("DYN_HEVI", 3)

       if ( centered ) then
          fact = dti**2 * J33G
       else
          fact = dtrk**2 * J33G
       end if
       gfact = 0.5_RP * GRAV * fact

       ! the unknown is Z (MOMZ is Z, DENS is D, ...; see the description of the module)

#ifdef KAMAX
       ! All the steps of the implicit solver are done in a single kernel, in which
       ! each gang handles HEVI_NCOL columns along i. The column work arrays are
       ! private to the gang and have the fixed size KAMAX, so that they are placed
       ! in the shared memory. The coefficients and the results are computed for one
       ! column after another with the vector lanes along k, while the tridiagonal
       ! systems are solved with one chunk of rows on each lane (partition method).
       ! In the latter, the lanes for the different columns access the work arrays
       ! with the stride KAMAX, which is odd to avoid bank conflicts.
       ! The loads from the device memory dominate the time of this kernel: each
       ! vector loop waits for its loads, so the coefficients and the right-hand side
       ! are computed in one loop, and so are all the updates after the solve, in
       ! which the loads of the inner levels are written before their stores (a load
       ! after a store of the same iteration waits for the earlier loads; issue #4256).
       !$acc parallel vector_length(32) async create(DPRES_N)
       !$acc loop gang collapse(2) private(i,nc,PT,Co,F1,F2,F3)
       do j = JJS, JJE
       do ii = IIS, IIE, HEVI_NCOL
          ! without the cache directive, the multi-dimensional work arrays are not placed in the shared memory
          !$acc cache(PT,Co,F1,F2,F3)
          nc = min( HEVI_NCOL, IIE-ii+1 )

          ! the upwind direction from Z (the sign of MOMZ)
          !$acc loop seq
          do l = 1, nc
             i = ii + l - 1
             call ATMOS_DYN_FVM_flux_valueW_Z( PT(:,l), & ! (out)
                  MOMZ(:,i,j), POTT(:,i,j), GSQRT(:,i,j,I_XYZ), & ! (in)
                  CDZ )
          end do

          ! Note: F3(KS,l) (the sub-diagonal of the first row) and F1(KE-1,l)
          !       (the super-diagonal of the last row) are deliberately left
          !       unset. They are outside the tridiagonal system and none of
          !       the solvers used below reads them.
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i,az,azj,tmp,A0,A1,B0,B1,pg)
          do k = KS, KE-1
             i = ii + l - 1
             ! the area of the face normal to z without J33G, and with it (constant in the column)
             az  = AREAZ_XY (i,j)
             azj = AREAZJ_XY(i,j)
             ! the coefficients of MOMZ: RFDZ RGSQRT_XYW = AREAZ_XY RVOL_XYW, RCDZ RGSQRT_XYZ = AREAZ_XY RVOL_XYZ,
             ! and RCDZ RT2P RGSQRT_XYZ = AREAZ_XY RT2P (RT2P is RT2P RVOL_XYZ here)
             tmp = fact * azj * RVOL_XYW(k,i,j)
             A0 = RT2P(k  ,i,j) * az * tmp
             A1 = RT2P(k+1,i,j) * az * tmp
             B0 = gfact * az * RVOL_XYZ(k  ,i,j)
             B1 = gfact * az * RVOL_XYZ(k+1,i,j)
             if ( k < KE-1 ) &
             F1(k,l) =        - ( PT(k+1,l) *   A1      + B1      )
             F2(k,l) = 1.0_RP + ( PT(k  ,l) * ( A1+A0 ) + B1 - B0 )
             if ( k > KS ) &
             F3(k,l) =        - ( PT(k-1,l) *      A0        - B0 )

             ! the right-hand side of Z: the pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW, and the buoyancy
             ! with the densities ( D - REF_dens + dt Sr ) RVOL_XYZ (the deviation is the difference of the stored arrays)
             if ( .not. centered ) then
                ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                pg = - ( DPRES(k+1,i,j) + RT2P(k+1,i,j)*dtrk*St(k+1,i,j) &
                       - DPRES(k  ,i,j) - RT2P(k  ,i,j)*dtrk*St(k  ,i,j) ) &
                       * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj &
                       * ( ( DENS(k+1,i,j) - REF_dens(k+1,i,j) + Sr(k+1,i,j) * dtrk ) * RVOL_XYZ(k+1,i,j) &
                         + ( DENS(k  ,i,j) - REF_dens(k  ,i,j) + Sr(k  ,i,j) * dtrk ) * RVOL_XYZ(k  ,i,j) )
                Ci(k,l) = MOMZ(k,i,j) + dtrk * ( pg + Sw(k,i,j) )
             else
                ! CENTERED: the base y0 + theta ( Y - y0 ) of Z, D and Theta (the pressure DPRES - ( 1 - theta ) RT2P
                ! ( Theta - Theta0 )) and the explicit tendencies times dti
                pg = - ( DPRES(k+1,i,j) &
                         + RT2P(k+1,i,j) * ( dti * St(k+1,i,j) - omt * ( RHOT(k+1,i,j) - RHOT0(k+1,i,j) ) ) &
                       - DPRES(k  ,i,j) &
                         - RT2P(k  ,i,j) * ( dti * St(k  ,i,j) - omt * ( RHOT(k  ,i,j) - RHOT0(k  ,i,j) ) ) ) &
                       * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj &
                       * ( ( DENS(k+1,i,j) - REF_dens(k+1,i,j) &
                           + ( dti * Sr(k+1,i,j) - omt * ( DENS(k+1,i,j) - DENS0(k+1,i,j) ) ) ) * RVOL_XYZ(k+1,i,j) &
                         + ( DENS(k  ,i,j) - REF_dens(k  ,i,j) &
                           + ( dti * Sr(k  ,i,j) - omt * ( DENS(k  ,i,j) - DENS0(k  ,i,j) ) ) ) * RVOL_XYZ(k  ,i,j) )
                Ci(k,l) = MOMZ0(k,i,j) + ths * ( MOMZ(k,i,j) - MOMZ0(k,i,j) ) + dti * ( pg + Sw(k,i,j) )
             end if
          end do
          end do

          ! The tridiagonal systems are solved in place by the partition method.
#define TDPM_UD(k,l) F1(k,l)
#define TDPM_MD(k,l) F2(k,l)
#define TDPM_LD(k,l) F3(k,l)
#define TDPM_X(k,l)  Co(k,l)
#define TDPM_KS      KS
#define TDPM_KE      (KE-1)
#define TDPM_NC      nc
#define TDPM_NPART   HEVI_NPART
#include "matrix_solver_tridiagonal_pm.h"

#ifdef DEBUG_HEVI2HEVE
          ! for debug (change to explicit integration): Z is MOMZ in the fluxes and in D and Theta
          if ( .not. centered ) then
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i)
          do k = KS, KE-1
             i = ii + l - 1
             Co(k,l) = MOMZ(k,i,j)
          end do
          end do
          end if
#endif

          ! The fluxes and Z (k < KE), D and Theta, and the pressure of the implicit level (CENTERED).
          ! The levels KS and KE of D and Theta, at which Co at KS-1 and KE are zero, are computed as
          ! the inner levels.
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i,azj,advcv,dRT,dRD,vD,vT,vP,vM,vF,vZ)
          do k = KS, KE
             i = ii + l - 1
             ! D and Theta: the differences of the fluxes (no metric)
             advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) &
                       - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) )
             vD = DENS0(k,i,j) + dtrk * ( advcv + Sr(k,i,j) )
             advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) * PT(min(k,KE-1),l) &
                       - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) * PT(max(k-1,KS),l) )
             vT = RHOT0(k,i,j) + dtrk * ( advcv + St(k,i,j) )
             ! CENTERED: the pressure of the implicit level from the increment of Theta (the pressure of the
             ! right-hand side of the solver plus dti RT2P times the divergence of the vertical flux of Theta),
             ! read by X and Y
             if ( centered ) &
             vP = DPRES(k,i,j) &
                + RT2P(k,i,j) * ( dti * ( advcv + St(k,i,j) ) - omt * ( RHOT(k,i,j) - RHOT0(k,i,j) ) )
             if ( k < KE ) then
                ! z-flux: Co is Z [kg/s]
                vM = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                vF = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                if ( .not. centered ) then
#ifdef DEBUG_HEVI2HEVE
                   ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                   azj = AREAZJ_XY(i,j)
                   vZ = MOMZ0(k,i,j) &
                      + dtrk*( &
                      - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( azj * azj * RVOL_XYW(k,i,j) ) &
                      - GRAV * 0.5_RP * azj * ( (DENS(k,i,j)-REF_dens(k,i,j)) * RVOL_XYZ(k,i,j) &
                                              + (DENS(k+1,i,j)-REF_dens(k+1,i,j)) * RVOL_XYZ(k+1,i,j) ) &
                      + Sw(k,i,j) )
#else
                   ! z-momentum
                   vZ = MOMZ0(k,i,j) + ( Co(k,l) - MOMZ(k,i,j) )
#endif
                else
                   ! CENTERED: Co is Z of the implicit level, and the tendency is ( Z - base ) / dti
                   vZ = MOMZ0(k,i,j) &
                      + rdti * ( Co(k,l) - MOMZ0(k,i,j) - ths * ( MOMZ(k,i,j) - MOMZ0(k,i,j) ) )
                end if
             end if

             DENS_RK(k,i,j) = vD
             RHOT_RK(k,i,j) = vT
             if ( centered ) DPRES_N(k,i,j) = vP
             if ( k < KE ) then
                mflx_hi(k,i,j,ZDIR) = vM
                tflx_hi(k,i,j,ZDIR) = vF
                MOMZ_RK(k,i,j) = vZ
             else
                MOMZ_RK(KE,i,j) = 0.0_RP
             end if
             if ( k == KS ) MOMZ_RK(KS-1,i,j) = 0.0_RP

             ! CENTERED: the levels below and above the domain as in calc_dpres_nv, with the changes of Theta at
             ! KS+1 (KE-1) and of D at KS (KE) to the implicit level
             if ( centered .and. k == KS ) then
                advcv = - ( merge( Co(min(KS+1,KE-1),l) * PT(min(KS+1,KE-1),l), 0.0_RP, KS+1 < KE ) &
                          - Co(KS,l) * PT(KS,l) )
                dRT = dti * ( advcv + St(KS+1,i,j) ) - omt * ( RHOT(KS+1,i,j) - RHOT0(KS+1,i,j) )
                dRD = dti * ( - Co(KS,l) + Sr(KS,i,j) ) - omt * ( DENS(KS,i,j) - DENS0(KS,i,j) )
                DPRES_N(KS-1,i,j) = DPRES(KS-1,i,j) + RT2P(KS+1,i,j) * dRT &
                                  - ( dRD * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
             end if
             if ( centered .and. k == KE ) then
                advcv = - ( Co(KE-1,l) * PT(KE-1,l) &
                          - merge( Co(max(KE-2,KS),l) * PT(max(KE-2,KS),l), 0.0_RP, KE-1 > KS ) )
                dRT = dti * ( advcv + St(KE-1,i,j) ) - omt * ( RHOT(KE-1,i,j) - RHOT0(KE-1,i,j) )
                dRD = dti * ( Co(KE-1,l) + Sr(KE,i,j) ) - omt * ( DENS(KE,i,j) - DENS0(KE,i,j) )
                DPRES_N(KE+1,i,j) = DPRES(KE+1,i,j) + RT2P(KE-1,i,j) * dRT &
                                  - ( dRD * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
             end if
          end do
          end do

          ! check_equation is not run in OpenACC builds: making it a device routine
          ! (print/stop in place of LOG_ERROR/PRC_abort) crashed the compiler
          ! (nvfortran 25.1: fort2 TERMINATED by signal 11)
#if defined(DEBUG) && ! defined(_OPENACC)
          do l = 1, nc
             i = ii + l - 1
             azj = AREAZJ_XY(i,j)
             call check_equation_nv( &
                  Co(KS:KE-1,l), PT(KS:KE-1,l), &
                  DENS(:,i,j), MOMZ(:,i,j), RHOT(:,i,j), DPRES(:,i,j), &
                  REF_dens(:,i,j), &
                  Sr(:,i,j), Sw(:,i,j), St(:,i,j), &
                  azj, RVOL_XYZ(:,i,j), RVOL_XYW(:,i,j), &
                  RT2P(:,i,j), &
                  dtrk, i, j, &
                  DENS0(:,i,j), DENS_RK(:,i,j), RHOT0(:,i,j), RHOT_RK(:,i,j), &
                  MOMZ0(:,i,j), centered, ths, dti )
          end do
#endif

       enddo
       enddo
       !$acc end parallel
#else
       !OCL INDEPENDENT
!OCL PREFETCH_SEQUENTIAL(SOFT)
#ifndef __GFORTRAN__
       !$omp parallel do default(none) OMP_SCHEDULE_ &
       !$omp private(k,i,j,ii,A,B0,B1,pg,advcv,tmp,az,azj,dRT,dRD) &
#if LSIZE != 1
       !$omp private(l) &
#endif
       !$omp private(PT,Ci,Co,F1,F2,F3) &
#if defined DEBUG || defined QUICKDEBUG
       !$omp shared(UNDEF) &
#endif
       !$omp shared(JJS,JJE,IIS,IIE,KA,KMAX,KS,KE) &
       !$omp shared(mflx_hi,tflx_hi,MOMZ_RK,MOMZ0) &
       !$omp shared(DENS_RK,RHOT_RK,DENS0,RHOT0,DENS,MOMZ,POTT,DPRES) &
       !$omp shared(GRAV,dtrk,fact,gfact,REF_dens,Sr,Sw,St,RT2P) &
       !$omp shared(RHOT,PHI,DPRES_N,centered,ths,omt,dti,rdti) &
       !$omp shared(ATMOS_DYN_FVM_flux_valueW_Z) &
       !$omp shared(GSQRT,J33G,CDZ) &
       !$omp shared(RVOL_XYZ,RVOL_XYW,AREAZ_XY,AREAZJ_XY)
#else
       !$omp parallel do default(shared) private(i,j,k,ii) OMP_SCHEDULE_ &
#if LSIZE != 1
       !$omp private(l) &
#endif
       !$omp private(PT,Ci,Co,F1,F2,F3) &
       !$omp private(A,B0,B1,pg,advcv,tmp,az,azj,dRT,dRD)
#endif
       do j = JJS, JJE
#if LSIZE == 1
       do i = IIS, IIE
#else
       do ii = IIS, IIE, HEVI_NCOL
#if defined DEBUG || defined QUICKDEBUG
    PT(:,:) = UNDEF
    Ci(:,:) = UNDEF
    Co(:,:) = UNDEF

    F1(:,:) = UNDEF
    F2(:,:) = UNDEF
    F3(:,:) = 0.0_RP
#endif

          do l = 1, min( HEVI_NCOL, IIE-ii+1 )
             i = ii + l - 1
#endif

             ! the upwind direction from Z (the sign of MOMZ)
             call ATMOS_DYN_FVM_flux_valueW_Z( PT(:,l), & ! (out)
                  MOMZ(:,i,j), POTT(:,i,j), GSQRT(:,i,j,I_XYZ), & ! (in)
                  CDZ )
             ! the area of the face normal to z without J33G, and with it (constant in the column)
             az  = AREAZ_XY (i,j)
             azj = AREAZJ_XY(i,j)

             ! Note: F3(KS,l) (the sub-diagonal of the first row) and F1(KE-1,l)
             !       (the super-diagonal of the last row) are deliberately left
             !       unset. They are outside the tridiagonal system and none of
             !       the solvers used below reads them.
             ! the coefficients of MOMZ: RFDZ RGSQRT_XYW = AREAZ_XY RVOL_XYW, RCDZ RGSQRT_XYZ = AREAZ_XY RVOL_XYZ,
             ! and RCDZ RT2P RGSQRT_XYZ = AREAZ_XY RT2P (RT2P is RT2P RVOL_XYZ here)
             do k = KS, KE
                A(k) = RT2P(k,i,j) * azj
             enddo

             ! gravity term: the density at the half level is the mean of the two levels, as in the right-hand side
             tmp = fact * az * RVOL_XYW(KS,i,j)
             B0 = gfact * az * RVOL_XYZ(KS  ,i,j)
             B1 = gfact * az * RVOL_XYZ(KS+1,i,j)
             ! F1(KS,l) and F3(KE-1,l) are outside the system when KMAX = 2 (KS = KE-1), and PT(KE)
             ! and PT(KS-1) are not set (issue #3871)
             if ( KE-1 > KS ) &
             F1(KS,l) =        - ( PT(KS+1,l) *   A(KS+1)         * tmp + B1      )
             F2(KS,l) = 1.0_RP + ( PT(KS  ,l) * ( A(KS+1)+A(KS) ) * tmp + B1 - B0 )
             do k = KS+1, KE-2
                tmp = fact * az * RVOL_XYW(k,i,j)
                B0 = B1
                B1 = gfact * az * RVOL_XYZ(k+1,i,j)
                F1(k,l) =        - ( PT(k+1,l) *   A(k+1)        * tmp + B1      )
                F2(k,l) = 1.0_RP + ( PT(k  ,l) * ( A(k+1)+A(k) ) * tmp + B1 - B0 )
                F3(k,l) =        - ( PT(k-1,l) *          A(k)   * tmp      - B0 )
             enddo
             tmp = fact * az * RVOL_XYW(KE-1,i,j)
             B0 = gfact * az * RVOL_XYZ(KE-1,i,j) ! not B1 of the previous row, which is the row KS if KMAX = 2
             B1 = gfact * az * RVOL_XYZ(KE  ,i,j)
             F2(KE-1,l) = 1.0_RP + ( PT(KE-1,l) * ( A(KE)+A(KE-1) ) * tmp + B1 - B0 )
             if ( KE-1 > KS ) &
             F3(KE-1,l) =        - ( PT(KE-2,l) *         A(KE-1)  * tmp      - B0 )

             ! the right-hand side of Z: the pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW, and the buoyancy
             ! with the densities ( D - REF_dens + dt Sr ) RVOL_XYZ (the deviation is the difference of the stored arrays)
             if ( .not. centered ) then
             do k = KS, KE-1
                ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                pg = - ( DPRES(k+1,i,j) + RT2P(k+1,i,j)*dtrk*St(k+1,i,j) &
                       - DPRES(k  ,i,j) - RT2P(k  ,i,j)*dtrk*St(k  ,i,j) ) &
                       * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj &
                       * ( ( DENS(k+1,i,j) - REF_dens(k+1,i,j) + Sr(k+1,i,j) * dtrk ) * RVOL_XYZ(k+1,i,j) &
                         + ( DENS(k  ,i,j) - REF_dens(k  ,i,j) + Sr(k  ,i,j) * dtrk ) * RVOL_XYZ(k  ,i,j) )
                Ci(k,l) = MOMZ(k,i,j) + dtrk * ( pg + Sw(k,i,j) )
             enddo
             else
             ! CENTERED: the base y0 + theta ( Y - y0 ) of Z, D and Theta (the pressure DPRES - ( 1 - theta ) RT2P
             ! ( Theta - Theta0 )) and the explicit tendencies times dti
             do k = KS, KE-1
                pg = - ( DPRES(k+1,i,j) &
                         + RT2P(k+1,i,j) * ( dti * St(k+1,i,j) - omt * ( RHOT(k+1,i,j) - RHOT0(k+1,i,j) ) ) &
                       - DPRES(k  ,i,j) &
                         - RT2P(k  ,i,j) * ( dti * St(k  ,i,j) - omt * ( RHOT(k  ,i,j) - RHOT0(k  ,i,j) ) ) ) &
                       * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj &
                       * ( ( DENS(k+1,i,j) - REF_dens(k+1,i,j) &
                           + ( dti * Sr(k+1,i,j) - omt * ( DENS(k+1,i,j) - DENS0(k+1,i,j) ) ) ) * RVOL_XYZ(k+1,i,j) &
                         + ( DENS(k  ,i,j) - REF_dens(k  ,i,j) &
                           + ( dti * Sr(k  ,i,j) - omt * ( DENS(k  ,i,j) - DENS0(k  ,i,j) ) ) ) * RVOL_XYZ(k  ,i,j) )
                Ci(k,l) = MOMZ0(k,i,j) + ths * ( MOMZ(k,i,j) - MOMZ0(k,i,j) ) + dti * ( pg + Sw(k,i,j) )
             enddo
             end if

#if LSIZE == 1
             call MATRIX_SOLVER_tridiagonal_1D_CR( KMAX-1, 1, KMAX-1, &
                                                   F1(:,1), F2(:,1), F3(:,1), & ! (in)
                                                   Ci(:,1),                   & ! (in)
                                                   Co(:,1)                    ) ! (out)
#else
          end do

          call MATRIX_SOLVER_tridiagonal( KMAX-1, 1, KMAX-1, &
                                          F1(:,:), F2(:,:), F3(:,:), & ! (in)
                                          Ci(:,:),                   & ! (in)
                                          Co(:,:)                    ) ! (out)

          do l = 1, min( HEVI_NCOL, IIE-ii+1 )
             i = ii + l - 1
#endif
             azj = AREAZJ_XY(i,j) ! for the column of this l

             if ( .not. centered ) then
!OCL NORECURRENCE
             do k = KS, KE-1
#ifdef DEBUG_HEVI2HEVE
                ! for debug (change to explicit integration)
                Co(k,l) = MOMZ(k,i,j)
                mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
                     + dtrk*( &
                     - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj * ( (DENS(k,i,j)-REF_dens(k,i,j)) * RVOL_XYZ(k,i,j) &
                                             + (DENS(k+1,i,j)-REF_dens(k+1,i,j)) * RVOL_XYZ(k+1,i,j) ) &
                     + Sw(k,i,j) )
#else
                ! z-flux: Co is Z [kg/s]
                mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                ! z-momentum
                MOMZ_RK(k,i,j) = MOMZ0(k,i,j) + ( Co(k,l) - MOMZ(k,i,j) )
#endif
             enddo
             else
             ! CENTERED: Co is Z of the implicit level, and the tendency is ( Z - base ) / dti
             do k = KS, KE-1
                mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
                               + rdti * ( Co(k,l) - MOMZ0(k,i,j) - ths * ( MOMZ(k,i,j) - MOMZ0(k,i,j) ) )
             enddo
             end if
             MOMZ_RK(KS-1,i,j) = 0.0_RP
             MOMZ_RK(KE  ,i,j) = 0.0_RP

             ! D and Theta: the differences of the fluxes (no metric)
             ! The levels KS and KE, at which Co at KS-1 and KE are zero, are computed in
             ! the loop for the inner levels.
!OCL NORECURRENCE
             do k = KS, KE
                advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) &
                          - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) )
                DENS_RK(k,i,j) = DENS0(k,i,j) + dtrk * ( advcv + Sr(k,i,j) )
                advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) * PT(min(k,KE-1),l) &
                          - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) * PT(max(k-1,KS),l) )
                RHOT_RK(k,i,j) = RHOT0(k,i,j) + dtrk * ( advcv + St(k,i,j) )
             end do

             if ( centered ) then
             ! the pressure of the implicit level from the increment of Theta (the pressure of the right-hand side of
             ! the solver plus dti RT2P times the divergence of the vertical flux of Theta), read by X and Y
!OCL NORECURRENCE
             do k = KS, KE
                advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) * PT(min(k,KE-1),l) &
                          - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) * PT(max(k-1,KS),l) )
                DPRES_N(k,i,j) = DPRES(k,i,j) &
                               + RT2P(k,i,j) * ( dti * ( advcv + St(k,i,j) ) - omt * ( RHOT(k,i,j) - RHOT0(k,i,j) ) )
             end do
             ! the levels below and above the domain as in calc_dpres_nv, with the changes of Theta at KS+1 (KE-1)
             ! and of D at KS (KE) to the implicit level
             advcv = - ( merge( Co(min(KS+1,KE-1),l) * PT(min(KS+1,KE-1),l), 0.0_RP, KS+1 < KE ) &
                       - Co(KS,l) * PT(KS,l) )
             dRT = dti * ( advcv + St(KS+1,i,j) ) - omt * ( RHOT(KS+1,i,j) - RHOT0(KS+1,i,j) )
             dRD = dti * ( - Co(KS,l) + Sr(KS,i,j) ) - omt * ( DENS(KS,i,j) - DENS0(KS,i,j) )
             DPRES_N(KS-1,i,j) = DPRES(KS-1,i,j) + RT2P(KS+1,i,j) * dRT &
                               - ( dRD * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
             advcv = - ( Co(KE-1,l) * PT(KE-1,l) &
                       - merge( Co(max(KE-2,KS),l) * PT(max(KE-2,KS),l), 0.0_RP, KE-1 > KS ) )
             dRT = dti * ( advcv + St(KE-1,i,j) ) - omt * ( RHOT(KE-1,i,j) - RHOT0(KE-1,i,j) )
             dRD = dti * ( Co(KE-1,l) + Sr(KE,i,j) ) - omt * ( DENS(KE,i,j) - DENS0(KE,i,j) )
             DPRES_N(KE+1,i,j) = DPRES(KE+1,i,j) + RT2P(KE-1,i,j) * dRT &
                               - ( dRD * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
             end if
#ifdef DEBUG
             call check_equation_nv( &
                  Co(KS:KE-1,l), PT(KS:KE-1,l), &
                  DENS(:,i,j), MOMZ(:,i,j), RHOT(:,i,j), DPRES(:,i,j), &
                  REF_dens(:,i,j), &
                  Sr(:,i,j), Sw(:,i,j), St(:,i,j), &
                  azj, RVOL_XYZ(:,i,j), RVOL_XYW(:,i,j), &
                  RT2P(:,i,j), &
                  dtrk, i, j, &
                  DENS0(:,i,j), DENS_RK(:,i,j), RHOT0(:,i,j), RHOT_RK(:,i,j), &
                  MOMZ0(:,i,j), centered, ths, dti )
#endif

#if LSIZE > 1
          end do
#endif

       enddo
       enddo
#endif

#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif


       call PROF_rapend("DYN_HEVI", 3)

       PROFILE_STOP("hevi_solver")

    end if ! ipass == 1

    if ( ipass == npass ) then

       !##### momentum equation (x) #####

       if ( vel_wait ) then
          ! the exchange of the velocities posted before the blocks (first block only), and VELX at i = IA and
          ! VELY at j = JA at the lateral boundaries of the domain
          call ATMOS_DYN_FVM_velocity_wait( MOMX, MOMY, DENS, & ! (in)
                                            BND_E, BND_N,     & ! (in)
                                            TwoD              ) ! (in)
          vel_wait = .false.
       end if

       PROFILE_START("hevi_momx")

       ! at (u, y, w)
       call ATMOS_DYN_FVM_fluxMFZ_UYZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELX, num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (x, y, z)
       ! note that x-index is added by -1
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_UYZ( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELX, num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (u, v, z)
       call ATMOS_DYN_FVM_fluxMFY_UYZ( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELX, num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,XDIR), qflx_hi, XDIR, 1.0_RP, .false., &
                                                         KE, TwoD, IIS, IIE, JJS, JJE )
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = min(IIE,IEH)
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMX), advch_t(:,:,:,I_MOMX), qflx_hi, RVOL_UYZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif


       !--- update momentum(x)
       ! the equation of X: the fluxes are integrated over the faces, the convergence times AREAX_UYZ divided by
       ! the volume of the cell of MOMX (m1 / FDX in 3-D); the pressure gradient times AREAX_UYZ / GSQRT(I_UYZ)
       ! (CDZ CDY / m2); the Coriolis and metric terms: Y averaged to the u point, times the width in y, the
       ! area of the face and divided by the volume of the cell of MOMX; the divergence damping times VOL_UYZ
       if ( TwoD ) then
          call ATMOS_DYN_FVM_helper_momx_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, ATMOS_DYN_FVM_helper_ASYNC, &
                                             dtrk, MOMX_RK, MOMY, MOMX0, MOMX_t, VELX, VELY, AREAX_UYZ, &
                                             RVOL_UYZ, qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
                                             , last, cf_t(:,:,:,1) &
#endif
                                             )
       else
          iee = min(IIE,IEH)
          call ATMOS_DYN_FVM_helper_momx( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, ATMOS_DYN_FVM_helper_ASYNC, &
                                          dtrk, divdmp_coef, MOMX_RK, DPRES, MOMY, DDIV, MOMX0, MOMX_t, VELX, &
                                          VELY, VOL_UYZ, qflx_hi, RCDZ, RFDX, CDZ, CDY, MAPF, GSQRT, J13G, &
                                          COEF_CF_U, RMAPF, F2H_UYZ &
#ifdef HIST_TEND
                                          , last, pg_t(:,:,:,2), cf_t(:,:,:,1), ddiv_t(:,:,:,2) &
#endif
                                          )
       end if
       PROFILE_STOP("hevi_momx")
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !##### momentum equation (y) #####
       PROFILE_START("hevi_momy")

       ! at (x, v, w)
       call ATMOS_DYN_FVM_fluxMFZ_XVZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELY, num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (u, v, z)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XVZ( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELY, num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (x, y, z)
       ! note that y-index is added by -1
       call ATMOS_DYN_FVM_fluxMFY_XVZ( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELY, num_diff(:,:,:,I_MOMY,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
       if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,YDIR), qflx_hi, YDIR, 1.0_RP, .false., &
                                                         KE, TwoD, IIS, IIE, JJS, JJE )
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMY), advch_t(:,:,:,I_MOMY), qflx_hi, RVOL_XVZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, min(JJE,JEH) )
       end if
#endif


       !--- update momentum(y)
       ! the equation of Y: the fluxes are integrated over the faces, the convergence times AREAY_XVZ divided by
       ! the volume of the cell of MOMY (m2 / FDY); the pressure gradient times AREAY_XVZ / GSQRT(I_XVZ)
       ! (CDZ CDX / m1); the Coriolis and metric terms: X averaged to the v point, times the width in x, the
       ! area of the face and divided by the volume of the cell of MOMY; the divergence damping times VOL_XVZ
       if ( TwoD ) then
          call ATMOS_DYN_FVM_helper_momy_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, JEH, &
                                             ATMOS_DYN_FVM_helper_ASYNC, dtrk, divdmp_coef, MOMY_RK, DPRES, &
                                             MOMX, DDIV, MOMY0, MOMY_t, VELX, VOL_XVZ, qflx_hi, RCDZ, RFDY, &
                                             CDZ, CDX, MAPF, GSQRT, J23G, RMAPF, COEF_CF_V, F2H_XVZ &
#ifdef HIST_TEND
                                             , last, pg_t(:,:,:,3), cf_t(:,:,:,2), ddiv_t(:,:,:,3) &
#endif
                                             )
       else
          call ATMOS_DYN_FVM_helper_momy( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, &
                                          ATMOS_DYN_FVM_helper_ASYNC, dtrk, divdmp_coef, MOMY_RK, DPRES, MOMX, &
                                          DDIV, MOMY0, MOMY_t, VELX, VELY, VOL_XVZ, qflx_hi, RCDZ, RFDY, CDZ, &
                                          CDX, MAPF, GSQRT, J23G, COEF_CF_V, RMAPF, F2H_XVZ &
#ifdef HIST_TEND
                                          , last, pg_t(:,:,:,3), cf_t(:,:,:,2), ddiv_t(:,:,:,3) &
#endif
                                          )
       end if
       PROFILE_STOP("hevi_momy")
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    end if ! ipass == npass

    enddo
    enddo

    enddo ! ipass

#ifdef PROFILE_FIPP
       call fipp_stop()
#endif

    !$acc wait

#ifdef HIST_TEND
    if ( last ) then
       ! MOMZ_t_pg: the change of Z by the implicit solver (the pressure gradient and the buoyancy of the new level
       ! with BACKWARD, of the implicit level with CENTERED)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
          pg_t(k,i,j,1) = ( MOMZ_RK(k,i,j) - MOMZ0(k,i,j) ) / dtrk - Sw(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
       ! D and Theta from the final fluxes (the vertical ones with the new Z); the other terms in the units of the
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
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi
#ifdef KAMAX
#undef Ci
#endif


  !-----------------------------------------------------------------------------
  !> The explicit part of the vertical mass flux (mflx_hi) and the mass flux advecting the momenta mfZ
  !! (3-D); in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_mflx_z_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, mfZ, MOMX, MOMY, &
       MOMZ, num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(inout) :: mfZ(KA,IA,JA)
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
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,MOMX,MOMY,MOMZ,mflx_hi,mfZ,num_diff,CDX,CDY) &
    !$omp shared(C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW,RMAPF)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, IIE+1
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
       if ( i <= IIE .and. j <= JJE ) mflx_hi(k,i,j,ZDIR) = flx
       mfZ(k,i,j) = flx + MOMZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_mflx_z_nv

  !-----------------------------------------------------------------------------
  !> The explicit part of the vertical mass flux (mflx_hi) and the mass flux advecting the momenta mfZ
  !! (2-D); in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_mflx_z_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, mfZ, MOMY, MOMZ, &
       num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(inout) :: mfZ(KA,IA,JA)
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
    !$omp shared(JJS,JJE,IS,KS,KE,MOMY,MOMZ,mflx_hi,mfZ,num_diff,CDX,CDY,C23A_XVW,C23B_XVW) &
    !$omp shared(RMAPF)
    !$acc kernels async
    do j = JJS, JJE+1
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
          if ( j <= JJE ) mflx_hi(k,IS,j,ZDIR) = flx
          mfZ(k,IS,j) = flx + MOMZ(k,IS,j)
       enddo
       if ( j <= JJE ) then
          mflx_hi(KS-1,IS,j,ZDIR) = 0.0_RP
          mflx_hi(KE  ,IS,j,ZDIR) = 0.0_RP
       end if
    enddo
    !$acc end kernels

    return
  end subroutine calc_mflx_z_2d_nv

#ifdef DEBUG
  !-----------------------------------------------------------------------------
  !> check of the equations of the implicit solver, in the new variables: VECT is Z at the implicit level, DENS, MOMZ, RHOT
  !! are D, Z, Theta of the stage, REF_dens is VOL_XYZ REF_dens, RT2P is RT2P RVOL_XYZ, and Sr, Sw, St are the
  !! tendencies of D, Z, Theta; AREAZJ = J33G AREAZ_XY of the column. DENS_N and RHOT_N are the changes of D and Theta
  !! from the stage to the implicit level. dt is the time step of the stage dtrk (the update of D and Theta);
  !! with CENTERED (centered) the implicit level is y0 + ths ( Y - y0 ) + dti k (MOMZ0, D_O and T_O are y0), with
  !! BACKWARD Y + dt k
!OCL SERIAL
  subroutine check_equation_nv( &
       VECT, PT_W, &
       DENS, MOMZ, RHOT, DPRES, &
       REF_dens, &
       Sr, Sw, St, &
       AREAZJ, RVOL, RVOLW, &
       RT2P, &
       dt, i, j, &
       D_O, D_N, T_O, T_N, &
       MOMZ0, centered, ths, dti )
    use scale_const, only: &
         EPS => CONST_EPS, &
         GRAV => CONST_GRAV
    use scale_prc, only: &
         PRC_abort
    implicit none
    real(RP), intent(in) :: VECT(KS:KE-1)
    real(RP), intent(in) :: PT_W(KS:KE-1) ! potential temperature at the half levels used in the solver
    real(RP), intent(in) :: DENS(KA)
    real(RP), intent(in) :: MOMZ(KA)
    real(RP), intent(in) :: RHOT(KA)
    real(RP), intent(in) :: DPRES(KA)
    real(RP), intent(in) :: REF_dens(KA)
    real(RP), intent(in) :: Sr(KA)
    real(RP), intent(in) :: Sw(KA)
    real(RP), intent(in) :: St(KA)
    real(RP), intent(in) :: AREAZJ
    real(RP), intent(in) :: RVOL(KA)
    real(RP), intent(in) :: RVOLW(KA)
    real(RP), intent(in) :: RT2P(KA)
    real(RP), intent(in) :: dt
    integer , intent(in) :: i
    integer , intent(in) :: j
    real(RP), intent(in) :: D_O(KA) ! D (dD) before the update of the kernel
    real(RP), intent(in) :: D_N(KA) ! D (dD) after the update of the kernel
    real(RP), intent(in) :: T_O(KA) ! Theta (dTheta) before the update
    real(RP), intent(in) :: T_N(KA) ! Theta (dTheta) after the update
    real(RP), intent(in) :: MOMZ0(KA) ! Z of the step start
    logical,  intent(in) :: centered
    real(RP), intent(in) :: ths     ! theta of CENTERED
    real(RP), intent(in) :: dti     ! the time step of the implicit terms of CENTERED

    real(RP), parameter :: small = 1e-6_RP

    real(RP) :: dtz        ! the time step of the implicit terms
    real(RP) :: omt        ! 1 - theta (0 with BACKWARD)
    real(RP) :: MOMZ_B(KA) ! Z of the base of the implicit level

    real(RP) :: MOMZ_N(KA)
    real(RP) :: DENS_N(KA)
    real(RP) :: RHOT_N(KA)

    real(RP) :: PT(KA)

    real(RP) :: error, lhs, rhs, scale, pgt, bct, allow
    integer :: k


    do k = KS, KE-1
       MOMZ_N(k) = VECT(k)
    enddo
    MOMZ_N(:KS-1) = 0.0_RP
    MOMZ_N(KE:) = 0.0_RP

    PT(:) = 0.0_RP
    do k = KS, KE-1
       PT(k) = PT_W(k)
    enddo

    if ( centered ) then
       dtz = dti
       omt = 1.0_RP - ths
       do k = KS, KE-1
          MOMZ_B(k) = MOMZ0(k) + ths * ( MOMZ(k) - MOMZ0(k) )
       end do
    else
       dtz = dt
       omt = 0.0_RP
       do k = KS, KE-1
          MOMZ_B(k) = MOMZ(k)
       end do
    end if

    ! the changes from the stage to the implicit level (the increments, not the differences of the large D and Theta
    ! at the two times, which would lose the digits of the small changes of a cell integral)
    do k = KS, KE
       DENS_N(k) = dtz * ( - ( MOMZ_N(k) - MOMZ_N(k-1) ) + Sr(k) ) - omt * ( DENS(k) - D_O(k) )
       RHOT_N(k) = dtz * ( - ( MOMZ_N(k)*PT(k) - MOMZ_N(k-1)*PT(k-1) ) + St(k) ) - omt * ( RHOT(k) - T_O(k) )
    enddo

    ! the relative errors (the mass and the momentum of the cell are not of the order of 1);
    ! the rows of D and Theta: the update of the kernel (the new value less the old one) against the equation with
    ! the fluxes of the solver, relative to the terms of the equation; the rounding of the difference of the two
    ! stored values (a few epsilon of the values) is allowed
    do k = KS, KE
       lhs = ( D_N(k) - D_O(k) ) / dt
       rhs = - ( MOMZ_N(k) - MOMZ_N(k-1) ) + Sr(k)
       scale = max( abs(lhs), abs(MOMZ_N(k)) + abs(MOMZ_N(k-1)) + abs(Sr(k)) )
       allow = small * scale + 4.0_RP * epsilon(1.0_RP) * ( abs(D_N(k)) + abs(D_O(k)) ) / dt
       if ( abs( lhs - rhs ) > allow ) then
          LOG_ERROR("check_equation_nv",*)"D error", k, i, j, lhs - rhs, lhs, rhs, allow
          call PRC_abort
       endif
    enddo

    do k = KS, KE-1
       lhs = ( MOMZ_N(k) - MOMZ_B(k) ) / dtz
       ! the difference of the pressure of the stage and that of the changes separately (DPRES may be large)
       pgt = - ( ( DPRES(k+1) - DPRES(k) ) + ( RT2P(k+1) * RHOT_N(k+1) - RT2P(k) * RHOT_N(k) ) ) &
             * AREAZJ * AREAZJ * RVOLW(k)
       bct = - GRAV * AREAZJ * ( ( DENS(k+1) - REF_dens(k+1) + DENS_N(k+1) ) * RVOL(k+1) &
                               + ( DENS(k  ) - REF_dens(k  ) + DENS_N(k  ) ) * RVOL(k  ) ) * 0.5_RP
       rhs = pgt + bct + Sw(k)
       ! the solver adds the small changes to the pressure of the stage, whose rounding is included in the scale;
       ! the rounding of the difference of the two stored momenta (a few epsilon of the values) is allowed, as in the
       ! rows of D and Theta (a momentum near its turning point changes by much less than its value)
       scale = max( abs(lhs), abs(pgt), abs(bct), abs(Sw(k)), &
                    small * abs( DPRES(k+1) + DPRES(k) ) * AREAZJ * AREAZJ * RVOLW(k) )
       allow = small * scale + 4.0_RP * epsilon(1.0_RP) * ( abs(MOMZ_N(k)) + abs(MOMZ_B(k)) ) / dtz
       if ( scale > 0.0_RP ) then
          error = ( lhs - rhs ) / scale
       else
          error = 0.0_RP
       end if
       if ( abs( lhs - rhs ) > allow ) then
          LOG_ERROR("check_equation_nv",*)"Z error", k, i, j, error, lhs, rhs
          LOG_ERROR_CONT(*) MOMZ_N(k), MOMZ_B(k), dtz
          call PRC_abort
       endif
    enddo

    do k = KS, KE
       lhs = ( T_N(k) - T_O(k) ) / dt
       rhs = - ( MOMZ_N(k)*PT(k) - MOMZ_N(k-1)*PT(k-1) ) + St(k)
       scale = max( abs(lhs), abs(MOMZ_N(k)*PT(k)) + abs(MOMZ_N(k-1)*PT(k-1)) + abs(St(k)) )
       allow = small * scale + 4.0_RP * epsilon(1.0_RP) * ( abs(T_N(k)) + abs(T_O(k)) ) / dt
       if ( abs( lhs - rhs ) > allow ) then
          LOG_ERROR("check_equation_nv",*)"Theta error", k, i, j, lhs - rhs, lhs, rhs, allow
          call PRC_abort
       endif
    enddo

    return
  end subroutine check_equation_nv
#endif

  !-----------------------------------------------------------------------------
  !> St, the convergence of the fluxes of Theta (3-D, Sr not fused);
  !! in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_st_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, tflx_hi, RHOT_t, St )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: St(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE) &
    !$omp shared(tflx_hi,RHOT_t,St)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, RHOT_t(k,i,j) )
#endif
       St(k,i,j) = - ( ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) &
                     + ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) &
                     + ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                 + RHOT_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_st_nv

  !-----------------------------------------------------------------------------
  !> Sr and St in one kernel, the convergences of the mass fluxes and the fluxes of Theta
  !! (3-D, fuse_srst); in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_srst_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DENS_t, Sr, tflx_hi, &
       RHOT_t, St )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(inout) :: Sr(KA,IA,JA)
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: St(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE) &
    !$omp shared(mflx_hi,DENS_t,Sr,tflx_hi,RHOT_t,St)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DENS_t(k,i,j) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, RHOT_t(k,i,j) )
#endif
       Sr(k,i,j) = - ( ( mflx_hi(k,i,j,ZDIR) - mflx_hi(k-1,i  ,j,  ZDIR) ) &
                     + ( mflx_hi(k,i,j,XDIR) - mflx_hi(k  ,i-1,j,  XDIR) ) &
                     + ( mflx_hi(k,i,j,YDIR) - mflx_hi(k  ,i,  j-1,YDIR) ) ) &
                 + DENS_t(k,i,j)
       St(k,i,j) = - ( ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) &
                     + ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) &
                     + ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                 + RHOT_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_srst_nv

  !-----------------------------------------------------------------------------
  !> St, the convergence of the fluxes of Theta (2-D);
  !! in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_st_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, tflx_hi, RHOT_t, St )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: St(KA,IA,JA)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(j,k) &
    !$omp shared(JJS,JJE,IS,KS,KE) &
    !$omp shared(tflx_hi,RHOT_t,St)
    !$acc kernels async
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, RHOT_t(k,IS,j) )
#endif
       St(k,IS,j) = - ( ( tflx_hi(k,IS,j,ZDIR) - tflx_hi(k-1,IS,j  ,ZDIR) ) &
                      + ( tflx_hi(k,IS,j,YDIR) - tflx_hi(k  ,IS,j-1,YDIR) ) ) &
                  + RHOT_t(k,IS,j)
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_st_2d_nv

  !-----------------------------------------------------------------------------
  !> Sr, the convergence of the mass fluxes (3-D, not fused with St);
  !! in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_sr_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DENS_t, Sr )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(inout) :: Sr(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE) &
    !$omp shared(Sr,mflx_hi,DENS_t)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DENS_t(k,i,j) )
#endif
       Sr(k,i,j) = - ( ( mflx_hi(k,i,j,ZDIR) - mflx_hi(k-1,i  ,j,  ZDIR) ) &
                     + ( mflx_hi(k,i,j,XDIR) - mflx_hi(k  ,i-1,j,  XDIR) ) &
                     + ( mflx_hi(k,i,j,YDIR) - mflx_hi(k  ,i,  j-1,YDIR) ) ) &
                 + DENS_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_sr_nv

  !-----------------------------------------------------------------------------
  !> Sr, the convergence of the mass fluxes (2-D);
  !! in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_sr_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, DENS_t, Sr )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(inout) :: Sr(KA,IA,JA)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(j,k) &
    !$omp shared(JJS,JJE,IS,KS,KE) &
    !$omp shared(Sr,mflx_hi,DENS_t)
    !$acc kernels async
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, DENS_t(k,IS,j) )
#endif
       Sr(k,IS,j) = - ( ( mflx_hi(k,IS,j,ZDIR) - mflx_hi(k-1,IS,j  ,ZDIR) ) &
                      + ( mflx_hi(k,IS,j,YDIR) - mflx_hi(k  ,IS,j-1,YDIR) ) ) &
                  + DENS_t(k,IS,j)
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_sr_2d_nv

  !-----------------------------------------------------------------------------
  !> The pressure deviation DPRES with the levels below and above the domain;
  !! in a routine with explicit-shape arguments, as calc_velocity_3d
  subroutine calc_dpres_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPRES0, RT2P, RHOT, &
       REF_rhot, DENS, PHI, RVOL_XYZ )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: DPRES0(KA,IA,JA)
    real(RP), intent(in)    :: RT2P(KA,IA,JA)
    real(RP), intent(in)    :: RHOT(KA,IA,JA)
    real(RP), intent(in)    :: REF_rhot(KA,IA,JA)
    real(RP), intent(in)    :: DENS(KA,IA,JA)
    real(RP), intent(in)    :: PHI(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
#ifndef HEVI_FISSION
    !$omp shared(RVOL_XYZ) &
#endif
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,DPRES0,RT2P,RHOT,REF_rhot,DPRES,DENS,PHI)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, min(IIE+1,IA)
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DPRES0(k,i,j) )
       call CHECK( __LINE__, RT2P(k,i,j) )
       call CHECK( __LINE__, RHOT(k,i,j) )
       call CHECK( __LINE__, REF_rhot(k,i,j) )
#endif
       DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT(k,i,j) - REF_rhot(k,i,j) )
    enddo
       ! pressure below (above) the domain, read only by the metric terms (J13G, J23G): that of the level
       ! KS+1 (KE-1) at the stage plus the hydrostatic offset with the density of the stage
       ! (DPRES0(KS-1) is DPRES0(KS+1) plus the difference of the reference pressure). The change at KS+1 (KE-1)
       ! from the beginning of the large step is computed from the inputs, not read from DPRES of this loop.
#ifdef HEVI_FISSION
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do default(shared) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j)
    !$acc kernels async(1)
    do j = JJS, JJE+1
    do i = IIS, min(IIE+1,IA)
       DPRES(KS-1,i,j) = DPRES0(KS-1,i,j) + RT2P(KS+1,i,j) * ( RHOT(KS+1,i,j) - REF_rhot(KS+1,i,j) ) &
                       - ( DENS(KS,i,j) * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       DPRES(KE+1,i,j) = DPRES0(KE+1,i,j) + RT2P(KE-1,i,j) * ( RHOT(KE-1,i,j) - REF_rhot(KE-1,i,j) ) &
                       - ( DENS(KE,i,j) * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
    enddo
    enddo
    !$acc end kernels
#else
       DPRES(KS-1,i,j) = DPRES0(KS-1,i,j) + RT2P(KS+1,i,j) * ( RHOT(KS+1,i,j) - REF_rhot(KS+1,i,j) ) &
                       - ( DENS(KS,i,j) * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       DPRES(KE+1,i,j) = DPRES0(KE+1,i,j) + RT2P(KE-1,i,j) * ( RHOT(KE-1,i,j) - REF_rhot(KE-1,i,j) ) &
                       - ( DENS(KE,i,j) * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
    enddo
    enddo
    !$acc end kernels
#endif

    return
  end subroutine calc_dpres_nv

end module scale_atmos_dyn_tstep_short_fvm_hevi
