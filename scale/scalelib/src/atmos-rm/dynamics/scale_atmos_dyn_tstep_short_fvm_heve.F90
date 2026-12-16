!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics RK
!!
!! @par Description
!!          HEVE FVM scheme for Atmospheric dynamical process (FVM-HEVE),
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
!!          - It is FVM-HEVI (scale_atmos_dyn_tstep_short_fvm_hevi) without the implicit solver: the same
!!            velocities at the points of the momenta (scale_atmos_dyn_fvm_velocity, computed once per call),
!!            the same advecting mass fluxes mfX, mfY, mfZ and fluxes ATMOS_DYN_FVM_fluxMF*, and the same
!!            equations of X and Y. The vertical mass flux is the total one (the parts of J13G, J23G, the
!!            numerical diffusion and Z), returned in mflx_hi and advecting the momenta and Theta; the equation
!!            of Z has the explicit pressure gradient and buoyancy. The kernels of the potential temperature, the
!!            horizontal mass fluxes, Sw and the updates of X and Y are those of FVM-HEVI
!!            (scale_atmos_dyn_fvm_helper, on the default asynchronous queue); the kernels of the pressure and
!!            the vertical mass flux are transcriptions of those of FVM-HEVI.
!!          - The mass fluxes mfX, mfY, mfZ are computed per block one face beyond it, with the faces held at
!!            the lateral boundaries (and those of the neighbour process in the halo toward it), so that a face
!!            has the same value in all the blocks and the processes.
!!          - The FCT of Theta (FLAG_FCT_T) is applied after the update by the unchanged ATMOS_DYN_fvm_fct,
!!            called in the units of the present form: GSQRT := VOL_XYZ, the densities D RVOL_XYZ, and the
!!            factors of the differences RDZ = RDX = RDY := s with MAPF := (1/s, 1), where s is a power of two
!!            not smaller than 1 / min( CDX CDY CDZ ) (exact scaling): the thresholds of the routine act on
!!            the changes in the present units [K kg/m3], and the at-rest threshold of its stream weights is
!!            never stricter than that of the present form. The fluxes of Theta returned are those of the
!!            high-order scheme (the limited part is added to Theta only), as in the present form.
!!          - With the FCT (FLAG_FCT_T or FLAG_FCT_MOMENTUM), the mass fluxes returned have the halos exchanged, and
!!            those at the lateral boundaries of the domain filled (ATMOS_DYN_fill_mass_flux_halo) and scaled by
!!            the areas of the faces (ATMOS_DYN_FVM_massflux_scale_halo), as the large step sets them.
!!          - The FCT of the momenta (FLAG_FCT_MOMENTUM) limits the velocities at the points of the momenta,
!!            after the update and the FCT of Theta, by the same ATMOS_DYN_fvm_fct in the same units: phi is the
!!            velocity of the state at the beginning of the step (scale_atmos_dyn_fvm_velocity, computed again from
!!            the *0 variables: the update is X0 + dtrk f), the densities are the masses of the cells of the
!!            momenta (the means of the two D at XYZ, of DENS0 and of DENS_RK) times the reciprocals of their
!!            volumes, GSQRT := the volumes VOL_UYZ, VOL_XVZ, VOL_XYW, and the low-order fluxes are those of UD1 in
!!            the mass-flux form (ATMOS_DYN_FVM_fluxMF*_ud1) with the mass fluxes of the continuity equation, so that
!!            the low-order solution is a convex combination of the velocities (the vertical mass flux is the total
!!            one). The high-order fluxes of the update are kept for it (FCT_QFLX). As for Theta and the tracers,
!!            the bounds are taken along the stream with FLAG_FCT_ALONG_STREAM (the mass fluxes of the faces of the
!!            cells of the momenta give the directions). The two faces of MOMZ at the
!!            bottom and the top boundaries (KS and KE) are limited with the factors of their one cell (KS, KE-1), the
!!            level KE is a ghost of the level KE-1, and the held faces MOMX(IE) and MOMY(JE) at the lateral
!!            boundaries keep their values in the limiter (the argument stagger of ATMOS_DYN_fvm_fct). The
!!            numerical diffusion of the momenta is part of the anti-diffusive fluxes, as for Theta. After a call with
!!            the flag, VELX, VELY and VELZ hold the velocities of the state at the beginning of the step.
!!          - The Rayleigh damping of Z, minus wdamp_coef times Z, uses Z of the stage of the short time integrator,
!!            as the other terms of the equation of Z (issue #4112).
!!          - The momentum fluxes (the history [ZXY]FLX_MOM[ZXY]) are the fluxes integrated over the faces [N]
!!            (ATMOS_DYN_store_momflx_nv), with the FCT of the momenta less the limited
!!            correction.
!!          - The tendency history (a build with -DHIST_TEND; ATMOS_DYN_hist_tend_put) is put at the last stage of the
!!            short time integrator: the advection from the final fluxes (with the limited corrections of the FCT),
!!            the pressure gradient and the buoyancy, the Rayleigh damping, the divergence damping and the Coriolis
!!            and metric terms of the equations, in the units of the model.
!!
!!          The setup must be reached only through ATMOS_DYN_setup after ATMOS_DYN_finalize.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_short_fvm_heve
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
#ifndef NO_FCT_DYN
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     FCT_RD, &
     FCT_MAPF
#endif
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
  public :: ATMOS_DYN_Tstep_short_fvm_heve_regist
  public :: ATMOS_DYN_Tstep_short_fvm_heve_setup
  public :: ATMOS_DYN_Tstep_short_fvm_heve_finalize
  public :: ATMOS_DYN_Tstep_short_fvm_heve

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
#ifndef NO_FCT_DYN
  private :: fct_alloc
  private :: fct_exchange
  private :: fct_rhot
  private :: fct_momentum
  private :: save_qflx
  private :: copy_density_boundary
#endif

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer, private, parameter :: VA_FVM_HEVE = 0

  ! the velocities at the points of the momenta (VELX, VELY, VELZ), their exchange and the mass fluxes advecting
  ! the momenta (mfX, mfY, mfZ) are those of scale_atmos_dyn_fvm_velocity

#ifndef NO_FCT_DYN
  ! the FCT of Theta (FLAG_FCT_T) and of the momenta (FLAG_FCT_MOMENTUM): the factors of the differences of the
  ! fluxes (FCT_RD = s) and the map factors (FCT_MAPF = (1/s, 1)) given to ATMOS_DYN_fvm_fct are those of
  ! scale_atmos_dyn_fvm_metric_massflux; the densities of the present form (the mass of the cell times the
  ! reciprocal of its volume; Theta and then each momentum in turn; allocated at the first call with either flag)
  real(RP), private, allocatable :: FCT_DENS0(:,:,:) ! (KA,IA,JA)
  real(RP), private, allocatable :: FCT_DENS (:,:,:) ! (KA,IA,JA)
  ! the FCT of the momenta (allocated at the first call with FLAG_FCT_MOMENTUM): the high-order fluxes of the update
  ! of the three momenta, saved per block (direction, momentum: I_FCT_MZ, I_FCT_MX, I_FCT_MY), and ones (the
  ! velocity with which the low-order flux routines give the mass fluxes of the faces of the cells of the momenta)
  real(RP), private, allocatable :: FCT_QFLX(:,:,:,:,:) ! (KA,IA,JA,3,3)
  real(RP), private, allocatable :: FCT_ONE (:,:,:)     ! (KA,IA,JA)
  integer,  private, parameter   :: I_FCT_MZ = 1
  integer,  private, parameter   :: I_FCT_MX = 2
  integer,  private, parameter   :: I_FCT_MY = 3
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_regist( &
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

    if ( ATMOS_DYN_TYPE /= 'FVM-HEVE' .AND. ATMOS_DYN_TYPE /= 'HEVE' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_regist",*) 'ATMOS_DYN_TYPE is not FVM-HEVE. Check!'
       call PRC_abort
    endif

    VA_out      = VA_FVM_HEVE
    VAR_NAME(:) = ""
    VAR_DESC(:) = ""
    VAR_UNIT(:) = ""

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_heve_regist",*) 'Register additional prognostic variables (HEVE)'
    if ( VA_out < 1 ) then
       LOG_INFO_CONT(*) '=> nothing.'
    endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_regist

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_setup
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_setup
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RAREAX_UYZ
    implicit none
    !---------------------------------------------------------------------------

    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_heve_setup",*) 'HEVE Setup'
    LOG_INFO_CONT(*) 'The momenta are advected by the mass fluxes; the new variables of the large step are integrated'

    ! the coefficients of the new variables must be set up (ATMOS_DYN_setup with the selection of this scheme)
    if ( .not. allocated(RAREAX_UYZ) ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_setup",*) 'FVM-HEVE integrates the new variables of the large step:', &
                                                           ' the metric of the new variables is not set up', &
                                                           ' (reach this setup only through ATMOS_DYN_setup)'
       call PRC_abort
    end if

    ! the arrays of a previous setup (e.g., in the bulk jobs)
    call ATMOS_DYN_Tstep_short_fvm_heve_finalize

    ! the velocities, their exchanges and the mass fluxes advecting the momenta
    call ATMOS_DYN_FVM_velocity_setup

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the arrays are not allocated, so it can be called more than once.
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_finalize
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_finalize
    implicit none
    !---------------------------------------------------------------------------

    call ATMOS_DYN_FVM_velocity_finalize

#ifndef NO_FCT_DYN
    if ( allocated(FCT_DENS0) ) then
       !$acc exit data delete(FCT_DENS0, FCT_DENS)
       deallocate( FCT_DENS0, FCT_DENS )
    end if
    if ( allocated(FCT_QFLX) ) then
       !$acc exit data delete(FCT_QFLX, FCT_ONE)
       deallocate( FCT_QFLX, FCT_ONE )
    end if
#endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_finalize

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_heve( &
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
    use scale_atmos_dyn_fvm_flux, only: &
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
       VOL_XYZ,    &
       VOL_UYZ,    &
       VOL_XVZ,    &
       VOL_XYW,    &
       RVOL_XYZ,   &
       RVOL_UYZ,   &
       RVOL_XYW,   &
       C13A_UYW,   &
       C13B_UYW,   &
       C23A_XVW,   &
       C23B_XVW,   &
       CDX => MF_CDX, & ! the widths of the cells, which are not arguments of the short step
       CDY => MF_CDY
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
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_calc, &
       ATMOS_DYN_FVM_velocity_post, &
       ATMOS_DYN_FVM_velocity_wait
    implicit none

    real(RP), intent(out) :: DENS_RK(KA,IA,JA)   ! prognostic variables
    real(RP), intent(out) :: MOMZ_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMX_RK(KA,IA,JA)   !
    real(RP), intent(out) :: MOMY_RK(KA,IA,JA)   !
    real(RP), intent(out) :: RHOT_RK(KA,IA,JA)   !

    real(RP), intent(out) :: PROG_RK(KA,IA,JA,VA)  !

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux [kg/s]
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
    real(RP), intent(in)  :: dt   ! the short time step (not used)
    logical,  intent(in)  :: last
    logical,  intent(in)  :: hist_momflx

    ! diagnostic variables (work space)
    real(RP) :: POTT(KA,IA,JA) ! potential temperature [K]
    real(RP) :: DPRES(KA,IA,JA) ! pressure deviation from reference pressure

    real(RP) :: qflx_hi (KA,IA,JA,3)
    real(RP) :: Sw(KA,IA,JA)

    integer  :: iee1   ! IIE+1 in 3-D, IS in 2-D
    integer  :: jss, jee ! the range in j of mflx_hi(:,:,:,YDIR) computed in this block
    logical  :: vel_wait ! the exchange of the velocities is to be waited for

    integer :: IIS, IIE, JJS, JJE
    integer :: iss, iee
    integer :: IFS_OFF, JFS_OFF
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
    !---------------------------------------------------------------------------

#ifndef NO_FCT_DYN
    ! the work arrays of the FCT (allocated at the first call with a flag); before the blocks, which save the
    ! high-order fluxes of the momenta
    if ( FLAG_FCT_T .or. FLAG_FCT_MOMENTUM ) call fct_alloc( FLAG_FCT_MOMENTUM )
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

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    ! the momentum fluxes for the history (ATMOS_DYN_store_momflx_nv): the fluxes integrated over the faces [N],
    ! with the FCT of the momenta less the limited correction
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
    !$acc create(POTT,DPRES,qflx_hi,Sw)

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
    Sw(:,:,:) = UNDEF

    qflx_hi (:,:,:,:) = UNDEF
    !$acc end kernels
#endif

    !##### velocities at the points of the momenta #####
    ! the momentum times the volume of its cell divided by the mass of the cell, the mean of the masses
    ! of the two cells at XYZ that it spans
    call ATMOS_DYN_FVM_velocity_calc( MOMZ, MOMX, MOMY, DENS, & ! (in)
                                      FDX, FDY,               & ! (in)
                                      TwoD                    ) ! (in)

    ! VELX at i = IA and VELY at j = JA from the neighbour processes (also through the periodic boundaries).
    ! The exchange is posted here and waited for before the momentum equation (x) of the first block
    ! (vel_wait), so that it proceeds while the pressure, the continuity equation, the momentum equation (z)
    ! and the thermodynamic equation, which do not read VELX or VELY, are computed.
    call ATMOS_DYN_FVM_velocity_post( TwoD )
    vel_wait = .true.

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       ! RT2P is RT2P RVOL_XYZ, RHOT and REF_rhot are Theta and VOL_XYZ REF_rhot, and DENS is D
       ! (the density of the ghost levels below is D RVOL_XYZ)
       call calc_dpres_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPRES0, RT2P, RHOT, &
                           REF_rhot, DENS, PHI, RVOL_XYZ )

       ! the potential temperature Theta / D
       call ATMOS_DYN_FVM_helper_pott( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO, &
                                       ATMOS_DYN_FVM_helper_ASYNC, RHOT, DENS, POTT )

       !##### continuity equation #####

       ! at (x, y, w): the total vertical mass flux, the parts of J13G and J23G from X and Y [kg/s], num_diff
       ! integrated over the face and Z, returned in mflx_hi; in the same kernel the mass flux advecting the
       ! momenta, mfZ (the same flux), for i = IIS to IIE+1 (IS in 2-D), j = JJS to JJE+1 (0 at KS-1 and KE)
       if ( TwoD ) then
          call calc_mflx_z_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, mfZ, MOMY, MOMZ, &
                                  num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
       else
          call calc_mflx_z_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, mfZ, MOMX, MOMY, &
                               MOMZ, num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, &
                               RMAPF )
       end if

       if ( .not. TwoD ) then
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

       !--- update density: the convergence of the mass fluxes [kg/s] (no metric)
       if ( TwoD ) then
          call calc_dens_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, mflx_hi, DENS0, DENS_t, DENS_RK )
       else
          call calc_dens_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, mflx_hi, DENS0, DENS_t, DENS_RK )
       end if

       !##### momentum equation (z) #####

       ! at (x, y, z)
       ! note that z-index is added by -1
       call ATMOS_DYN_FVM_fluxMFZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
            mfZ, VELZ, num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (u, y, w)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
            mfX, VELZ, num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)

       ! at (x, v, w)
       call ATMOS_DYN_FVM_fluxMFY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
            mfY, VELZ, num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE ) ! (in)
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
       ! the fluxes are integrated over the faces: the convergence times J33G AREAZ_XY divided by the volume of
       ! the cell (the equation of Z); the divergence damping times J33G AREAZ_XY is VOL_XYW times the difference;
       ! then the explicit pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW and the buoyancy with the
       ! densities ( D - REF_dens ) RVOL_XYZ (the deviation is the difference of the stored arrays)
       if ( TwoD ) then
          call ATMOS_DYN_FVM_helper_sw_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, ATMOS_DYN_FVM_helper_ASYNC, dtrk, &
                                           divdmp_coef, Sw, qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, &
                                           VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
                                           , last, wdmp_t, ddiv_t(:,:,:,1) &
#endif
                                           )
          call calc_momz_nv( KA, KS, KE, IA, JA, IS, IS, JJS, JJE, dtrk, MOMZ_RK, MOMZ0, Sw, DPRES, &
                             DENS, REF_dens, RVOL_XYZ, RVOL_XYW, AREAZJ_XY, GRAV &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,1) &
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
          call calc_momz_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, MOMZ_RK, MOMZ0, Sw, DPRES, &
                             DENS, REF_dens, RVOL_XYZ, RVOL_XYW, AREAZJ_XY, GRAV &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,1) &
#endif
                             )
       end if
#ifndef NO_FCT_DYN
       ! the high-order fluxes of this block, for the FCT of the momenta
       if ( FLAG_FCT_MOMENTUM ) &
          call save_qflx( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, qflx_hi, FCT_QFLX(:,:,:,:,I_FCT_MZ) )
#endif
#ifdef DEBUG
       !$acc kernels async
       qflx_hi(:,:,:,:) = UNDEF
       !$acc end kernels
#endif

       !##### Thermodynamic Equation #####

       ! the fluxes of Theta [K kg/s]: the mass fluxes (the vertical one is the total) and num_diff are integrated
       ! over the faces (no GSQRT)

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

       !--- update rho*theta: the convergence of the fluxes [K kg/s] (no metric)
       if ( TwoD ) then
          call calc_rhot_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, tflx_hi, RHOT0, RHOT_t, RHOT_RK )
       else
          call calc_rhot_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, tflx_hi, RHOT0, RHOT_t, RHOT_RK )
       end if

       !##### momentum equation (x) #####

       if ( vel_wait ) then
          ! the exchange of the velocities posted before the blocks (first block only), and VELX at i = IA and
          ! VELY at j = JA at the lateral boundaries of the domain
          call ATMOS_DYN_FVM_velocity_wait( MOMX, MOMY, DENS, & ! (in)
                                            BND_E, BND_N,     & ! (in)
                                            TwoD              ) ! (in)
          vel_wait = .false.
       end if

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
#ifndef NO_FCT_DYN
       if ( FLAG_FCT_MOMENTUM ) &
          call save_qflx( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, qflx_hi, FCT_QFLX(:,:,:,:,I_FCT_MX) )
#endif
#ifdef DEBUG
       !$acc kernels async
       qflx_hi(:,:,:,:) = UNDEF
       !$acc end kernels
#endif

       !##### momentum equation (y) #####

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
#ifndef NO_FCT_DYN
       if ( FLAG_FCT_MOMENTUM ) &
          call save_qflx( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, qflx_hi, FCT_QFLX(:,:,:,:,I_FCT_MY) )
#endif
#ifdef DEBUG
       !$acc kernels async
       qflx_hi(:,:,:,:) = UNDEF
       !$acc end kernels
#endif

    enddo
    enddo

    !$acc wait

#ifdef HIST_TEND
    if ( last ) then
       ! D and Theta from the final fluxes (the limited correction of the FCT of Theta is added by fct_rhot)
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_DENS), advch_t(:,:,:,I_DENS), mflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_RHOT), advch_t(:,:,:,I_RHOT), tflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
    end if
#endif

#ifndef NO_FCT_DYN
    ! the mass fluxes and the updated density on the halos, read by the limiters
    if ( FLAG_FCT_T .or. FLAG_FCT_MOMENTUM ) &
       call fct_exchange( DENS_RK, mflx_hi, DENS0, BND_W, BND_E, BND_S, BND_N, TwoD )
    if ( FLAG_FCT_T ) then
       call fct_rhot( RHOT_RK, DENS_RK, mflx_hi, tflx_hi, & ! (inout)
                      POTT,                               & ! (inout)
                      DENS0, RHOT0, num_diff,             & ! (in)
                      CDZ, VOL_XYZ, RVOL_XYZ,             & ! (in)
                      TwoD,                               & ! (in)
                      dtrk, FLAG_FCT_ALONG_STREAM         & ! (in)
#ifdef HIST_TEND
                      , last, advcv_t, advch_t            & ! (inout)
#endif
                      )
    end if
    if ( FLAG_FCT_MOMENTUM ) then
       call fct_momentum( MOMZ_RK, MOMX_RK, MOMY_RK,       & ! (inout)
                          momflx_hi,                       & ! (inout)
                          DENS_RK, mflx_hi,                & ! (in)
                          DENS0, MOMZ0, MOMX0, MOMY0,      & ! (in)
                          num_diff, CDZ, FDZ, FDX, FDY,    & ! (in)
                          RFDX, RFDY, MAPF,                & ! (in)
                          BND_E, BND_N, TwoD,              & ! (in)
                          dtrk, FLAG_FCT_ALONG_STREAM, hist_momflx & ! (in)
#ifdef HIST_TEND
                          , last, advcv_t, advch_t         & ! (inout)
#endif
                          )
    end if
#endif

#ifdef HIST_TEND
    if ( last ) then
       ! the other terms in the units of the model
       call ATMOS_DYN_hist_tend_scale( pg_t, wdmp_t, ddiv_t, cf_t, RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ )
       call ATMOS_DYN_hist_tend_put( advcv_t, advch_t, pg_t, wdmp_t, ddiv_t, cf_t, '', TwoD )
    end if
    !$acc end data
#endif

    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve

#ifndef NO_FCT_DYN
  !-----------------------------------------------------------------------------
  !> The FCT of Theta (FLAG_FCT_T) after the update of the short step and fct_exchange: the low-order fluxes (UD1)
  !! with the mass fluxes exchanged, the limiter ATMOS_DYN_fvm_fct in the units of the present form (see the
  !! description of the module) and the limited correction added to Theta (no metric). tflx_hi stays the
  !! high-order flux.
  !! POTT: the potential temperature of the stage on the halos of the blocks (ATMOS_DYN_FVM_helper_pott), of which
  !! the points from IS-2 (JS-2) to IE+2 (JE+2) are replaced by that at the beginning of the step: all the points
  !! that the low-order fluxes of the blocks extended by one cell and the limiter read.
  !! The arguments must be present on the device (OpenACC)
  subroutine fct_rhot( &
       RHOT_RK, DENS_RK, mflx_hi, tflx_hi, &
       POTT,                               &
       DENS0, RHOT0, num_diff,             &
       CDZ, VOL_XYZ, RVOL_XYZ,             &
       TwoD,                               &
       dtrk, FLAG_FCT_ALONG_STREAM         &
#ifdef HIST_TEND
       , lhist, advcv_t, advch_t           &
#endif
       )
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux
#endif
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_ud1
    implicit none
    real(RP), intent(inout) :: RHOT_RK(KA,IA,JA)
    real(RP), intent(in)    :: DENS_RK(KA,IA,JA)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(inout) :: POTT(KA,IA,JA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: RHOT0(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: VOL_XYZ(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: dtrk
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
#ifdef HIST_TEND
    logical,  intent(in)    :: lhist                ! the tendency history: the limited correction is added to
    real(RP), intent(inout) :: advcv_t(KA,IA,JA,5)  ! the advection of Theta
    real(RP), intent(inout) :: advch_t(KA,IA,JA,5)
#endif

    real(RP) :: tflx_lo  (KA,IA,JA,3)
    real(RP) :: tflx_anti(KA,IA,JA,3)

    integer :: IOFF ! x-offset of the range of the low-order fluxes and of the densities (0 in 2-D)
    integer :: IIS, IIE, JJS, JJE
    integer :: k, i, j
    !---------------------------------------------------------------------------

    IOFF = merge( 0, 1, TwoD )

    !$acc data create(tflx_lo,tflx_anti)

#ifdef DEBUG
    !$acc kernels
    tflx_lo(:,:,:,:) = UNDEF
    FCT_DENS0(:,:,:) = UNDEF
    FCT_DENS (:,:,:) = UNDEF
    !$acc end kernels
#endif

    ! the potential temperature at the beginning of the step (also on the columns IS-2 and the rows JS-2, which
    ! the low-order fluxes at the faces IS-2 and JS-2 of the ring read), and the densities of the present form (on
    ! the levels and the columns that the limiter reads)
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = max(JS-2,1), min(JE+2,JA)
    do i = max(IS-2,1), min(IE+2,IA)
    do k = KS, KE
       POTT(k,i,j) = RHOT0(k,i,j) / DENS0(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS-1, JE+1
    do i = IS-IOFF, IE+IOFF
    do k = KS, KE
       FCT_DENS0(k,i,j) = DENS0  (k,i,j) * RVOL_XYZ(k,i,j)
       FCT_DENS (k,i,j) = DENS_RK(k,i,j) * RVOL_XYZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       ! monotonic flux [K kg/s] (UD1 adds no numerical diffusion)
       ! at (x, y, interface)
       call ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1( tflx_lo(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, .true. ) ! (in) the flag is not used by UD1

       ! at (u, y, layer)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ_ud1( tflx_lo(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, .true. ) ! (in) the flag is not used by UD1

       ! at (x, v, layer)
       call ATMOS_DYN_FVM_fluxMFY_XYZ_ud1( tflx_lo(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), POTT, & ! (in)
            num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, .true. ) ! (in) the flag is not used by UD1
       !$acc wait

    enddo
    enddo

    ! the limiter in the units of the present form: GSQRT := VOL_XYZ, the densities D RVOL_XYZ, RD* := s and
    ! MAPF := (1/s, 1). The changes in [K kg/m3] are those of the present form (s (1/s) is exact), and the
    ! stream weights read the mass fluxes [kg/s] times s, not smaller than those of the present form, which are
    ! the mass fluxes [kg/s] divided by CDX CDY CDZ (the present mass flux per unit area times RCDX, RCDY, RCDZ;
    ! neither GSQRT nor the map factors enter, so the volume VOL_XYZ is not the measure here)
    call ATMOS_DYN_FVM_fct( tflx_anti,                   & ! (out)
                            POTT, FCT_DENS0, FCT_DENS,   & ! (in)
                            tflx_hi, tflx_lo,            & ! (in)
                            mflx_hi,                     & ! (in)
                            FCT_RD, FCT_RD, FCT_RD,      & ! (in)
                            VOL_XYZ,                     & ! (in)
                            FCT_MAPF,                    & ! (in)
                            TwoD, dtrk,                  & ! (in)
                            FLAG_FCT_ALONG_STREAM        ) ! (in)

#ifdef HIST_TEND
    if ( lhist ) call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_RHOT), advch_t(:,:,:,I_RHOT), tflx_anti, RVOL_XYZ, &
                                                -1.0_RP, .true., KS, KE, TwoD, IS, IE, JS, JE )
#endif

    !--- update rho*theta: the limited correction [K kg/s] (no metric)
    if ( TwoD ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, RHOT_RK(k,IS,j) )
          call CHECK( __LINE__, tflx_anti(k  ,IS,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_anti(k-1,IS,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,IS,j  ,YDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,IS,j-1,YDIR) )
#endif
          RHOT_RK(k,IS,j) = RHOT_RK(k,IS,j) &
                          + dtrk * ( ( tflx_anti(k,IS,j,ZDIR) - tflx_anti(k-1,IS,j  ,ZDIR) ) &
                                   + ( tflx_anti(k,IS,j,YDIR) - tflx_anti(k  ,IS,j-1,YDIR) ) )
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, RHOT_RK(k,i,j) )
          call CHECK( __LINE__, tflx_anti(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_anti(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, tflx_anti(k  ,i  ,j-1,YDIR) )
#endif
          RHOT_RK(k,i,j) = RHOT_RK(k,i,j) &
                         + dtrk * ( ( tflx_anti(k,i,j,ZDIR) - tflx_anti(k-1,i  ,j  ,ZDIR) ) &
                                  + ( tflx_anti(k,i,j,XDIR) - tflx_anti(k  ,i-1,j  ,XDIR) ) &
                                  + ( tflx_anti(k,i,j,YDIR) - tflx_anti(k  ,i  ,j-1,YDIR) ) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine fct_rhot


  !-----------------------------------------------------------------------------
  !> The work arrays of the FCT, allocated at the first call with a flag: the densities (Theta and the momenta),
  !! and with FLAG_FCT_MOMENTUM the saved high-order fluxes of the momenta and the ones (each group once)
  subroutine fct_alloc( FLAG_FCT_MOMENTUM )
    implicit none
    logical, intent(in) :: FLAG_FCT_MOMENTUM
    !---------------------------------------------------------------------------

    if ( .not. allocated(FCT_DENS0) ) then
       allocate( FCT_DENS0(KA,IA,JA), FCT_DENS(KA,IA,JA) )
       !$acc enter data create(FCT_DENS0, FCT_DENS)
    end if
    if ( FLAG_FCT_MOMENTUM .and. ( .not. allocated(FCT_QFLX) ) ) then
       allocate( FCT_QFLX(KA,IA,JA,3,3), FCT_ONE(KA,IA,JA) )
       FCT_ONE(:,:,:) = 1.0_RP
#if defined DEBUG || defined QUICKDEBUG
       FCT_QFLX(:,:,:,:,:) = UNDEF
#endif
       !$acc enter data copyin(FCT_QFLX, FCT_ONE)
    end if

    return
  end subroutine fct_alloc

  !-----------------------------------------------------------------------------
  !> The halos read by the limiters after the update of the short step (the FCT of Theta and of the momenta): the
  !! updated density in the physical halo (which the integrator copies only after this short step returns), the
  !! mass fluxes and the updated density exchanged with the neighbour processes and filled at the lateral
  !! boundaries. The arguments must be present on the device (OpenACC)
  subroutine fct_exchange( DENS_RK, mflx_hi, DENS0, BND_W, BND_E, BND_S, BND_N, TwoD )
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_fill_mass_flux_halo
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       ATMOS_DYN_FVM_massflux_scale_halo
    implicit none
    real(RP), intent(inout) :: DENS_RK(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    logical,  intent(in)    :: BND_W, BND_E, BND_S, BND_N, TwoD
    !---------------------------------------------------------------------------

    call copy_density_boundary( DENS_RK, DENS0, BND_W, BND_E, BND_S, BND_N, TwoD )

    call COMM_vars8( mflx_hi(:,:,:,ZDIR), 1 )
    call COMM_vars8( mflx_hi(:,:,:,XDIR), 2 )
    call COMM_vars8( mflx_hi(:,:,:,YDIR), 3 )
    call COMM_wait ( mflx_hi(:,:,:,ZDIR), 1, .true. )
    call COMM_wait ( mflx_hi(:,:,:,XDIR), 2, .false. )
    call COMM_wait ( mflx_hi(:,:,:,YDIR), 3, .false. )
    call ATMOS_DYN_fill_mass_flux_halo( mflx_hi, BND_W, BND_E, BND_S, BND_N, TwoD )
    ! the copies in the halos at the lateral boundaries scaled by the areas of the faces, as in the large step
    call ATMOS_DYN_FVM_massflux_scale_halo( mflx_hi, BND_W, BND_E, BND_S, BND_N, TwoD )
    !$acc wait

    call COMM_vars8( DENS_RK, 1 )
    call COMM_wait ( DENS_RK, 1, .false. )

    return
  end subroutine fct_exchange

  !-----------------------------------------------------------------------------
  !> The high-order fluxes of a momentum of the block (IIS to IIE, JJS to JJE) saved for the FCT of the momenta:
  !! the faces that ATMOS_DYN_fvm_fct reads (z: KS-1 to KE; x: IIS-1 to IIE, not in 2-D; y: JJS-1 to JJE), only
  !! of this block (the faces of the other blocks are kept). Asynchronous on the queue of the flux kernels
  !! (OpenACC). In a routine with explicit-shape arguments
  subroutine save_qflx( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, qflx_hi, qsave )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(inout) :: qsave(KA,IA,JA,3)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) shared(JJS,JJE,IIS,IIE,KS,KE,qflx_hi,qsave)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS-1, KE
       qsave(k,i,j,ZDIR) = qflx_hi(k,i,j,ZDIR)
    enddo
    enddo
    enddo
    !$acc end kernels

    if ( .not. TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,k) shared(JJS,JJE,IIS,IIE,KS,KE,qflx_hi,qsave)
       !$acc kernels async
       do j = JJS, JJE
       do i = IIS-1, IIE
       do k = KS, KE
          qsave(k,i,j,XDIR) = qflx_hi(k,i,j,XDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) shared(JJS,JJE,IIS,IIE,KS,KE,qflx_hi,qsave)
    !$acc kernels async
    do j = JJS-1, JJE
    do i = IIS, IIE
    do k = KS, KE
       qsave(k,i,j,YDIR) = qflx_hi(k,i,j,YDIR)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine save_qflx

  !-----------------------------------------------------------------------------
  !> The FCT of the momenta (FLAG_FCT_MOMENTUM) after the update of the short step and fct_exchange (and the FCT of
  !! Theta, whose densities FCT_DENS0 and FCT_DENS are reused): for MOMZ, MOMX and MOMY in turn, the limiter
  !! ATMOS_DYN_fvm_fct on the velocities of the state at the beginning of the step at the points of the momenta,
  !! in the units of the present form (see the description of the module), and the limited correction added to
  !! the momentum with the coefficient of its advection in the update.
  !! - phi: VELZ, VELX, VELY computed again from MOMZ0, MOMX0, MOMY0 and DENS0 (scale_atmos_dyn_fvm_velocity; the
  !!   exchange 'DYN_vel' gives VELX(IA) and VELY(JA)): the update is X0 + dtrk f, so that the low-order solution
  !!   (phi0 M0 - dt sum of the low-order fluxes) / M is a convex combination of the phi0 of the cell and of its
  !!   upwind neighbours.
  !! - The densities: the masses of the cells of the momenta M0 and M (the means of the two D0, D_RK at XYZ; D in
  !!   2-D for MOMX) times RVOL of the cell; GSQRT := VOL_UYZ, VOL_XVZ, VOL_XYW.
  !! - The low-order fluxes: ATMOS_DYN_FVM_fluxMF*_ud1 with the exchanged mflx_hi, which equals mfX, mfY, mfZ on the
  !!   faces of the updated cells, on the blocks extended by one cell (the limiter computes the low-order values on
  !!   the ring of the block); with the weights along the stream (FLAG_FCT_ALONG_STREAM), the mass fluxes of the
  !!   faces of the cells of the momenta are the same routines with the velocity 1 (FCT_ONE).
  !! - MOMZ: the faces at KS and KE (KS-1 and KE-1 in the index of the fluxes) are limited with the factors of
  !!   the cells KS and KE-1 alone (stagger = ZDIR); the level KE is a ghost, a
  !!   copy of KE-1. With the weights along the stream, the lowest cell KS takes the weight in z
  !!   from both its faces, mm(KS) and mm(KS-1) = 0.5 mflx(KS) (the limiter reads mm(KS-1) with stagger = ZDIR).
  !!   The bound does not depend on the weights.
  !! - MOMX (MOMY): the held faces IE (JE) at the lateral boundaries keep their values (stagger = XDIR (YDIR)).
  !! The arguments must be present on the device (OpenACC)
  subroutine fct_momentum( &
       MOMZ_RK, MOMX_RK, MOMY_RK,       &
       momflx_hi,                       &
       DENS_RK, mflx_hi,                &
       DENS0, MOMZ0, MOMX0, MOMY0,      &
       num_diff, CDZ, FDZ, FDX, FDY,    &
       RFDX, RFDY, MAPF,                &
       BND_E, BND_N, TwoD,              &
       dtrk, FLAG_FCT_ALONG_STREAM,     &
       hist_momflx                      &
#ifdef HIST_TEND
       , lhist, advcv_t, advch_t        &
#endif
       )
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_calc, &
       ATMOS_DYN_FVM_velocity_post, &
       ATMOS_DYN_FVM_velocity_wait
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAX_UYZ,  &
       AREAZJ_XY,  &
       VOL_UYZ,    &
       VOL_XVZ,    &
       VOL_XYW,    &
       RVOL_UYZ,   &
       RVOL_XVZ,   &
       RVOL_XYW,   &
       CDX => MF_CDX, &
       CDY => MF_CDY
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_store_momflx_nv
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux
#endif
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxMFZ_XYW_ud1, &
       ATMOS_DYN_FVM_fluxMFX_XYW_ud1, &
       ATMOS_DYN_FVM_fluxMFY_XYW_ud1, &
       ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFX_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFY_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxMFX_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxMFY_XVZ_ud1
    implicit none
    real(RP), intent(inout) :: MOMZ_RK(KA,IA,JA)
    real(RP), intent(inout) :: MOMX_RK(KA,IA,JA)
    real(RP), intent(inout) :: MOMY_RK(KA,IA,JA)
    real(RP), intent(inout) :: momflx_hi(KA,IA,JA,3,3) ! the momentum fluxes (hist_momflx): less the limited correction
    real(RP), intent(in)    :: DENS_RK(KA,IA,JA)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ0(KA,IA,JA)
    real(RP), intent(in)    :: MOMX0(KA,IA,JA)
    real(RP), intent(in)    :: MOMY0(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: FDZ(KA-1)
    real(RP), intent(in)    :: FDX(IA-1)
    real(RP), intent(in)    :: FDY(JA-1)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    logical,  intent(in)    :: BND_E, BND_N, TwoD
    real(RP), intent(in)    :: dtrk
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
    logical,  intent(in)    :: hist_momflx
#ifdef HIST_TEND
    integer  :: ie_hist ! the last i of the items of the advection (IS in 2-D)
    logical,  intent(in)    :: lhist                ! the tendency history: the limited corrections are added to
    real(RP), intent(inout) :: advcv_t(KA,IA,JA,5)  ! the advection of the momenta
    real(RP), intent(inout) :: advch_t(KA,IA,JA,5)
#endif

    real(RP) :: qflx_lo  (KA,IA,JA,3)
    real(RP) :: qflx_anti(KA,IA,JA,3)
    real(RP) :: mm       (KA,IA,JA,3) ! the mass fluxes of the faces of the cells of the momenta (weights along the stream)

    integer :: IOFF ! x-offset of the range of the low-order fluxes and of the densities (0 in 2-D)
    integer :: IIS, IIE, JJS, JJE
    integer :: iee, jee
    integer :: k, i, j
    !---------------------------------------------------------------------------

    IOFF = merge( 0, 1, TwoD )

    !$acc data create(qflx_lo,qflx_anti,mm)

    ! the velocities of the state at the beginning of the step (VELX(IA) and VELY(JA) exchanged, or given at the
    ! lateral boundaries)
    call ATMOS_DYN_FVM_velocity_calc( MOMZ0, MOMX0, MOMY0, DENS0, & ! (in)
                                      FDX, FDY,                   & ! (in)
                                      TwoD                        ) ! (in)
    call ATMOS_DYN_FVM_velocity_post( TwoD )
    call ATMOS_DYN_FVM_velocity_wait( MOMX0, MOMY0, DENS0, & ! (in)
                                      BND_E, BND_N,        & ! (in)
                                      TwoD                 ) ! (in)
    !$acc wait

    !##### MOMZ #####

#ifdef DEBUG
    !$acc kernels
    qflx_lo(:,:,:,:) = UNDEF
    mm(:,:,:,:) = UNDEF
    FCT_DENS0(:,:,:) = UNDEF
    FCT_DENS (:,:,:) = UNDEF
    !$acc end kernels
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1
       ! the low-order fluxes [kg m/s2] (UD1 adds no numerical diffusion) on the block extended by one cell
       call ATMOS_DYN_FVM_fluxMFZ_XYW_ud1( qflx_lo(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), VELZ, num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYW_ud1( qflx_lo(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), VELZ, num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_XYW_ud1( qflx_lo(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), VELZ, num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( FLAG_FCT_ALONG_STREAM ) then
          ! the mass fluxes of the faces of the cells, in the indices that the limiter reads
          call ATMOS_DYN_FVM_fluxMFZ_XYW_ud1( mm(:,:,:,ZDIR), & ! (out)
               mflx_hi(:,:,:,ZDIR), FCT_ONE, num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          if ( .not. TwoD ) &
          call ATMOS_DYN_FVM_fluxMFX_XYW_ud1( mm(:,:,:,XDIR), & ! (out)
               mflx_hi(:,:,:,XDIR), FCT_ONE, num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          call ATMOS_DYN_FVM_fluxMFY_XYW_ud1( mm(:,:,:,YDIR), & ! (out)
               mflx_hi(:,:,:,YDIR), FCT_ONE, num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
       end if
       !$acc wait
    enddo
    enddo

    ! the densities M0 RVOL_XYW and M RVOL_XYW (the mean of the two D at XYZ); the ghost level KE: M0(KE-1) RVOL_XYW(KE)
    ! (only positive; the limiter keeps phi_in there)
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
    !$omp shared(JS,JE,IS,IE,IOFF,KS,KE,FCT_DENS0,FCT_DENS,DENS0,DENS_RK,RVOL_XYW)
    !$acc kernels
    do j = JS-1, JE+1
    do i = IS-IOFF, IE+IOFF
       do k = KS, KE-1
          FCT_DENS0(k,i,j) = ( 0.5_RP * ( DENS0  (k,i,j) + DENS0  (k+1,i,j) ) ) * RVOL_XYW(k,i,j)
          FCT_DENS (k,i,j) = ( 0.5_RP * ( DENS_RK(k,i,j) + DENS_RK(k+1,i,j) ) ) * RVOL_XYW(k,i,j)
       enddo
       FCT_DENS0(KE,i,j) = ( 0.5_RP * ( DENS0(KE-1,i,j) + DENS0(KE,i,j) ) ) * RVOL_XYW(KE,i,j)
       FCT_DENS (KE,i,j) = FCT_DENS0(KE,i,j)
    enddo
    enddo
    !$acc end kernels

    ! the ghost level KE is a copy of KE-1; the faces at KS and KE (KS-1 and KE-1) are limited by the limiter with
    ! the factors of the cells KS and KE-1 (stagger = ZDIR)
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j) &
    !$omp shared(JS,JE,IS,IE,IOFF,KE,VELZ)
    !$acc kernels
    do j = JS-1, JE+1
    do i = IS-IOFF, IE+IOFF
       VELZ(KE,i,j) = VELZ(KE-1,i,j)
    enddo
    enddo
    !$acc end kernels

    if ( FLAG_FCT_ALONG_STREAM ) then
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELZ, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MZ), qflx_lo, & ! (in)
                               mm,                                & ! (in)
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_XYW,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = ZDIR                     ) ! (in)
    else
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELZ, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MZ), qflx_lo, & ! (in)
                               mflx_hi,                           & ! (in) not read
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_XYW,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = ZDIR                     ) ! (in)
    end if

    ! the momentum fluxes for the history: the limited correction (the update below adds its convergence)
    if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,ZDIR), qflx_anti, ZDIR, -1.0_RP, .true., &
                                                      KE-1, TwoD, IS, IE, JS, JE )
#ifdef HIST_TEND
    if ( lhist ) call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMZ), advch_t(:,:,:,I_MOMZ), qflx_anti, RVOL_XYW, &
                                                -1.0_RP, .true., KS, KE-1, TwoD, IS, IE, JS, JE )
#endif

    !--- update MOMZ: the limited correction [kg m/s2] times the coefficient of the advection of Z
    if ( TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ private(j,k) &
       !$omp shared(JS,JE,IS,KS,KE,MOMZ_RK,qflx_anti,AREAZJ_XY,RVOL_XYW,dtrk,FCT_DENS0,FCT_DENS)
       !$acc kernels
       do j = JS, JE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, MOMZ_RK(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS0(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS (k,IS,j) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j-1,YDIR) )
#endif
          MOMZ_RK(k,IS,j) = MOMZ_RK(k,IS,j) &
                          + dtrk * ( ( qflx_anti(k,IS,j,ZDIR) - qflx_anti(k-1,IS,j,ZDIR) ) &
                                   + ( qflx_anti(k,IS,j,YDIR) - qflx_anti(k,IS,j-1,YDIR) ) ) &
                                 * ( AREAZJ_XY(IS,j) * RVOL_XYW(k,IS,j) )
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
       !$omp shared(JS,JE,IS,IE,KS,KE,MOMZ_RK,qflx_anti,AREAZJ_XY,RVOL_XYW,dtrk,FCT_DENS0,FCT_DENS)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, MOMZ_RK(k,i,j) )
          call CHECK( __LINE__, FCT_DENS0(k,i,j) )
          call CHECK( __LINE__, FCT_DENS (k,i,j) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j-1,YDIR) )
#endif
          MOMZ_RK(k,i,j) = MOMZ_RK(k,i,j) &
                         + dtrk * ( ( qflx_anti(k,i,j,ZDIR) - qflx_anti(k-1,i,j,ZDIR) ) &
                                  + ( qflx_anti(k,i,j,XDIR) - qflx_anti(k,i-1,j,XDIR) ) &
                                  + ( qflx_anti(k,i,j,YDIR) - qflx_anti(k,i,j-1,YDIR) ) ) &
                                * ( AREAZJ_XY(i,j) * RVOL_XYW(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    ! the value of the setup at the level KE (no flux routine reads it)
    !$omp parallel do default(none) OMP_SCHEDULE_ private(i,j) shared(JA,IA,KE,VELZ)
    !$acc kernels
    do j = 1, JA
    do i = 1, IA
       VELZ(KE,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    !##### MOMX #####

#ifdef DEBUG
    !$acc kernels
    qflx_lo(:,:,:,:) = UNDEF
    mm(:,:,:,:) = UNDEF
    FCT_DENS0(:,:,:) = UNDEF
    FCT_DENS (:,:,:) = UNDEF
    !$acc end kernels
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1
       call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1( qflx_lo(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), VELX, num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_UYZ_ud1( qflx_lo(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), VELX, num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_UYZ_ud1( qflx_lo(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), VELX, num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( FLAG_FCT_ALONG_STREAM ) then
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1( mm(:,:,:,ZDIR), & ! (out)
               mflx_hi(:,:,:,ZDIR), FCT_ONE, num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          if ( .not. TwoD ) &
          call ATMOS_DYN_FVM_fluxMFX_UYZ_ud1( mm(:,:,:,XDIR), & ! (out)
               mflx_hi(:,:,:,XDIR), FCT_ONE, num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          call ATMOS_DYN_FVM_fluxMFY_UYZ_ud1( mm(:,:,:,YDIR), & ! (out)
               mflx_hi(:,:,:,YDIR), FCT_ONE, num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
       end if
       !$acc wait
    enddo
    enddo

    ! the densities M0 RVOL_UYZ and M RVOL_UYZ (the mean of the two D at XYZ; D in 2-D)
    if ( TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ private(j,k) &
       !$omp shared(JS,JE,IS,KS,KE,FCT_DENS0,FCT_DENS,DENS0,DENS_RK,RVOL_UYZ)
       !$acc kernels
       do j = JS-1, JE+1
       do k = KS, KE
          FCT_DENS0(k,IS,j) = DENS0  (k,IS,j) * RVOL_UYZ(k,IS,j)
          FCT_DENS (k,IS,j) = DENS_RK(k,IS,j) * RVOL_UYZ(k,IS,j)
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
       !$omp shared(JS,JE,IS,IE,KS,KE,FCT_DENS0,FCT_DENS,DENS0,DENS_RK,RVOL_UYZ)
       !$acc kernels
       do j = JS-1, JE+1
       do i = IS-1, IE+1
       do k = KS, KE
          FCT_DENS0(k,i,j) = ( 0.5_RP * ( DENS0  (k,i,j) + DENS0  (k,i+1,j) ) ) * RVOL_UYZ(k,i,j)
          FCT_DENS (k,i,j) = ( 0.5_RP * ( DENS_RK(k,i,j) + DENS_RK(k,i+1,j) ) ) * RVOL_UYZ(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    if ( FLAG_FCT_ALONG_STREAM ) then
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELX, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MX), qflx_lo, & ! (in)
                               mm,                                & ! (in)
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_UYZ,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = XDIR                     ) ! (in)
    else
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELX, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MX), qflx_lo, & ! (in)
                               mflx_hi,                           & ! (in) not read
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_UYZ,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = XDIR                     ) ! (in)
    end if

    ! the momentum fluxes for the history: the limited correction (the update below adds its convergence)
    if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,XDIR), qflx_anti, XDIR, -1.0_RP, .true., &
                                                      KE, TwoD, IS, IE, JS, JE )
#ifdef HIST_TEND
    if ( lhist ) then
       ie_hist = min(IE,IEH)
       if ( TwoD ) ie_hist = IS
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMX), advch_t(:,:,:,I_MOMX), qflx_anti, RVOL_UYZ, &
                                      -1.0_RP, .true., KS, KE, TwoD, IS, ie_hist, JS, JE )
    end if
#endif

    !--- update MOMX: the limited correction times the coefficient of the advection of X (m1 / FDX; the area of the
    ! face divided by the volume of the cell in 2-D); not the faces held at the eastern boundary (IEH)
    if ( TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ private(j,k) &
       !$omp shared(JS,JE,IS,KS,KE,MOMX_RK,qflx_anti,AREAX_UYZ,RVOL_UYZ,dtrk,FCT_DENS0,FCT_DENS)
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMX_RK(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS0(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS (k,IS,j) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k-1,IS,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j-1,YDIR) )
#endif
          MOMX_RK(k,IS,j) = MOMX_RK(k,IS,j) &
                          + dtrk * ( ( qflx_anti(k,IS,j,ZDIR) - qflx_anti(k-1,IS,j,ZDIR) ) &
                                   + ( qflx_anti(k,IS,j,YDIR) - qflx_anti(k,IS,j-1,YDIR) ) ) &
                                 * ( AREAX_UYZ(k,IS,j) * RVOL_UYZ(k,IS,j) )
       enddo
       enddo
       !$acc end kernels
    else
       iee = min(IE,IEH)
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
       !$omp shared(JS,JE,IS,iee,KS,KE,MOMX_RK,qflx_anti,MAPF,RFDX,dtrk,FCT_DENS0,FCT_DENS,I_UY)
       !$acc kernels
       do j = JS, JE
       do i = IS, iee
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMX_RK(k,i,j) )
          call CHECK( __LINE__, FCT_DENS0(k,i,j) )
          call CHECK( __LINE__, FCT_DENS (k,i,j) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j-1,YDIR) )
#endif
          MOMX_RK(k,i,j) = MOMX_RK(k,i,j) &
                         + dtrk * ( ( qflx_anti(k,i,j,ZDIR) - qflx_anti(k-1,i,j,ZDIR) ) &
                                  + ( qflx_anti(k,i,j,XDIR) - qflx_anti(k,i-1,j,XDIR) ) &
                                  + ( qflx_anti(k,i,j,YDIR) - qflx_anti(k,i,j-1,YDIR) ) ) &
                                * ( MAPF(i,j,1,I_UY) * RFDX(i) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !##### MOMY #####

#ifdef DEBUG
    !$acc kernels
    qflx_lo(:,:,:,:) = UNDEF
    mm(:,:,:,:) = UNDEF
    FCT_DENS0(:,:,:) = UNDEF
    FCT_DENS (:,:,:) = UNDEF
    !$acc end kernels
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1
       call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1( qflx_lo(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), VELY, num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XVZ_ud1( qflx_lo(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), VELY, num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       call ATMOS_DYN_FVM_fluxMFY_XVZ_ud1( qflx_lo(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), VELY, num_diff(:,:,:,I_MOMY,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS-IOFF, IIE+IOFF, JJS-1, JJE+1 ) ! (in)
       if ( FLAG_FCT_ALONG_STREAM ) then
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1( mm(:,:,:,ZDIR), & ! (out)
               mflx_hi(:,:,:,ZDIR), FCT_ONE, num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          if ( .not. TwoD ) &
          call ATMOS_DYN_FVM_fluxMFX_XVZ_ud1( mm(:,:,:,XDIR), & ! (out)
               mflx_hi(:,:,:,XDIR), FCT_ONE, num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
          call ATMOS_DYN_FVM_fluxMFY_XVZ_ud1( mm(:,:,:,YDIR), & ! (out)
               mflx_hi(:,:,:,YDIR), FCT_ONE, num_diff(:,:,:,I_MOMY,YDIR), & ! (in)
               CDZ, TwoD, & ! (in)
               IIS, IIE, JJS, JJE ) ! (in)
       end if
       !$acc wait
    enddo
    enddo

    ! the densities M0 RVOL_XVZ and M RVOL_XVZ (the mean of the two D at XYZ)
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
    !$omp shared(JS,JE,IS,IE,IOFF,KS,KE,FCT_DENS0,FCT_DENS,DENS0,DENS_RK,RVOL_XVZ)
    !$acc kernels
    do j = JS-1, JE+1
    do i = IS-IOFF, IE+IOFF
    do k = KS, KE
       FCT_DENS0(k,i,j) = ( 0.5_RP * ( DENS0  (k,i,j) + DENS0  (k,i,j+1) ) ) * RVOL_XVZ(k,i,j)
       FCT_DENS (k,i,j) = ( 0.5_RP * ( DENS_RK(k,i,j) + DENS_RK(k,i,j+1) ) ) * RVOL_XVZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    if ( FLAG_FCT_ALONG_STREAM ) then
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELY, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MY), qflx_lo, & ! (in)
                               mm,                                & ! (in)
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_XVZ,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = YDIR                     ) ! (in)
    else
       call ATMOS_DYN_FVM_fct( qflx_anti,                         & ! (out)
                               VELY, FCT_DENS0, FCT_DENS,         & ! (in)
                               FCT_QFLX(:,:,:,:,I_FCT_MY), qflx_lo, & ! (in)
                               mflx_hi,                           & ! (in) not read
                               FCT_RD, FCT_RD, FCT_RD,            & ! (in)
                               VOL_XVZ,                           & ! (in)
                               FCT_MAPF,                          & ! (in)
                               TwoD, dtrk,                        & ! (in)
                               FLAG_FCT_ALONG_STREAM,             & ! (in)
                               stagger = YDIR                     ) ! (in)
    end if

    ! the momentum fluxes for the history: the limited correction (the update below adds its convergence)
    if ( hist_momflx ) call ATMOS_DYN_store_momflx_nv( momflx_hi(:,:,:,:,YDIR), qflx_anti, YDIR, -1.0_RP, .true., &
                                                      KE, TwoD, IS, IE, JS, JE )
#ifdef HIST_TEND
    if ( lhist ) call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMY), advch_t(:,:,:,I_MOMY), qflx_anti, RVOL_XVZ, &
                                                -1.0_RP, .true., KS, KE, TwoD, IS, IE, JS, min(JE,JEH) )
#endif

    !--- update MOMY: the limited correction times the coefficient of the advection of Y (m2 / FDY); not the faces
    ! held at the northern boundary (JEH)
    jee = min(JE,JEH)
    if ( TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ private(j,k) &
       !$omp shared(JS,jee,IS,KS,KE,MOMY_RK,qflx_anti,MAPF,RFDY,dtrk,FCT_DENS0,FCT_DENS)
       !$acc kernels
       do j = JS, jee
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMY_RK(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS0(k,IS,j) )
          call CHECK( __LINE__, FCT_DENS (k,IS,j) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k-1,IS,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,IS,j-1,YDIR) )
#endif
          MOMY_RK(k,IS,j) = MOMY_RK(k,IS,j) &
                          + dtrk * ( ( qflx_anti(k,IS,j,ZDIR) - qflx_anti(k-1,IS,j,ZDIR) ) &
                                   + ( qflx_anti(k,IS,j,YDIR) - qflx_anti(k,IS,j-1,YDIR) ) ) &
                                 * ( MAPF(IS,j,2,I_XV) * RFDY(j) )
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) private(i,j,k) &
       !$omp shared(JS,jee,IS,IE,KS,KE,MOMY_RK,qflx_anti,MAPF,RFDY,dtrk,FCT_DENS0,FCT_DENS)
       !$acc kernels
       do j = JS, jee
       do i = IS, IE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMY_RK(k,i,j) )
          call CHECK( __LINE__, FCT_DENS0(k,i,j) )
          call CHECK( __LINE__, FCT_DENS (k,i,j) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, qflx_anti(k  ,i  ,j-1,YDIR) )
#endif
          MOMY_RK(k,i,j) = MOMY_RK(k,i,j) &
                         + dtrk * ( ( qflx_anti(k,i,j,ZDIR) - qflx_anti(k-1,i,j,ZDIR) ) &
                                  + ( qflx_anti(k,i,j,XDIR) - qflx_anti(k,i-1,j,XDIR) ) &
                                  + ( qflx_anti(k,i,j,YDIR) - qflx_anti(k,i,j-1,YDIR) ) ) &
                                * ( MAPF(i,j,2,I_XV) * RFDY(j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine fct_momentum

  !-----------------------------------------------------------------------------
  !> Preserve the fixed lateral density before FCT reads the short-step output.
  subroutine copy_density_boundary( DENS_RK, DENS0, BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: DENS_RK(KA,IA,JA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    logical,  intent(in)    :: BND_W, BND_E, BND_S, BND_N, TwoD

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copy(DENS_RK) copyin(DENS0)

    if ( BND_W .and. .not. TwoD ) then
       !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          DENS_RK(k,i,j) = DENS0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    endif
    if ( BND_E .and. .not. TwoD ) then
       !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          DENS_RK(k,i,j) = DENS0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    endif
    if ( BND_S ) then
       !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          DENS_RK(k,i,j) = DENS0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    endif
    if ( BND_N ) then
       !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          DENS_RK(k,i,j) = DENS0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    endif

    !$acc end data

    return
  end subroutine copy_density_boundary
#endif

  !-----------------------------------------------------------------------------
  !> The pressure deviation DPRES with the levels below and above the domain (as FVM-HEVI);
  !! in a routine with explicit-shape arguments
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
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,DPRES0,RT2P,RHOT,REF_rhot,DPRES)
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
    enddo
    enddo
    !$acc end kernels

    ! pressure below (above) the domain, read only by the metric terms (J13G, J23G): that of the level
    ! KS+1 (KE-1) at the stage plus the hydrostatic offset with the density of the stage
    ! (DPRES0(KS-1) is DPRES0(KS+1) plus the difference of the reference pressure). The change at KS+1 (KE-1)
    ! from the beginning of the large step is computed from the inputs, not read from DPRES of the loop above.
    !$omp parallel do default(none) private(i,j) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,DPRES0,RT2P,RHOT,REF_rhot,DPRES,DENS,PHI,RVOL_XYZ)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, min(IIE+1,IA)
       DPRES(KS-1,i,j) = DPRES0(KS-1,i,j) + RT2P(KS+1,i,j) * ( RHOT(KS+1,i,j) - REF_rhot(KS+1,i,j) ) &
                       - ( DENS(KS,i,j) * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       DPRES(KE+1,i,j) = DPRES0(KE+1,i,j) + RT2P(KE-1,i,j) * ( RHOT(KE-1,i,j) - REF_rhot(KE-1,i,j) ) &
                       - ( DENS(KE,i,j) * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_dpres_nv

  !-----------------------------------------------------------------------------
  !> The total vertical mass flux (mflx_hi) and the mass flux advecting the momenta mfZ (3-D), both
  !! the parts of J13G and J23G, num_diff and Z; in a routine with explicit-shape arguments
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
       call CHECK( __LINE__, MOMZ(k,i,j) )
#endif
       flx = CDX(i) * CDY(j) &
           * ( ( C13A_UYW(k,i  ,j) * MOMX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * MOMX(k,i  ,j) &
               + C13A_UYW(k,i-1,j) * MOMX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * MOMX(k,i-1,j) ) &
             * RMAPF(i,j,2,I_XY) & ! [{u,y,z->x,y,w}]
             + ( C23A_XVW(k,i,j  ) * MOMY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * MOMY(k,i,j  ) &
               + C23A_XVW(k,i,j-1) * MOMY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * MOMY(k,i,j-1) ) &
             * RMAPF(i,j,1,I_XY) ) & ! [{x,v,z->x,y,w}]
           + num_diff(k,i,j,I_DENS,ZDIR)
       flx = flx + MOMZ(k,i,j)
       if ( i <= IIE .and. j <= JJE ) mflx_hi(k,i,j,ZDIR) = flx
       mfZ(k,i,j) = flx
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,mflx_hi)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
       mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
       mflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_mflx_z_nv

  !-----------------------------------------------------------------------------
  !> The total vertical mass flux (mflx_hi) and the mass flux advecting the momenta mfZ (2-D);
  !! in a routine with explicit-shape arguments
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
          call CHECK( __LINE__, MOMZ(k,IS,j) )
#endif
          flx = CDX(IS) * CDY(j) * RMAPF(IS,j,1,I_XY) & ! [{x,v,z->x,y,w}]
              * ( C23A_XVW(k,IS,j  ) * MOMY(k+1,IS,j  ) + C23B_XVW(k,IS,j  ) * MOMY(k,IS,j  ) &
                + C23A_XVW(k,IS,j-1) * MOMY(k+1,IS,j-1) + C23B_XVW(k,IS,j-1) * MOMY(k,IS,j-1) ) &
              + num_diff(k,IS,j,I_DENS,ZDIR)
          flx = flx + MOMZ(k,IS,j)
          if ( j <= JJE ) mflx_hi(k,IS,j,ZDIR) = flx
          mfZ(k,IS,j) = flx
       enddo
       if ( j <= JJE ) then
          mflx_hi(KS-1,IS,j,ZDIR) = 0.0_RP
          mflx_hi(KE  ,IS,j,ZDIR) = 0.0_RP
       end if
    enddo
    !$acc end kernels

    return
  end subroutine calc_mflx_z_2d_nv

  !-----------------------------------------------------------------------------
  !> The update of D (3-D): the convergence of the mass fluxes [kg/s] (no metric);
  !! in a routine with explicit-shape arguments
  subroutine calc_dens_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, mflx_hi, DENS0, DENS_t, &
       DENS_RK )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(inout) :: DENS_RK(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,dtrk) &
    !$omp shared(mflx_hi,DENS0,DENS_t,DENS_RK)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, mflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DENS0(k,i,j) )
       call CHECK( __LINE__, DENS_t(k,i,j) )
#endif
       DENS_RK(k,i,j) = DENS0(k,i,j) &
                      + dtrk * ( - ( ( mflx_hi(k,i,j,ZDIR) - mflx_hi(k-1,i  ,j,  ZDIR) ) &
                                   + ( mflx_hi(k,i,j,XDIR) - mflx_hi(k  ,i-1,j,  XDIR) ) &
                                   + ( mflx_hi(k,i,j,YDIR) - mflx_hi(k  ,i,  j-1,YDIR) ) ) &
                               + DENS_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_dens_nv

  !-----------------------------------------------------------------------------
  !> The update of D (2-D): the convergence of the mass fluxes [kg/s] (no metric);
  !! in a routine with explicit-shape arguments
  subroutine calc_dens_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, mflx_hi, DENS0, DENS_t, DENS_RK )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(inout) :: DENS_RK(KA,IA,JA)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(j,k) &
    !$omp shared(JJS,JJE,IS,KS,KE,dtrk) &
    !$omp shared(mflx_hi,DENS0,DENS_t,DENS_RK)
    !$acc kernels async
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, mflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, mflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, DENS0(k,IS,j) )
       call CHECK( __LINE__, DENS_t(k,IS,j) )
#endif
       DENS_RK(k,IS,j) = DENS0(k,IS,j) &
                       + dtrk * ( - ( ( mflx_hi(k,IS,j,ZDIR) - mflx_hi(k-1,IS,j  ,ZDIR) ) &
                                    + ( mflx_hi(k,IS,j,YDIR) - mflx_hi(k  ,IS,j-1,YDIR) ) ) &
                                + DENS_t(k,IS,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_dens_2d_nv

  !-----------------------------------------------------------------------------
  !> The update of Z: Sw, the explicit pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW and the buoyancy
  !! with the densities ( D - REF_dens ) RVOL_XYZ (the mean of the two levels); 0 at KS-1 and KE.
  !! In 2-D, IIS = IIE = IS. In a routine with explicit-shape arguments
  subroutine calc_momz_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, MOMZ_RK, MOMZ0, Sw, DPRES, &
       DENS, REF_dens, RVOL_XYZ, RVOL_XYW, AREAZJ_XY, GRAV &
#ifdef HIST_TEND
       , lhist, hpg &
#endif
       )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(inout) :: MOMZ_RK(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ0(KA,IA,JA)
    real(RP), intent(in)    :: Sw(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: DENS(KA,IA,JA)
    real(RP), intent(in)    :: REF_dens(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: GRAV

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
#endif

    integer  :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg) &
#endif
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,dtrk,GRAV) &
    !$omp shared(MOMZ_RK,MOMZ0,Sw,DPRES,DENS,REF_dens,RVOL_XYZ,RVOL_XYW,AREAZJ_XY)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, DPRES(k  ,i,j) )
       call CHECK( __LINE__, DPRES(k+1,i,j) )
       call CHECK( __LINE__, DENS(k  ,i,j) )
       call CHECK( __LINE__, DENS(k+1,i,j) )
       call CHECK( __LINE__, REF_dens(k  ,i,j) )
       call CHECK( __LINE__, REF_dens(k+1,i,j) )
       call CHECK( __LINE__, Sw(k,i,j) )
#endif
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( AREAZJ_XY(i,j) * AREAZJ_XY(i,j) * RVOL_XYW(k,i,j) ) &
                - GRAV * 0.5_RP * AREAZJ_XY(i,j) * ( ( DENS(k  ,i,j) - REF_dens(k  ,i,j) ) * RVOL_XYZ(k  ,i,j) &
                                                   + ( DENS(k+1,i,j) - REF_dens(k+1,i,j) ) * RVOL_XYZ(k+1,i,j) )
       end if
#endif
       ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
       MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
            + dtrk * ( &
            - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( AREAZJ_XY(i,j) * AREAZJ_XY(i,j) * RVOL_XYW(k,i,j) ) &
            - GRAV * 0.5_RP * AREAZJ_XY(i,j) * ( ( DENS(k  ,i,j) - REF_dens(k  ,i,j) ) * RVOL_XYZ(k  ,i,j) &
                                               + ( DENS(k+1,i,j) - REF_dens(k+1,i,j) ) * RVOL_XYZ(k+1,i,j) ) &
            + Sw(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,MOMZ_RK)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
       MOMZ_RK(KS-1,i,j) = 0.0_RP
       MOMZ_RK(KE  ,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_momz_nv

  !-----------------------------------------------------------------------------
  !> The update of Theta (3-D): the convergence of the fluxes [K kg/s] (no metric);
  !! in a routine with explicit-shape arguments
  subroutine calc_rhot_nv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, tflx_hi, RHOT0, RHOT_t, &
       RHOT_RK )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RHOT0(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_RK(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,dtrk) &
    !$omp shared(tflx_hi,RHOT0,RHOT_t,RHOT_RK)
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
       call CHECK( __LINE__, RHOT0(k,i,j) )
       call CHECK( __LINE__, RHOT_t(k,i,j) )
#endif
       RHOT_RK(k,i,j) = RHOT0(k,i,j) &
                      + dtrk * ( - ( ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) &
                                   + ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) &
                                   + ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                               + RHOT_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_rhot_nv

  !-----------------------------------------------------------------------------
  !> The update of Theta (2-D): the convergence of the fluxes [K kg/s] (no metric);
  !! in a routine with explicit-shape arguments
  subroutine calc_rhot_2d_nv( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, tflx_hi, RHOT0, RHOT_t, RHOT_RK )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(in)    :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RHOT0(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_RK(KA,IA,JA)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(j,k) &
    !$omp shared(JJS,JJE,IS,KS,KE,dtrk) &
    !$omp shared(tflx_hi,RHOT0,RHOT_t,RHOT_RK)
    !$acc kernels async
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, tflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, RHOT0(k,IS,j) )
       call CHECK( __LINE__, RHOT_t(k,IS,j) )
#endif
       RHOT_RK(k,IS,j) = RHOT0(k,IS,j) &
                       + dtrk * ( - ( ( tflx_hi(k,IS,j,ZDIR) - tflx_hi(k-1,IS,j  ,ZDIR) ) &
                                    + ( tflx_hi(k,IS,j,YDIR) - tflx_hi(k  ,IS,j-1,YDIR) ) ) &
                                + RHOT_t(k,IS,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_rhot_2d_nv

end module scale_atmos_dyn_tstep_short_fvm_heve
