!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics RK
!!
!! @par Description
!!          HEVI FVM scheme for Atmospheric dynamical process, split-explicit (FVM-HEVI-SplitExplicit):
!!          the terms associated with the fast waves propagating horizontally are integrated with the short time
!!          step, the others (the slow terms) once per stage of the large time step.
!!          The momenta are advected by the mass fluxes and the new variables of the large step are integrated
!!          (issue #3869), as in FVM-HEVI (scale_atmos_dyn_tstep_short_fvm_hevi):
!!
!!          - The state of the large step is in the new variables, integrated over the cells and the faces
!!            (scale_atmos_dyn_fvm_metric_massflux): D = VOL_XYZ DENS,
!!            Theta = VOL_XYZ RHOT [kg, K kg], X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY, Z = J33G AREAZ_XY MOMZ
!!            [kg/s]. The fast step integrates the deviations from the time n (the beginning of the large step) in
!!            these units, DDENS to DRHOT; the tendencies (the slow ones, *_t_se, and those of the large step,
!!            *_t) are per second in these units; the mass fluxes are in [kg/s], the fluxes of Theta in [K kg/s];
!!            num_diff of all the variables is integrated over the faces; RT2P is RT2P RVOL_XYZ, the factor of
!!            Theta to the pressure.
!!          - The slow terms (ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms) are those of the stage:
!!            the advection of the momenta by the mass fluxes of the stage (the stage D, Z, X, Y and the numerical
!!            diffusion of the density of the beginning of the large step; the held mass fluxes at the lateral
!!            boundaries, those of the beginning of the large step) with the velocities of the stage (VELX, VELY,
!!            VELZ of scale_atmos_dyn_fvm_velocity), the Coriolis force and the metric terms in the form of FVM-HEVI,
!!            the numerical diffusion of the momenta; the pressure gradient, the buoyancy and the Rayleigh damping
!!            of the time n (the present arrays DPRES0, DENS0, MOMZ0, REF_dens).
!!            The continuity equation is computed at the first stage only, from the mass flux of the time n (the
!!            stage is then the state of the time n), which is returned in mflx_hi and given back at the later
!!            stages. The thermodynamic equation is computed at every stage: the flux of Theta is the mass flux of
!!            the time n times the potential temperature of the stage (RHOT0 / DENS0, the present arrays, at the
!!            first stage; Theta / D of the stage at the later stages, issue #3894), which is kept in the module for
!!            the fast steps of the stage (a fast step without the slow terms of the first stage stops).
!!            The numerical diffusion (num_diff) is that of the time n, computed by the large step at the first
!!            stage with the whole large time step as the time increment of its coefficient, and fixed in all the
!!            stages, so that its strength does not depend on the large integrator (issue #3986).
!!          - The fast step (ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit) is the same linear system in the
!!            deviations as in the present variables, every term multiplied by the coefficient of its variable:
!!            the pressure gradient of the deviations in x and y, the divergence damping, the continuity and the
!!            thermodynamic equations with the deviations of the mass fluxes (without numerical diffusion) and the
!!            potential temperature of the stage, and the implicit vertical equation with the unknown dZ (the
!!            coefficients of FVM-HEVI).
!!          - The divergence damping (issue #3986) damps the tendency of the pressure: it acts on X and Y only, as
!!            - divdmp_coef ( dx_i / dtau )**2 times the gradient along the coordinate surface (the difference at the
!!            same level k, without the metric terms of the pressure gradient) of Q = ( dTheta - dTheta at the
!!            beginning of the short step ) / ( the volume times the potential temperature of the stage ), dx_i the
!!            distance at the point of the momentum and dtau the short time step; it has no vertical part and no slow
!!            part. The gradient at constant z, with the metric terms, would make the fast step unstable over steep
!!            slopes for short time steps well below the acoustic limit (the decision experiments of issue #3986).
!!            Q is the change of dTheta over the short step itself (after the implicit vertical solver), and the
!!            damping is applied to dX and dY after the update of dTheta, at the end of the fast step: the fast step
!!            keeps no state between the short steps. It is stable over flat ground
!!            for divdmp_coef < 1/4 (1/2 in 2-D) and ( c dtau )**2 ( 1 / dx**2 + 1 / dy**2 ) <= 1 - 4 divdmp_coef
!!            (2-D: ( c dtau / dy )**2 <= 1 - 2 divdmp_coef).
!!          - In OpenACC builds the kernels of the slow terms and of the fast step run on the default asynchronous
!!            queue, as those of the FVM fluxes and of the exchanges; both routines wait for it before they return.
!!
!!          The momentum fluxes (the history [ZXY]FLX_MOM[ZXY]) are those of the slow terms, integrated over the faces
!!          [N] (ATMOS_DYN_store_momflx_nv).
!!
!!          The tendency history (a build with -DHIST_TEND; ATMOS_DYN_hist_tend_put): the items without suffix are the
!!          slow terms of the last stage of the large step (put by the slow-term routine with last; D that of the
!!          first stage, the time n, which the fast steps of all the stages use), the items with the suffix
!!          '_se' the terms of the fast step of the last short step of the last stage: the advection of the
!!          deviations of D and Theta (vertical and horizontal), the pressure gradient of the deviations, the
!!          divergence damping and the Rayleigh damping of the deviations, and as MOMZ_t_pg_se the change of dZ by
!!          the implicit solver, ( dZ_new - dZ ) / dt - Sww. Their sum with the tendencies of the large step is the
!!          tendency of that short step. In the units of the model. The items of the divergence damping of the slow
!!          terms (MOM[ZXY]_t_ddiv) and MOMZ_t_ddiv_se are zero.
!!
!!          The setup must be reached only through ATMOS_DYN_setup after ATMOS_DYN_finalize.
!!
!! @author Yuta Kawai, Team SCALE
!!
!<
!-------------------------------------------------------------------------------

#ifdef PROFILE_FAPP
#define PROFILE_START(name) call fapp_start(name, 1, 1)
#define PROFILE_STOP(name)  call fapp_stop (name, 1, 1)
#else
#define PROFILE_START(name)
#define PROFILE_STOP(name)
#endif

#include "scalelib.h"

! The implicit solver in OpenACC builds is that of FVM-HEVI (scale_atmos_dyn_tstep_short_fvm_hevi), with the same
! macros, so that -DKAMAX, -DHEVI_NCOL and -DHEVI_NPART apply to both.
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

#ifdef KAMAX
! number of the columns handled together by a gang in the implicit solver; with HEVI_NPART, 2 and 8 are faster
! than 1 and 16 or 8, 2 and 4 or 16, and 4 and 4 on GB200 with KMAX = 90, as in FVM-HEVI
#ifndef HEVI_NCOL
#define HEVI_NCOL 2
#endif
! upper limit of the number of the chunks into which each tridiagonal system is
! partitioned in the implicit solver; a lane handles a chunk.
#ifndef HEVI_NPART
#define HEVI_NPART (16/HEVI_NCOL)
#endif
#endif

module scale_atmos_dyn_tstep_short_fvm_hevi_split_explicit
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
     RMAPF,     &
     F2H_UYZ,   &
     F2H_XVZ,   &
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
     ATMOS_DYN_FVM_helper_ASYNC, &
     ATMOS_DYN_FVM_helper_pott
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
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit
  public :: ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms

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
  integer,  private, parameter :: NB = 1
  integer,  private, parameter :: VA_FVM_HEVI = 0

  ! the IDs of the exchanges of DMOMX, DMOMY, DDENS and DRHOT in the short step: the persistent exchanges of
  ! the arrays of the large step registered in its setup (ATMOS_DYN_Tstep_large_fvm_heve_setup), set by
  ! ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid; without persistent communication the
  ! registration leaves them non-persistent IDs (3, 4, 1 and 5); the setup of this scheme resets them to these.
  ! DDENS and DRHOT are posted consecutively (the group DYN_large_heve_Dstate of the large step), at every short
  ! step except the last of a stage without the divergence damping
  integer                      :: I_COMM_DMOMX = 3
  integer                      :: I_COMM_DMOMY = 4
  integer                      :: I_COMM_DDENS = 1
  integer                      :: I_COMM_DRHOT = 5

  ! the potential temperature of the stage [K]: set by the slow terms of each stage (on the inner columns and their
  ! halos, KS to KE; RHOT0 / DENS0, the present arrays, at the first stage, Theta / D of the stage at the later
  ! stages) and read by the fast steps of that stage
  real(RP), private, allocatable :: POTT_ST(:,:,:)
  ! zero: the numerical diffusion of the fluxes of Theta of the deviations
  real(RP), private, allocatable :: ND0(:,:,:)
  ! POTT_ST has been set by the slow terms at the first stage since the setup
  logical,  private :: pott_st_set = .false.
#ifdef HIST_TEND
  ! the tendency history: the advection of D (1: vertical, 2: horizontal) of the slow terms of the first stage (the
  ! time n), put with the slow terms of the last stage [kg/m3/s]
  real(RP), private, allocatable :: HIST_SE_DR(:,:,:,:)
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist( &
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

    if ( ATMOS_DYN_TYPE /= 'FVM-HEVI-SplitExplicit' .AND. ATMOS_DYN_TYPE /= 'HEVI-SplitExplicit' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist",*) 'ATMOS_DYN_TYPE is not FVM-HEVI-SplitExplicit. Check!'
       call PRC_abort
    endif

    VA_out      = VA_FVM_HEVI
    VAR_NAME(:) = ""
    VAR_DESC(:) = ""
    VAR_UNIT(:) = ""

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist",*) 'Register additional prognostic variables (HEVI)'
    if ( VA_out < 1 ) then
       LOG_INFO_CONT(*) '=> nothing.'
    endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_setup
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RAREAX_UYZ
    implicit none
    !---------------------------------------------------------------------------

    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup",*) 'HEVI Setup (split-explicit)'
    LOG_INFO_CONT(*) 'The momenta are advected by the mass fluxes; the new variables of the large step are integrated'

    ! the coefficients of the new variables must be set up (ATMOS_DYN_setup with the selection of this scheme)
    if ( .not. allocated(RAREAX_UYZ) ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup",*) 'FVM-HEVI-SplitExplicit integrates the new', &
                 ' variables of the large step: the metric of the new variables is not set up', &
                 ' (reach this setup only through ATMOS_DYN_setup)'
       call PRC_abort
    end if

#ifdef KAMAX
    if ( KA > KAMAX ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup",*) 'KA exceeds KAMAX! ', KA, KAMAX
       LOG_ERROR_CONT(*) 'KAMAX is the size of the column work arrays of the implicit solver, fixed at the compilation.'
       LOG_ERROR_CONT(*) 'Rebuild with a larger KAMAX, e.g. -DKAMAX=', KA
       call PRC_abort
    endif
#endif

    ! the IDs of the exchanges of DMOMX, DMOMY, DDENS and DRHOT are those of the direct calls (non-persistent)
    ! until the setup of the large step, which follows this setup in ATMOS_DYN_setup, sets those of its
    ! registration (ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid); the IDs of a released registration do
    ! not remain
    I_COMM_DMOMX = 3
    I_COMM_DMOMY = 4
    I_COMM_DDENS = 1
    I_COMM_DRHOT = 5

    ! the arrays of a previous setup (e.g., in the bulk jobs)
    call ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize

    ! the velocities, their exchanges and the mass fluxes advecting the momenta
    call ATMOS_DYN_FVM_velocity_setup

    allocate( POTT_ST(KA,IA,JA), ND0(KA,IA,JA) )
    POTT_ST(:,:,:) = 0.0_RP
    ND0  (:,:,:) = 0.0_RP
    !$acc enter data copyin(POTT_ST, ND0)
    pott_st_set = .false.
#ifdef HIST_TEND
    allocate( HIST_SE_DR(KA,IA,JA,2) )
    HIST_SE_DR(:,:,:,:) = 0.0_RP
    !$acc enter data copyin(HIST_SE_DR)
#endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the arrays are not allocated, so it can be called more than once.
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_finalize
    implicit none
    !---------------------------------------------------------------------------

    call ATMOS_DYN_FVM_velocity_finalize

    if ( allocated(POTT_ST) ) then
       !$acc exit data delete(POTT_ST, ND0)
       deallocate( POTT_ST, ND0 )
    end if
    pott_st_set = .false.
#ifdef HIST_TEND
    if ( allocated(HIST_SE_DR) ) then
       !$acc exit data delete(HIST_SE_DR)
       deallocate( HIST_SE_DR )
    end if
#endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize

  !-----------------------------------------------------------------------------
  !> Set the IDs of the exchanges of DMOMX, DMOMY, DDENS and DRHOT (the IDs of their registration, COMM_vars8_init)
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid( &
       vid_dmomx, &
       vid_dmomy, &
       vid_ddens, &
       vid_drhot  )
    implicit none

    integer, intent(in) :: vid_dmomx !< ID of the exchange of DMOMX
    integer, intent(in) :: vid_dmomy !< ID of the exchange of DMOMY
    integer, intent(in) :: vid_ddens !< ID of the exchange of DDENS
    integer, intent(in) :: vid_drhot !< ID of the exchange of DRHOT
    !---------------------------------------------------------------------------

    I_COMM_DMOMX = vid_dmomx
    I_COMM_DMOMY = vid_dmomy
    I_COMM_DDENS = vid_ddens
    I_COMM_DRHOT = vid_drhot

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid

  !-----------------------------------------------------------------------------
  !> The slow terms, once per stage of the large step (they do not depend on the time step of the stage).
  !! DENS, MOMZ, MOMX, MOMY, RHOT: D, Z, X, Y, Theta of the stage (on all the points); DENS0, MOMZ0, RHOT0: the
  !! present arrays of the time n; REF_dens: the present reference density; mflx_hi: the mass fluxes [kg/s] held at
  !! the lateral boundaries (also those of the neighbour process in the halo toward it), and the mass flux of the
  !! time n returned at the first stage; at the later stages it is an input on all the faces, the mass flux of the
  !! time n returned at the first stage (the flux of Theta reads it on all the faces, the momenta only at the held
  !! faces); tflx_hi: the fluxes of Theta of the stage [K kg/s], the mass flux of the time n times the potential
  !! temperature of the stage (issue #3894). DENS_t_se is written only at the first stage, RHOT_t_se at every stage.
!OCL SERIAL
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms( &
       DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se, &
       mflx_hi, tflx_hi, momflx_hi,                 &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    &
       DENS0,   MOMZ0,   RHOT0,                     &
       DPRES0, CORIOLI,                             &
       num_diff, wdamp_coef,                        &
       CDZ, FDZ, FDX, FDY,                          &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,          &
       REF_dens,                                    &
       BND_W, BND_E, BND_S, BND_N, TwoD,            &
       first, last, hist_momflx                     )
    use scale_const, only: &
       GRAV   => CONST_GRAV
    use scale_prc, only: &
       PRC_abort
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
       AREAZ_XY,   &
       AREAZJ_XY,  &
       RVOL_UYZ,   &
       RVOL_XYW,   &
       C13A_UYW,   &
       C13B_UYW,   &
       C23A_XVW,   &
       C23B_XVW,   &
       CDX => MF_CDX, &
       CDY => MF_CDY
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_store_momflx_nv
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux,  &
       ATMOS_DYN_hist_tend_scale, &
       ATMOS_DYN_hist_tend_put
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XYZ_H => RVOL_XYZ, &
       RVOL_XVZ,   &
       RAREAX_UYZ, &
       RAREAY_XVZ, &
       RAREAZ_XY
#endif
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_calc, &
       ATMOS_DYN_FVM_velocity_post, &
       ATMOS_DYN_FVM_velocity_wait
    implicit none

    real(RP), intent(inout) :: DENS_t_se(KA,IA,JA) ! set only at the first stage
    real(RP), intent(out) :: MOMZ_t_se(KA,IA,JA)
    real(RP), intent(out) :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(out) :: MOMY_t_se(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_t_se(KA,IA,JA) ! set at every stage

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux [kg/s]; set at the first stage, input at the later stages
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! flux of Theta [K kg/s]
    real(RP), intent(out)   :: momflx_hi(KA,IA,JA,3,3) ! momentum flux (direction, MOMZ/MOMX/MOMY); set only if hist_momflx

    real(RP), intent(in) :: DENS(KA,IA,JA)
    real(RP), intent(in) :: MOMZ(KA,IA,JA)
    real(RP), intent(in) :: MOMX(KA,IA,JA)
    real(RP), intent(in) :: MOMY(KA,IA,JA)
    real(RP), intent(in) :: RHOT(KA,IA,JA)

    real(RP), intent(in) :: DENS0(KA,IA,JA)
    real(RP), intent(in) :: MOMZ0(KA,IA,JA)
    real(RP), intent(in) :: RHOT0(KA,IA,JA)

    real(RP), intent(in) :: DPRES0(KA,IA,JA)
    real(RP), intent(in) :: CORIOLI(IA,JA)
    real(RP), intent(in) :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in) :: wdamp_coef(KA)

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
    real(RP), intent(in)  :: REF_dens(KA,IA,JA)   !< reference density (the present form)

    logical,  intent(in)  :: BND_W
    logical,  intent(in)  :: BND_E
    logical,  intent(in)  :: BND_S
    logical,  intent(in)  :: BND_N
    logical,  intent(in)  :: TwoD

    logical,  intent(in)  :: first
    logical,  intent(in)  :: last
    logical,  intent(in)  :: hist_momflx

    ! diagnostic variables (work space)
    real(RP) :: DPRES(KA,IA,JA) ! pressure deviation from the reference pressure of the time n
    real(RP) :: qflx_hi(KA,IA,JA,3)

    integer :: IIS, IIE, JJS, JJE
    integer :: iss, iee, jss, jee, iee1
    integer :: IFS_OFF, JFS_OFF
    logical :: vel_wait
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
    integer :: i, j, k
#endif
    !------------------------------------------------------------------------------------

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    ! the momentum fluxes of the slow terms for the history (ATMOS_DYN_store_momflx_nv): the fluxes integrated over
    ! the faces [N] (the fast step has no momentum flux)
    !$acc data copyout(momflx_hi) if(hist_momflx)
    if ( hist_momflx ) then
       !$acc kernels async
       momflx_hi(:,:,:,:,:) = 0.0_RP
       !$acc end kernels
    end if

    !$acc data &
    !$acc copy(DENS_t_se,RHOT_t_se,mflx_hi) &
    !$acc copyout(MOMZ_t_se,MOMX_t_se,MOMY_t_se,tflx_hi) &
    !$acc copyin(DENS,MOMZ,MOMX,MOMY,RHOT,DENS0,MOMZ0,RHOT0, &
    !$acc        DPRES0,num_diff,wdamp_coef, &
    !$acc        CDZ,CDX,CDY,FDZ,FDX,FDY,RCDZ,RCDX,RCDY,RFDZ,RFDX,RFDY, &
    !$acc        PHI,GSQRT,J13G,J23G,MAPF,REF_dens) &
    !$acc create(DPRES,qflx_hi)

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
    DPRES(:,:,:) = UNDEF
    qflx_hi (:,:,:,:) = UNDEF
    !$acc end kernels
#endif

    !##### velocities at the points of the momenta (of the stage) #####
    PROFILE_START("hevi_se_vel")
    call ATMOS_DYN_FVM_velocity_calc( MOMZ, MOMX, MOMY, DENS, & ! (in)
                                      FDX, FDY,               & ! (in)
                                      TwoD                    ) ! (in)
    ! VELX at i = IA and VELY at j = JA from the neighbour processes, waited for before the momentum equation (x) of
    ! the first block
    call ATMOS_DYN_FVM_velocity_post( TwoD )
    vel_wait = .true.
    PROFILE_STOP("hevi_se_vel")

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### pressure of the time n #####
       PROFILE_START("hevi_se_pres")
       call se_dpres0( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPRES0, DENS0, PHI )
       PROFILE_STOP("hevi_se_pres")

       !##### the mass fluxes advecting the momenta (and that of the time n at the first stage) #####
       PROFILE_START("hevi_se_mflx")
       ! z: the total mass flux of the stage (the parts of J13G and J23G, num_diff of the density and Z), also in
       ! the faces of the next block or process; at the first stage also mflx_hi on the block (0 at KS-1 and KE)
       if ( TwoD ) then
          call se_mflx_z_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, first, mflx_hi, mfZ, MOMY, MOMZ, num_diff, &
                             CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
       else
          call se_mflx_z( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, first, mflx_hi, mfZ, MOMX, MOMY, MOMZ, &
                          num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
          ! x: X + num_diff of the density, the held faces those given; at the first stage also mflx_hi
          iss = max(IIS-1,IS-IFS_OFF)
          iee = min(IIE,IEH)
          call se_mflx_x( KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE, BND_W, BND_E, BND_N, &
                          first, mfX, mflx_hi, MOMX, num_diff )
       end if
       ! y likewise
       jss = max(JJS-1,JS-JFS_OFF)
       jee = min(JJE,JEH)
       iee1 = IIE + 1
       if ( TwoD ) iee1 = IS
       call se_mflx_y( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, JE, BND_S, BND_N, BND_E, &
                       first, mfY, mflx_hi, MOMY, num_diff )
       PROFILE_STOP("hevi_se_mflx")

       !##### continuity equation of the time n and thermodynamic equation of the stage #####
       PROFILE_START("hevi_se_sr")
       if ( first ) then
          call se_conv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, mflx_hi, ND0, ND0, DENS_t_se )
          ! the potential temperature of the time n (the stage), from the present arrays
          call ATMOS_DYN_FVM_helper_pott( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO, &
                                          ATMOS_DYN_FVM_helper_ASYNC, RHOT0, DENS0, POTT_ST )
       else
          ! the potential temperature of the stage, Theta / D
          call ATMOS_DYN_FVM_helper_pott( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO, &
                                          ATMOS_DYN_FVM_helper_ASYNC, RHOT, DENS, POTT_ST )
       end if

       ! the flux of Theta: the mass flux of the time n (that of the continuity equation) times the potential
       ! temperature of the stage
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( tflx_hi(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), POTT_ST, & ! (in)
            num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ( tflx_hi(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), POTT_ST, & ! (in)
            num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       call ATMOS_DYN_FVM_fluxMFY_XYZ( tflx_hi(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), POTT_ST, & ! (in)
            num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       call se_conv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, tflx_hi, ND0, ND0, RHOT_t_se )
       PROFILE_STOP("hevi_se_sr")

       !##### momentum equation (z) #####
       PROFILE_START("hevi_se_momz")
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
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMZ), advch_t(:,:,:,I_MOMZ), qflx_hi, RVOL_XYW, &
                                         1.0_RP, .false., KS, KE-1, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif
       ! the advection, the pressure gradient, the buoyancy (the deviation of the density of the time n from the
       ! reference, the difference of the present arrays) and the Rayleigh damping of the time n, times J33G
       ! AREAZ_XY (the divergence damping has no slow part, issue #3986: the items ddiv stay zero)
       call se_momz_tend( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, GRAV, MOMZ_t_se, &
                          qflx_hi, DPRES, DENS0, REF_dens, MOMZ0, wdamp_coef, AREAZJ_XY, RVOL_XYW &
#ifdef HIST_TEND
                          , last, pg_t(:,:,:,1), wdmp_t &
#endif
                          )
       PROFILE_STOP("hevi_se_momz")

       !##### momentum equation (x) #####
       if ( vel_wait ) then
          call ATMOS_DYN_FVM_velocity_wait( MOMX, MOMY, DENS, & ! (in)
                                            BND_E, BND_N,     & ! (in)
                                            TwoD              ) ! (in)
          vel_wait = .false.
       end if

       PROFILE_START("hevi_se_momx")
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
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = min(IIE,IEH)
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMX), advch_t(:,:,:,I_MOMX), qflx_hi, RVOL_UYZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, JJE )
       end if
#endif
       if ( TwoD ) then
          call se_momx_tend_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, MOMX_t_se, MOMY, VELX, AREAX_UYZ, RVOL_UYZ, &
                                qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
                                , last, cf_t(:,:,:,1) &
#endif
                                )
       else
          iee = min(IIE,IEH)
          call se_momx_tend( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, MOMX_t_se, DPRES, &
                             MOMY, VELX, VELY, qflx_hi, RCDZ, RFDX, CDZ, CDY, MAPF, GSQRT, J13G, &
                             COEF_CF_U, RMAPF, F2H_UYZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,2), cf_t(:,:,:,1) &
#endif
                             )
       end if
       PROFILE_STOP("hevi_se_momx")

       !##### momentum equation (y) #####
       PROFILE_START("hevi_se_momy")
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
#ifdef HIST_TEND
       if ( last ) then
          ie_hist = IIE
          if ( TwoD ) ie_hist = IS
          call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_MOMY), advch_t(:,:,:,I_MOMY), qflx_hi, RVOL_XVZ, &
                                         1.0_RP, .false., KS, KE, TwoD, IIS, ie_hist, JJS, min(JJE,JEH) )
       end if
#endif
       if ( TwoD ) then
          call se_momy_tend( KA, KS, KE, IA, JA, IS, IS, JJS, JJE, JEH, TwoD, MOMY_t_se, &
                             DPRES, MOMX, VELX, VELY, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, &
                             GSQRT, J23G, COEF_CF_V, RMAPF, F2H_XVZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,3), cf_t(:,:,:,2) &
#endif
                             )
       else
          call se_momy_tend( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, TwoD, MOMY_t_se, &
                             DPRES, MOMX, VELX, VELY, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, &
                             GSQRT, J23G, COEF_CF_V, RMAPF, F2H_XVZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,3), cf_t(:,:,:,2) &
#endif
                             )
       end if
       PROFILE_STOP("hevi_se_momy")

    enddo
    enddo

    if ( first ) pott_st_set = .true.

#ifdef HIST_TEND
    ! D: the slow terms of the first stage (the time n), used by the fast steps of all the stages; Theta: the slow
    ! terms of this stage (put with the last)
    if ( first ) then
       call ATMOS_DYN_hist_tend_flux( HIST_SE_DR(:,:,:,1), HIST_SE_DR(:,:,:,2), mflx_hi, RVOL_XYZ_H, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
    end if
    if ( last ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          advcv_t(k,i,j,I_DENS) = HIST_SE_DR(k,i,j,1)
          advch_t(k,i,j,I_DENS) = HIST_SE_DR(k,i,j,2)
       enddo
       enddo
       enddo
       !$acc end kernels
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_RHOT), advch_t(:,:,:,I_RHOT), tflx_hi, RVOL_XYZ_H, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_scale( pg_t, wdmp_t, ddiv_t, cf_t, RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ )
       call ATMOS_DYN_hist_tend_put( advcv_t, advch_t, pg_t, wdmp_t, ddiv_t, cf_t, '', TwoD )
    end if
    ! the kernels are asynchronous: wait for them before the end of the data regions
    !$acc wait
    !$acc end data
#endif

    !$acc wait
    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms

  !-----------------------------------------------------------------------------
  !> The fast step (dtrk is the short time step): DDENS, DMOMZ, DMOMX, DMOMY, DRHOT are the deviations of D, Z, X,
  !! Y, Theta from the time n, updated; mflx_hi and tflx_hi: the mass fluxes and the fluxes of Theta of the
  !! deviations (without numerical diffusion; the potential temperature is that of the stage, POTT_ST, set by the
  !! slow terms of the stage). last: the last short step of the last stage (the tendency history); stage_last: the
  !! last short step of the stage. On return the halos of DDENS and DRHOT toward the neighbour processes are
  !! exchanged, except at the last short step of a stage without the divergence damping (stage_last and
  !! divdmp_coef = 0): nothing reads them then, as the end of the stage composes the state on the inner cells and
  !! exchanges it, the averages of USE_AVERAGE at the last short step read that state, and the large step sets the
  !! deviations to zero before the first short step of the next stage. With divdmp_coef > 0 the divergence damping
  !! by the change of dTheta over this step is added to dX and dY on the inner faces after the update (issue #3986);
  !! the halos of dX and dY toward the neighbours, exchanged before the update of dTheta, do not include it.
  !! Nothing reads them: the next
  !! fast step updates the inner faces and exchanges them, the end of the stage composes the state on the inner
  !! cells and exchanges it, and the averages of USE_AVERAGE read the inner cells and the halos at the lateral
  !! boundaries only
!OCL SERIAL
  subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit( &
       DDENS, DMOMZ, DMOMX, DMOMY, DRHOT,                      &
       mflx_hi, tflx_hi,                                       &
       DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,                 &
       DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se,  &
       RT2P, wdamp_coef, divdmp_coef,                          &
       CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                     &
       BND_W, BND_E, BND_S, BND_N, TwoD,                       &
       dtrk, last, stage_last                                  )
    use scale_const, only: &
       GRAV   => CONST_GRAV
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_flux_valueW_Z, &
       ATMOS_DYN_FVM_fluxMFZ_XYZ,   &
       ATMOS_DYN_FVM_fluxMFX_XYZ,   &
       ATMOS_DYN_FVM_fluxMFY_XYZ
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAZ_XY,   &
       AREAZJ_XY,  &
       RVOL_XYZ,   &
       RVOL_XYW,   &
       C13A_UYW,   &
       C13B_UYW,   &
       C23A_XVW,   &
       C23B_XVW,   &
       CDX => MF_CDX, &
       CDY => MF_CDY
    use scale_matrix, only: &
       MATRIX_SOLVER_TRIDIAGONAL, &
       MATRIX_SOLVER_TRIDIAGONAL_1D_CR
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
#ifdef HIST_TEND
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_hist_tend_flux,  &
       ATMOS_DYN_hist_tend_scale, &
       ATMOS_DYN_hist_tend_put
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XYZ_H => RVOL_XYZ, &
       RVOL_XVZ,   &
       RAREAX_UYZ, &
       RAREAY_XVZ, &
       RAREAZ_XY
#endif
    implicit none

    real(RP), intent(inout) :: DDENS(KA,IA,JA)   ! deviations from the time n
    real(RP), intent(inout) :: DMOMZ(KA,IA,JA)   !
    real(RP), intent(inout) :: DMOMX(KA,IA,JA)   !
    real(RP), intent(inout) :: DMOMY(KA,IA,JA)   !
    real(RP), intent(inout) :: DRHOT(KA,IA,JA)   !

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux of the deviations [kg/s]
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! flux of Theta of the deviations [K kg/s]

    real(RP), intent(in)  :: DENS_t(KA,IA,JA)    ! tendency
    real(RP), intent(in)  :: MOMZ_t(KA,IA,JA)    !
    real(RP), intent(in)  :: MOMX_t(KA,IA,JA)    !
    real(RP), intent(in)  :: MOMY_t(KA,IA,JA)    !
    real(RP), intent(in)  :: RHOT_t(KA,IA,JA)    !

    real(RP), intent(in) :: DENS_t_se(KA,IA,JA)
    real(RP), intent(in) :: MOMZ_t_se(KA,IA,JA)
    real(RP), intent(in) :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(in) :: MOMY_t_se(KA,IA,JA)
    real(RP), intent(in) :: RHOT_t_se(KA,IA,JA)

    real(RP), intent(in) :: RT2P(KA,IA,JA)
    real(RP), intent(in) :: wdamp_coef(KA)
    real(RP), intent(in) :: divdmp_coef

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

    logical,  intent(in)  :: BND_W
    logical,  intent(in)  :: BND_E
    logical,  intent(in)  :: BND_S
    logical,  intent(in)  :: BND_N
    logical,  intent(in)  :: TwoD

    real(RP), intent(in)  :: dtrk
    logical,  intent(in)  :: last
    logical,  intent(in)  :: stage_last

    ! diagnostic variables (work space)
    real(RP) :: DPRES(KA,IA,JA) ! pressure of the deviations
    real(RP) :: QDMP(KA,IA,JA)  ! dTheta at the beginning of the step, then the quantity of the divergence damping [kg/m3]

    real(RP) :: advcv ! vertical advection
    real(RP) :: pg    ! pressure gradient force

    ! for implicit solver
#ifdef KAMAX
    real(RP) :: A0, A1
#else
    real(RP) :: A(KA)
#endif
    real(RP) :: B0, B1
    real(RP) :: fact  ! dtrk**2 J33G
    real(RP) :: gfact ! 0.5 * GRAV * fact
    real(RP) :: tmp
    real(RP) :: az, azj ! AREAZ_XY and J33G AREAZ_XY of the column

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
    real(RP) :: vD, vT, vM, vF, vZ ! the results, stored after all the loads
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

    real(RP) :: Srr(KA,IA,JA)
    real(RP) :: Stt(KA,IA,JA)
    real(RP) :: Sww(KA,IA,JA)

    integer :: IIS, IIE, JJS, JJE
    integer :: k, i, j, ii
    integer :: iss, iee, jss, jee
    integer :: IFS_OFF, JFS_OFF
    integer :: iqe, jqe
#if LSIZE == 1 && !defined(KAMAX)
    integer, parameter :: l = 1
#else
    integer  :: l
#endif

#ifdef DEBUG
    real(RP) :: DDENS0(KA,IA,JA)
    real(RP) :: DMOMZ0(KA,IA,JA)
    real(RP) :: DRHOT0(KA,IA,JA)
#endif
#ifdef HIST_TEND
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
    real(RP) :: DZ_IN(KA,IA,JA) ! dZ before the implicit solver
#endif
    !-------------------------------------------------------------------------

    if ( .not. pott_st_set ) then
       ! fail closed: the potential temperature of the stage is set by the slow terms, first at the first stage
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit",*) &
            'The fast step is called without the slow terms of the first stage (the potential temperature of', &
            ' the stage is not set)'
       call PRC_abort
    end if

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    !$acc data &
    !$acc copy(DDENS,DMOMZ,DMOMX,DMOMY,DRHOT,mflx_hi) &
    !$acc copyout(tflx_hi) &
    !$acc copyin(DENS_t,MOMZ_t,MOMX_t,MOMY_t,RHOT_t, &
    !$acc        DENS_t_se,MOMZ_t_se,MOMX_t_se,MOMY_t_se,RHOT_t_se, &
    !$acc        RT2P,wdamp_coef, &
    !$acc        CDZ,CDX,CDY,FDX,FDY,RCDZ,RFDX,RFDY, &
    !$acc        PHI,GSQRT,J13G,J23G,MAPF) &
    !$acc create(DPRES,QDMP, &
#ifdef DEBUG
    !$acc        DDENS0,DMOMZ0,DRHOT0, &
#endif
    !$acc        Srr,Stt,Sww)

#ifdef HIST_TEND
    !$acc data create(advcv_t,advch_t,pg_t,wdmp_t,ddiv_t,cf_t,DZ_IN)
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
    DPRES(:,:,:) = UNDEF
    DDENS0(:,:,:) = DDENS(:,:,:)
    DMOMZ0(:,:,:) = DMOMZ(:,:,:)
    DRHOT0(:,:,:) = DRHOT(:,:,:)
    !$acc end kernels
#endif

#ifdef PROFILE_FIPP
    call fipp_start()
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### pressure of the deviations #####
       ! and, for the divergence damping (issue #3986), dTheta at the beginning of the step (QDMP) on the same points,
       ! which include those that the gradients of the damping read; its halo toward the neighbours is that exchanged
       ! by the previous short step (zero at the first short step of a stage)
       PROFILE_START("hevi_pres")
       call se_fast_dpres( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, divdmp_coef > 0.0_RP, DPRES, QDMP, RT2P, DRHOT, &
                          DDENS, PHI, RVOL_XYZ )
       PROFILE_STOP("hevi_pres")

       !##### momentum equation (x) #####
       PROFILE_START("hevi_momx")
       if ( TwoD ) then
          call se_fast_momx_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, DMOMX, MOMX_t_se, MOMX_t )
       else
          iee = min(IIE,IEH)
          call se_fast_momx( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, dtrk, DMOMX, DPRES, &
                             MOMX_t_se, MOMX_t, RCDZ, RFDX, CDZ, CDY, MAPF, RMAPF, GSQRT, J13G, F2H_UYZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,2) &
#endif
                             )
       end if
       PROFILE_STOP("hevi_momx")

    enddo
    enddo

    ! start the communication after DMOMX is updated in all the blocks
    call PROF_rapstart("DYN_SE_COMM_vars",3)
    call COMM_vars8( DMOMX(:,:,:), I_COMM_DMOMX )
    call PROF_rapend("DYN_SE_COMM_vars",3)

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### momentum equation (y) #####
       PROFILE_START("hevi_momy")
       if ( TwoD ) then
          call se_fast_momy( KA, KS, KE, IA, JA, IS, IS, JJS, JJE, JEH, dtrk, DMOMY, DPRES, &
                             MOMY_t_se, MOMY_t, RCDZ, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT, J23G, F2H_XVZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,3) &
#endif
                             )
       else
          call se_fast_momy( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, dtrk, DMOMY, DPRES, &
                             MOMY_t_se, MOMY_t, RCDZ, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT, J23G, F2H_XVZ &
#ifdef HIST_TEND
                             , last, pg_t(:,:,:,3) &
#endif
                             )
       end if
       PROFILE_STOP("hevi_momy")

    enddo
    enddo

    call PROF_rapstart("DYN_SE_COMM_vars",3)
    call COMM_vars8( DMOMY(:,:,:), I_COMM_DMOMY )
    call PROF_rapend("DYN_SE_COMM_vars",3)
    call PROF_rapstart("DYN_SE_COMM_wait",3)
    call COMM_wait ( DMOMX(:,:,:), I_COMM_DMOMX, .false. )
    call COMM_wait ( DMOMY(:,:,:), I_COMM_DMOMY, .false. )
    call PROF_rapend("DYN_SE_COMM_wait",3)

    !------------------------------------------------------------------------------------------------------

#ifdef HIST_TEND
    if ( last ) then
       ! dZ before the implicit solver, for MOMZ_t_pg_se
       !$acc kernels async
       DZ_IN(:,:,:) = DMOMZ(:,:,:)
       !$acc end kernels
    end if
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### continuity equation #####
       ! the mass fluxes of the deviations [kg/s] (without numerical diffusion); the vertical one is the explicit
       ! part (the parts of J13G and J23G), the implicit part is added by the solver
       PROFILE_START("hevi_mflx_z")
       if ( TwoD ) then
          call se_fast_mflx_z_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, DMOMY, CDX, CDY, C23A_XVW, &
                                  C23B_XVW, RMAPF )
       else
          call se_fast_mflx_z( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DMOMX, DMOMY, CDX, CDY, &
                               C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
          iss = max(IIS-1,IS-IFS_OFF)
          iee = min(IIE,IEH)
          call se_fast_mflx_h( KA, KS, KE, IA, JA, iss, iee, JJS, JJE, mflx_hi(:,:,:,XDIR), DMOMX )
       end if
       jss = max(JJS-1,JS-JFS_OFF)
       jee = min(JJE,JEH)
       call se_fast_mflx_h( KA, KS, KE, IA, JA, IIS, IIE, jss, jee, mflx_hi(:,:,:,YDIR), DMOMY )
       PROFILE_STOP("hevi_mflx_z")

       !--- the tendency of D
       PROFILE_START("hevi_sr")
       call se_conv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, mflx_hi, DENS_t_se, DENS_t, Srr )
       PROFILE_STOP("hevi_sr")

       !##### momentum equation (z) #####
       PROFILE_START("hevi_sw")
       call se_fast_sww( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, Sww, DMOMZ, &
                         MOMZ_t_se, MOMZ_t, wdamp_coef &
#ifdef HIST_TEND
                         , last, wdmp_t &
#endif
                         )
       PROFILE_STOP("hevi_sw")

       !##### Thermodynamic Equation #####
       ! the fluxes of Theta of the deviations with the potential temperature of the stage
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( tflx_hi(:,:,:,ZDIR),  & ! (out)
            mflx_hi(:,:,:,ZDIR), POTT_ST, ND0,             & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ( tflx_hi(:,:,:,XDIR),  & ! (out)
            mflx_hi(:,:,:,XDIR), POTT_ST, ND0,             & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added
       call ATMOS_DYN_FVM_fluxMFY_XYZ( tflx_hi(:,:,:,YDIR),  & ! (out)
            mflx_hi(:,:,:,YDIR), POTT_ST, ND0,             & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, .true. ) ! (in) num_diff is added

       PROFILE_START("hevi_st")
       call se_conv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, tflx_hi, RHOT_t_se, RHOT_t, Stt )
       PROFILE_STOP("hevi_st")

       ! implicit solver

       PROFILE_START("hevi_solver")

       call PROF_rapstart("DYN_HEVI", 3)

       fact = dtrk**2 * J33G
       gfact = 0.5_RP * GRAV * fact

       ! the unknown is dZ (see the description of the module)

#ifdef KAMAX
       ! All the steps of the implicit solver are done in a single kernel, as in FVM-HEVI: each gang handles
       ! HEVI_NCOL columns along i, with the column work arrays private to the gang and of the fixed size KAMAX,
       ! so that they are placed in the shared memory. The coefficients and the right-hand side are computed in
       ! one loop for one column after another with the vector lanes along k, the tridiagonal systems are solved
       ! with one chunk of rows on each lane (partition method), and all the updates after the solve are done in
       ! one loop, in which the loads of a level are written before its stores (issue #4256).
       ! The deviations dZ, dD and dTheta are updated in place.
       !$acc parallel vector_length(32) async
       !$acc loop gang collapse(2) private(i,nc,PT,Co,F1,F2,F3)
       do j = JJS, JJE
       do ii = IIS, IIE, HEVI_NCOL
          ! without the cache directive, the multi-dimensional work arrays are not placed in the shared memory
          !$acc cache(PT,Co,F1,F2,F3)
          nc = min( HEVI_NCOL, IIE-ii+1 )

          ! the upwind direction from dZ (the sign of DMOMZ)
          !$acc loop seq
          do l = 1, nc
             i = ii + l - 1
             call ATMOS_DYN_FVM_flux_valueW_Z( PT(:,l), & ! (out)
                  DMOMZ(:,i,j), POTT_ST(:,i,j), GSQRT(:,i,j,I_XYZ), & ! (in)
                  CDZ )
          end do

          ! Note: F3(KS,l) (the sub-diagonal of the first row) and F1(KE-1,l)
          !       (the super-diagonal of the last row) are deliberately left
          !       unset. They are outside the tridiagonal system and the
          !       solver does not read them (KMAX = 2 included, issue #3871).
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i,az,azj,tmp,A0,A1,B0,B1,pg)
          do k = KS, KE-1
             i = ii + l - 1
             ! the area of the face normal to z without J33G, and with it (constant in the column)
             az  = AREAZ_XY (i,j)
             azj = AREAZJ_XY(i,j)
             ! the coefficients of dZ: RFDZ RGSQRT_XYW = AREAZ_XY RVOL_XYW, RCDZ RGSQRT_XYZ = AREAZ_XY RVOL_XYZ,
             ! and RCDZ RT2P RGSQRT_XYZ = AREAZ_XY RT2P (RT2P is RT2P RVOL_XYZ here)
             A0  = RT2P(k  ,i,j) * azj
             A1  = RT2P(k+1,i,j) * azj
             ! gravity term: the density at the half level is the mean of the two levels, as in the right-hand side
             tmp = fact * az * RVOL_XYW(k,i,j)
             B0  = gfact * az * RVOL_XYZ(k  ,i,j)
             B1  = gfact * az * RVOL_XYZ(k+1,i,j)
             if ( k < KE-1 ) &
             F1(k,l) =        - ( PT(k+1,l) *   A1        * tmp + B1      )
             F2(k,l) = 1.0_RP + ( PT(k  ,l) * ( A1+A0 )   * tmp + B1 - B0 )
             if ( k > KS ) &
             F3(k,l) =        - ( PT(k-1,l) *        A0   * tmp      - B0 )

             ! the right-hand side of dZ: the pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW, and the
             ! buoyancy with the densities ( dD + dt Sr ) RVOL_XYZ
             ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
             pg = - ( ( DPRES(k+1,i,j) + RT2P(k+1,i,j)*dtrk*Stt(k+1,i,j) ) &
                    - ( DPRES(k  ,i,j) + RT2P(k  ,i,j)*dtrk*Stt(k  ,i,j) ) ) &
                    * ( azj * azj * RVOL_XYW(k,i,j) ) &
                  - GRAV * 0.5_RP * azj &
                    * ( ( DDENS(k+1,i,j) + Srr(k+1,i,j) * dtrk ) * RVOL_XYZ(k+1,i,j) &
                      + ( DDENS(k  ,i,j) + Srr(k  ,i,j) * dtrk ) * RVOL_XYZ(k  ,i,j) )
             Ci(k,l) = DMOMZ(k,i,j) + dtrk * ( pg + Sww(k,i,j) )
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
          ! for debug (change to explicit integration): dZ from the old dD, computed before the loop of the updates,
          ! in which a lane would read dD at k+1 while another lane updates it, and kept in F2 (the main diagonal,
          ! not needed after the solve); the old dZ in the fluxes and in dD and dTheta
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i,azj)
          do k = KS, KE-1
             i = ii + l - 1
             azj = AREAZJ_XY(i,j)
             ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
             F2(k,l) = DMOMZ(k,i,j) &
                  + dtrk*( &
                  - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( azj * azj * RVOL_XYW(k,i,j) ) &
                  - GRAV * 0.5_RP * azj * ( DDENS(k,i,j) * RVOL_XYZ(k,i,j) + DDENS(k+1,i,j) * RVOL_XYZ(k+1,i,j) ) &
                  + Sww(k,i,j) )
             Co(k,l) = DMOMZ(k,i,j)
          end do
          end do
#endif

          ! The fluxes and dZ (k < KE), dD and dTheta: the differences of the fluxes (no metric). The levels KS and
          ! KE of dD and dTheta, at which Co at KS-1 and KE are zero, are computed as the inner levels.
          !$acc loop seq
          do l = 1, nc
          !$acc loop vector private(i,advcv,vD,vT,vM,vF,vZ)
          do k = KS, KE
             i = ii + l - 1
             advcv = - ( merge( Co(min(k,KE-1),l), 0.0_RP, k < KE ) &
                       - merge( Co(max(k-1,KS),l), 0.0_RP, k > KS ) )
             vD = DDENS(k,i,j) + dtrk * ( advcv + Srr(k,i,j) )
             advcv = - ( merge( Co(min(k,KE-1),l) * PT(min(k,KE-1),l), 0.0_RP, k < KE ) &
                       - merge( Co(max(k-1,KS),l) * PT(max(k-1,KS),l), 0.0_RP, k > KS ) )
             vT = DRHOT(k,i,j) + dtrk * ( advcv + Stt(k,i,j) )
             if ( k < KE ) then
                ! z-flux: Co is dZ [kg/s]
                vM = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                vF = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                ! z-momentum
#ifdef DEBUG_HEVI2HEVE
                vZ = F2(k,l)
#else
                vZ = Co(k,l)
#endif
             end if

             DDENS(k,i,j) = vD
             DRHOT(k,i,j) = vT
             if ( k < KE ) then
                mflx_hi(k,i,j,ZDIR) = vM
                tflx_hi(k,i,j,ZDIR) = vF
                DMOMZ  (k,i,j)      = vZ
             else
                DMOMZ(KE,i,j) = 0.0_RP
             end if
             if ( k == KS ) DMOMZ(KS-1,i,j) = 0.0_RP
          end do
          end do

       enddo
       enddo
       !$acc end parallel
#else
!OCL INDEPENDENT
!OCL PREFETCH_SEQUENTIAL(SOFT)
#ifndef __GFORTRAN__
       !$omp parallel do default(none) OMP_SCHEDULE_ &
       !$omp private(k,i,j,ii,A,B0,B1,tmp,az,azj,Ci,Co,F1,F2,F3,PT,pg,advcv) &
#if LSIZE != 1
       !$omp private(l) &
#endif
#ifdef DEBUG
       !$omp shared(DDENS0,DMOMZ0,DRHOT0) &
#endif
#if defined DEBUG || defined QUICKDEBUG
       !$omp shared(UNDEF) &
#endif
       !$omp shared(JJS,JJE,IIS,IIE,KA,KMAX,KS,KE) &
       !$omp shared(mflx_hi,tflx_hi,DMOMZ) &
       !$omp shared(DDENS,DRHOT,POTT_ST,DPRES) &
       !$omp shared(GRAV,dtrk,fact,gfact,Srr,Sww,Stt,RT2P) &
       !$omp shared(ATMOS_DYN_FVM_flux_valueW_Z) &
       !$omp shared(GSQRT,CDZ,AREAZ_XY,AREAZJ_XY,RVOL_XYZ,RVOL_XYW)
#else
       !$omp parallel do default(shared) private(i,j,k,ii) OMP_SCHEDULE_ &
#if LSIZE != 1
       !$omp private(l) &
#endif
       !$omp private(A,B0,B1,tmp,az,azj,Ci,Co,F1,F2,F3,PT,pg,advcv)
#endif
       do j = JJS, JJE
#if LSIZE == 1
       do i = IIS, IIE
#else
       do ii = IIS, IIE, LSIZE

#if defined DEBUG || defined QUICKDEBUG
    PT(:,:) = UNDEF
    Ci(:,:) = UNDEF
    Co(:,:) = UNDEF

    F1(:,:) = UNDEF
    F2(:,:) = UNDEF
    F3(:,:) = 0.0_RP
#endif

          do l = 1, LSIZE
             i = ii + l - 1
             if ( i > IIE ) exit
#endif

             ! the upwind direction from dZ (the sign of DMOMZ)
             call ATMOS_DYN_FVM_flux_valueW_Z( PT(:,l), & ! (out)
                  DMOMZ(:,i,j), POTT_ST(:,i,j), GSQRT(:,i,j,I_XYZ), & ! (in)
                  CDZ )
             ! the area of the face normal to z without J33G, and with it (constant in the column)
             az  = AREAZ_XY (i,j)
             azj = AREAZJ_XY(i,j)

             ! the coefficients of dZ: RFDZ RGSQRT_XYW = AREAZ_XY RVOL_XYW, RCDZ RGSQRT_XYZ = AREAZ_XY RVOL_XYZ,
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

             ! the right-hand side of dZ: the pressure gradient times ( J33G AREAZ_XY )**2 RVOL_XYW, and the
             ! buoyancy with the densities ( dD + dt Sr ) RVOL_XYZ
             do k = KS, KE-1
                ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                pg = - ( ( DPRES(k+1,i,j) + RT2P(k+1,i,j)*dtrk*Stt(k+1,i,j) ) &
                       - ( DPRES(k  ,i,j) + RT2P(k  ,i,j)*dtrk*Stt(k  ,i,j) ) ) &
                       * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj &
                       * ( ( DDENS(k+1,i,j) + Srr(k+1,i,j) * dtrk ) * RVOL_XYZ(k+1,i,j) &
                         + ( DDENS(k  ,i,j) + Srr(k  ,i,j) * dtrk ) * RVOL_XYZ(k  ,i,j) )
                Ci(k,l) = DMOMZ(k,i,j) + dtrk * ( pg + Sww(k,i,j) )
             enddo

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

          do l = 1, LSIZE
             i = ii + l - 1
             if ( i > IIE ) exit
#endif
             azj = AREAZJ_XY(i,j) ! for the column of this l

!OCL NORECURRENCE
             do k = KS, KE-1
#ifdef DEBUG_HEVI2HEVE
                ! for debug (change to explicit integration)
                Co(k,l) = DMOMZ(k,i,j)
                mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
                DMOMZ(k,i,j) = DMOMZ(k,i,j) &
                     + dtrk*( &
                     - ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * ( azj * azj * RVOL_XYW(k,i,j) ) &
                     - GRAV * 0.5_RP * azj * ( DDENS(k,i,j) * RVOL_XYZ(k,i,j) + DDENS(k+1,i,j) * RVOL_XYZ(k+1,i,j) ) &
                     + Sww(k,i,j) )
#else
                ! z-flux: Co is dZ [kg/s]
                mflx_hi(k,i,j,ZDIR) = mflx_hi(k,i,j,ZDIR) + Co(k,l)
                tflx_hi(k,i,j,ZDIR) = tflx_hi(k,i,j,ZDIR) + Co(k,l) * PT(k,l)
                ! z-momentum
                DMOMZ(k,i,j) = Co(k,l)
#endif
             enddo
             DMOMZ(KS-1,i,j) = 0.0_RP
             DMOMZ(KE  ,i,j) = 0.0_RP

             ! dD and dTheta: the differences of the fluxes (no metric)
             advcv = - Co(KS,l) ! Co(KS-1) = 0
             DDENS(KS,i,j) = DDENS(KS,i,j) + dtrk * ( advcv + Srr(KS,i,j) )
             advcv = - Co(KS,l) * PT(KS,l) ! Co(KS-1) = 0
             DRHOT(KS,i,j) = DRHOT(KS,i,j) + dtrk * ( advcv + Stt(KS,i,j) )
!OCL NORECURRENCE
             do k = KS+1, KE-1
                advcv = - ( Co(k,l)         - Co(k-1,l) )
                DDENS(k,i,j) = DDENS(k,i,j) + dtrk * ( advcv + Srr(k,i,j) )
                advcv = - ( Co(k,l) * PT(k,l) - Co(k-1,l) * PT(k-1,l) )
                DRHOT(k,i,j) = DRHOT(k,i,j) + dtrk * ( advcv + Stt(k,i,j) )
             enddo
             advcv = Co(KE-1,l) ! Co(KE) = 0
             DDENS(KE,i,j) = DDENS(KE,i,j) + dtrk * ( advcv + Srr(KE,i,j) )
             advcv = Co(KE-1,l) * PT(KE-1,l) ! Co(KE) = 0
             DRHOT(KE,i,j) = DRHOT(KE,i,j) + dtrk * ( advcv + Stt(KE,i,j) )

             ! check_equation_nv is not run in OpenACC builds: making it a device routine
             ! (print/stop in place of LOG_ERROR/PRC_abort) crashed the compiler
             ! (nvfortran 25.1: fort2 TERMINATED by signal 11)
#if defined(DEBUG) && ! defined(_OPENACC)
             call check_equation_nv( &
                  Co(:,l), PT(KS:KE-1,l), &
                  F1(:,l), F2(:,l), F3(:,l), &
                  DDENS0(:,i,j), DMOMZ0(:,i,j), DPRES(:,i,j), &
                  Srr(:,i,j), Sww(:,i,j), Stt(:,i,j), &
                  azj, RVOL_XYZ(:,i,j), RVOL_XYW(:,i,j), &
                  RT2P(:,i,j), &
                  dtrk, i, j, &
                  DDENS0(:,i,j), DDENS(:,i,j), DRHOT0(:,i,j), DRHOT(:,i,j) )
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

    enddo
    enddo

#ifdef PROFILE_FIPP
       call fipp_stop()
#endif

    ! the halos of the new dD and dTheta toward the neighbour processes (posted consecutively, both: the group
    ! DYN_large_heve_Dstate of the large step), read by the next short step of the stage and by the divergence
    ! damping below; not at the last short step of a stage without the damping, where nothing reads them
    if ( ( .not. stage_last ) .or. divdmp_coef > 0.0_RP ) then
       call PROF_rapstart("DYN_SE_COMM_vars",3)
       call COMM_vars8( DDENS(:,:,:), I_COMM_DDENS )
       call COMM_vars8( DRHOT(:,:,:), I_COMM_DRHOT )
       call PROF_rapend("DYN_SE_COMM_vars",3)
       call PROF_rapstart("DYN_SE_COMM_wait",3)
       call COMM_wait ( DDENS(:,:,:), I_COMM_DDENS, .false. )
       call COMM_wait ( DRHOT(:,:,:), I_COMM_DRHOT, .false. )
       call PROF_rapend("DYN_SE_COMM_wait",3)
    end if

    ! the divergence damping (issue #3986): Q = ( dTheta - dTheta at the beginning of the step ) / ( the volume
    ! times the potential temperature of the stage ), the change of dTheta over this step (with the halo exchanged
    ! above), then the damping of dX and dY by its gradient on the inner faces (the ranges of the pressure gradient)
    if ( divdmp_coef > 0.0_RP ) then
       iqe = max( IS, min( IEH+1, IA ) )
       jqe = JEH + 1
       call se_fast_qdmp( KA, KS, KE, IA, JA, IS, iqe, JS, jqe, QDMP, DRHOT, RVOL_XYZ, POTT_ST )
       if ( .not. TwoD ) then
          call se_fast_dmpx( KA, KS, KE, IA, JA, IS, IEH, JS, JE, dtrk, divdmp_coef, DMOMX, QDMP, &
                             FDX, RFDX, CDZ, CDY, MAPF, RMAPF, GSQRT &
#ifdef HIST_TEND
                             , last, ddiv_t(:,:,:,2) &
#endif
                             )
          call se_fast_dmpy( KA, KS, KE, IA, JA, IS, IE, JS, JEH, dtrk, divdmp_coef, DMOMY, QDMP, &
                             FDY, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT &
#ifdef HIST_TEND
                             , last, ddiv_t(:,:,:,3) &
#endif
                             )
       else
          call se_fast_dmpy( KA, KS, KE, IA, JA, IS, IS, JS, JEH, dtrk, divdmp_coef, DMOMY, QDMP, &
                             FDY, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT &
#ifdef HIST_TEND
                             , last, ddiv_t(:,:,:,3) &
#endif
                             )
       end if
    end if

#ifdef HIST_TEND
    if ( last ) then
       ! MOMZ_t_pg_se: the change of dZ by the implicit solver (the pressure gradient and the buoyancy of the
       ! deviations at the new level)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
          pg_t(k,i,j,1) = ( DMOMZ(k,i,j) - DZ_IN(k,i,j) ) / dtrk - Sww(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
       ! D and Theta from the fluxes of the deviations (with the new dZ)
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_DENS), advch_t(:,:,:,I_DENS), mflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_flux( advcv_t(:,:,:,I_RHOT), advch_t(:,:,:,I_RHOT), tflx_hi, RVOL_XYZ, &
                                      1.0_RP, .false., KS, KE, TwoD, IS, IE, JS, JE )
       call ATMOS_DYN_hist_tend_scale( pg_t, wdmp_t, ddiv_t, cf_t, RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ )
       call ATMOS_DYN_hist_tend_put( advcv_t, advch_t, pg_t, wdmp_t, ddiv_t, cf_t, '_se', TwoD )
    end if
    ! the kernels are asynchronous: wait for them before the end of the data regions
    !$acc wait
    !$acc end data
#endif

    !$acc wait
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit
#ifdef KAMAX
#undef Ci
#endif

  !-----------------------------------------------------------------------------
  !> The pressure of the time n (the present arrays) with the levels below and above the domain, which the metric
  !! terms read: DPRES0(KS-1) is DPRES0(KS+1) plus the difference of the reference pressure, and the hydrostatic
  !! offset uses DENS0, the density that the deviations of the fast steps are relative to
  subroutine se_dpres0( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, DPRES, DPRES0, DENS0, PHI )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: DPRES0(KA,IA,JA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: PHI(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,DPRES0,DPRES,DENS0,PHI)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, min(IIE+1,IA)
       ! one warp per column: the levels after the k loop leave idle lanes in larger vectors
       !$acc loop vector(32)
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, DPRES0(k,i,j) )
#endif
          DPRES(k,i,j) = DPRES0(k,i,j)
       enddo
       DPRES(KS-1,i,j) = DPRES0(KS-1,i,j) - DENS0(KS,i,j) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       DPRES(KE+1,i,j) = DPRES0(KE+1,i,j) - DENS0(KE,i,j) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_dpres0

  !-----------------------------------------------------------------------------
  !> X + num_diff of the density [kg/s] and the mass flux advecting the momenta mfX (3-D), for i = IIS-1 to IIE+1,
  !! j = JJS to JJE+1 (0 at KS-1 and KE+1, set at the setup): the held faces at the lateral boundaries (in any block;
  !! the rows and the columns toward a neighbour process are given by the large step) are those of mflx_hi, the
  !! others X + num_diff, so that a face has the same value in all the blocks and the processes; at the first stage
  !! also mflx_hi on the faces of the block (iss to iee, JJS to JJE)
  subroutine se_mflx_x( KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE, BND_W, BND_E, BND_N, &
       first, mfX, mflx_hi, MOMX, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE
    logical,  intent(in)    :: BND_W, BND_E, BND_N, first
    real(RP), intent(inout) :: mfX(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    real(RP) :: flx
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k,held,flx) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,iss,iee,KS,KE,IS,IE,JE,BND_W,BND_E,BND_N,first) &
    !$omp shared(mfX,mflx_hi,MOMX,num_diff)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS-1, IIE+1
    do k = KS, KE
       held = ( ( BND_W .and. i == IS-1 ) .or. ( BND_E .and. i == IE ) ) &
            .and. ( j <= JE .or. ( .not. BND_N ) )
       if ( held ) then
          mfX(k,i,j) = mflx_hi(k,i,j,XDIR)
       else
#ifdef DEBUG
          call CHECK( __LINE__, MOMX(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,XDIR) )
#endif
          flx = MOMX(k,i,j) + num_diff(k,i,j,I_DENS,XDIR)
          mfX(k,i,j) = flx
          if ( first .and. iss <= i .and. i <= iee .and. j <= JJE ) mflx_hi(k,i,j,XDIR) = flx
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_mflx_x

  !-----------------------------------------------------------------------------
  !> Y + num_diff of the density [kg/s] and the mass flux advecting the momenta mfY, for i = IIS to iee1 (IIE+1;
  !! IS in 2-D), j = JJS-1 to JJE+1, as se_mflx_x
  subroutine se_mflx_y( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, JE, BND_S, BND_N, BND_E, &
       first, mfY, mflx_hi, MOMY, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, JE
    logical,  intent(in)    :: BND_S, BND_N, BND_E, first
    real(RP), intent(inout) :: mfY(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    real(RP) :: flx
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k,held,flx) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,iee1,jss,jee,KS,KE,IE,JS,JE,BND_S,BND_N,BND_E,first) &
    !$omp shared(mfY,mflx_hi,MOMY,num_diff)
    !$acc kernels async
    do j = JJS-1, JJE+1
    do i = IIS, iee1
    do k = KS, KE
       held = ( ( BND_S .and. j == JS-1 ) .or. ( BND_N .and. j == JE ) ) &
            .and. ( i <= IE .or. ( .not. BND_E ) )
       if ( held ) then
          mfY(k,i,j) = mflx_hi(k,i,j,YDIR)
       else
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,YDIR) )
#endif
          flx = MOMY(k,i,j) + num_diff(k,i,j,I_DENS,YDIR)
          mfY(k,i,j) = flx
          if ( first .and. jss <= j .and. j <= jee .and. i <= IIE ) mflx_hi(k,i,j,YDIR) = flx
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_mflx_y

  !-----------------------------------------------------------------------------
  !> The total vertical mass flux of the stage [kg/s] (the parts of J13G and J23G, num_diff of the density and Z)
  !! advecting the momenta, mfZ, for i = IIS to IIE+1, j = JJS to JJE+1, k = KS to KE-1; at the first stage also
  !! mflx_hi on the block (0 at KS-1 and KE) (3-D)
  subroutine se_mflx_z( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, first, mflx_hi, mfZ, MOMX, MOMY, MOMZ, &
       num_diff, CDX, CDY, C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    logical,  intent(in)    :: first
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
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,first,MOMX,MOMY,MOMZ,mflx_hi,mfZ,num_diff,CDX,CDY) &
    !$omp shared(C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW,RMAPF)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, IIE+1
       ! one warp per column: the levels after the k loop leave idle lanes in larger vectors
       !$acc loop vector(32)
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
              + num_diff(k,i,j,I_DENS,ZDIR) &
              + MOMZ(k,i,j)
          mfZ(k,i,j) = flx
          if ( first .and. i <= IIE .and. j <= JJE ) mflx_hi(k,i,j,ZDIR) = flx
       enddo
       if ( first .and. i <= IIE .and. j <= JJE ) then
          mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
          mflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
       end if
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_mflx_z

  !-----------------------------------------------------------------------------
  !> se_mflx_z in 2-D (the part of J23G only)
  subroutine se_mflx_z_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, first, mflx_hi, mfZ, MOMY, MOMZ, &
       num_diff, CDX, CDY, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    logical,  intent(in)    :: first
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
    !$omp shared(JJS,JJE,IS,KS,KE,first,MOMY,MOMZ,mflx_hi,mfZ,num_diff,CDX,CDY,C23A_XVW,C23B_XVW) &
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
              + num_diff(k,IS,j,I_DENS,ZDIR) &
              + MOMZ(k,IS,j)
          mfZ(k,IS,j) = flx
          if ( first .and. j <= JJE ) mflx_hi(k,IS,j,ZDIR) = flx
       enddo
       if ( first .and. j <= JJE ) then
          mflx_hi(KS-1,IS,j,ZDIR) = 0.0_RP
          mflx_hi(KE  ,IS,j,ZDIR) = 0.0_RP
       end if
    enddo
    !$acc end kernels

    return
  end subroutine se_mflx_z_2d

  !-----------------------------------------------------------------------------
  !> The convergence of the fluxes (integrated over the faces, no metric) plus two tendencies, on the inner cells
  !! of the block, KS to KE (the fluxes in x only in 3-D)
  subroutine se_conv( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, flx, t1, t2, S )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: flx(KA,IA,JA,3)
    real(RP), intent(in)    :: t1(KA,IA,JA)
    real(RP), intent(in)    :: t2(KA,IA,JA)
    real(RP), intent(inout) :: S(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    if ( TwoD ) then
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(j,k) &
       !$omp shared(JJS,JJE,IIS,KS,KE,flx,t1,t2,S)
       !$acc kernels async
       do j = JJS, JJE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, flx(k  ,IIS,j  ,ZDIR) )
          call CHECK( __LINE__, flx(k-1,IIS,j  ,ZDIR) )
          call CHECK( __LINE__, flx(k  ,IIS,j  ,YDIR) )
          call CHECK( __LINE__, flx(k  ,IIS,j-1,YDIR) )
          call CHECK( __LINE__, t1(k,IIS,j) )
          call CHECK( __LINE__, t2(k,IIS,j) )
#endif
          S(k,IIS,j) = - ( ( flx(k,IIS,j,ZDIR) - flx(k-1,IIS,j  ,ZDIR) ) &
                         + ( flx(k,IIS,j,YDIR) - flx(k  ,IIS,j-1,YDIR) ) ) &
                     + t1(k,IIS,j) + t2(k,IIS,j)
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,k) &
       !$omp shared(JJS,JJE,IIS,IIE,KS,KE,flx,t1,t2,S)
       !$acc kernels async
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, flx(k  ,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, flx(k-1,i  ,j  ,ZDIR) )
          call CHECK( __LINE__, flx(k  ,i  ,j  ,XDIR) )
          call CHECK( __LINE__, flx(k  ,i-1,j  ,XDIR) )
          call CHECK( __LINE__, flx(k  ,i  ,j  ,YDIR) )
          call CHECK( __LINE__, flx(k  ,i  ,j-1,YDIR) )
          call CHECK( __LINE__, t1(k,i,j) )
          call CHECK( __LINE__, t2(k,i,j) )
#endif
          S(k,i,j) = - ( ( flx(k,i,j,ZDIR) - flx(k-1,i  ,j  ,ZDIR) ) &
                       + ( flx(k,i,j,XDIR) - flx(k  ,i-1,j  ,XDIR) ) &
                       + ( flx(k,i,j,YDIR) - flx(k  ,i  ,j-1,YDIR) ) ) &
                   + t1(k,i,j) + t2(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    return
  end subroutine se_conv

  !-----------------------------------------------------------------------------
  !> The slow tendency of Z: the convergence of the fluxes times J33G AREAZ_XY divided by the volume of the cell,
  !! the pressure gradient and the buoyancy of the time n and the Rayleigh damping of the time n (k = KS to KE-1,
  !! the inner columns of the block; i = IIS in 2-D)
  subroutine se_momz_tend( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, TwoD, GRAV, MOMZ_t_se, &
       qflx_hi, DPRES, DENS0, REF_dens, MOMZ0, wdamp_coef, AREAZJ_XY, RVOL_XYW &
#ifdef HIST_TEND
       , lhist, hpg, hwdmp &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: GRAV
    real(RP), intent(inout) :: MOMZ_t_se(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: REF_dens(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ0(KA,IA,JA)
    real(RP), intent(in)    :: wdamp_coef(KA)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
    real(RP), intent(inout) :: hwdmp(KA,IA,JA)
#endif

    integer  :: k, i, j, iee
    real(RP) :: advc, pg, buoy, wdmp, azj, qx
    !---------------------------------------------------------------------------

    iee = IIE
    if ( TwoD ) iee = IIS

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hwdmp) &
#endif
    !$omp private(i,j,k,advc,pg,buoy,wdmp,azj,qx) &
    !$omp shared(JJS,JJE,IIS,iee,KS,KE,TwoD,GRAV,MOMZ_t_se,qflx_hi,DPRES,DENS0,REF_dens) &
    !$omp shared(MOMZ0,wdamp_coef,AREAZJ_XY,RVOL_XYW)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, iee
!OCL NORECURRENCE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DPRES(k  ,i,j) )
       call CHECK( __LINE__, DPRES(k+1,i,j) )
       call CHECK( __LINE__, MOMZ0(k,i,j) )
#endif
       azj = AREAZJ_XY(i,j)
       if ( TwoD ) then
          qx = 0.0_RP
       else
          qx = qflx_hi(k,i,j,XDIR) - qflx_hi(k,i-1,j,XDIR)
       end if
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i,j,ZDIR) &
                + qx &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k,i,j-1,YDIR) ) * ( azj * RVOL_XYW(k,i,j) )
       pg = - ( DPRES(k+1,i,j) - DPRES(k,i,j) ) * ( azj * azj * RVOL_XYW(k,i,j) )
       ! use not density at the half level but mean density between CZ(k) and CZ(k+1)
       buoy = - GRAV * 0.5_RP * azj * ( ( DENS0(k+1,i,j) - REF_dens(k+1,i,j) ) &
                                      + ( DENS0(k  ,i,j) - REF_dens(k  ,i,j) ) )
       wdmp = - wdamp_coef(k) * ( azj * MOMZ0(k,i,j) )
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = pg + buoy
          hwdmp(k,i,j) = wdmp
       end if
#endif
       MOMZ_t_se(k,i,j) = advc + pg + buoy + wdmp
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_momz_tend

  !-----------------------------------------------------------------------------
  !> The slow tendency of X (3-D): the advection, the pressure gradient of the time n, the Coriolis force and the
  !! metric terms of FVM-HEVI (ATMOS_DYN_FVM_helper_momx)
  subroutine se_momx_tend( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, MOMX_t_se, DPRES, MOMY, &
       VELX, VELY, qflx_hi, RCDZ, RFDX, CDZ, CDY, MAPF, GSQRT, J13G, COEF_CF_U, RMAPF, F2H_UYZ &
#ifdef HIST_TEND
       , lhist, hpg, hcf &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_UY, I_UYW, I_XY_MAX, I_XYZ_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, iee, JJS, JJE
    real(RP), intent(inout) :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J13G(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: COEF_CF_U(4,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: F2H_UYZ(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
    real(RP), intent(inout) :: hcf(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, pg, cf, ybar, vbar
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hcf) &
#endif
    !$omp private(i,j,k,advc,pg,cf,ybar,vbar,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,IIS,iee,KS,KE,MOMX_t_se,DPRES,MOMY,VELX,VELY,qflx_hi) &
    !$omp shared(RCDZ,RFDX,CDZ,CDY,MAPF,GSQRT,J13G,COEF_CF_U,RMAPF,F2H_UYZ,I_UY,I_UYW)
    !$acc kernels async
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
       call CHECK( __LINE__, DPRES(k,i+1,j) )
       call CHECK( __LINE__, DPRES(k,i  ,j) )
       call CHECK( __LINE__, MOMY(k,i  ,j  ) )
       call CHECK( __LINE__, MOMY(k,i+1,j  ) )
       call CHECK( __LINE__, MOMY(k,i  ,j-1) )
       call CHECK( __LINE__, MOMY(k,i+1,j-1) )
       call CHECK( __LINE__, VELY(k,i  ,j  ) )
       call CHECK( __LINE__, VELY(k,i+1,j  ) )
       call CHECK( __LINE__, VELY(k,i  ,j-1) )
       call CHECK( __LINE__, VELY(k,i+1,j-1) )
       call CHECK( __LINE__, VELX(k,i,j) )
#endif
       f2h1 = F2H_UYZ(k,i,j)
       f2h2 = 1.0_RP - f2h1
       f2h1m = F2H_UYZ(k-1,i,j)
       f2h2m = 1.0_RP - f2h1m
       dpresm = 0.5_RP * ( DPRES(k-1,i+1,j) + DPRES(k-1,i,j) ) ! [x,y,z->u,y,w]
       dpresk = 0.5_RP * ( DPRES(k  ,i+1,j) + DPRES(k  ,i,j) ) ! [x,y,z->u,y,w]
       dpresp = 0.5_RP * ( DPRES(k+1,i+1,j) + DPRES(k+1,i,j) ) ! [x,y,z->u,y,w]
       pg = ( ( GSQRT(k,i+1,j,I_XYZ) * DPRES(k,i+1,j) & ! [x,y,z]
              - GSQRT(k,i  ,j,I_XYZ) * DPRES(k,i  ,j) & ! [x,y,z]
              ) * RFDX(i) &
            + ( J13G(k  ,i,j,I_UYW) &
              * ( f2h1  * dpresp + f2h2  * dpresk ) & ! [u,y,z->u,y,w]
              - J13G(k-1,i,j,I_UYW) &
              * ( f2h1m * dpresk + f2h2m * dpresm ) & ! [u,y,z->u,y,w]
              ) * RCDZ(k) ) &
            * MAPF(i,j,1,I_UY) * ( CDZ(k) * CDY(j) * RMAPF(i,j,2,I_UY) )
       ybar = ( MOMY(k,i  ,j  ) + MOMY(k,i+1,j  ) &
              + MOMY(k,i  ,j-1) + MOMY(k,i+1,j-1) ) * 0.25_RP
       vbar = ( VELY(k,i,j) + VELY(k,i+1,j) + VELY(k,i,j-1) + VELY(k,i+1,j-1) ) * 0.25_RP
       cf = ybar * CDY(j) * RMAPF(i,j,2,I_UY) * ( MAPF(i,j,1,I_UY) * RFDX(i) ) &
          * ( COEF_CF_U(1,i,j) &
            + COEF_CF_U(2,i,j) * ( vbar * COEF_CF_U(3,i,j) - VELX(k,i,j) * COEF_CF_U(4,i,j) ) ) ! metric term
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( MAPF(i,j,1,I_UY) * RFDX(i) )
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
          hcf(k,i,j) = cf
       end if
#endif
       MOMX_t_se(k,i,j) = advc - pg + cf
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_momx_tend

  !-----------------------------------------------------------------------------
  !> The slow tendency of X (2-D): the advection, the Coriolis force and the metric terms of FVM-HEVI
  !! (ATMOS_DYN_FVM_helper_momx_2d); no pressure gradient and no divergence damping
  subroutine se_momx_tend_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, MOMX_t_se, MOMY, VELX, AREAX_UYZ, RVOL_UYZ, &
       qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
       , lhist, hcf &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_UY, I_XY_MAX, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(inout) :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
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
    !$omp shared(JJS,JJE,IS,KS,KE,MOMX_t_se,MOMY,VELX,AREAX_UYZ,RVOL_UYZ,qflx_hi,CDY,RMAPF,COEF_CF_U,I_UY)
    !$acc kernels async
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
       MOMX_t_se(k,IS,j) = advc + cf
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_momx_tend_2d

  !-----------------------------------------------------------------------------
  !> The slow tendency of Y: the advection, the pressure gradient of the time n, the Coriolis force and the metric
  !! terms of FVM-HEVI (ATMOS_DYN_FVM_helper_momy and ATMOS_DYN_FVM_helper_momy_2d); j = JJS to min(JJE,JEH),
  !! i = IIS to IIE (IS in 2-D)
  subroutine se_momy_tend( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, TwoD, MOMY_t_se, &
       DPRES, MOMX, VELX, VELY, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, GSQRT, J23G, COEF_CF_V, &
       RMAPF, F2H_XVZ &
#ifdef HIST_TEND
       , lhist, hpg, hcf &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_XV, I_XVW, I_XY_MAX, I_XYZ_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH
    logical,  intent(in)    :: TwoD
    real(RP), intent(inout) :: MOMY_t_se(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: COEF_CF_V(4,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: F2H_XVZ(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
    real(RP), intent(inout) :: hcf(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, pg, cf, xbar, ubar
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hcf) &
#endif
    !$omp private(i,j,k,advc,pg,cf,xbar,ubar,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,JEH,IIS,IIE,KS,KE,TwoD,MOMY_t_se,DPRES,MOMX,VELX,VELY) &
    !$omp shared(qflx_hi,RCDZ,RFDY,CDZ,CDX,MAPF,GSQRT,J23G,COEF_CF_V,RMAPF,F2H_XVZ)
    !$acc kernels async
    do j = JJS, min(JJE,JEH)
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DPRES(k,i,j  ) )
       call CHECK( __LINE__, DPRES(k,i,j+1) )
       call CHECK( __LINE__, MOMX(k,i  ,j  ) )
       call CHECK( __LINE__, MOMX(k,i  ,j+1) )
       call CHECK( __LINE__, VELX(k,i  ,j  ) )
       call CHECK( __LINE__, VELX(k,i  ,j+1) )
#endif
       f2h1  = F2H_XVZ(k,i,j)
       f2h2  = 1.0_RP - f2h1
       f2h1m = F2H_XVZ(k-1,i,j)
       f2h2m = 1.0_RP - f2h1m
       dpresm = 0.5_RP * ( DPRES(k-1,i,j+1) + DPRES(k-1,i,j) ) ! [x,y,z->x,v,w]
       dpresk = 0.5_RP * ( DPRES(k  ,i,j+1) + DPRES(k  ,i,j) ) ! [x,y,z->x,v,w]
       dpresp = 0.5_RP * ( DPRES(k+1,i,j+1) + DPRES(k+1,i,j) ) ! [x,y,z->x,v,w]
       pg = ( ( GSQRT(k,i,j+1,I_XYZ) * DPRES(k,i,j+1) & ! [x,y,z]
              - GSQRT(k,i,j  ,I_XYZ) * DPRES(k,i,j  ) & ! [x,y,z]
              ) * RFDY(j) &
            + ( J23G(k  ,i,j,I_XVW) &
              * ( f2h1  * dpresp + f2h2  * dpresk ) & ! [x,v,z->x,v,w]
              - J23G(k-1,i,j,I_XVW) &
              * ( f2h1m * dpresk + f2h2m * dpresm ) & ! [x,v,z->x,v,w]
              ) * RCDZ(k) ) &
            * MAPF(i,j,2,I_XV) * ( CDZ(k) * CDX(i) * RMAPF(i,j,1,I_XV) )
       if ( TwoD ) then
          xbar = ( MOMX(k,i,j) + MOMX(k,i,j+1) ) * 0.5_RP
          ubar = ( VELX(k,i,j) + VELX(k,i,j+1) ) * 0.5_RP
          cf = - xbar * CDX(i) * RMAPF(i,j,1,I_XV) * ( MAPF(i,j,2,I_XV) * RFDY(j) ) &
               * ( COEF_CF_V(1,i,j) &
                 + COEF_CF_V(2,i,j) * ( - ubar * COEF_CF_V(4,i,j) ) ) ! no d(1/m2)/dx in 2-D
          advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i,j  ,ZDIR) &
                   + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i,j-1,YDIR) ) * ( MAPF(i,j,2,I_XV) * RFDY(j) )
       else
          xbar = ( MOMX(k,i  ,j  ) + MOMX(k,i-1,j  ) &
                 + MOMX(k,i  ,j+1) + MOMX(k,i-1,j+1) ) * 0.25_RP
          ubar = ( VELX(k,i,j) + VELX(k,i-1,j) + VELX(k,i,j+1) + VELX(k,i-1,j+1) ) * 0.25_RP
          cf = - xbar * CDX(i) * RMAPF(i,j,1,I_XV) * ( MAPF(i,j,2,I_XV) * RFDY(j) ) &
               * ( COEF_CF_V(1,i,j) &
                 + COEF_CF_V(2,i,j) * ( VELY(k,i,j) * COEF_CF_V(3,i,j) - ubar * COEF_CF_V(4,i,j) ) ) ! metric term
          advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                   + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                   + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( MAPF(i,j,2,I_XV) * RFDY(j) )
       end if
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
          hcf(k,i,j) = cf
       end if
#endif
       MOMY_t_se(k,i,j) = advc - pg + cf
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_momy_tend

  !-----------------------------------------------------------------------------
  !> The pressure of the deviations, RT2P dTheta (RT2P is RT2P RVOL_XYZ), with the levels below and above the
  !! domain, read only by the metric terms (J13G, J23G): that of the level KS+1 (KE-1) of the substep plus the
  !! change of the hydrostatic offset by the density of the substep, dD(KS) RVOL_XYZ (dD(KE) RVOL_XYZ). The slow
  !! terms hold DPRES0 and the offset with DENS0, so the total is the pressure at KS+1 (KE-1) of the substep plus the
  !! offset with the density of the substep. With qentry, also QDMP = DRHOT on k = KS to KE (dTheta at the
  !! beginning of the short step for the divergence damping)
  subroutine se_fast_dpres( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, qentry, DPRES, QDMP, RT2P, DRHOT, DDENS, PHI, &
       RVOL_XYZ )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    logical,  intent(in)    :: qentry
    real(RP), intent(inout) :: DPRES(KA,IA,JA)
    real(RP), intent(inout) :: QDMP(KA,IA,JA)
    real(RP), intent(in)    :: RT2P(KA,IA,JA)
    real(RP), intent(in)    :: DRHOT(KA,IA,JA)
    real(RP), intent(in)    :: DDENS(KA,IA,JA)
    real(RP), intent(in)    :: PHI(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,IA,KS,KE,RT2P,DRHOT,DDENS,PHI,DPRES,RVOL_XYZ,qentry,QDMP)
    !$acc kernels async
    do j = JJS, JJE+1
    do i = IIS, min(IIE+1,IA)
       ! one warp per column: the levels after the k loop leave idle lanes in larger vectors
       !$acc loop vector(32)
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, RT2P(k,i,j) )
          call CHECK( __LINE__, DRHOT(k,i,j) )
#endif
          DPRES(k,i,j) = RT2P(k,i,j) * DRHOT(k,i,j)
          if ( qentry ) QDMP(k,i,j) = DRHOT(k,i,j)
       enddo
       DPRES(KS-1,i,j) = RT2P(KS+1,i,j) * DRHOT(KS+1,i,j) &
                       - ( DDENS(KS,i,j) * RVOL_XYZ(KS,i,j) ) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
       DPRES(KE+1,i,j) = RT2P(KE-1,i,j) * DRHOT(KE-1,i,j) &
                       - ( DDENS(KE,i,j) * RVOL_XYZ(KE,i,j) ) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_dpres

  !-----------------------------------------------------------------------------
  !> The quantity of the divergence damping, QDMP = ( DRHOT - QDMP ) RVOL_XYZ / POTT_ST [kg/m3] with QDMP dTheta at
  !! the beginning of the short step on input (se_fast_dpres): the change of the density over the short step
  !! for a uniform potential temperature, on k = KS to KE, i = IIS to IIE, j = JJS to JJE (the gradient of the
  !! damping along the coordinate surface reads no level below KS or above KE)
  subroutine se_fast_qdmp( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, QDMP, DRHOT, RVOL_XYZ, POTT_ST )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: QDMP(KA,IA,JA)
    real(RP), intent(in)    :: DRHOT(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYZ(KA,IA,JA)
    real(RP), intent(in)    :: POTT_ST(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,QDMP,DRHOT,RVOL_XYZ,POTT_ST)
    !$acc kernels async copy(QDMP) copyin(DRHOT,RVOL_XYZ,POTT_ST)
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DRHOT(k,i,j) )
       call CHECK( __LINE__, QDMP(k,i,j) )
       call CHECK( __LINE__, POTT_ST(k,i,j) )
#endif
       QDMP(k,i,j) = ( DRHOT(k,i,j) - QDMP(k,i,j) ) * RVOL_XYZ(k,i,j) / POTT_ST(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_qdmp

  !-----------------------------------------------------------------------------
  !> The update of dX (3-D): the pressure gradient of the deviations times AREAX_UYZ / GSQRT(I_UYZ), the slow and the
  !! physics tendencies (the divergence damping is added after the update of dTheta, se_fast_dmpx)
  subroutine se_fast_momx( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, dtrk, DMOMX, DPRES, &
       MOMX_t_se, MOMX_t, RCDZ, RFDX, CDZ, CDY, MAPF, RMAPF, GSQRT, J13G, F2H_UYZ &
#ifdef HIST_TEND
       , lhist, hpg &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_UY, I_UYW, I_XY_MAX, I_XYZ_MAX
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, iee, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(inout) :: DMOMX(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J13G(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: F2H_UYZ(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: pg
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg) &
#endif
    !$omp private(i,j,k,pg,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,IIS,iee,KS,KE,dtrk,DMOMX,DPRES,MOMX_t_se,MOMX_t) &
    !$omp shared(RCDZ,RFDX,CDZ,CDY,MAPF,RMAPF,GSQRT,J13G,F2H_UYZ,I_UY,I_UYW)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, iee
!OCL NORECURRENCE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DPRES(k,i+1,j) )
       call CHECK( __LINE__, DPRES(k,i  ,j) )
       call CHECK( __LINE__, DPRES(k+1,i+1,j) )
       call CHECK( __LINE__, DPRES(k+1,i  ,j) )
       call CHECK( __LINE__, DMOMX(k,i,j) )
#endif
       f2h1 = F2H_UYZ(k,i,j)
       f2h2 = 1.0_RP - f2h1
       f2h1m = F2H_UYZ(k-1,i,j)
       f2h2m = 1.0_RP - f2h1m
       dpresm = 0.5_RP * ( DPRES(k-1,i+1,j) + DPRES(k-1,i,j) ) ! [x,y,z->u,y,w]
       dpresk = 0.5_RP * ( DPRES(k  ,i+1,j) + DPRES(k  ,i,j) ) ! [x,y,z->u,y,w]
       dpresp = 0.5_RP * ( DPRES(k+1,i+1,j) + DPRES(k+1,i,j) ) ! [x,y,z->u,y,w]
       pg = ( ( GSQRT(k,i+1,j,I_XYZ) * DPRES(k,i+1,j) & ! [x,y,z]
              - GSQRT(k,i  ,j,I_XYZ) * DPRES(k,i  ,j) & ! [x,y,z]
              ) * RFDX(i) &
            + ( J13G(k  ,i,j,I_UYW) &
              * ( f2h1  * dpresp + f2h2  * dpresk ) & ! [u,y,z->u,y,w]
              - J13G(k-1,i,j,I_UYW) &
              * ( f2h1m * dpresk + f2h2m * dpresm ) & ! [u,y,z->u,y,w]
              ) * RCDZ(k) ) &
            * MAPF(i,j,1,I_UY) * ( CDZ(k) * CDY(j) * RMAPF(i,j,2,I_UY) )
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
       end if
#endif
       DMOMX(k,i,j) = DMOMX(k,i,j) + dtrk * ( - pg + MOMX_t_se(k,i,j) + MOMX_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_momx

  !-----------------------------------------------------------------------------
  !> The update of dX (2-D): the slow and the physics tendencies only
  subroutine se_fast_momx_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, dtrk, DMOMX, MOMX_t_se, MOMX_t )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(in)    :: dtrk
    real(RP), intent(inout) :: DMOMX(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t_se(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ private(j,k) &
    !$omp shared(JJS,JJE,IS,KS,KE,dtrk,DMOMX,MOMX_t_se,MOMX_t)
    !$acc kernels async
    do j = JJS, JJE
!OCL NORECURRENCE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DMOMX(k,IS,j) )
#endif
       DMOMX(k,IS,j) = DMOMX(k,IS,j) + dtrk * ( MOMX_t_se(k,IS,j) + MOMX_t(k,IS,j) )
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_momx_2d

  !-----------------------------------------------------------------------------
  !> The update of dY: the pressure gradient of the deviations times AREAY_XVZ / GSQRT(I_XVZ), the slow and the
  !! physics tendencies (the divergence damping is added after the update of dTheta, se_fast_dmpy); j = JJS to
  !! min(JJE,JEH), i = IIS to IIE
  subroutine se_fast_momy( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, dtrk, DMOMY, DPRES, &
       MOMY_t_se, MOMY_t, RCDZ, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT, J23G, F2H_XVZ &
#ifdef HIST_TEND
       , lhist, hpg &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_XV, I_XVW, I_XY_MAX, I_XYZ_MAX
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH
    real(RP), intent(in)    :: dtrk
    real(RP), intent(inout) :: DMOMY(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t_se(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: F2H_XVZ(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: pg
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg) &
#endif
    !$omp private(i,j,k,pg,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,JEH,IIS,IIE,KS,KE,dtrk,DMOMY,DPRES,MOMY_t_se,MOMY_t) &
    !$omp shared(RCDZ,RFDY,CDZ,CDX,MAPF,RMAPF,GSQRT,J23G,F2H_XVZ)
    !$acc kernels async
    do j = JJS, min(JJE,JEH)
    do i = IIS, IIE
!OCL NORECURRENCE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DPRES(k,i,j  ) )
       call CHECK( __LINE__, DPRES(k,i,j+1) )
       call CHECK( __LINE__, DPRES(k+1,i,j  ) )
       call CHECK( __LINE__, DPRES(k+1,i,j+1) )
       call CHECK( __LINE__, DMOMY(k,i,j) )
#endif
       f2h1  = F2H_XVZ(k,i,j)
       f2h2  = 1.0_RP - f2h1
       f2h1m = F2H_XVZ(k-1,i,j)
       f2h2m = 1.0_RP - f2h1m
       dpresm = 0.5_RP * ( DPRES(k-1,i,j+1) + DPRES(k-1,i,j) ) ! [x,y,z->x,v,w]
       dpresk = 0.5_RP * ( DPRES(k  ,i,j+1) + DPRES(k  ,i,j) ) ! [x,y,z->x,v,w]
       dpresp = 0.5_RP * ( DPRES(k+1,i,j+1) + DPRES(k+1,i,j) ) ! [x,y,z->x,v,w]
       pg = ( ( GSQRT(k,i,j+1,I_XYZ) * DPRES(k,i,j+1) & ! [x,y,z]
              - GSQRT(k,i,j  ,I_XYZ) * DPRES(k,i,j  ) & ! [x,y,z]
              ) * RFDY(j) &
            + ( J23G(k  ,i,j,I_XVW) &
              * ( f2h1  * dpresp + f2h2  * dpresk ) & ! [x,v,z->x,v,w]
              - J23G(k-1,i,j,I_XVW) &
              * ( f2h1m * dpresk + f2h2m * dpresm ) & ! [x,v,z->x,v,w]
              ) * RCDZ(k) ) &
            * MAPF(i,j,2,I_XV) * ( CDZ(k) * CDX(i) * RMAPF(i,j,1,I_XV) )
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
       end if
#endif
       DMOMY(k,i,j) = DMOMY(k,i,j) + dtrk * ( - pg + MOMY_t_se(k,i,j) + MOMY_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_momy

  !-----------------------------------------------------------------------------
  !> The divergence damping of dX (issue #3986), after the update of dTheta: dX = dX + dtrk div, with div =
  !! - divdmp_coef ( FDX / m1 / dtrk )**2 times the gradient of QDMP along the coordinate surface, the difference of
  !! QDMP at the same level k times GSQRT at the point of the momentum, without the metric terms (J13G) of the
  !! pressure gradient of se_fast_momx, in its form otherwise (the map factors and the area factors); j = JJS to
  !! JJE, i = IIS to IIE (the ranges of the pressure gradient). The gradient at constant z, with the metric terms,
  !! makes the fast step unstable over steep slopes for short time steps well below the acoustic limit (roughly
  !! c dtau / dx < 1.5 s sqrt(divdmp_coef), s the slope), which the gradient along the coordinate surface does not
  !! (the decision experiments of issue #3986)
  subroutine se_fast_dmpx( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, divdmp_coef, DMOMX, QDMP, &
       FDX, RFDX, CDZ, CDY, MAPF, RMAPF, GSQRT &
#ifdef HIST_TEND
       , lhist, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_UYZ, I_UY, I_XY_MAX, I_XYZ_MAX
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: DMOMX(KA,IA,JA)
    real(RP), intent(in)    :: QDMP(KA,IA,JA)
    real(RP), intent(in)    :: FDX(IA-1)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: ddmp, div, gq
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hdiv) &
#endif
    !$omp private(i,j,k,ddmp,div,gq) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,dtrk,divdmp_coef,DMOMX,QDMP,FDX) &
    !$omp shared(RFDX,CDZ,CDY,MAPF,RMAPF,GSQRT,I_UY,I_UYZ)
#ifdef HIST_TEND
    !$acc kernels async copy(DMOMX,hdiv) &
#else
    !$acc kernels async copy(DMOMX) &
#endif
    !$acc copyin(QDMP,FDX,RFDX,CDZ,CDY,MAPF,RMAPF,GSQRT)
    do j = JJS, JJE
    do i = IIS, IIE
       ! out of the k loop: a division at each point is slow on the GPU; one warp per column
       ddmp = - divdmp_coef * ( FDX(i) * RMAPF(i,j,1,I_UY) / dtrk )**2
       !$acc loop vector(32)
!OCL NORECURRENCE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, QDMP(k,i+1,j) )
       call CHECK( __LINE__, QDMP(k,i,j) )
       call CHECK( __LINE__, DMOMX(k,i,j) )
#endif
       gq = GSQRT(k,i,j,I_UYZ) * ( QDMP(k,i+1,j) - QDMP(k,i,j) ) * RFDX(i) &
          * MAPF(i,j,1,I_UY) * ( CDZ(k) * CDY(j) * RMAPF(i,j,2,I_UY) )
       div = ddmp * gq
#ifdef HIST_TEND
       if ( lhist ) hdiv(k,i,j) = div
#endif
       DMOMX(k,i,j) = DMOMX(k,i,j) + dtrk * div
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_dmpx

  !-----------------------------------------------------------------------------
  !> The divergence damping of dY (issue #3986), after the update of dTheta: dY = dY + dtrk div, with div =
  !! - divdmp_coef ( FDY / m2 / dtrk )**2 times the gradient of QDMP along the coordinate surface, the difference of
  !! QDMP at the same level k times GSQRT at the point of the momentum, without the metric terms (J23G) of the
  !! pressure gradient of se_fast_momy, in its form otherwise (the map factors and the area factors); j = JJS to
  !! JJE, i = IIS to IIE (the ranges of the pressure gradient). The gradient at constant z, with the metric terms,
  !! makes the fast step unstable over steep slopes for short time steps well below the acoustic limit (roughly
  !! c dtau / dx < 1.5 s sqrt(divdmp_coef), s the slope), which the gradient along the coordinate surface does not
  !! (the decision experiments of issue #3986)
  subroutine se_fast_dmpy( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, dtrk, divdmp_coef, DMOMY, QDMP, &
       FDY, RFDY, CDZ, CDX, MAPF, RMAPF, GSQRT &
#ifdef HIST_TEND
       , lhist, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XVZ, I_XV, I_XY_MAX, I_XYZ_MAX
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: DMOMY(KA,IA,JA)
    real(RP), intent(in)    :: QDMP(KA,IA,JA)
    real(RP), intent(in)    :: FDY(JA-1)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: ddmp, div, gq
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hdiv) &
#endif
    !$omp private(i,j,k,ddmp,div,gq) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,dtrk,divdmp_coef,DMOMY,QDMP,FDY) &
    !$omp shared(RFDY,CDZ,CDX,MAPF,RMAPF,GSQRT)
#ifdef HIST_TEND
    !$acc kernels async copy(DMOMY,hdiv) &
#else
    !$acc kernels async copy(DMOMY) &
#endif
    !$acc copyin(QDMP,FDY,RFDY,CDZ,CDX,MAPF,RMAPF,GSQRT)
    do j = JJS, JJE
    do i = IIS, IIE
       ! out of the k loop: a division at each point is slow on the GPU; one warp per column
       ddmp = - divdmp_coef * ( FDY(j) * RMAPF(i,j,2,I_XV) / dtrk )**2
       !$acc loop vector(32)
!OCL NORECURRENCE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, QDMP(k,i,j+1) )
       call CHECK( __LINE__, QDMP(k,i,j) )
       call CHECK( __LINE__, DMOMY(k,i,j) )
#endif
       gq = GSQRT(k,i,j,I_XVZ) * ( QDMP(k,i,j+1) - QDMP(k,i,j) ) * RFDY(j) &
          * MAPF(i,j,2,I_XV) * ( CDZ(k) * CDX(i) * RMAPF(i,j,1,I_XV) )
       div = ddmp * gq
#ifdef HIST_TEND
       if ( lhist ) hdiv(k,i,j) = div
#endif
       DMOMY(k,i,j) = DMOMY(k,i,j) + dtrk * div
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_dmpy

  !-----------------------------------------------------------------------------
  !> The explicit part of the vertical mass flux of the deviations [kg/s] (the parts of J13G and J23G from dX and dY;
  !! 0 at KS-1 and KE) on the inner columns of the block (3-D)
  subroutine se_fast_mflx_z( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, mflx_hi, DMOMX, DMOMY, CDX, CDY, &
       C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DMOMX(KA,IA,JA)
    real(RP), intent(in)    :: DMOMY(KA,IA,JA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: C13A_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C13B_UYW(KA,IA,JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,DMOMX,DMOMY,mflx_hi,CDX,CDY,C13A_UYW,C13B_UYW,C23A_XVW,C23B_XVW,RMAPF)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
       mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
       ! one warp per column: the levels after the k loop leave idle lanes in larger vectors
       !$acc loop vector(32)
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, DMOMX(k+1,i  ,j) )
          call CHECK( __LINE__, DMOMX(k+1,i-1,j) )
          call CHECK( __LINE__, DMOMX(k  ,i  ,j) )
          call CHECK( __LINE__, DMOMX(k  ,i-1,j) )
          call CHECK( __LINE__, DMOMY(k+1,i,j) )
          call CHECK( __LINE__, DMOMY(k+1,i,j-1) )
          call CHECK( __LINE__, DMOMY(k  ,i,j) )
          call CHECK( __LINE__, DMOMY(k  ,i,j-1) )
#endif
          mflx_hi(k,i,j,ZDIR) = CDX(i) * CDY(j) &
                              * ( ( C13A_UYW(k,i  ,j) * DMOMX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * DMOMX(k,i  ,j) &
                                  + C13A_UYW(k,i-1,j) * DMOMX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * DMOMX(k,i-1,j) ) &
                                * RMAPF(i,j,2,I_XY) & ! [{u,y,z->x,y,w}]
                                + ( C23A_XVW(k,i,j  ) * DMOMY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * DMOMY(k,i,j  ) &
                                  + C23A_XVW(k,i,j-1) * DMOMY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * DMOMY(k,i,j-1) ) &
                                * RMAPF(i,j,1,I_XY) ) ! [{x,v,z->x,y,w}]
       enddo
       mflx_hi(KE,i,j,ZDIR) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_mflx_z

  !-----------------------------------------------------------------------------
  !> se_fast_mflx_z in 2-D (the part of J23G only)
  subroutine se_fast_mflx_z_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, mflx_hi, DMOMY, CDX, CDY, C23A_XVW, &
       C23B_XVW, RMAPF )
    use scale_atmos_grid_cartesC_index, only: &
       I_XY, I_XY_MAX, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DMOMY(KA,IA,JA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: C23A_XVW(KA,IA,JA)
    real(RP), intent(in)    :: C23B_XVW(KA,IA,JA)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)

    integer :: k, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ &
    !$omp shared(JJS,JJE,IS,KS,KE,DMOMY,mflx_hi,CDX,CDY,C23A_XVW,C23B_XVW,RMAPF)
    !$acc kernels async
    do j = JJS, JJE
       mflx_hi(KS-1,IS,j,ZDIR) = 0.0_RP
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, DMOMY(k+1,IS,j) )
          call CHECK( __LINE__, DMOMY(k+1,IS,j-1) )
          call CHECK( __LINE__, DMOMY(k  ,IS,j) )
          call CHECK( __LINE__, DMOMY(k  ,IS,j-1) )
#endif
          mflx_hi(k,IS,j,ZDIR) = CDX(IS) * CDY(j) * RMAPF(IS,j,1,I_XY) & ! [{x,v,z->x,y,w}]
                               * ( C23A_XVW(k,IS,j  ) * DMOMY(k+1,IS,j  ) + C23B_XVW(k,IS,j  ) * DMOMY(k,IS,j  ) &
                                 + C23A_XVW(k,IS,j-1) * DMOMY(k+1,IS,j-1) + C23B_XVW(k,IS,j-1) * DMOMY(k,IS,j-1) )
       enddo
       mflx_hi(KE,IS,j,ZDIR) = 0.0_RP
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_mflx_z_2d

  !-----------------------------------------------------------------------------
  !> A horizontal mass flux of the deviations [kg/s]: the deviation of the momentum (dX or dY) on the faces
  !! i = iss to iee, j = jss to jee, k = KS to KE
  subroutine se_fast_mflx_h( KA, KS, KE, IA, JA, iss, iee, jss, jee, mflx, DMOM )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, iss, iee, jss, jee
    real(RP), intent(inout) :: mflx(KA,IA,JA)
    real(RP), intent(in)    :: DMOM(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(jss,jee,iss,iee,KS,KE,mflx,DMOM)
    !$acc kernels async
    ! four columns of 32 threads per block: the collapse of the three loops spends most instructions on the indices
    !$acc loop gang collapse(2) vector(4)
    do j = jss, jee
    do i = iss, iee
    !$acc loop vector(32)
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DMOM(k,i,j) )
#endif
       mflx(k,i,j) = DMOM(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_mflx_h

  !-----------------------------------------------------------------------------
  !> The right-hand side of the equation of dZ without the pressure gradient and the buoyancy, Sww: the Rayleigh
  !! damping of the deviation, the slow and the physics tendencies (k = KS to KE-1, the inner columns of the block;
  !! the divergence damping has no vertical part, issue #3986)
  subroutine se_fast_sww( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, Sww, DMOMZ, &
       MOMZ_t_se, MOMZ_t, wdamp_coef &
#ifdef HIST_TEND
       , lhist, hwdmp &
#endif
       )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    real(RP), intent(inout) :: Sww(KA,IA,JA)
    real(RP), intent(in)    :: DMOMZ(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t_se(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in)    :: wdamp_coef(KA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hwdmp(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: wdmp
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hwdmp) &
#endif
    !$omp private(i,j,k,wdmp) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,Sww,DMOMZ,MOMZ_t_se,MOMZ_t,wdamp_coef)
    !$acc kernels async
    ! four columns of 32 threads per block: the collapse of the three loops spends most instructions on the indices
    !$acc loop gang collapse(2) vector(4)
    do j = JJS, JJE
    do i = IIS, IIE
    !$acc loop vector(32)
!OCL NORECURRENCE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, DMOMZ(k,i,j) )
#endif
       wdmp = - wdamp_coef(k) * DMOMZ(k,i,j)
#ifdef HIST_TEND
       if ( lhist ) then
          hwdmp(k,i,j) = wdmp
       end if
#endif
       Sww(k,i,j) = wdmp + MOMZ_t_se(k,i,j) + MOMZ_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine se_fast_sww

#ifdef DEBUG
  !-----------------------------------------------------------------------------
  !> check of the equations of the implicit solver, in the new variables: VECT is dZ at the new time, DDENS and
  !! DMOMZ are dD and dZ before the substep, DPRES the pressure of the deviations before the substep, RT2P is RT2P
  !! RVOL_XYZ, Sr, Sw, St are the tendencies of dD, dZ, dTheta; AREAZJ = J33G AREAZ_XY of the column. DENS_N and
  !! RHOT_N are the changes of dD and dTheta. The errors are relative to the largest term of each row (the scale of
  !! the row of dZ is that of its terms, weaker than the relative error of the present form)
!OCL SERIAL
  subroutine check_equation_nv( &
       VECT, PT_W, &
       upper, diagonal, lower, &
       DDENS, DMOMZ, DPRES, &
       Sr, Sw, St, &
       AREAZJ, RVOL, RVOLW, &
       RT2P, &
       dt, i, j, &
       D_O, D_N, T_O, T_N )
    use scale_const, only: &
         EPS => CONST_EPS, &
         GRAV => CONST_GRAV
    use scale_prc, only: &
         PRC_abort
    implicit none
    real(RP), intent(in) :: VECT(KS:KE-1)
    real(RP), intent(in) :: PT_W(KS:KE-1) ! potential temperature at the half levels used in the solver
    real(RP), intent(in) :: upper(KS:KE-1), diagonal(KS:KE-1), lower(KS:KE-1) ! tridiagonal coefficients
    real(RP), intent(in) :: DDENS(KA)
    real(RP), intent(in) :: DMOMZ(KA)
    real(RP), intent(in) :: DPRES(KA)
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

    ! 1e-6 in double precision; 100 epsilon in single precision.
    real(RP), parameter :: small = max( 1e-6_RP, 100.0_RP * epsilon(1.0_RP) )

    real(RP) :: MOMZ_N(KA)
    real(RP) :: DENS_N(KA)
    real(RP) :: RHOT_N(KA)

    real(RP) :: PT(KA)

    real(RP) :: error, lhs, rhs, scale, pgt, bct, allow, matrix_scale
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

    ! the changes (the increments)
    do k = KS, KE
       DENS_N(k) = dt * ( - ( MOMZ_N(k) - MOMZ_N(k-1) ) + Sr(k) )
       RHOT_N(k) = dt * ( - ( MOMZ_N(k)*PT(k) - MOMZ_N(k-1)*PT(k-1) ) + St(k) )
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
          LOG_ERROR("check_equation_nv",*)"dD error", k, i, j, lhs - rhs, lhs, rhs, allow
          call PRC_abort
       endif
    enddo

    do k = KS, KE-1
       lhs = ( MOMZ_N(k) - DMOMZ(k) ) / dt
       pgt = - ( ( DPRES(k+1) - DPRES(k) ) + ( RT2P(k+1) * RHOT_N(k+1) - RT2P(k) * RHOT_N(k) ) ) &
             * AREAZJ * AREAZJ * RVOLW(k)
       bct = - GRAV * AREAZJ * ( ( DDENS(k+1) + DENS_N(k+1) ) * RVOL(k+1) &
                               + ( DDENS(k  ) + DENS_N(k  ) ) * RVOL(k  ) ) * 0.5_RP
       rhs = pgt + bct + Sw(k)
       scale = max( abs(lhs), abs(pgt), abs(bct), abs(Sw(k)) )
       if ( RP /= DP ) then
          ! Include the operands before differencing the momenta and the pressure terms.
          scale = max( scale, ( abs(MOMZ_N(k)) + abs(DMOMZ(k)) ) / dt, &
                              ( abs(DPRES(k+1)) + abs(DPRES(k)) &
                                + abs(RT2P(k+1) * RHOT_N(k+1)) + abs(RT2P(k) * RHOT_N(k)) ) &
                              * AREAZJ * AREAZJ * RVOLW(k) )
          ! At large vertical Courant numbers the matrix products can cancel. Scale the
          ! solver's rounding error by their magnitudes, in the same tendency units.
          matrix_scale = abs( diagonal(k) * MOMZ_N(k) )
          if ( k < KE-1 ) matrix_scale = matrix_scale + abs( upper(k) * MOMZ_N(k+1) )
          if ( k > KS   ) matrix_scale = matrix_scale + abs( lower(k) * MOMZ_N(k-1) )
          scale = max( scale, matrix_scale / dt )
       endif
       if ( scale > 0.0_RP ) then
          error = ( lhs - rhs ) / scale
       else
          error = 0.0_RP
       end if
       if ( abs(error) > small ) then
          LOG_ERROR("check_equation_nv",*)"dZ error", k, i, j, error, lhs, rhs
          LOG_ERROR_CONT(*) MOMZ_N(k), DMOMZ(k), dt
          call PRC_abort
       endif
    enddo

    do k = KS, KE
       lhs = ( T_N(k) - T_O(k) ) / dt
       rhs = - ( MOMZ_N(k)*PT(k) - MOMZ_N(k-1)*PT(k-1) ) + St(k)
       scale = max( abs(lhs), abs(MOMZ_N(k)*PT(k)) + abs(MOMZ_N(k-1)*PT(k-1)) + abs(St(k)) )
       allow = small * scale + 4.0_RP * epsilon(1.0_RP) * ( abs(T_N(k)) + abs(T_O(k)) ) / dt
       if ( abs( lhs - rhs ) > allow ) then
          LOG_ERROR("check_equation_nv",*)"dTheta error", k, i, j, lhs - rhs, lhs, rhs, allow
          call PRC_abort
       endif
    enddo

    return
  end subroutine check_equation_nv
#endif

end module scale_atmos_dyn_tstep_short_fvm_hevi_split_explicit
