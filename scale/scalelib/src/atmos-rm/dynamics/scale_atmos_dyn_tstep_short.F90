!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamical scheme
!!
!! @par Description
!!          Dynamical scheme selector for dynamical short time step
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_short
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
  public :: ATMOS_DYN_Tstep_short_regist

  abstract interface
     !> setup
     subroutine short_setup
     end subroutine short_setup

     !> finalize
     subroutine short_finalize
     end subroutine short_finalize

     !> calculation values at next temporal step
     subroutine short( DENS_new, MOMZ_new, MOMX_new, MOMY_new, RHOT_new, & ! (out)
                       PROG_new,                                         & ! (out)
                       mflx_hi,  tflx_hi,  momflx_hi,                    & ! (out)
                       DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! (in)
                       DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! (in)
                       DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! (in)
                       PROG0, PROG,                                      & ! (in)
                       DPRES0, RT2P, CORIOLI,                            & ! (in)
                       num_diff, wdamp_coef, divdmp_coef, DDIV,          & ! (in)
                       FLAG_FCT_MOMENTUM, FLAG_FCT_T,                    & ! (in)
                       FLAG_FCT_ALONG_STREAM,                            & ! (in)
                       CDZ, FDZ, FDX, FDY,                               & ! (in)
                       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! (in)
                       PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! (in)
                       REF_dens, REF_rhot,                               & ! (in)
                       BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! (in)
                       dtrk, dt, last, hist_momflx                       ) ! (in)
       use scale_precision
       use scale_atmos_grid_cartesC_index
       use scale_index
       real(RP), intent(out) :: DENS_new(KA,IA,JA)   ! prognostic variables
       real(RP), intent(out) :: MOMZ_new(KA,IA,JA)   !
       real(RP), intent(out) :: MOMX_new(KA,IA,JA)   !
       real(RP), intent(out) :: MOMY_new(KA,IA,JA)   !
       real(RP), intent(out) :: RHOT_new(KA,IA,JA)   !
       real(RP), intent(out) :: PROG_new(KA,IA,JA,VA)  !

       real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux
       real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! internal energy flux
       real(RP), intent(out)   :: momflx_hi(KA,IA,JA,3,3) ! momentum flux (direction, MOMZ/MOMX/MOMY); set only if hist_momflx

       real(RP), intent(in),target :: DENS0(KA,IA,JA) ! prognostic variables at previous dynamical time step
       real(RP), intent(in),target :: MOMZ0(KA,IA,JA) !
       real(RP), intent(in),target :: MOMX0(KA,IA,JA) !
       real(RP), intent(in),target :: MOMY0(KA,IA,JA) !
       real(RP), intent(in),target :: RHOT0(KA,IA,JA) !

       real(RP), intent(in)  :: DENS(KA,IA,JA)      ! prognostic variables at previous RK step
       real(RP), intent(in)  :: MOMZ(KA,IA,JA)      !
       real(RP), intent(in)  :: MOMX(KA,IA,JA)      !
       real(RP), intent(in)  :: MOMY(KA,IA,JA)      !
       real(RP), intent(in)  :: RHOT(KA,IA,JA)      !

       real(RP), intent(in)  :: DENS_t(KA,IA,JA)    ! tendency
       real(RP), intent(in)  :: MOMZ_t(KA,IA,JA)    !
       real(RP), intent(in)  :: MOMX_t(KA,IA,JA)    !
       real(RP), intent(in)  :: MOMY_t(KA,IA,JA)    !
       real(RP), intent(in)  :: RHOT_t(KA,IA,JA)    !

       real(RP), intent(in)  :: PROG0(KA,IA,JA,VA)
       real(RP), intent(in)  :: PROG (KA,IA,JA,VA)

       real(RP), intent(in)  :: DPRES0  (KA,IA,JA)
       real(RP), intent(in)  :: RT2P    (KA,IA,JA)
       real(RP), intent(in)  :: CORIOLI (   IA,JA)
       ! num_diff: integrated over the faces (ATMOS_DYN_fvm_numfilter_flux with GSQRT; the new variables)
       real(RP), intent(in)  :: num_diff(KA,IA,JA,5,3)
       real(RP), intent(in)  :: wdamp_coef(KA)
       ! divdmp_coef: the coefficient of the divergence damping of this call, which adds divdmp_coef dx**2 grad(DDIV)
       ! to the momenta whatever its time step; the short time integrators give ATMOS_DYN_DIVDMP_COEF times the time
       ! step of the stage over the short time step, so that the damping is the same per short step with every
       ! integrator (issue #3999)
       real(RP), intent(in)  :: divdmp_coef
       real(RP), intent(in)  :: DDIV(KA,IA,JA)

       logical,  intent(in)  :: FLAG_FCT_MOMENTUM
       logical,  intent(in)  :: FLAG_FCT_T
       logical,  intent(in)  :: FLAG_FCT_ALONG_STREAM

       real(RP), intent(in)  :: CDZ (KA)
       real(RP), intent(in)  :: FDZ (KA-1)
       real(RP), intent(in)  :: FDX (IA-1)
       real(RP), intent(in)  :: FDY (JA-1)
       real(RP), intent(in)  :: RCDZ(KA)
       real(RP), intent(in)  :: RCDX(IA)
       real(RP), intent(in)  :: RCDY(JA)
       real(RP), intent(in)  :: RFDZ(KA-1)
       real(RP), intent(in)  :: RFDX(IA-1)
       real(RP), intent(in)  :: RFDY(JA-1)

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

       real(RP), intent(in)  :: dtrk ! time step of the stage: the output is the state of the step start plus dtrk
                                     ! times the tendency of the stage
       real(RP), intent(in)  :: dt   ! the short time step of the integrator (FVM-HIVI, and FVM-HEVI with
                                     ! IMPLICIT_SCHEME = "CENTERED", evaluate their implicit terms at a time level
                                     ! within it; not used by FVM-HEVE)
       logical,  intent(in)  :: last
       logical,  intent(in)  :: hist_momflx
     end subroutine short

     !> calculation values at next temporal step (split explicit)
     subroutine short_split_explicit( DDENS_new, DMOMZ_new, DMOMX_new, DMOMY_new, DRHOT_new, & ! (inout)
                       mflx_hi,  tflx_hi,                                & ! (out)
                       DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! (in)
                       DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se, &  ! (in)
                       RT2P,                                             & ! (in)
                       wdamp_coef, divdmp_coef,                          & ! (in)
                       CDZ, FDZ, FDX, FDY,                               & ! (in)
                       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! (in)
                       PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! (in)
                       BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! (in)
                       dtrk, last, stage_last                            ) ! (in)
       use scale_precision
       use scale_atmos_grid_cartesC_index
       use scale_index
       real(RP), intent(inout) :: DDENS_new(KA,IA,JA)   ! prognostic variables
       real(RP), intent(inout) :: DMOMZ_new(KA,IA,JA)   !
       real(RP), intent(inout) :: DMOMX_new(KA,IA,JA)   !
       real(RP), intent(inout) :: DMOMY_new(KA,IA,JA)   !
       real(RP), intent(inout) :: DRHOT_new(KA,IA,JA)   !

       real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! mass flux
       real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! internal energy flux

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

       real(RP), intent(in)  :: RT2P    (KA,IA,JA)
       real(RP), intent(in)  :: wdamp_coef(KA)
       real(RP), intent(in) :: divdmp_coef

       real(RP), intent(in)  :: CDZ (KA)
       real(RP), intent(in)  :: FDZ (KA-1)
       real(RP), intent(in)  :: FDX (IA-1)
       real(RP), intent(in)  :: FDY (JA-1)
       real(RP), intent(in)  :: RCDZ(KA)
       real(RP), intent(in)  :: RCDX(IA)
       real(RP), intent(in)  :: RCDY(JA)
       real(RP), intent(in)  :: RFDZ(KA-1)
       real(RP), intent(in)  :: RFDX(IA-1)
       real(RP), intent(in)  :: RFDY(JA-1)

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
       logical,  intent(in)  :: stage_last ! the last short step of the stage
     end subroutine short_split_explicit

     !> set the IDs of the exchanges of DMOMX, DMOMY, DDENS and DRHOT of the split-explicit short step
     subroutine short_split_explicit_set_vid( vid_dmomx, vid_dmomy, vid_ddens, vid_drhot )
       integer, intent(in) :: vid_dmomx
       integer, intent(in) :: vid_dmomy
       integer, intent(in) :: vid_ddens
       integer, intent(in) :: vid_drhot
     end subroutine short_split_explicit_set_vid

     subroutine short_split_explicit_calc_slow_terms( &
       DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se, &  ! (inout, out, out, out, inout)
       mflx_hi, tflx_hi, momflx_hi,                 & ! (inout, out, out)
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

       use scale_precision
       use scale_atmos_grid_cartesC_index
       use scale_index
       real(RP), intent(inout) :: DENS_t_se(KA,IA,JA) ! set only at the first stage
       real(RP), intent(out) :: MOMZ_t_se(KA,IA,JA)
       real(RP), intent(out) :: MOMX_t_se(KA,IA,JA)
       real(RP), intent(out) :: MOMY_t_se(KA,IA,JA)
       real(RP), intent(inout) :: RHOT_t_se(KA,IA,JA) ! set at every stage

       real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3) ! rho * vel(x,y,z); set at the first stage, input at the later stages
       real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3) ! rho * theta * vel(x,y,z); set at every stage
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
       real(RP), intent(in)  :: REF_dens(KA,IA,JA)   !< reference density
   
       logical,  intent(in)  :: BND_W
       logical,  intent(in)  :: BND_E
       logical,  intent(in)  :: BND_S
       logical,  intent(in)  :: BND_N
       logical,  intent(in)  :: TwoD
   
       logical,  intent(in)  :: first
       logical,  intent(in)  :: last
       logical,  intent(in)  :: hist_momflx
     end subroutine short_split_explicit_calc_slow_terms

  end interface

  procedure(short_setup), pointer :: ATMOS_DYN_Tstep_short_setup => NULL()
  public :: ATMOS_DYN_Tstep_short_setup
  procedure(short_finalize), pointer :: ATMOS_DYN_Tstep_short_finalize => NULL()
  public :: ATMOS_DYN_Tstep_short_finalize
  procedure(short), pointer :: ATMOS_DYN_Tstep_short => NULL()
  public :: ATMOS_DYN_Tstep_short
  procedure(short_split_explicit), pointer :: ATMOS_DYN_Tstep_short_split_explicit => NULL()
  public :: ATMOS_DYN_Tstep_short_split_explicit
  procedure(short_split_explicit_calc_slow_terms), pointer :: ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms => NULL()
  public :: ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms
  procedure(short_split_explicit_set_vid), pointer :: ATMOS_DYN_Tstep_short_split_explicit_set_vid => NULL()
  public :: ATMOS_DYN_Tstep_short_split_explicit_set_vid

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical, public :: SplitExplicit_flag


  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: DYN_Tstep_short_finalize

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_regist( &
       ATMOS_DYN_TYPE, &
       VA_out, &
       VAR_NAME, VAR_DESC, VAR_UNIT )
    use scale_precision
    use scale_atmos_grid_cartesC_index
    use scale_index
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_tstep_short_fvm_heve, only: &
       ATMOS_DYN_Tstep_short_fvm_heve_regist, &
       ATMOS_DYN_Tstep_short_fvm_heve_setup,  &
       ATMOS_DYN_Tstep_short_fvm_heve,        &
       ATMOS_DYN_Tstep_short_fvm_heve_finalize
    use scale_atmos_dyn_tstep_short_fvm_hevi_split_explicit, only: &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist,    &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup,     &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit,           &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms, &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize,  &
       ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid
    use scale_atmos_dyn_tstep_short_fvm_hivi, only: &
       ATMOS_DYN_Tstep_short_fvm_hivi_regist, &
       ATMOS_DYN_Tstep_short_fvm_hivi_setup,  &
       ATMOS_DYN_Tstep_short_fvm_hivi,        &
       ATMOS_DYN_Tstep_short_fvm_hivi_finalize
    use scale_atmos_dyn_tstep_short_fvm_hevi, only: &
       ATMOS_DYN_Tstep_short_fvm_hevi_regist,   &
       ATMOS_DYN_Tstep_short_fvm_hevi_setup,    &
       ATMOS_DYN_Tstep_short_fvm_hevi,          &
       ATMOS_DYN_Tstep_short_fvm_hevi_finalize
    implicit none

    character(len=*),       intent(in)  :: ATMOS_DYN_TYPE
    integer,                intent(out) :: VA_out         !< number of prognostic variables
    character(len=H_SHORT), intent(out) :: VAR_NAME(:)    !< name  of the variables
    character(len=H_MID),   intent(out) :: VAR_DESC(:)    !< desc. of the variables
    character(len=H_SHORT), intent(out) :: VAR_UNIT(:)    !< unit  of the variables
    !---------------------------------------------------------------------------

    SplitExplicit_flag = .false.

    ATMOS_DYN_Tstep_short_finalize => DYN_Tstep_short_finalize

    select case( ATMOS_DYN_TYPE )
    case( 'FVM-HEVE', 'HEVE' )

       call ATMOS_DYN_Tstep_short_fvm_heve_regist( ATMOS_DYN_TYPE,              & ! [IN]
                                                   VA_out,                      & ! [OUT]
                                                   VAR_NAME, VAR_DESC, VAR_UNIT ) ! [OUT]

       ! the momenta are advected by the mass fluxes and the new variables are integrated, as FVM-HEVI (also with
       ! the FCT of the momenta)
       ATMOS_DYN_Tstep_short_setup    => ATMOS_DYN_Tstep_short_fvm_heve_setup
       ATMOS_DYN_Tstep_short          => ATMOS_DYN_Tstep_short_fvm_heve
       ATMOS_DYN_Tstep_short_finalize => ATMOS_DYN_Tstep_short_fvm_heve_finalize

    case( 'FVM-HEVI', 'HEVI' )

       call ATMOS_DYN_Tstep_short_fvm_hevi_regist( ATMOS_DYN_TYPE,              & ! [IN]
                                                            VA_out,                      & ! [OUT]
                                                            VAR_NAME, VAR_DESC, VAR_UNIT ) ! [OUT]

       ATMOS_DYN_Tstep_short_setup    => ATMOS_DYN_Tstep_short_fvm_hevi_setup
       ATMOS_DYN_Tstep_short          => ATMOS_DYN_Tstep_short_fvm_hevi
       ATMOS_DYN_Tstep_short_finalize => ATMOS_DYN_Tstep_short_fvm_hevi_finalize

       ! the momenta are advected by the mass fluxes; the short step integrates the new variables and reads the
       ! held mass fluxes in the halo (in 3-D)

    case( 'FVM-HEVI-SplitExplicit', 'HEVI-SplitExplicit' )

       call ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_regist( ATMOS_DYN_TYPE,              & ! [IN]
                                                                  VA_out,                      & ! [OUT]
                                                                  VAR_NAME, VAR_DESC, VAR_UNIT ) ! [OUT]

       ! the momenta are advected by the mass fluxes and the new variables are integrated, as FVM-HEVI
       ATMOS_DYN_Tstep_short_setup => ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_setup
       ATMOS_DYN_Tstep_short_split_explicit => ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit
       ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms => ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_calc_slow_terms
       ATMOS_DYN_Tstep_short_split_explicit_set_vid => ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_set_vid
       ATMOS_DYN_Tstep_short_finalize => ATMOS_DYN_Tstep_short_fvm_hevi_split_explicit_finalize
       SplitExplicit_flag = .true.

    case( 'FVM-HIVI', 'HIVI' )

       call ATMOS_DYN_Tstep_short_fvm_hivi_regist( ATMOS_DYN_TYPE,              & ! [IN]
                                                   VA_out,                      & ! [OUT]
                                                   VAR_NAME, VAR_DESC, VAR_UNIT ) ! [OUT]

       ! the momenta are advected by the mass fluxes and the new variables are integrated, as FVM-HEVI
       ATMOS_DYN_Tstep_short_setup    => ATMOS_DYN_Tstep_short_fvm_hivi_setup
       ATMOS_DYN_Tstep_short          => ATMOS_DYN_Tstep_short_fvm_hivi
       ATMOS_DYN_Tstep_short_finalize => ATMOS_DYN_Tstep_short_fvm_hivi_finalize

    case( 'OFF', 'NONE' )

       VA_out      = 0
       VAR_NAME(:) = ""
       VAR_DESC(:) = ""
       VAR_UNIT(:) = ""

    case default
       LOG_ERROR("ATMOS_DYN_Tstep_short_regist",*) 'ATMOS_DYN_TYPE is invalid: ', ATMOS_DYN_TYPE
       call PRC_abort
    end select

    return
  end subroutine ATMOS_DYN_Tstep_short_regist

  !-----------------------------------------------------------------------------
  !> Finalize of the schemes without work arrays
  subroutine DYN_Tstep_short_finalize

    return
  end subroutine DYN_Tstep_short_finalize

end module scale_atmos_dyn_tstep_short
