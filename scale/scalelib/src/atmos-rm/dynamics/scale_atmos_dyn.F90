!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics driver
!!
!! @par Description
!!          Dynamical core for Atmospheric process
!!          Driver
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_fortran_env, only: int64
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
  use scale_tracer
#ifdef DEBUG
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
  public :: ATMOS_DYN_setup
  public :: ATMOS_DYN_finalize
  public :: ATMOS_DYN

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
  ! for communication
  integer,  private              :: I_COMM_DENS = 1
  integer,  private              :: I_COMM_MOMZ = 2
  integer,  private              :: I_COMM_MOMX = 3
  integer,  private              :: I_COMM_MOMY = 4
  integer,  private              :: I_COMM_RHOT = 5
  integer,  private, allocatable :: I_COMM_PROG(:)
  integer,  private, allocatable :: I_COMM_QTRC(:)

  logical,  private              :: BND_W
  logical,  private              :: BND_E
  logical,  private              :: BND_S
  logical,  private              :: BND_N

  real(RP), private, allocatable :: num_diff  (:,:,:,:,:)
  real(RP), private, allocatable :: num_diff_q(:,:,:,:)
  logical, private              :: num_diff_used
  logical, private              :: num_diff_q_used
  real(RP), private, allocatable :: wdamp_coef(:)         ! coefficient for Rayleigh damping of w

  logical,  private              :: DYN_NONE

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  !! DENS, MOMZ, MOMX, MOMY, RHOT, QTRC and PROG are registered for the persistent communication
  !! (COMM_vars8_init): they must stay allocated and at the same address until the persistent
  !! variables are released (ATMOS_DYN_finalize). Give them the TARGET attribute if they are
  !! allocatable (see COMM_vars_init).
  subroutine ATMOS_DYN_setup( &
       DYN_Tinteg_Short_TYPE,        &
       DYN_Tinteg_Tracer_TYPE,       &
       DYN_Tinteg_Large_TYPE,        &
       DYN_Tstep_Tracer_TYPE,        &
       DYN_Tstep_Large_TYPE,         &
       DYN_Tstep_Short_TYPE,         &
       DYN_FVM_FLUX_TYPE,            &
       DYN_FVM_FLUX_TYPE_TRACER,     &
       DENS, MOMZ, MOMX, MOMY, RHOT, &
       QTRC, PROG,                   &
       CDZ, CDX, CDY,                &
       FDZ, FDX, FDY,                &
       RCDX, RCDY, RFDX, RFDY,       &
       CORIOLIS, MAPF, GSQRT,        &
       wdamp_tau,                    &
       wdamp_height,                 &
       CZ, FZ,                       &
       DTSEC, DTSEC_DYN,             &
       none,                         &
       J33G, J13G, J23G              )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD,  &
       PRC_HAS_E, &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_S
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_comm_cartesC, only: &
       COMM_vars8_init, &
       COMM_vars_group_init
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_wdamp_setup
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_setup
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_tinteg_short_setup
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_tinteg_tracer_setup
    use scale_atmos_dyn_tinteg_large, only: &
       ATMOS_DYN_tinteg_large_setup
    use scale_atmos_dyn_tstep_short, only: &
       ATMOS_DYN_tstep_short_setup
    use scale_atmos_dyn_tstep_tracer, only: &
       ATMOS_DYN_tstep_tracer_setup
    use scale_atmos_dyn_tstep_large, only: &
       ATMOS_DYN_tstep_large_setup
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_flux_setup
    use scale_atmos_dyn_fvm_metric, only: &
       ATMOS_DYN_FVM_metric_setup
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       ATMOS_DYN_FVM_metric_massflux_setup
    use scale_spnudge, only: &
       SPNUDGE_setup
#ifdef USE_CUDALIB
    use cudafor
#endif
    implicit none

    character(len=*),  intent(in)    :: DYN_Tinteg_Short_TYPE
    character(len=*),  intent(in)    :: DYN_Tinteg_Tracer_TYPE
    character(len=*),  intent(in)    :: DYN_Tinteg_Large_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Tracer_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Large_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Short_TYPE
    character(len=*),  intent(in)    :: DYN_FVM_FLUX_TYPE
    character(len=*),  intent(in)    :: DYN_FVM_FLUX_TYPE_TRACER
    real(RP),          intent(inout) :: DENS(KA,IA,JA)    ! MPI_RECV_INIT requires intent(inout)
    real(RP),          intent(inout) :: MOMZ(KA,IA,JA)
    real(RP),          intent(inout) :: MOMX(KA,IA,JA)
    real(RP),          intent(inout) :: MOMY(KA,IA,JA)
    real(RP),          intent(inout) :: RHOT(KA,IA,JA)
    real(RP),          intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP),          intent(inout) :: PROG(KA,IA,JA,VA)
    real(RP),          intent(in)    :: CDZ(KA)
    real(RP),          intent(in)    :: CDX(IA)
    real(RP),          intent(in)    :: CDY(JA)
    real(RP),          intent(in)    :: FDZ(KA-1)
    real(RP),          intent(in)    :: FDX(IA-1)
    real(RP),          intent(in)    :: FDY(JA-1)
    real(RP),          intent(in)    :: RCDX(IA)
    real(RP),          intent(in)    :: RCDY(JA)
    real(RP),          intent(in)    :: RFDX(IA-1)
    real(RP),          intent(in)    :: RFDY(JA-1)
    real(RP),          intent(in)    :: CORIOLIS(IA,JA)
    real(RP),          intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP),          intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP),          intent(in)    :: wdamp_tau
    real(RP),          intent(in)    :: wdamp_height
    real(RP),          intent(in)    :: CZ(KA)
    real(RP),          intent(in)    :: FZ(0:KA)
    real(RP),          intent(in)    :: DTSEC
    real(RP),          intent(in)    :: DTSEC_dyn
    logical, optional, intent(in)    :: none
    real(RP),         optional, intent(in) :: J33G               !< (3,3) element of the Jacobian matrix (required with the FVM dynamical cores)
    real(RP),         optional, intent(in) :: J13G(KA,IA,JA,I_XYZ_MAX) !< (1,3) element of the Jacobian matrix (required with the FVM dynamical cores)
    real(RP),         optional, intent(in) :: J23G(KA,IA,JA,I_XYZ_MAX) !< (2,3) element of the Jacobian matrix (required with the FVM dynamical cores)

    integer :: iv, iq
#ifdef USE_CUDALIB
    integer :: istat
#endif
    !---------------------------------------------------------------------------

    DYN_NONE = .false.

    if ( present(none) ) then
       DYN_NONE = none
    endif

    allocate( I_COMM_PROG(max(VA,1)) )
    allocate( I_COMM_QTRC(QA)        )

    if ( .NOT. DYN_NONE ) then
       BND_W = ( .NOT. PRC_HAS_W ) .and. ( .NOT. PRC_TwoD )
       BND_E = ( .NOT. PRC_HAS_E ) .and. ( .NOT. PRC_TwoD )
       BND_S = .NOT. PRC_HAS_S
       BND_N = .NOT. PRC_HAS_N

       allocate( num_diff  (KA,IA,JA,5,3) )
       allocate( num_diff_q(KA,IA,JA,3)   )
       allocate( wdamp_coef(KA)           )
       !$acc enter data create(num_diff, num_diff_q, wdamp_coef)
       ! initialize to zero; clear again when numerical diffusion is disabled after use
#ifdef USE_CUDALIB
       ! index calculation causes a significant drop in performance, since num_diff is a 5D array
       !$acc host_data use_device(num_diff)
       istat = cudaMemset(num_diff, 0.0_RP, int(KA,int64)*IA*JA*5*3)
       !$acc end host_data
       if ( istat /= cudaSuccess ) then
          LOG_ERROR("ATMOS_DYN_setup",*)'cudaMemset for num_diff failed'
          LOG_ERROR_CONT(*)'istat = ', istat
          LOG_ERROR_CONT(*)'cudaErrorString = ', cudaGetErrorString(istat)
          call PRC_abort
       endif
       !$acc host_data use_device(num_diff_q)
       istat = cudaMemset(num_diff_q, 0.0_RP, int(KA,int64)*IA*JA*3)
       !$acc end host_data
       if ( istat /= cudaSuccess ) then
          LOG_ERROR("ATMOS_DYN_setup",*)'cudaMemset for num_diff_q failed'
          LOG_ERROR_CONT(*)'istat = ', istat
          LOG_ERROR_CONT(*)'cudaErrorString = ', cudaGetErrorString(istat)
          call PRC_abort
       endif
#else
       !$omp parallel workshare
       !$acc kernels
       num_diff  (:,:,:,:,:) = 0.0_RP
       num_diff_q(:,:,:,:)   = 0.0_RP
       !$acc end kernels
       !$omp end parallel workshare
#endif

       num_diff_used   = .false.
       num_diff_q_used = .false.

       call ATMOS_DYN_FVM_flux_setup     ( DYN_FVM_FLUX_TYPE,            & ! [IN]
                                           DYN_FVM_FLUX_TYPE_TRACER      ) ! [IN]
       call ATMOS_DYN_FVM_metric_setup   ( CORIOLIS, MAPF, GSQRT,        & ! [IN]
                                           CDZ,                          & ! [IN]
                                           RCDX, RCDY, RFDX, RFDY        ) ! [IN]
       ! the metric of the mass-flux form: the FVM dynamical cores integrate the new variables
       if ( .not. ( present(J33G) .and. present(J13G) .and. present(J23G) ) ) then
          LOG_ERROR("ATMOS_DYN_setup",*) 'J33G, J13G and J23G are required with the FVM dynamical cores'
          call PRC_abort
       end if
       call ATMOS_DYN_FVM_metric_massflux_setup( GSQRT, MAPF,           & ! [IN]
                                                 CDZ, CDX, CDY,         & ! [IN]
                                                 FDZ, FDX, FDY,         & ! [IN]
                                                 PRC_TwoD,              & ! [IN]
                                                 J33G, J13G, J23G       ) ! [IN]
       call ATMOS_DYN_tstep_short_setup

       call ATMOS_DYN_tstep_tracer_setup ( DYN_Tstep_Tracer_TYPE         ) ! [IN]

       call ATMOS_DYN_tstep_large_setup  ( DYN_Tstep_Large_TYPE,         & ! [IN]
                                           DENS, MOMZ, MOMX, MOMY, RHOT, & ! [INOUT]
                                           QTRC, PROG                    ) ! [INOUT]

       call ATMOS_DYN_Tinteg_short_setup ( DYN_Tinteg_Short_TYPE, DYN_Tstep_Short_TYPE  ) ! [IN]

       call ATMOS_DYN_Tinteg_tracer_setup( DYN_Tinteg_Tracer_TYPE ) ! [IN]

       call ATMOS_DYN_Tinteg_large_setup ( DYN_Tinteg_Large_TYPE  ) ! [IN]

       ! numerical diffusion
       call ATMOS_DYN_FVM_numfilter_setup( num_diff, num_diff_q,      & ! [INOUT]
                                        CDZ, CDX, CDY, FDZ, FDX, FDY, & ! [IN]
                                        CZ, FZ                        ) ! [IN]

       ! sponge layer
       call ATMOS_DYN_wdamp_setup( wdamp_coef(:),           & ! [INOUT]
                                  wdamp_tau, wdamp_height, & ! [IN]
                                  FZ(:)                    ) ! [IN]

       ! setup for spectral nudging
       call SPNUDGE_setup( KA, KS, KE, IA, IS, IE, JA, JS, JE, DYN_Tstep_Large_TYPE )


    else

       ! COMM_vars8_init overwrites the ID, so set it again for the next bulk-job iteration
       I_COMM_DENS = 1
       I_COMM_MOMZ = 2
       I_COMM_MOMX = 3
       I_COMM_MOMY = 4
       I_COMM_RHOT = 5
       call COMM_vars8_init( 'DENS', DENS, I_COMM_DENS )
       call COMM_vars8_init( 'MOMZ', MOMZ, I_COMM_MOMZ )
       call COMM_vars8_init( 'MOMX', MOMX, I_COMM_MOMX )
       call COMM_vars8_init( 'MOMY', MOMY, I_COMM_MOMY )
       call COMM_vars8_init( 'RHOT', RHOT, I_COMM_RHOT )

       do iv = 1, VA
          I_COMM_PROG(iv) = 5 + iv
          call COMM_vars8_init( 'PROG', PROG(:,:,:,iv), I_COMM_PROG(iv) )
       enddo

       do iq = 1, QA
          I_COMM_QTRC(iq) = 5 + VA + iq
          call COMM_vars8_init( 'QTRC', QTRC(:,:,:,iq), I_COMM_QTRC(iq) )
       enddo

       ! the prognostic variables and the tracers are posted consecutively (ATMOS_DYN); PROG is not
       ! exchanged (COMM_vars_group_init)
       call COMM_vars_group_init( 'DYN_NONE', &
                                  [ I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT, I_COMM_QTRC(1:QA) ] )

    endif

    return
  end subroutine ATMOS_DYN_setup

  !-----------------------------------------------------------------------------
  !> finalize
  !! The persistent communication variables registered in ATMOS_DYN_setup and its sub-setups
  !! (on grid 1) are released here (COMM_vars_finalize) before their arrays are freed. This
  !! releases all the persistent variables of the grid, also those registered by other components.
  subroutine ATMOS_DYN_finalize
    use scale_comm_cartesC, only: &
       COMM_vars_finalize
    use scale_atmos_dyn_fvm_metric, only: &
       ATMOS_DYN_FVM_metric_finalize
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       ATMOS_DYN_FVM_metric_massflux_finalize
    use scale_atmos_dyn_tstep_large, only: &
       ATMOS_DYN_Tstep_large_finalize
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_Tinteg_short_finalize
    use scale_atmos_dyn_tstep_short, only: &
       ATMOS_DYN_Tstep_short_finalize
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_Tinteg_tracer_finalize
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_finalize
    use scale_spnudge, only: &
       SPNUDGE_finalize

    ! the registered arrays must stay allocated until the persistent requests are freed
    call COMM_vars_finalize( gid = 1 )

    deallocate( I_COMM_PROG )
    deallocate( I_COMM_QTRC )

    if ( .NOT. DYN_NONE ) then

      call ATMOS_DYN_Tstep_large_finalize

        call ATMOS_DYN_FVM_metric_finalize
        call ATMOS_DYN_FVM_metric_massflux_finalize ! nothing is done if it is not set up
        call ATMOS_DYN_Tinteg_short_finalize
        call ATMOS_DYN_Tstep_short_finalize
        call ATMOS_DYN_Tinteg_tracer_finalize
        call ATMOS_DYN_FVM_numfilter_finalize

      call SPNUDGE_finalize

      !$acc exit data delete(num_diff, num_diff_q, wdamp_coef)
      deallocate( num_diff   )
      deallocate( num_diff_q )
      deallocate( wdamp_coef )
    end if

    return
  end subroutine ATMOS_DYN_finalize
  !-----------------------------------------------------------------------------
  !> Dynamical Process
  subroutine ATMOS_DYN( &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    QTRC,    &
       PROG,                                                 &
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
       CORIOLIS,                                             &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                         &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   &
       PHI, GSQRT,                                           &
       J13G, J23G, J33G, MAPF,                               &
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          &
       REF_dens, REF_pott, REF_qv, REF_pres,                 &
       ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 &
       ND_SFC_FACT, ND_USE_RS,                               &
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    &
       DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          &
       DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          &
       DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    &
       DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    &
       MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       &
       divdmp_coef,                                          &
       FLAG_TRACER_SPLIT_TEND,                               &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       &
       FLAG_FCT_ALONG_STREAM,                                &
       USE_AVERAGE,                                          &
       I_QV,                                                 &
       DTSEC, DTSEC_DYN                                      )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_tinteg_large, only: &
       ATMOS_DYN_tinteg_large
    implicit none

    real(RP), intent(inout) :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ(KA,IA,JA)
    real(RP), intent(inout) :: MOMX(KA,IA,JA)
    real(RP), intent(inout) :: MOMY(KA,IA,JA)
    real(RP), intent(inout) :: RHOT(KA,IA,JA)
    real(RP), intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP), intent(inout) :: PROG(KA,IA,JA,VA)

    real(RP), intent(inout) :: DENS_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMX_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMY_av(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_av(KA,IA,JA)
    real(RP), intent(inout) :: QTRC_av(KA,IA,JA,QA)

    real(RP), intent(in)    :: DENS_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOQ_tp(KA,IA,JA,QA)

    real(RP), intent(in)    :: CORIOLIS(IA,JA)

    real(RP), intent(in)    :: CDZ (KA)
    real(RP), intent(in)    :: CDX (IA)
    real(RP), intent(in)    :: CDY (JA)
    real(RP), intent(in)    :: FDZ (KA-1)
    real(RP), intent(in)    :: FDX (IA-1)
    real(RP), intent(in)    :: FDY (JA-1)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RCDX(IA)
    real(RP), intent(in)    :: RCDY(JA)
    real(RP), intent(in)    :: RFDZ(KA-1)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)

    real(RP), intent(in)    :: PHI  (KA,IA,JA)           !< geopotential
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)    :: J13G (KA,IA,JA,I_XYZ_MAX) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)    :: J23G (KA,IA,JA,I_XYZ_MAX) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)    :: J33G                      !< (3,3) element of Jacobian matrix
    real(RP), intent(in)    :: MAPF (IA,JA,2,I_XY_MAX)   !< map factor

    real(RP), intent(in)    :: AQ_R   (QA)
    real(RP), intent(in)    :: AQ_CV  (QA)
    real(RP), intent(in)    :: AQ_CP  (QA)
    real(RP), intent(in)    :: AQ_MASS(QA)

    real(RP), intent(in)    :: REF_dens(KA,IA,JA)
    real(RP), intent(in)    :: REF_pott(KA,IA,JA)
    real(RP), intent(in)    :: REF_qv  (KA,IA,JA)
    real(RP), intent(in)    :: REF_pres(KA,IA,JA)   !< reference pressure
    real(RP), intent(in)    :: ND_COEF
    real(RP), intent(in)    :: ND_COEF_Q
    integer,  intent(in)    :: ND_LAPLACIAN_NUM
    real(RP), intent(in)    :: ND_SFC_FACT
    logical,  intent(in)    :: ND_USE_RS

    integer,  intent(in)    :: BND_QA
    integer,  intent(in)    :: BND_IQ(QA)
    real(RP), intent(in)    :: BND_SMOOTHER_FACT

    real(RP), intent(in)    :: DAMP_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_QTRC(KA,IA,JA,BND_QA)

    real(RP), intent(in)    :: DAMP_alpha_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_QTRC(KA,IA,JA,BND_QA)
    real(RP), intent(in)    :: MFLUX_OFFSET_X(KA,JA,2)
    real(RP), intent(in)    :: MFLUX_OFFSET_Y(KA,IA,2)

    real(RP), intent(in)    :: divdmp_coef

    logical,  intent(in)    :: FLAG_TRACER_SPLIT_TEND
    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_TRACER
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM

    logical,  intent(in)    :: USE_AVERAGE

    integer,  intent(in)    :: I_QV

    real(DP), intent(in)    :: DTSEC
    real(DP), intent(in)    :: DTSEC_DYN

    ! for time integartion
    real(RP) :: DENS00 (KA,IA,JA)   ! saved density before update

    ! For tracer advection
    real(RP) :: dt

    integer  :: i, j, k, iq
    !---------------------------------------------------------------------------

    LOG_PROGRESS(*) 'atmosphere / dynamics'

    dt = real(DTSEC, kind=RP)

    if ( DYN_NONE ) then

       call PROF_rapstart("DYN_Tinteg", 2)

       !$acc data create(DENS00)

       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          DENS00(k,i,j) = DENS(k,i,j) ! save previous value

          DENS  (k,i,j) = DENS(k,i,j) + DENS_tp(k,i,j) * dt
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1 ! MOMZ(KE) is at the top boundary
          MOMZ(k,i,j) = MOMZ(k,i,j) + MOMZ_tp(k,i,j) * dt
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMX(k,i,j) = MOMX(k,i,j) + MOMX_tp(k,i,j) * dt
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMY(k,i,j) = MOMY(k,i,j) + MOMY_tp(k,i,j) * dt
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOT(k,i,j) = RHOT(k,i,j) + RHOT_tp(k,i,j) * dt
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc kernels async
       do iq = 1, QA
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          QTRC(k,i,j,iq) = max( 0.0_RP, &
                                QTRC(k,i,j,iq) * DENS00(k,i,j) + RHOQ_tp(k,i,j,iq) * dt &
                              ) / DENS(k,i,j)
       enddo
       enddo
       enddo
       enddo
       !$acc end kernels

       !$acc wait
       !$acc end data

       call COMM_vars8( DENS(:,:,:), I_COMM_DENS )
       call COMM_vars8( MOMZ(:,:,:), I_COMM_MOMZ )
       call COMM_vars8( MOMX(:,:,:), I_COMM_MOMX )
       call COMM_vars8( MOMY(:,:,:), I_COMM_MOMY )
       call COMM_vars8( RHOT(:,:,:), I_COMM_RHOT )
       do iq = 1, QA
          call COMM_vars8( QTRC(:,:,:,iq), I_COMM_QTRC(iq) )
       enddo

       call COMM_wait ( DENS(:,:,:), I_COMM_DENS, .false. )
       call COMM_wait ( MOMZ(:,:,:), I_COMM_MOMZ, .false. )
       call COMM_wait ( MOMX(:,:,:), I_COMM_MOMX, .false. )
       call COMM_wait ( MOMY(:,:,:), I_COMM_MOMY, .false. )
       call COMM_wait ( RHOT(:,:,:), I_COMM_RHOT, .false. )
       do iq = 1, QA
          call COMM_wait ( QTRC(:,:,:,iq), I_COMM_QTRC(iq), .false. )
       enddo

       if ( USE_AVERAGE ) then
          !$acc kernels async
          DENS_av(:,:,:)   = DENS(:,:,:)
          !$acc end kernels
          !$acc kernels async
          MOMZ_av(:,:,:)   = MOMZ(:,:,:)
          !$acc end kernels
          !$acc kernels async
          MOMX_av(:,:,:)   = MOMX(:,:,:)
          !$acc end kernels
          !$acc kernels async
          MOMY_av(:,:,:)   = MOMY(:,:,:)
          !$acc end kernels
          !$acc kernels async
          RHOT_av(:,:,:)   = RHOT(:,:,:)
          !$acc end kernels
          !$acc kernels async
          QTRC_av(:,:,:,:) = QTRC(:,:,:,:)
          !$acc end kernels
       endif

       !$acc wait
       call PROF_rapend("DYN_Tinteg", 2)

       return
    endif ! if DYN_NONE == .true.

    call PROF_rapstart("DYN_Tinteg", 2)

    ! Disabling diffusion must also discard the fluxes of an earlier call (issue #3614).
    ! Clear only after use, so runs with fixed zero coefficients do not clear every step.
    if ( ND_COEF <= 0.0_RP .and. num_diff_used ) then
       !$omp parallel workshare
       !$acc kernels
       num_diff(:,:,:,:,:) = 0.0_RP
       !$acc end kernels
       !$omp end parallel workshare
    endif
    if ( ND_COEF_Q <= 0.0_RP .and. num_diff_q_used ) then
       !$omp parallel workshare
       !$acc kernels
       num_diff_q(:,:,:,:) = 0.0_RP
       !$acc end kernels
       !$omp end parallel workshare
    endif
    num_diff_used   = ND_COEF   > 0.0_RP
    num_diff_q_used = ND_COEF_Q > 0.0_RP

    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG) &
    !$acc      copyin(DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
    !$acc             CORIOLIS, &
    !$acc             CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
    !$acc             PHI, GSQRT, J13G, J23G, MAPF, &
    !$acc             AQ_R, AQ_CV, AQ_CP, AQ_MASS, &
    !$acc             REF_dens, REF_pott, REF_qv, REF_pres, &
    !$acc             BND_IQ, DAMP_DENS, DAMP_VELZ, DAMP_VELX, DAMP_VELY, DAMP_POTT, DAMP_QTRC, &
    !$acc             DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX, DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC, &
    !$acc             MFLUX_OFFSET_X, MFLUX_OFFSET_Y)

    !$acc data copy(DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av) if(USE_AVERAGE)


    call ATMOS_DYN_tinteg_large( DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    QTRC,    & ! [INOUT]
                                 PROG,                                                 & ! [INOUT]
                                 DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! [INOUT]
                                 num_diff, num_diff_q,                                 & ! [INOUT]
                                 DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, & ! [IN]
                                 CORIOLIS,                                             & ! [IN]
                                 CDZ, CDX, CDY, FDZ, FDX, FDY,                         & ! [IN]
                                 RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   & ! [IN]
                                 PHI, GSQRT,                                           & ! [IN]
                                 J13G, J23G, J33G, MAPF,                               & ! [IN]
                                 AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          & ! [IN]
                                 REF_dens, REF_pott, REF_qv, REF_pres,                 & ! [IN]
                                 BND_W, BND_E, BND_S, BND_N, PRC_TwoD,                 & ! [IN]
                                 ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 & ! [IN]
                                 ND_SFC_FACT, ND_USE_RS,                               & ! [IN]
                                 BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    & ! [IN]
                                 DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          & ! [IN]
                                 DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          & ! [IN]
                                 DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    & ! [IN]
                                 DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    & ! [IN]
                                 MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       & ! [IN] 
                                 wdamp_coef, divdmp_coef,                              & ! [IN]
                                 FLAG_TRACER_SPLIT_TEND,                               & ! [IN]
                                 FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       & ! [IN]
                                 FLAG_FCT_ALONG_STREAM,                                & ! [IN]
                                 USE_AVERAGE,                                          & ! [IN]
                                 I_QV,                                                 & ! [IN]
                                 DTSEC, DTSEC_DYN                                      ) ! [IN]

    ! The averages are accumulated only on local cells (and physical boundaries).
    ! Exchange them separately: persistent prognostic requests refer to other arrays.
    if ( USE_AVERAGE ) then
       !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(2)
       do j = JSB, JEB
       do i = ISB, IEB
          !$acc loop seq
          do k = 1, KS-1
             DENS_av(k,i,j) = DENS_av(KS,i,j)
             MOMZ_av(k,i,j) = 0.0_RP
             MOMX_av(k,i,j) = MOMX_av(KS,i,j)
             MOMY_av(k,i,j) = MOMY_av(KS,i,j)
             RHOT_av(k,i,j) = RHOT_av(KS,i,j)
          end do
          !$acc loop seq
          do k = KE+1, KA
             DENS_av(k,i,j) = DENS_av(KE,i,j)
             MOMZ_av(k,i,j) = 0.0_RP
             MOMX_av(k,i,j) = MOMX_av(KE,i,j)
             MOMY_av(k,i,j) = MOMY_av(KE,i,j)
             RHOT_av(k,i,j) = RHOT_av(KE,i,j)
          end do
       enddo
       enddo
       !$acc end kernels
       call COMM_vars8( DENS_av, 1 )
       call COMM_vars8( MOMZ_av, 2 )
       call COMM_vars8( MOMX_av, 3 )
       call COMM_vars8( MOMY_av, 4 )
       call COMM_vars8( RHOT_av, 5 )
       call COMM_wait ( DENS_av, 1, .false. )
       call COMM_wait ( MOMZ_av, 2, .false. )
       call COMM_wait ( MOMX_av, 3, .false. )
       call COMM_wait ( MOMY_av, 4, .false. )
       call COMM_wait ( RHOT_av, 5, .false. )
    endif

    !$acc wait
    call PROF_rapend  ("DYN_Tinteg", 2)

    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN

end module scale_atmos_dyn
