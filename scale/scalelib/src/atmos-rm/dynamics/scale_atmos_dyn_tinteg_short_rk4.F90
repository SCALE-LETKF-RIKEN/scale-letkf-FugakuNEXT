!-------------------------------------------------------------------------------
!> module Atmosphere / Dyn Tinteg
!!
!! @par Description
!!          Temporal integration in Dynamical core for Atmospheric process
!!          four stage Runge-Kutta scheme
!!
!! @author Team SCALE
!!
!! This module provides a 4th order and 4 stage classical runge=kutta method which is widely used.
!!   y_n+1 = y_n + (k1 + 2*k2 + 2*k3 + k4)/6
!!  where
!!   k1 = h f(xn,yn),
!!   k2 = h f(xn +  h/2, yn + k1/2),
!!   k3 = h f(xn +  h/2, yn + k2/2),
!!   k4 = h f(xn +  h  , yn + k3  ).
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tinteg_short_rk4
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
  public :: ATMOS_DYN_Tinteg_short_rk4_setup
  public :: ATMOS_DYN_Tinteg_short_rk4_finalize
  public :: ATMOS_DYN_Tinteg_short_rk4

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
  real(RP), parameter :: R6 = 1.0_RP / 6.0_RP
  real(RP), private, allocatable :: DENS_RK1(:,:,:) ! prognostic variables (registers for stage2)
  real(RP), private, allocatable :: MOMZ_RK1(:,:,:)
  real(RP), private, allocatable :: MOMX_RK1(:,:,:)
  real(RP), private, allocatable :: MOMY_RK1(:,:,:)
  real(RP), private, allocatable :: RHOT_RK1(:,:,:)
  real(RP), private, allocatable :: PROG_RK1(:,:,:,:)
  real(RP), private, allocatable :: DENS_RK2(:,:,:) ! prognostic variables (registers for stage3)
  real(RP), private, allocatable :: MOMZ_RK2(:,:,:)
  real(RP), private, allocatable :: MOMX_RK2(:,:,:)
  real(RP), private, allocatable :: MOMY_RK2(:,:,:)
  real(RP), private, allocatable :: RHOT_RK2(:,:,:)
  real(RP), private, allocatable :: PROG_RK2(:,:,:,:)
  real(RP), private, allocatable :: DENS_RK3(:,:,:) ! prognostic variables (registers for stage4)
  real(RP), private, allocatable :: MOMZ_RK3(:,:,:)
  real(RP), private, allocatable :: MOMX_RK3(:,:,:)
  real(RP), private, allocatable :: MOMY_RK3(:,:,:)
  real(RP), private, allocatable :: RHOT_RK3(:,:,:)
  real(RP), private, allocatable :: PROG_RK3(:,:,:,:)

  ! for communication
  integer :: I_COMM_DENS_RK1 = 1
  integer :: I_COMM_MOMZ_RK1 = 2
  integer :: I_COMM_MOMX_RK1 = 3
  integer :: I_COMM_MOMY_RK1 = 4
  integer :: I_COMM_RHOT_RK1 = 5
  integer :: I_COMM_VEL_RK1(2)
  integer :: I_COMM_VEL_RK2(2)
  integer :: I_COMM_VEL_RK3(2)
  integer :: nvel = 0 ! number of the velocities exchanged with the state of a stage (ATMOS_DYN_FVM_velocity_stage_init)
  integer, allocatable :: I_COMM_PROG_RK1(:)

  integer :: I_COMM_DENS_RK2 = 1
  integer :: I_COMM_MOMZ_RK2 = 2
  integer :: I_COMM_MOMX_RK2 = 3
  integer :: I_COMM_MOMY_RK2 = 4
  integer :: I_COMM_RHOT_RK2 = 5
  integer, allocatable :: I_COMM_PROG_RK2(:)

  integer :: I_COMM_DENS_RK3 = 1
  integer :: I_COMM_MOMZ_RK3 = 2
  integer :: I_COMM_MOMX_RK3 = 3
  integer :: I_COMM_MOMY_RK3 = 4
  integer :: I_COMM_RHOT_RK3 = 5
  integer, allocatable :: I_COMM_PROG_RK3(:)

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tinteg_short_rk4_setup( &
       tinteg_type )
    use scale_prc, only: &
       PRC_abort
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_comm_cartesC, only: &
       COMM_vars8_init, &
       COMM_vars_group_init
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_stage_init
    implicit none

    character(len=*) :: tinteg_type

    integer :: iv
    !---------------------------------------------------------------------------

    if ( tinteg_type /= 'RK4' ) then
       LOG_ERROR("ATMOS_DYN_Tinteg_short_rk4_setup",*) 'TINTEG_TYPE is not RK4. Check!'
       call PRC_abort
    end if

    allocate( DENS_RK1(KA,IA,JA) )
    allocate( MOMZ_RK1(KA,IA,JA) )
    allocate( MOMX_RK1(KA,IA,JA) )
    allocate( MOMY_RK1(KA,IA,JA) )
    allocate( RHOT_RK1(KA,IA,JA) )
    !$acc enter data create(DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1)

    allocate( DENS_RK2(KA,IA,JA) )
    allocate( MOMZ_RK2(KA,IA,JA) )
    allocate( MOMX_RK2(KA,IA,JA) )
    allocate( MOMY_RK2(KA,IA,JA) )
    allocate( RHOT_RK2(KA,IA,JA) )
    !$acc enter data create(DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2)

    allocate( DENS_RK3(KA,IA,JA) )
    allocate( MOMZ_RK3(KA,IA,JA) )
    allocate( MOMX_RK3(KA,IA,JA) )
    allocate( MOMY_RK3(KA,IA,JA) )
    allocate( RHOT_RK3(KA,IA,JA) )
    !$acc enter data create(DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3)

    allocate( PROG_RK1(KA,IA,JA,max(VA,1)) )
    allocate( PROG_RK2(KA,IA,JA,max(VA,1)) )
    allocate( PROG_RK3(KA,IA,JA,max(VA,1)) )
    allocate( I_COMM_PROG_RK1(max(VA,1)) )
    allocate( I_COMM_PROG_RK2(max(VA,1)) )
    allocate( I_COMM_PROG_RK3(max(VA,1)) )
    !$acc enter data create(PROG_RK1, PROG_RK2, PROG_RK3)

    I_COMM_DENS_RK1 = 1
    I_COMM_MOMZ_RK1 = 2
    I_COMM_MOMX_RK1 = 3
    I_COMM_MOMY_RK1 = 4
    I_COMM_RHOT_RK1 = 5
    call COMM_vars8_init( 'DENS_RK1', DENS_RK1, I_COMM_DENS_RK1 )
    call COMM_vars8_init( 'MOMZ_RK1', MOMZ_RK1, I_COMM_MOMZ_RK1 )
    call COMM_vars8_init( 'MOMX_RK1', MOMX_RK1, I_COMM_MOMX_RK1 )
    call COMM_vars8_init( 'MOMY_RK1', MOMY_RK1, I_COMM_MOMY_RK1 )
    call COMM_vars8_init( 'RHOT_RK1', RHOT_RK1, I_COMM_RHOT_RK1 )
    do iv = 1, VA
       I_COMM_PROG_RK1(iv) = 5 + iv
       call COMM_vars8_init( 'PROG_RK1', PROG_RK1(:,:,:,iv), I_COMM_PROG_RK1(iv) )
    enddo
    ! the variables of the stage (and the velocities for the next stage) are posted consecutively (ATMOS_DYN_tinteg_short_rk4), and then
    ! PROG after them: two groups (COMM_vars_group_init)
    call ATMOS_DYN_FVM_velocity_stage_init( 5 + VA, I_COMM_VEL_RK1, nvel )
    call COMM_vars_group_init( 'DYN_RK4_stage1', &
                               [ I_COMM_DENS_RK1, I_COMM_MOMZ_RK1, I_COMM_MOMX_RK1, I_COMM_MOMY_RK1, I_COMM_RHOT_RK1, &
                                 I_COMM_VEL_RK1(1:nvel) ] )
    call COMM_vars_group_init( 'DYN_RK4_stage1_PROG', I_COMM_PROG_RK1(1:VA) )

    I_COMM_DENS_RK2 = 1
    I_COMM_MOMZ_RK2 = 2
    I_COMM_MOMX_RK2 = 3
    I_COMM_MOMY_RK2 = 4
    I_COMM_RHOT_RK2 = 5
    call COMM_vars8_init( 'DENS_RK2', DENS_RK2, I_COMM_DENS_RK2 )
    call COMM_vars8_init( 'MOMZ_RK2', MOMZ_RK2, I_COMM_MOMZ_RK2 )
    call COMM_vars8_init( 'MOMX_RK2', MOMX_RK2, I_COMM_MOMX_RK2 )
    call COMM_vars8_init( 'MOMY_RK2', MOMY_RK2, I_COMM_MOMY_RK2 )
    call COMM_vars8_init( 'RHOT_RK2', RHOT_RK2, I_COMM_RHOT_RK2 )
    do iv = 1, VA
       I_COMM_PROG_RK2(iv) = 5 + iv
       call COMM_vars8_init( 'PROG_RK2', PROG_RK2(:,:,:,iv), I_COMM_PROG_RK2(iv) )
    enddo
    ! the variables of the stage (and the velocities for the next stage) are posted consecutively (ATMOS_DYN_tinteg_short_rk4), and then
    ! PROG after them: two groups (COMM_vars_group_init)
    call ATMOS_DYN_FVM_velocity_stage_init( 5 + VA, I_COMM_VEL_RK2, nvel )
    call COMM_vars_group_init( 'DYN_RK4_stage2', &
                               [ I_COMM_DENS_RK2, I_COMM_MOMZ_RK2, I_COMM_MOMX_RK2, I_COMM_MOMY_RK2, I_COMM_RHOT_RK2, &
                                 I_COMM_VEL_RK2(1:nvel) ] )
    call COMM_vars_group_init( 'DYN_RK4_stage2_PROG', I_COMM_PROG_RK2(1:VA) )

    I_COMM_DENS_RK3 = 1
    I_COMM_MOMZ_RK3 = 2
    I_COMM_MOMX_RK3 = 3
    I_COMM_MOMY_RK3 = 4
    I_COMM_RHOT_RK3 = 5
    call COMM_vars8_init( 'DENS_RK3', DENS_RK3, I_COMM_DENS_RK3 )
    call COMM_vars8_init( 'MOMZ_RK3', MOMZ_RK3, I_COMM_MOMZ_RK3 )
    call COMM_vars8_init( 'MOMX_RK3', MOMX_RK3, I_COMM_MOMX_RK3 )
    call COMM_vars8_init( 'MOMY_RK3', MOMY_RK3, I_COMM_MOMY_RK3 )
    call COMM_vars8_init( 'RHOT_RK3', RHOT_RK3, I_COMM_RHOT_RK3 )
    do iv = 1, VA
       I_COMM_PROG_RK3(iv) = 5 + iv
       call COMM_vars8_init( 'PROG_RK3', PROG_RK3(:,:,:,iv), I_COMM_PROG_RK3(iv) )
    enddo
    ! the variables of the stage (and the velocities for the next stage) are posted consecutively (ATMOS_DYN_tinteg_short_rk4), and then
    ! PROG after them: two groups (COMM_vars_group_init)
    call ATMOS_DYN_FVM_velocity_stage_init( 5 + VA, I_COMM_VEL_RK3, nvel )
    call COMM_vars_group_init( 'DYN_RK4_stage3', &
                               [ I_COMM_DENS_RK3, I_COMM_MOMZ_RK3, I_COMM_MOMX_RK3, I_COMM_MOMY_RK3, I_COMM_RHOT_RK3, &
                                 I_COMM_VEL_RK3(1:nvel) ] )
    call COMM_vars_group_init( 'DYN_RK4_stage3_PROG', I_COMM_PROG_RK3(1:VA) )

    DENS_RK1(:,:,:) = UNDEF
    MOMZ_RK1(:,:,:) = UNDEF
    MOMX_RK1(:,:,:) = UNDEF
    MOMY_RK1(:,:,:) = UNDEF
    RHOT_RK1(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK1(:,:,:,:) = UNDEF

    DENS_RK2(:,:,:) = UNDEF
    MOMZ_RK2(:,:,:) = UNDEF
    MOMX_RK2(:,:,:) = UNDEF
    MOMY_RK2(:,:,:) = UNDEF
    RHOT_RK2(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK2(:,:,:,:) = UNDEF

    DENS_RK3(:,:,:) = UNDEF
    MOMZ_RK3(:,:,:) = UNDEF
    MOMX_RK3(:,:,:) = UNDEF
    MOMY_RK3(:,:,:) = UNDEF
    RHOT_RK3(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK3(:,:,:,:) = UNDEF

    return
  end subroutine ATMOS_DYN_Tinteg_short_rk4_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_tinteg_short_rk4_finalize

    !$acc exit data delete(DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1)
    deallocate( DENS_RK1 )
    deallocate( MOMZ_RK1 )
    deallocate( MOMX_RK1 )
    deallocate( MOMY_RK1 )
    deallocate( RHOT_RK1 )

    !$acc exit data delete(DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2)
    deallocate( DENS_RK2 )
    deallocate( MOMZ_RK2 )
    deallocate( MOMX_RK2 )
    deallocate( MOMY_RK2 )
    deallocate( RHOT_RK2 )

    !$acc exit data delete(DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3)
    deallocate( DENS_RK3 )
    deallocate( MOMZ_RK3 )
    deallocate( MOMX_RK3 )
    deallocate( MOMY_RK3 )
    deallocate( RHOT_RK3 )

    !$acc exit data delete(PROG_RK1, PROG_RK2, PROG_RK3)
    deallocate( PROG_RK1 )
    deallocate( PROG_RK2 )
    deallocate( PROG_RK3 )
    deallocate( I_COMM_PROG_RK1 )
    deallocate( I_COMM_PROG_RK2 )
    deallocate( I_COMM_PROG_RK3 )

    return
  end subroutine ATMOS_DYN_tinteg_short_rk4_finalize
  !-----------------------------------------------------------------------------
  !> RK3
  subroutine ATMOS_DYN_tinteg_short_rk4( &
       DENS, MOMZ, MOMX, MOMY, RHOT, PROG,      &
       mflx_hi,  tflx_hi,  momflx_hi,           &
       DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,  &
       DPRES0, RT2P, CORIOLI,                   &
       num_diff, wdamp_coef, divdmp_coef, DDIV, &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T,           &
       FLAG_FCT_ALONG_STREAM,                   &
       CDZ, FDZ, FDX, FDY,                      &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,      &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,      &
       REF_dens, REF_rhot,                      &
       BND_W, BND_E, BND_S, BND_N, TwoD,        &
       dt, hist_momflx                          )
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_velocity, only: &
       ATMOS_DYN_FVM_velocity_stage_post, &
       ATMOS_DYN_FVM_velocity_stage_wait
    use scale_atmos_dyn_tstep_short, only: &
       ATMOS_DYN_tstep => ATMOS_DYN_Tstep_short
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_Copy_boundary, &
       ATMOS_DYN_accumulate_momflx
    implicit none

    real(RP), intent(inout) :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ(KA,IA,JA)
    real(RP), intent(inout) :: MOMX(KA,IA,JA)
    real(RP), intent(inout) :: MOMY(KA,IA,JA)
    real(RP), intent(inout) :: RHOT(KA,IA,JA)
    real(RP), intent(inout) :: PROG(KA,IA,JA,VA)

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3)
    real(RP), intent(out)   :: momflx_hi(KA,IA,JA,3,3)

    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)

    real(RP), intent(in)    :: DPRES0(KA,IA,JA)
    real(RP), intent(in)    :: RT2P(KA,IA,JA)
    real(RP), intent(in)    :: CORIOLI(IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: wdamp_coef(KA)
    real(RP), intent(in)    :: divdmp_coef
    real(RP), intent(in)    :: DDIV(KA,IA,JA)

    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM

    real(RP), intent(in)    :: CDZ (KA)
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

    real(RP), intent(in)    :: REF_dens(KA,IA,JA)   !< reference density
    real(RP), intent(in)    :: REF_rhot(KA,IA,JA)

    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    real(RP), intent(in)    :: dt
    logical,  intent(in)    :: hist_momflx

    real(RP) :: DENS0(KA,IA,JA)
    real(RP) :: MOMZ0(KA,IA,JA)
    real(RP) :: MOMX0(KA,IA,JA)
    real(RP) :: MOMY0(KA,IA,JA)
    real(RP) :: RHOT0(KA,IA,JA)
    real(RP) :: PROG0(KA,IA,JA,VA)

    real(RP) :: mflx_hi_RK(KA,IA,JA,3,3)
    real(RP) :: tflx_hi_RK(KA,IA,JA,3,3)
    real(RP) :: momflx_hi_sum(KA,IA,JA,3,3)

    real(RP) :: dtrk
    real(RP) :: divdmp_rk ! the coefficient of the divergence damping given to the short step of the stage

    integer  :: i, j, k, iv
    integer  :: jeb_x ! the last row of the held faces in x (JE+1 with the neighbour's, in 3-D)
    integer  :: ieb_y ! the last column of the held faces in y (IE+1 with the neighbour's)
    integer  :: iex   ! the last column of MOMX updated by the short step (IE-1 at the eastern boundary)
    integer  :: jey   ! the last row of MOMY updated by the short step (JE-1 at the northern boundary)
    !---------------------------------------------------------------------------

    call PROF_rapstart("DYN_RK4_Prep",3)

    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, PROG, mflx_hi) &
    !$acc      copyout(tflx_hi) &
    !$acc      copyin(DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, &
    !$acc             DPRES0, RT2P, CORIOLI, num_diff, wdamp_coef, DDIV, &
    !$acc             CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
    !$acc             PHI, GSQRT, J13G, J23G, MAPF, &
    !$acc             REF_dens, REF_rhot) &
    !$acc      create(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, PROG0, mflx_hi_RK, tflx_hi_RK)

    !$acc data copyout(momflx_hi) create(momflx_hi_sum) if(hist_momflx)

#ifdef DEBUG
    !$acc kernels async
    DENS_RK1(:,:,:) = UNDEF
    MOMZ_RK1(:,:,:) = UNDEF
    MOMX_RK1(:,:,:) = UNDEF
    MOMY_RK1(:,:,:) = UNDEF
    RHOT_RK1(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK1(:,:,:,:) = UNDEF

    DENS_RK2(:,:,:) = UNDEF
    MOMZ_RK2(:,:,:) = UNDEF
    MOMX_RK2(:,:,:) = UNDEF
    MOMY_RK2(:,:,:) = UNDEF
    RHOT_RK2(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK2(:,:,:,:) = UNDEF

    DENS_RK3(:,:,:) = UNDEF
    MOMZ_RK3(:,:,:) = UNDEF
    MOMX_RK3(:,:,:) = UNDEF
    MOMY_RK3(:,:,:) = UNDEF
    RHOT_RK3(:,:,:) = UNDEF
    if ( VA > 0 ) PROG_RK3(:,:,:,:) = UNDEF

    mflx_hi_RK(:,:,:,:,:) = UNDEF
    tflx_hi_RK(:,:,:,:,:) = UNDEF
    !$acc end kernels
#endif

#ifdef QUICKDEBUG
    !$acc kernels async
    mflx_hi(   1:KS-1,:,:,:) = UNDEF
    mflx_hi(KE+1:KA  ,:,:,:) = UNDEF
    !$acc end kernels
#endif

    !$acc kernels async
!OCL XFILL
    DENS0(:,:,:) = DENS(:,:,:)
    !$acc end kernels
    !$acc kernels async
!OCL XFILL
    MOMZ0(:,:,:) = MOMZ(:,:,:)
    !$acc end kernels
    !$acc kernels async
!OCL XFILL
    MOMX0(:,:,:) = MOMX(:,:,:)
    !$acc end kernels
    !$acc kernels async
!OCL XFILL
    MOMY0(:,:,:) = MOMY(:,:,:)
    !$acc end kernels
    !$acc kernels async
!OCL XFILL
    RHOT0(:,:,:) = RHOT(:,:,:)
    !$acc end kernels
    if ( VA > 0 ) then
    !$acc kernels async
!OCL XFILL
       PROG0(:,:,:,:) = PROG(:,:,:,:)
    !$acc end kernels
    end if

    ! the held faces, and those of the neighbour process in the halo toward it (set_lateral_mass_flux)
    if ( ( .not. BND_N ) .and. ( .not. TwoD ) ) then
       jeb_x = JE + 1
    else
       jeb_x = JE
    end if
    if ( ( .not. BND_E ) .and. ( .not. TwoD ) ) then
       ieb_y = IE + 1
    else
       ieb_y = IE
    end if
    if ( BND_W .and. (.not. TwoD) ) then
       !$acc kernels async
       do j = JS, jeb_x
       do k = KS, KE
          mflx_hi_RK(k,IS-1,j,2,:) = mflx_hi(k,IS-1,j,2)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$acc kernels async
       do j = JS, jeb_x
       do k = KS, KE
          mflx_hi_RK(k,IE,j,2,:) = mflx_hi(k,IE,j,2)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_S ) then
       !$acc kernels async
       do i = IS, ieb_y
       do k = KS, KE
          mflx_hi_RK(k,i,JS-1,3,:) = mflx_hi(k,i,JS-1,3)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$acc kernels async
       do i = IS, ieb_y
       do k = KS, KE
          mflx_hi_RK(k,i,JE,3,:) = mflx_hi(k,i,JE,3)
       end do
       end do
       !$acc end kernels
    end if

    ! the held faces MOMX(IE) and MOMY(JE) at the lateral boundaries are not written by the short step
    ! (intent(out)); they are not combined below but set by Copy_boundary
    if ( BND_E .and. (.not. TwoD) ) then
       iex = IE - 1
    else
       iex = IE
    end if
    if ( BND_N ) then
       jey = JE - 1
    else
       jey = JE
    end if

    call PROF_rapend  ("DYN_RK4_Prep",3)

    !------------------------------------------------------------------------
    ! Start RK
    !------------------------------------------------------------------------

    !##### RK1 : PROG0,PROG->PROG_RK1 #####

    call PROF_rapstart("DYN_RK4",3)

    ! The divergence damping is the tendency divdmp_coef dx**2 / dt grad(DDIV) of the short time step dt in every stage
    ! (DDIV is fixed over the stages), so that it damps by divdmp_coef per short step with every short time integrator
    ! (issue #3999). The short step adds its coefficient times dx**2 grad(DDIV) at each call, whatever its time step:
    ! the stage of the time step dtrk is given divdmp_coef * dtrk / dt.
    dtrk = dt / 2.0_RP
    divdmp_rk = divdmp_coef * 0.5_RP

    ! Short-step implementations can read the snapshots with synchronous kernels.
    ! Complete their initialization before dispatching the first RK stage.
    !$acc wait
    call ATMOS_DYN_tstep( DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, & ! [OUT]
                          PROG_RK1,                                         & ! [OUT]
                          mflx_hi_RK(:,:,:,:,1), tflx_hi_RK(:,:,:,:,1),     & ! [INOUT,OUT]
                          momflx_hi,                                        & ! [OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          PROG0, PROG,                                      & ! [IN]
                          DPRES0, RT2P, CORIOLI,                            & ! [IN]
                          num_diff, wdamp_coef, divdmp_rk,   DDIV,          & ! [IN]
                          FLAG_FCT_MOMENTUM, FLAG_FCT_T,                    & ! [IN]
                          FLAG_FCT_ALONG_STREAM,                            & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_dens, REF_rhot,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! [IN]
                          dtrk, dt, .false., hist_momflx                    ) ! [IN]

    if ( hist_momflx ) call ATMOS_DYN_accumulate_momflx( momflx_hi_sum, momflx_hi, 1.0_RP, .true. )

    call PROF_rapend  ("DYN_RK4",3)
    call PROF_rapstart("DYN_RK4_BND",3)

    call ATMOS_DYN_Copy_boundary( DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, & ! [INOUT]
                                  PROG_RK1,                                         & ! [INOUT]
                                  DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                                  PROG0,                                            & ! [IN]
                                  BND_W, BND_E, BND_S, BND_N, TwoD                  ) ! [IN]

    call PROF_rapend  ("DYN_RK4_BND",3)

    call COMM_vars8( DENS_RK1(:,:,:), I_COMM_DENS_RK1 )
    call COMM_vars8( MOMZ_RK1(:,:,:), I_COMM_MOMZ_RK1 )
    call COMM_vars8( MOMX_RK1(:,:,:), I_COMM_MOMX_RK1 )
    call COMM_vars8( MOMY_RK1(:,:,:), I_COMM_MOMY_RK1 )
    call COMM_vars8( RHOT_RK1(:,:,:), I_COMM_RHOT_RK1 )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_post( MOMX_RK1, MOMY_RK1, DENS_RK1, & ! [IN]
                                                            FDX, FDY,                     & ! [IN]
                                                            BND_W, BND_E, BND_S, BND_N,   & ! [IN]
                                                            I_COMM_VEL_RK1                ) ! [IN]
    do iv = 1, VA
       call COMM_vars8( PROG_RK1(:,:,:,iv), I_COMM_PROG_RK1(iv) )
    enddo

    call COMM_wait ( DENS_RK1(:,:,:), I_COMM_DENS_RK1, .false., async=.true. )
    call COMM_wait ( MOMZ_RK1(:,:,:), I_COMM_MOMZ_RK1, .false., async=.true. )
    call COMM_wait ( MOMX_RK1(:,:,:), I_COMM_MOMX_RK1, .false., async=.true. )
    call COMM_wait ( MOMY_RK1(:,:,:), I_COMM_MOMY_RK1, .false., async=.true. )
    call COMM_wait ( RHOT_RK1(:,:,:), I_COMM_RHOT_RK1, .false., async=(nvel>0) )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_wait( I_COMM_VEL_RK1 ) ! [IN]
    do iv = 1, VA
       call COMM_wait ( PROG_RK1(:,:,:,iv), I_COMM_PROG_RK1(iv), .false. )
    enddo

    !##### RK2 : PROG0,PROG_RK1->PROG_RK2 #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt / 2.0_RP
    divdmp_rk = divdmp_coef * 0.5_RP

    call ATMOS_DYN_tstep( DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, & ! [OUT]
                          PROG_RK2,                                         & ! [OUT]
                          mflx_hi_RK(:,:,:,:,2), tflx_hi_RK(:,:,:,:,2),     & ! [INOUT,OUT]
                          momflx_hi,                                        & ! [OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          PROG0, PROG_RK1,                                  & ! [IN]
                          DPRES0, RT2P, CORIOLI,                            & ! [IN]
                          num_diff, wdamp_coef, divdmp_rk,   DDIV,          & ! [IN]
                          FLAG_FCT_MOMENTUM, FLAG_FCT_T,                    & ! [IN]
                          FLAG_FCT_ALONG_STREAM,                            & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_dens, REF_rhot,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! [IN]
                          dtrk, dt, .false., hist_momflx                    ) ! [IN]

    if ( hist_momflx ) call ATMOS_DYN_accumulate_momflx( momflx_hi_sum, momflx_hi, 2.0_RP, .false. )

    call PROF_rapend  ("DYN_RK4",3)
    call PROF_rapstart("DYN_RK4_BND",3)

    call ATMOS_DYN_Copy_boundary( DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, & ! [INOUT]
                                  PROG_RK2,                                         & ! [INOUT]
                                  DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                                  PROG0,                                            & ! [IN]
                                  BND_W, BND_E, BND_S, BND_N, TwoD                  ) ! [IN]

    call PROF_rapend  ("DYN_RK4_BND",3)

    call COMM_vars8( DENS_RK2(:,:,:), I_COMM_DENS_RK2 )
    call COMM_vars8( MOMZ_RK2(:,:,:), I_COMM_MOMZ_RK2 )
    call COMM_vars8( MOMX_RK2(:,:,:), I_COMM_MOMX_RK2 )
    call COMM_vars8( MOMY_RK2(:,:,:), I_COMM_MOMY_RK2 )
    call COMM_vars8( RHOT_RK2(:,:,:), I_COMM_RHOT_RK2 )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_post( MOMX_RK2, MOMY_RK2, DENS_RK2, & ! [IN]
                                                            FDX, FDY,                     & ! [IN]
                                                            BND_W, BND_E, BND_S, BND_N,   & ! [IN]
                                                            I_COMM_VEL_RK2                ) ! [IN]
    do iv = 1, VA
       call COMM_vars8( PROG_RK2(:,:,:,iv), I_COMM_PROG_RK2(iv) )
    enddo

    call COMM_wait ( DENS_RK2(:,:,:), I_COMM_DENS_RK2, .false., async=.true. )
    call COMM_wait ( MOMZ_RK2(:,:,:), I_COMM_MOMZ_RK2, .false., async=.true. )
    call COMM_wait ( MOMX_RK2(:,:,:), I_COMM_MOMX_RK2, .false., async=.true. )
    call COMM_wait ( MOMY_RK2(:,:,:), I_COMM_MOMY_RK2, .false., async=.true. )
    call COMM_wait ( RHOT_RK2(:,:,:), I_COMM_RHOT_RK2, .false., async=(nvel>0) )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_wait( I_COMM_VEL_RK2 ) ! [IN]
    do iv = 1, VA
       call COMM_wait ( PROG_RK2(:,:,:,iv), I_COMM_PROG_RK2(iv), .false. )
    enddo

    !##### RK3 : PROG0,PROG_RK2->PROG_RK3 #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt
    divdmp_rk = divdmp_coef

    call ATMOS_DYN_tstep( DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [OUT]
                          PROG_RK3,                                         & ! [OUT]
                          mflx_hi_RK(:,:,:,:,3), tflx_hi_RK(:,:,:,:,3),     & ! [INOUT,OUT]
                          momflx_hi,                                        & ! [OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          PROG0, PROG_RK2,                                  & ! [IN]
                          DPRES0, RT2P, CORIOLI,                            & ! [IN]
                          num_diff, wdamp_coef, divdmp_rk,   DDIV,          & ! [IN]
                          FLAG_FCT_MOMENTUM, FLAG_FCT_T,                    & ! [IN]
                          FLAG_FCT_ALONG_STREAM,                            & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_dens, REF_rhot,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! [IN]
                          dtrk, dt, .false., hist_momflx                    ) ! [IN]

    if ( hist_momflx ) call ATMOS_DYN_accumulate_momflx( momflx_hi_sum, momflx_hi, 2.0_RP, .false. )

    call PROF_rapend  ("DYN_RK4",3)
    call PROF_rapstart("DYN_RK4_BND",3)

    call ATMOS_DYN_Copy_boundary( DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [INOUT]
                                  PROG_RK3,                                         & ! [INOUT]
                                  DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                                  PROG0,                                            & ! [IN]
                                  BND_W, BND_E, BND_S, BND_N, TwoD                  ) ! [IN]

    call PROF_rapend  ("DYN_RK4_BND",3)

    call COMM_vars8( DENS_RK3(:,:,:), I_COMM_DENS_RK3 )
    call COMM_vars8( MOMZ_RK3(:,:,:), I_COMM_MOMZ_RK3 )
    call COMM_vars8( MOMX_RK3(:,:,:), I_COMM_MOMX_RK3 )
    call COMM_vars8( MOMY_RK3(:,:,:), I_COMM_MOMY_RK3 )
    call COMM_vars8( RHOT_RK3(:,:,:), I_COMM_RHOT_RK3 )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_post( MOMX_RK3, MOMY_RK3, DENS_RK3, & ! [IN]
                                                            FDX, FDY,                     & ! [IN]
                                                            BND_W, BND_E, BND_S, BND_N,   & ! [IN]
                                                            I_COMM_VEL_RK3                ) ! [IN]
    do iv = 1, VA
       call COMM_vars8( PROG_RK3(:,:,:,iv), I_COMM_PROG_RK3(iv) )
    enddo

    call COMM_wait ( DENS_RK3(:,:,:), I_COMM_DENS_RK3, .false., async=.true. )
    call COMM_wait ( MOMZ_RK3(:,:,:), I_COMM_MOMZ_RK3, .false., async=.true. )
    call COMM_wait ( MOMX_RK3(:,:,:), I_COMM_MOMX_RK3, .false., async=.true. )
    call COMM_wait ( MOMY_RK3(:,:,:), I_COMM_MOMY_RK3, .false., async=.true. )
    call COMM_wait ( RHOT_RK3(:,:,:), I_COMM_RHOT_RK3, .false., async=(nvel>0) )
    if ( nvel > 0 ) call ATMOS_DYN_FVM_velocity_stage_wait( I_COMM_VEL_RK3 ) ! [IN]
    do iv = 1, VA
       call COMM_wait ( PROG_RK3(:,:,:,iv), I_COMM_PROG_RK3(iv), .false. )
    enddo

    !##### RK4 : PROG0,PROG_RK3->PROG #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt
    divdmp_rk = divdmp_coef

    call ATMOS_DYN_tstep( DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! [OUT]
                          PROG,                                             & ! [OUT]
                          mflx_hi,  tflx_hi,                                & ! [INOUT,OUT]
                          momflx_hi,                                        & ! [OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          PROG0, PROG_RK3,                                  & ! [IN]
                          DPRES0, RT2P, CORIOLI,                            & ! [IN]
                          num_diff, wdamp_coef, divdmp_rk,   DDIV,          & ! [IN]
                          FLAG_FCT_MOMENTUM, FLAG_FCT_T,                    & ! [IN]
                          FLAG_FCT_ALONG_STREAM,                            & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_dens, REF_rhot,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, TwoD,                 & ! [IN]
                          dtrk, dt, .true., hist_momflx                     ) ! [IN]

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JS,JE,IS,IE,KS,KE,DENS,DENS_RK1,DENS_RK2,DENS_RK3,DENS0)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       DENS(k,i,j) = DENS0(k,i,j) &
                     + ( ( DENS_RK1(k,i,j) - DENS0(k,i,j) ) * 2.0_RP &
                       + ( DENS_RK2(k,i,j) - DENS0(k,i,j) ) * 4.0_RP &
                       + ( DENS_RK3(k,i,j) - DENS0(k,i,j) ) * 2.0_RP &
                       + ( DENS(k,i,j) - DENS0(k,i,j) ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
       MOMZ(k,i,j) = MOMZ0(k,i,j) &
                     + ( ( MOMZ_RK1(k,i,j) - MOMZ0(k,i,j) ) * 2.0_RP &
                       + ( MOMZ_RK2(k,i,j) - MOMZ0(k,i,j) ) * 4.0_RP &
                       + ( MOMZ_RK3(k,i,j) - MOMZ0(k,i,j) ) * 2.0_RP &
                       + ( MOMZ(k,i,j) - MOMZ0(k,i,j) ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc kernels async
    do j = JS, JE
    do i = IS, iex
    do k = KS, KE
       MOMX(k,i,j) = MOMX0(k,i,j) &
                     + ( ( MOMX_RK1(k,i,j) - MOMX0(k,i,j) ) * 2.0_RP &
                       + ( MOMX_RK2(k,i,j) - MOMX0(k,i,j) ) * 4.0_RP &
                       + ( MOMX_RK3(k,i,j) - MOMX0(k,i,j) ) * 2.0_RP &
                       + ( MOMX(k,i,j) - MOMX0(k,i,j) ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc kernels async
    do j = JS, jey
    do i = IS, IE
    do k = KS, KE
       MOMY(k,i,j) = MOMY0(k,i,j) &
                     + ( ( MOMY_RK1(k,i,j) - MOMY0(k,i,j) ) * 2.0_RP &
                       + ( MOMY_RK2(k,i,j) - MOMY0(k,i,j) ) * 4.0_RP &
                       + ( MOMY_RK3(k,i,j) - MOMY0(k,i,j) ) * 2.0_RP &
                       + ( MOMY(k,i,j) - MOMY0(k,i,j) ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do default(none) &
    !$omp shared(JS,JE,IS,IE,KS,KE,RHOT,RHOT_RK1,RHOT_RK2,RHOT_RK3,RHOT0) &
    !$omp private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       RHOT(k,i,j) = RHOT0(k,i,j) &
                     + ( ( RHOT_RK1(k,i,j) - RHOT0(k,i,j) ) * 2.0_RP &
                       + ( RHOT_RK2(k,i,j) - RHOT0(k,i,j) ) * 4.0_RP &
                       + ( RHOT_RK3(k,i,j) - RHOT0(k,i,j) ) * 2.0_RP &
                       + ( RHOT(k,i,j) - RHOT0(k,i,j) ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc kernels async
    do iv = 1, VA
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       PROG(k,i,j,iv) = PROG0(k,i,j,iv) &
                        + ( ( PROG_RK1(k,i,j,iv) - PROG0(k,i,j,iv) ) * 2.0_RP &
                          + ( PROG_RK2(k,i,j,iv) - PROG0(k,i,j,iv) ) * 4.0_RP &
                          + ( PROG_RK3(k,i,j,iv) - PROG0(k,i,j,iv) ) * 2.0_RP &
                          + ( PROG(k,i,j,iv) - PROG0(k,i,j,iv) ) ) * R6
    enddo
    enddo
    enddo
    enddo
    !$acc end kernels


    call ATMOS_DYN_Copy_boundary( DENS, MOMZ, MOMX, MOMY, RHOT,      & ! [INOUT]
                                  PROG,                              & ! [INOUT]
                                  DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, & ! [IN]
                                  PROG0,                             & ! [IN]
                                  BND_W, BND_E, BND_S, BND_N, TwoD   ) ! [IN]

    ! the mass flux in x is not calculated in the 2-D experiment: mflx_hi(:,:,:,XDIR) is left as it is
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       mflx_hi(k,i,j,ZDIR) = ( mflx_hi_RK(k,i,j,ZDIR,1) &
                             + mflx_hi_RK(k,i,j,ZDIR,2) * 2.0_RP &
                             + mflx_hi_RK(k,i,j,ZDIR,3) * 2.0_RP &
                             + mflx_hi   (k,i,j,ZDIR  ) ) * R6
    enddo
    enddo
    enddo
    if ( .not. TwoD ) then
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          mflx_hi(k,i,j,XDIR) = ( mflx_hi_RK(k,i,j,XDIR,1) &
                                + mflx_hi_RK(k,i,j,XDIR,2) * 2.0_RP &
                                + mflx_hi_RK(k,i,j,XDIR,3) * 2.0_RP &
                                + mflx_hi   (k,i,j,XDIR  ) ) * R6
       enddo
       enddo
       enddo
    end if
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       mflx_hi(k,i,j,YDIR) = ( mflx_hi_RK(k,i,j,YDIR,1) &
                             + mflx_hi_RK(k,i,j,YDIR,2) * 2.0_RP &
                             + mflx_hi_RK(k,i,j,YDIR,3) * 2.0_RP &
                             + mflx_hi   (k,i,j,YDIR  ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    ! The held faces of the neighbour process in the halo toward it (X(IE, JE+1) and Y(IE+1, JE), given by
    ! set_lateral_mass_flux) are averaged as the neighbour averages its own held faces X(IE, JS) and Y(IS, JE)
    ! above, so that they stay the same bitwise in the two processes at the next short step (the average of
    ! the four equal values is not exact). X(IS-1, JE+1) and Y(IE+1, JS-1) are not averaged, as X(IS-1) and
    ! Y(JS-1) in the neighbour.
    if ( jeb_x > JE .and. BND_E ) then
       !$acc kernels async
       do k = KS, KE
          mflx_hi(k,IE,JE+1,XDIR) = ( mflx_hi_RK(k,IE,JE+1,XDIR,1) &
                                    + mflx_hi_RK(k,IE,JE+1,XDIR,2) * 2.0_RP &
                                    + mflx_hi_RK(k,IE,JE+1,XDIR,3) * 2.0_RP &
                                    + mflx_hi   (k,IE,JE+1,XDIR  ) ) * R6
       enddo
       !$acc end kernels
    end if
    if ( ieb_y > IE .and. BND_N ) then
       !$acc kernels async
       do k = KS, KE
          mflx_hi(k,IE+1,JE,YDIR) = ( mflx_hi_RK(k,IE+1,JE,YDIR,1) &
                                    + mflx_hi_RK(k,IE+1,JE,YDIR,2) * 2.0_RP &
                                    + mflx_hi_RK(k,IE+1,JE,YDIR,3) * 2.0_RP &
                                    + mflx_hi   (k,IE+1,JE,YDIR  ) ) * R6
       enddo
       !$acc end kernels
    end if

    ! the flux in x (y) at the western (southern) boundary face IS-1 (JS-1) is output in a non-periodic domain
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       tflx_hi(k,i,j,ZDIR) = ( tflx_hi_RK(k,i,j,ZDIR,1) &
                             + tflx_hi_RK(k,i,j,ZDIR,2) * 2.0_RP &
                             + tflx_hi_RK(k,i,j,ZDIR,3) * 2.0_RP &
                             + tflx_hi   (k,i,j,ZDIR  ) ) * R6
    enddo
    enddo
    enddo
    if ( .not. TwoD ) then
       do j = JS, JE
       do i = IS-1, IE
       do k = KS, KE
          tflx_hi(k,i,j,XDIR) = ( tflx_hi_RK(k,i,j,XDIR,1) &
                                + tflx_hi_RK(k,i,j,XDIR,2) * 2.0_RP &
                                + tflx_hi_RK(k,i,j,XDIR,3) * 2.0_RP &
                                + tflx_hi   (k,i,j,XDIR  ) ) * R6
       enddo
       enddo
       enddo
    end if
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
       tflx_hi(k,i,j,YDIR) = ( tflx_hi_RK(k,i,j,YDIR,1) &
                             + tflx_hi_RK(k,i,j,YDIR,2) * 2.0_RP &
                             + tflx_hi_RK(k,i,j,YDIR,3) * 2.0_RP &
                             + tflx_hi   (k,i,j,YDIR  ) ) * R6
    enddo
    enddo
    enddo
    !$acc end kernels

    if ( hist_momflx ) then
       call ATMOS_DYN_accumulate_momflx( momflx_hi_sum, momflx_hi, 1.0_RP, .false. )
       !$omp parallel workshare
       !$acc kernels async
       momflx_hi(:,:,:,:,:) = momflx_hi_sum(:,:,:,:,:) * R6
       !$acc end kernels
       !$omp end parallel workshare
    end if

    !$acc wait
    !$acc end data
    !$acc end data

    call PROF_rapend  ("DYN_RK4",3)

    return
  end subroutine ATMOS_DYN_tinteg_short_rk4


end module scale_atmos_dyn_tinteg_short_rk4
