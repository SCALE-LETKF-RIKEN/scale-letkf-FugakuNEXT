!-------------------------------------------------------------------------------
!> module Atmosphere / Dyn Tinteg
!!
!! @par Description
!!          Temporal integration for tracer advection for Atmospheric process
!!          three stage Runge-Kutta scheme
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tinteg_tracer_rk3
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
  public :: ATMOS_DYN_Tinteg_tracer_rk3_setup
  public :: ATMOS_DYN_Tinteg_tracer_rk3_finalize
  public :: ATMOS_DYN_Tinteg_tracer_rk3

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
  real(RP), allocatable :: QTRC_RK1(:,:,:)
  real(RP), allocatable :: QTRC_RK2(:,:,:)
  integer :: I_COMM_RK1
  integer :: I_COMM_RK2
  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tinteg_tracer_rk3_setup( &
       tinteg_type )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8_init
    implicit none

    character(len=*) :: tinteg_type

    integer :: iv
    !---------------------------------------------------------------------------

    if ( tinteg_type /= 'RK3WS2002' ) then
       LOG_ERROR("ATMOS_DYN_Tinteg_tracer_rk3_setup",*) 'TINTEG_TRACER_TYPE is not RK3WS2002. Check!'
       call PRC_abort
    end if

    allocate( QTRC_RK1(KA,IA,JA) )
    allocate( QTRC_RK2(KA,IA,JA) )
    QTRC_RK1(:,:,:) = UNDEF
    QTRC_RK2(:,:,:) = UNDEF
    !$acc enter data copyin(QTRC_RK1, QTRC_RK2)

    I_COMM_RK1 = 1
    call COMM_vars8_init( 'QTRC_RK1', QTRC_RK1, I_COMM_RK1 )

    I_COMM_RK2 = 1
    call COMM_vars8_init( 'QTRC_RK2', QTRC_RK2, I_COMM_RK2 )

    return
  end subroutine ATMOS_DYN_Tinteg_tracer_rk3_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_Tinteg_tracer_rk3_finalize

    !$acc exit data delete(QTRC_RK1, QTRC_RK2)
    deallocate( QTRC_RK1 )
    deallocate( QTRC_RK2 )

    return
  end subroutine ATMOS_DYN_Tinteg_tracer_rk3_finalize

  !-----------------------------------------------------------------------------
  !> RK3
  subroutine ATMOS_DYN_tinteg_tracer_rk3( &
       QTRC, & ! (inout)
       qflx, & ! (out)
       QTRC0, RHOQ_t, &! (in)
       D0, D, & ! (in)
       DENS0, DENS, & ! (in)
       mflx_hi, num_diff, & ! (in)
       CDZ, & ! (in)
       BND_W, BND_E, BND_S, BND_N, & ! (in)
       TwoD, & ! (in)
       dtl, & ! (in)
       FLAG_FCT_TRACER, & ! (in)
       FLAG_FCT_ALONG_STREAM, & ! (in)
       FLAG_NUM_DIFF ) ! (in)
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_tstep_tracer, only: &
       ATMOS_DYN_tstep_tracer
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_Copy_Boundary_tracer
    implicit none
    real(RP), intent(inout) :: QTRC    (KA,IA,JA)
    real(RP), intent(out)   :: qflx    (KA,IA,JA,3) ! [kg/s]
    real(RP), intent(in)    :: QTRC0   (KA,IA,JA)
    real(RP), intent(in)    :: RHOQ_t  (KA,IA,JA)
    real(RP), intent(in)    :: D0      (KA,IA,JA)   ! [kg]; inner cells
    real(RP), intent(in)    :: D       (KA,IA,JA)   ! [kg]; inner cells
    real(RP), intent(in)    :: DENS0   (KA,IA,JA)
    real(RP), intent(in)    :: DENS    (KA,IA,JA)
    real(RP), intent(in)    :: mflx_hi (KA,IA,JA,3) ! [kg/s]
    real(RP), intent(in)    :: num_diff(KA,IA,JA,3) ! [kg/s]
    real(RP), intent(in)    :: CDZ(KA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: dtl
    logical,  intent(in)    :: FLAG_FCT_TRACER
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
    logical,  intent(in)    :: FLAG_NUM_DIFF ! add the numerical diffusion num_diff to the fluxes (.false.: num_diff is not read)

    real(RP) :: D_RK(KA,IA,JA) ! masses of the cells of the intermediate stages [kg]
    real(RP) :: dtrk
    integer :: k, i, j

    !$acc data copy(QTRC), copyout(qflx) &
    !$acc      copyin(QTRC0, RHOQ_t, D0, D, DENS0, DENS, mflx_hi, num_diff, CDZ) &
    !$acc      create(D_RK)
    !------------------------------------------------------------------------
    ! Start RK
    !------------------------------------------------------------------------

    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       D_RK(k,i,j) = D0(k,i,j) &
                   + ( D(k,i,j) - D0(k,i,j) ) * ( 1.0_RP / 3.0_RP )
    end do
    end do
    end do
    !$acc end kernels

    dtrk = DTL / 3.0_RP
    call ATMOS_DYN_tstep_tracer( &
         QTRC_RK1, & ! (inout)
         qflx, & ! (out)
         QTRC, QTRC0, RHOQ_t, &! (in)
         D0, D_RK, & ! (in)
         DENS0, DENS, & ! (in) not read (no FCT)
         mflx_hi, num_diff, & ! (in)
         CDZ, & ! (in)
         TwoD, dtrk, & ! (in)
         .false., FLAG_FCT_ALONG_STREAM, FLAG_NUM_DIFF ) ! (in)

    call ATMOS_DYN_Copy_boundary_tracer( QTRC_RK1,                   & ! [INOUT]
                                         QTRC0,                      & ! [IN]
                                         BND_W, BND_E, BND_S, BND_N, & ! [IN]
                                         TwoD                        ) ! [IN]

    call COMM_vars8( QTRC_RK1(:,:,:), I_COMM_RK1 )
    call COMM_wait ( QTRC_RK1(:,:,:), I_COMM_RK1, .false. )


    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       D_RK(k,i,j) = D0(k,i,j) &
                   + ( D(k,i,j) - D0(k,i,j) ) * 0.5_RP
    end do
    end do
    end do
    !$acc end kernels

    dtrk = DTL / 2.0_RP
    call ATMOS_DYN_tstep_tracer( &
         QTRC_RK2, & ! (inout)
         qflx, & ! (out)
         QTRC_RK1, QTRC0, RHOQ_t, &! (in)
         D0, D_RK, & ! (in)
         DENS0, DENS, & ! (in) not read (no FCT)
         mflx_hi, num_diff, & ! (in)
         CDZ, & ! (in)
         TwoD, dtrk, & ! (in)
         .false., FLAG_FCT_ALONG_STREAM, FLAG_NUM_DIFF ) ! (in)

    call ATMOS_DYN_Copy_boundary_tracer( QTRC_RK2,                   & ! [INOUT]
                                         QTRC0,                      & ! [IN]
                                         BND_W, BND_E, BND_S, BND_N, & ! [IN]
                                         TwoD                        ) ! [IN]

    call COMM_vars8( QTRC_RK2(:,:,:), I_COMM_RK2 )
    call COMM_wait ( QTRC_RK2(:,:,:), I_COMM_RK2, .false. )


    dtrk = DTL
    call ATMOS_DYN_tstep_tracer( &
         QTRC, & ! (inout)
         qflx, & ! (out)
         QTRC_RK2, QTRC0, RHOQ_t, &! (in)
         D0, D, & ! (in)
         DENS0, DENS, & ! (in)
         mflx_hi, num_diff, & ! (in)
         CDZ, & ! (in)
         TwoD, & ! (in)
         dtrk, & ! (in)
         FLAG_FCT_TRACER, FLAG_FCT_ALONG_STREAM, FLAG_NUM_DIFF ) ! (in)

    !$acc wait
    !$acc end data

    return
  end subroutine ATMOS_DYN_tinteg_tracer_rk3

end module scale_atmos_dyn_tinteg_tracer_rk3
