!-------------------------------------------------------------------------------
!> module Atmosphere / Dyn Tinteg
!!
!! @par Description
!!          Temporal integration for tracer advection for Atmospheric process
!!         'Linear case' Runge-Kutta scheme with N stage
!!          
!! For a linear, homogeneous and time-indepent ODE system defined by equation (9) in Baldauf (2008, JCP), 
!! the 'Linear case' Runge-Kutta scheme with N stage has Nth order accuracy.
!!  
!! The 'Linear case' Runge-Kutta scheme with 3 stage corresponds to the 3-stage Runge-Kutta scheme in Wicker and Skamarock (2002). 
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tinteg_tracer_linrk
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
  public :: ATMOS_DYN_Tinteg_tracer_linrk_setup
  public :: ATMOS_DYN_Tinteg_tracer_linrk_finalize
  public :: ATMOS_DYN_Tinteg_tracer_linrk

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
  real(RP), allocatable :: QTRC_RK_list(:,:,:,:)
  integer, private  :: I_COMM_RK_list(2) 
  integer, private  :: nstage = 3

  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tinteg_tracer_linrk_setup( &
       tinteg_type )
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8_init
    implicit none

    character(len=*) :: tinteg_type

    !---------------------------------------------------------------------------

    if ( tinteg_type(1:5) /= 'LINRK' .or. tinteg_type(7:7) /= 's' ) then
       LOG_ERROR("ATMOS_DYN_Tinteg_tracer_linrkNs_setup",*) 'TINTEG_TRACER_TYPE is invalid. Check!'
       call PRC_abort
    end if
    read(tinteg_type(6:6),*) nstage

    allocate( QTRC_RK_list(KA,IA,JA,2) )
    !$acc enter data create(QTRC_RK_list)
    I_COMM_RK_list(:) = (/ 1, 2 /)
    call COMM_vars8_init( 'QTRC_RK1', QTRC_RK_list(:,:,:,1), I_COMM_RK_list(1) )
    call COMM_vars8_init( 'QTRC_RK2', QTRC_RK_list(:,:,:,2), I_COMM_RK_list(2) )

    return
  end subroutine ATMOS_DYN_Tinteg_tracer_linrk_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_Tinteg_tracer_linrk_finalize

    !$acc exit data delete(QTRC_RK_list)
    deallocate( QTRC_RK_list )

    return
  end subroutine ATMOS_DYN_Tinteg_tracer_linrk_finalize

  !-----------------------------------------------------------------------------
  !> linear case RK
  subroutine ATMOS_DYN_tinteg_tracer_linrk(   &
       QTRC, qflx,                            & ! (inout,out)
       QTRC0, RHOQ_t, D0, D, DENS0, DENS,     & ! (in)
       mflx_hi, num_diff,                     & ! (in)
       CDZ,                                   & ! (in)
       BND_W, BND_E, BND_S, BND_N,            & ! (in)
       TwoD,                                  & ! (in)
       dtl,                                   & ! (in)
       FLAG_FCT_TRACER, FLAG_FCT_ALONG_STREAM, & ! (in)
       FLAG_NUM_DIFF                          ) ! (in)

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
    integer :: k, i, j
    integer :: nowstage
    real(RP) :: linrk_coef
    integer :: i_in, i_out, i_tmp

    !------------------------------------------------------------------------
    ! Start RK
    !------------------------------------------------------------------------

    !$acc data copy(QTRC), copyout(qflx) &
    !$acc      copyin(QTRC0, RHOQ_t, D0, D, DENS0, DENS, mflx_hi, num_diff, CDZ) &
    !$acc      create(D_RK)

    i_in = 1; i_out = 2

    !$omp parallel do collapse(2) private(k)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      QTRC_RK_list(k,i,j,i_in) = QTRC0(k,i,j)
    end do
    end do
    end do    
    !$acc end kernels

    do nowstage=1, nstage
      linrk_coef = 1.0_RP/real(nstage - nowstage + 1, kind=RP)
    
      call ATMOS_DYN_Copy_boundary_tracer( QTRC_RK_list(:,:,:,i_in),  & ! [INOUT]
         QTRC0,                                                       & ! [IN]
         BND_W, BND_E, BND_S, BND_N,                                  & ! [IN]
         TwoD                                                         ) ! [IN]

      call COMM_vars8( QTRC_RK_list(:,:,:,i_in), I_COMM_RK_list(i_in) )
      call COMM_wait ( QTRC_RK_list(:,:,:,i_in), I_COMM_RK_list(i_in), .false. )
            
      if (nowstage < nstage) then
         !$omp parallel do collapse(2) private(k)
         !$acc kernels
         do j = JS, JE
         do i = IS, IE
         do k = KS, KE
            D_RK(k,i,j) = D0(k,i,j) &
                        + ( D(k,i,j) - D0(k,i,j) ) * linrk_coef
         end do
         end do
         end do
         !$acc end kernels

         call ATMOS_DYN_tstep_tracer( &
               QTRC_RK_list(:,:,:,i_out), qflx,          & ! (inout,out)
               QTRC_RK_list(:,:,:,i_in), QTRC0, RHOQ_t,  & ! (in)
               D0, D_RK,                                 & ! (in)
               DENS0, DENS,                              & ! (in) not read (no FCT)
               mflx_hi, num_diff,                        & ! (in)
               CDZ,                                      & ! (in)
               TwoD, DTL*linrk_coef,                     & ! (in)
               .false., FLAG_FCT_ALONG_STREAM,           & ! (in)
               FLAG_NUM_DIFF                             ) ! (in)
                           
      else ! final stage
         call ATMOS_DYN_tstep_tracer( &
               QTRC, qflx,                              & ! (inout,out)
               QTRC_RK_list(:,:,:,i_in), QTRC0, RHOQ_t, & ! (in)
               D0, D,                                   & ! (in)
               DENS0, DENS,                             & ! (in)
               mflx_hi, num_diff,                       & ! (in)
               CDZ,                                     & ! (in)
               TwoD, DTL,                               & ! (in)
               FLAG_FCT_TRACER, FLAG_FCT_ALONG_STREAM,  & ! (in)
               FLAG_NUM_DIFF                            ) ! (in)
           
      end if

      i_tmp = i_out
      i_out = i_in; i_in = i_tmp
    end do

    !$acc end data

    return
  end subroutine ATMOS_DYN_tinteg_tracer_linrk

end module scale_atmos_dyn_tinteg_tracer_linrk
