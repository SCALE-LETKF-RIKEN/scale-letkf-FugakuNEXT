!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamical scheme
!!
!! @par Description
!!          Dynamical scheme selecter for dynamical tracer advection
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_tracer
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
  public :: ATMOS_DYN_Tstep_tracer_setup

  abstract interface
     !> calculation values at next temporal step
     subroutine step( &
          QTRCo, & ! (inout)
          qflx, & ! (out)
          QTRC, QTRC0, RHOQ_t, &! (in)
          D0, D, & ! (in)
          DENS0, DENS, & ! (in)
          mflx_hi, num_diff, & ! (in)
          CDZ, & ! (in)
          TwoD, & ! (in)
          dtl, & ! (in)
          FLAG_FCT_TRACER, & ! (in)
          FLAG_FCT_ALONG_STREAM, & ! (in)
          FLAG_NUM_DIFF ) ! (in)
       use scale_precision
       use scale_atmos_grid_cartesC_index
       use scale_index
       real(RP), intent(inout) :: QTRCo   (KA,IA,JA) ! must not be the same array as any input
       real(RP), intent(out) :: qflx    (KA,IA,JA,3) ! integrated over the face [kg/s]
       real(RP), intent(in)  :: QTRC    (KA,IA,JA)
       real(RP), intent(in)  :: QTRC0   (KA,IA,JA)
       real(RP), intent(in)  :: RHOQ_t  (KA,IA,JA)
       real(RP), intent(in)  :: D0      (KA,IA,JA)   ! masses of the cells [kg] (VOL_XYZ DENS0) and of the end of the (sub)step
       real(RP), intent(in)  :: D       (KA,IA,JA)
       real(RP), intent(in)  :: DENS0   (KA,IA,JA)   ! densities of the same times [kg/m3], read only with FLAG_FCT_TRACER
       real(RP), intent(in)  :: DENS    (KA,IA,JA)
       real(RP), intent(in)  :: mflx_hi (KA,IA,JA,3) ! integrated over the face [kg/s]
       real(RP), intent(in)  :: num_diff(KA,IA,JA,3) ! integrated over the face [kg/s]
       real(RP), intent(in)  :: CDZ(KA)
       logical , intent(in)  :: TwoD
       real(RP), intent(in)  :: dtl
       logical,  intent(in)  :: FLAG_FCT_TRACER
       logical,  intent(in)  :: FLAG_FCT_ALONG_STREAM
       logical,  intent(in)  :: FLAG_NUM_DIFF ! add the numerical diffusion num_diff to the fluxes (.false.: num_diff is not read)
     end subroutine step

  end interface

  procedure(step), pointer :: ATMOS_DYN_Tstep_tracer => NULL()
  public :: ATMOS_DYN_Tstep_tracer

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
  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_tracer_setup( &
       ATMOS_DYN_TSTEP_TRACER_TYPE )
    use scale_precision
    use scale_atmos_grid_cartesC_index
    use scale_index
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_dyn_tstep_tracer_fvm_heve, only: &
       ATMOS_DYN_Tstep_tracer_fvm_heve_setup, &
       ATMOS_DYN_Tstep_tracer_fvm_heve
    implicit none
    character(len=*),       intent(in)  :: ATMOS_DYN_TSTEP_TRACER_TYPE
    !---------------------------------------------------------------------------

    select case( ATMOS_DYN_TSTEP_TRACER_TYPE )
    case( 'FVM-HEVE', 'HEVE' )
       call ATMOS_DYN_Tstep_tracer_fvm_heve_setup( &
            ATMOS_DYN_TSTEP_TRACER_TYPE )
       ATMOS_DYN_Tstep_tracer => ATMOS_DYN_Tstep_tracer_fvm_heve       
    case default
       LOG_ERROR("ATMOS_DYN_Tstep_tracer_setup",*) 'ATMOS_DYN_TSTEP_TRACER_TYPE is invalid: ', ATMOS_DYN_TSTEP_TRACER_TYPE
       call PRC_abort
    end select

    return
  end subroutine ATMOS_DYN_Tstep_tracer_setup

end module scale_atmos_dyn_tstep_tracer
