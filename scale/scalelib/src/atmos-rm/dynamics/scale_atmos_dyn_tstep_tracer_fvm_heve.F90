!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics
!!
!! @par Description
!!          HEVE FVM scheme for tracer advection in Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_tracer_fvm_heve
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
  public :: ATMOS_DYN_Tstep_tracer_fvm_heve_setup
  public :: ATMOS_DYN_Tstep_tracer_fvm_heve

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
  !> Setup
  subroutine ATMOS_DYN_Tstep_tracer_fvm_heve_setup( type )
    use scale_prc, only: &
       PRC_abort
    implicit none
    character(len=*), intent(in) :: type

    if ( type /= 'FVM-HEVE' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_tracer_fvm_heve_setup",*) 'Tstep_tracer_type is not "FVM-HEVE"!'
       call PRC_abort
    end if

    return
  end subroutine ATMOS_DYN_Tstep_tracer_fvm_heve_setup

  !-----------------------------------------------------------------------------
  !> The tracer step in the new variables of the large step (issue #3869): the mass fluxes, the fluxes of the
  !! tracer and of its numerical diffusion are integrated over the faces [kg/s] and the masses of the cells
  !! [kg], so that the update has no metric
  !!   QTRCo = ( QTRC0 D0 + dtl ( - div( qflx_hi ) + RHOQ_t VOL_XYZ ) ) / D
  !! (div: the differences of the fluxes of the faces of the cell). The FCT limits the changes in the units of
  !! the present form, through the arguments of scale_atmos_dyn_fvm_metric_massflux (FCT_RD, FCT_MAPF and VOL_XYZ
  !! as GSQRT) and the densities of the model DENS0 and DENS.
  subroutine ATMOS_DYN_Tstep_tracer_fvm_heve( &
       QTRCo, & ! (inout)
       qflx_hi,  & ! (out)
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
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer, &
       ATMOS_DYN_FVM_fluxMFX_XYZ_tracer, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_tracer
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxMFY_XYZ_ud1
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       VOL_XYZ,  &
       FCT_RD,   &
       FCT_MAPF
    implicit none
    real(RP), intent(inout) :: QTRCo   (KA,IA,JA) ! must not be the same array as any input
    real(RP), intent(out) :: qflx_hi (KA,IA,JA,3) ! q times the mass flux @ (u,v,w)-face, high order, integrated over the face [kg/s]
    real(RP), intent(in)  :: QTRC    (KA,IA,JA)
    real(RP), intent(in)  :: QTRC0   (KA,IA,JA)
    real(RP), intent(in)  :: RHOQ_t  (KA,IA,JA)
    real(RP), intent(in)  :: D0      (KA,IA,JA) ! mass of the cell at the beginning of the step (VOL_XYZ DENS0) [kg]; inner cells
    real(RP), intent(in)  :: D       (KA,IA,JA) ! mass of the cell at the end of the (sub)step [kg]; inner cells
    real(RP), intent(in)  :: DENS0   (KA,IA,JA) ! densities [kg/m3] of the same two times, read only with FLAG_FCT_TRACER
    real(RP), intent(in)  :: DENS    (KA,IA,JA) ! (with their halos)
    real(RP), intent(in)  :: mflx_hi (KA,IA,JA,3) ! mass flux integrated over the face [kg/s]
    real(RP), intent(in)  :: num_diff(KA,IA,JA,3) ! flux of the numerical diffusion integrated over the face [kg/s]
    real(RP), intent(in)  :: CDZ(KA)
    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: dtl
    logical,  intent(in)  :: FLAG_FCT_TRACER
    logical,  intent(in)  :: FLAG_FCT_ALONG_STREAM
    logical,  intent(in)  :: FLAG_NUM_DIFF ! add the numerical diffusion num_diff to the fluxes (.false.: num_diff is not read)

    ! For tracer advection
    real(RP) :: qflx_lo  (KA,IA,JA,3)  ! q times the mass flux, monotone flux [kg/s]
    real(RP) :: qflx_anti(KA,IA,JA,3)  ! anti-diffusive flux [kg/s]

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IIS0, JJS0
    integer  :: IOFF ! x-offset of the range of the low-order fluxes (0 for TwoD)
    integer  :: i, j, k
    !---------------------------------------------------------------------------

    IOFF = merge( 0, 1, TwoD )

    !$acc data copy(QTRCo) &
    !$acc      copyout(qflx_hi) &
    !$acc      copyin(QTRC, QTRC0, RHOQ_t, D0, D, DENS0, DENS, mflx_hi, num_diff, CDZ) &
    !$acc      create(qflx_lo, qflx_anti)

#ifdef DEBUG
    !$acc kernels async
    qflx_hi(:,:,:,:) = UNDEF
    qflx_lo(:,:,:,:) = UNDEF
    !$acc end kernels
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       ! at (x, y, w)
       call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer( qflx_hi(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), QTRC, & ! (in)
            num_diff(:,:,:,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, & ! (in)
            FLAG_NUM_DIFF ) ! (in)

       ! at (u, y, z)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer( qflx_hi(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), QTRC, & ! (in)
            num_diff(:,:,:,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, & ! (in)
            FLAG_NUM_DIFF ) ! (in)

       ! at (x, v, z)
       call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer( qflx_hi(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), QTRC, & ! (in)
            num_diff(:,:,:,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, & ! (in)
            FLAG_NUM_DIFF ) ! (in)
       
       if ( FLAG_FCT_TRACER ) then

          call ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1( qflx_lo(:,:,:,ZDIR), & ! (out)
               mflx_hi(:,:,:,ZDIR), QTRC0, & ! (in)
               num_diff(:,:,:,ZDIR), & ! (in)
               CDZ, & ! (in)
               IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, & ! (in)
               FLAG_NUM_DIFF ) ! (in) not used by UD1

          if ( .not. TwoD ) &
          call ATMOS_DYN_FVM_fluxMFX_XYZ_ud1( qflx_lo(:,:,:,XDIR), & ! (out)
               mflx_hi(:,:,:,XDIR), QTRC0, & ! (in)
               num_diff(:,:,:,XDIR), & ! (in)
               CDZ, & ! (in)
               IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, & ! (in)
               FLAG_NUM_DIFF ) ! (in) not used by UD1

          call ATMOS_DYN_FVM_fluxMFY_XYZ_ud1( qflx_lo(:,:,:,YDIR), & ! (out)
               mflx_hi(:,:,:,YDIR), QTRC0, & ! (in)
               num_diff(:,:,:,YDIR), & ! (in)
               CDZ, & ! (in)
               IIS-IOFF, IIE+IOFF, JJS-1, JJE+1, & ! (in)
               FLAG_NUM_DIFF ) ! (in) not used by UD1
       end if

    enddo
    enddo

    if ( FLAG_FCT_TRACER ) then

       !$acc wait
       ! the limiter in the units of the present form: GSQRT := VOL_XYZ, RD* := s and MAPF := (1/s, 1), with the
       ! densities of the model (see scale_atmos_dyn_fvm_metric_massflux)
       call ATMOS_DYN_FVM_fct( qflx_anti,        & ! (out)
                           QTRC0, DENS0, DENS,   & ! (in)
                           qflx_hi, qflx_lo,     & ! (in)
                           mflx_hi,              & ! (in)
                           FCT_RD, FCT_RD, FCT_RD, & ! (in)
                           VOL_XYZ, FCT_MAPF,    & ! (in)
                           TwoD, dtl,            & ! (in)
                           FLAG_FCT_ALONG_STREAM ) ! (in)

       do JJS = JS, JE, JBLOCK
       JJE = JJS+JBLOCK-1
       do IIS = IS, IE, IBLOCK
       IIE = IIS+IBLOCK-1

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS-1, KE
             qflx_hi(k,i,j,ZDIR) = qflx_hi(k,i,j,ZDIR) - qflx_anti(k,i,j,ZDIR)
          end do
          end do
          end do
          !$acc end kernels

          if ( .not. TwoD ) then
             if ( IIS == IS ) then
                IIS0 = IIS-1
             else
                IIS0 = IIS
             end if
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
             !$acc kernels
             do j = JJS, JJE
             do i = IIS0, IIE
             do k = KS, KE
                qflx_hi(k,i,j,XDIR) = qflx_hi(k,i,j,XDIR) - qflx_anti(k,i,j,XDIR)
             end do
             end do
             end do
             !$acc end kernels
          end if

          if ( JJS == JS ) then
             JJS0 = JJS-1
          else
             JJS0 = JJS
          end if
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS0, JJE
          do i = IIS, IIE
          do k = KS, KE
             qflx_hi(k,i,j,YDIR) = qflx_hi(k,i,j,YDIR) - qflx_anti(k,i,j,YDIR)
          end do
          end do
          end do
          !$acc end kernels

          ! the masses of the cells: no metric
          if ( TwoD ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS, KE
                QTRCo(k,IS,j) = ( QTRC0(k,IS,j) * D0(k,IS,j) &
                                + dtl * ( - ( ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) ) &
                                            + ( qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) ) &
                                          + RHOQ_t(k,IS,j) * VOL_XYZ(k,IS,j) ) ) / D(k,IS,j)
             enddo
             enddo
             !$acc end kernels
          else
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
             !$acc kernels
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS, KE
                QTRCo(k,i,j) = ( QTRC0(k,i,j) * D0(k,i,j) &
                               + dtl * ( - ( ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) ) &
                                           + ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) &
                                           + ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                                         + RHOQ_t(k,i,j) * VOL_XYZ(k,i,j) ) ) / D(k,i,j)
             enddo
             enddo
             enddo
             !$acc end kernels
          end if

       enddo
       enddo

    else ! skip FCT

       do JJS = JS, JE, JBLOCK
       JJE = JJS+JBLOCK-1
       do IIS = IS, IE, IBLOCK
       IIE = IIS+IBLOCK-1

          ! the masses of the cells: no metric
          if ( TwoD ) then
             !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ &
             !$omp shared(JJS,JJE,IS,KS,KE,QTRCo,QTRC0,D0,dtl,qflx_hi) &
             !$omp shared(VOL_XYZ,RHOQ_t,D)
             !$acc kernels async
             do j = JJS, JJE
             do k = KS, KE
                QTRCo(k,IS,j) = ( QTRC0(k,IS,j) * D0(k,IS,j) &
                                + dtl * ( - ( ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) ) &
                                            + ( qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) ) &
                                          + RHOQ_t(k,IS,j) * VOL_XYZ(k,IS,j) ) ) / D(k,IS,j)
             enddo
             enddo
             !$acc end kernels
          else
             !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
             !$omp shared(JJS,JJE,IIS,IIE,KS,KE,QTRCo,QTRC0,D0,dtl,qflx_hi) &
             !$omp shared(VOL_XYZ,RHOQ_t,D)
             !$acc kernels async
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS, KE
                QTRCo(k,i,j) = ( QTRC0(k,i,j) * D0(k,i,j) &
                               + dtl * ( - ( ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) ) &
                                           + ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) &
                                           + ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) ) &
                                         + RHOQ_t(k,i,j) * VOL_XYZ(k,i,j) ) ) / D(k,i,j)
             enddo
             enddo
             enddo
             !$acc end kernels
          end if

       enddo
       enddo

    end if
    !$acc wait
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_tracer_fvm_heve

end module scale_atmos_dyn_tstep_tracer_fvm_heve
