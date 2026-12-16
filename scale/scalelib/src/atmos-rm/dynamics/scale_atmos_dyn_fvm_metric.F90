!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics FVM metric coefficients
!!
!! @par Description
!!          Time-invariant metric, map-factor and Coriolis coefficients
!!          shared by the FVM short time step schemes
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_metric
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_atmos_grid_cartesC_index
  use scale_index
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_FVM_metric_setup
  public :: ATMOS_DYN_FVM_metric_finalize

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  ! The following arrays are set in ATMOS_DYN_FVM_metric_setup and are
  ! present on the device (OpenACC) until ATMOS_DYN_FVM_metric_finalize.

  ! map-factor coefficients (always allocated)
  real(RP), public, allocatable :: RMAPF   (:,:,:,:) ! (IA,JA,2,I_XY_MAX) 1 / MAPF

  ! weight of the full level k+1 used to interpolate to the half level k+1/2;
  ! the weight of the level k is 1 - F2H (always allocated)
  real(RP), public, allocatable :: F2H_UYZ (:,:,:)   ! (KA,IA,JA) at (u,y,z)
  real(RP), public, allocatable :: F2H_XVZ (:,:,:)   ! (KA,IA,JA) at (x,v,z)

  ! (always allocated)
  real(RP), public, allocatable :: MAPF_M12(:,:,:)   ! (IA,JA,I_XY_MAX)   MAPF(1) * MAPF(2)
  real(RP), public, allocatable :: MAPF_R12(:,:,:)   ! (IA,JA,I_XY_MAX)   1 / ( MAPF(1) * MAPF(2) )

  ! coefficients of the Coriolis and metric terms (always allocated)
  ! COEF_CF_U at (u,y): 0.5*(f(i+1)+f(i)), m1*m2, d(1/m2)/dx, d(1/m1)/dy
  ! COEF_CF_V at (x,v): 0.5*(f(j+1)+f(j)), m1*m2, d(1/m2)/dx, d(1/m1)/dy
  ! (2), (4) and COEF_CF_V(1) are set on all the columns; COEF_CF_U(1) where the x neighbour exists, and
  ! f itself in 2-D (IA == 1); (3) is 0 in 2-D. The 2-D branches of the dynamical cores use only (2) and
  ! (4), and compute the Coriolis force from CORIOLI.
  real(RP), public, allocatable :: COEF_CF_U(:,:,:)  ! (4,IA,JA)
  real(RP), public, allocatable :: COEF_CF_V(:,:,:)  ! (4,IA,JA)

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
#if 1
#define F2H(k,idx,i,j) (CDZ(k)*GSQRT(k,i,j,idx)/(CDZ(k)*GSQRT(k,i,j,idx)+CDZ(k+1)*GSQRT(k+1,i,j,idx)))
#else
#define F2H(k,idx,i,j) 0.5_RP
#endif
  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup: the 2D map-factor and Coriolis coefficients and F2H_*
  subroutine ATMOS_DYN_FVM_metric_setup( &
       CORIOLI,                &
       MAPF, GSQRT,            &
       CDZ,                    &
       RCDX, RCDY, RFDX, RFDY  )
    implicit none

    real(RP), intent(in) :: CORIOLI(IA,JA)
    real(RP), intent(in) :: MAPF   (IA,JA,2,I_XY_MAX)
    real(RP), intent(in) :: GSQRT  (KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in) :: CDZ (KA)
    real(RP), intent(in) :: RCDX(IA)
    real(RP), intent(in) :: RCDY(JA)
    real(RP), intent(in) :: RFDX(IA-1)
    real(RP), intent(in) :: RFDY(JA-1)

    integer :: k, i, j, n
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_FVM_metric_setup",*) 'Setup'

    ! map-factor coefficients
    allocate( RMAPF(IA,JA,2,I_XY_MAX) )
    do n = 1, I_XY_MAX
    do j = 1, JA
    do i = 1, IA
       RMAPF(i,j,1,n) = 1.0_RP / MAPF(i,j,1,n)
       RMAPF(i,j,2,n) = 1.0_RP / MAPF(i,j,2,n)
    enddo
    enddo
    enddo
    !$acc enter data copyin(RMAPF)

    ! F2H weights
    allocate( F2H_UYZ(KA,IA,JA) )
    allocate( F2H_XVZ(KA,IA,JA) )
    do j = 1, JA
    do i = 1, IA
       do k = 1, KA-1
          F2H_UYZ(k,i,j) = F2H(k,I_UYZ,i,j)
          F2H_XVZ(k,i,j) = F2H(k,I_XVZ,i,j)
       enddo
       F2H_UYZ(KA,i,j) = 0.0_RP
       F2H_XVZ(KA,i,j) = 0.0_RP
    enddo
    enddo
    !$acc enter data copyin(F2H_UYZ, F2H_XVZ)

    allocate( MAPF_M12(IA,JA,I_XY_MAX) )
    allocate( MAPF_R12(IA,JA,I_XY_MAX) )
    do n = 1, I_XY_MAX
    do j = 1, JA
    do i = 1, IA
       MAPF_M12(i,j,n) = MAPF(i,j,1,n) * MAPF(i,j,2,n)
       MAPF_R12(i,j,n) = 1.0_RP / MAPF_M12(i,j,n)
    enddo
    enddo
    enddo
    !$acc enter data copyin(MAPF_M12, MAPF_R12)

    allocate( COEF_CF_U(4,IA,JA) )
    allocate( COEF_CF_V(4,IA,JA) )

    ! at (u, y, z)
    COEF_CF_U(:,:,:) = 0.0_RP
    do j = 2, JA
    do i = 1, IA
       ! m1*m2 and d(1/m1)/dy need no x neighbour: set also in 2-D (IA == 1)
       COEF_CF_U(2,i,j) = MAPF(i,j,1,I_UY) * MAPF(i,j,2,I_UY)
       COEF_CF_U(4,i,j) = ( 1.0_RP/MAPF(i  ,j,1,I_UV) - 1.0_RP/MAPF(i,j-1,1,I_UV) ) * RCDY(j)
    enddo
    do i = 1, IA-1
       COEF_CF_U(1,i,j) = 0.5_RP * ( CORIOLI(i+1,j) + CORIOLI(i,j) )
       COEF_CF_U(3,i,j) = ( 1.0_RP/MAPF(i+1,j,2,I_XY) - 1.0_RP/MAPF(i,j  ,2,I_XY) ) * RFDX(i)
    enddo
    ! 2-D: the average in x is the column itself; COEF_CF_U(3) is 0 (no derivative in x)
    if ( IA == 1 ) COEF_CF_U(1,1,j) = CORIOLI(1,j)
    enddo

    ! at (x, v, z)
    COEF_CF_V(:,:,:) = 0.0_RP
    do j = 1, JA-1
    do i = 1, IA
       ! f at v, m1*m2 and d(1/m1)/dy need no x neighbour: set also in 2-D (IA == 1)
       COEF_CF_V(1,i,j) = 0.5_RP * ( CORIOLI(i,j+1) + CORIOLI(i,j) )
       COEF_CF_V(2,i,j) = MAPF(i,j,1,I_XV) * MAPF(i,j,2,I_XV)
       COEF_CF_V(4,i,j) = ( 1.0_RP/MAPF(i,j+1,1,I_XY) - 1.0_RP/MAPF(i  ,j,1,I_XY) ) * RFDY(j)
    enddo
    do i = 2, IA
       COEF_CF_V(3,i,j) = ( 1.0_RP/MAPF(i,j  ,2,I_UV) - 1.0_RP/MAPF(i-1,j,2,I_UV) ) * RCDX(i)
    enddo
    enddo
    !$acc enter data copyin(COEF_CF_U, COEF_CF_V)

    return
  end subroutine ATMOS_DYN_FVM_metric_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  subroutine ATMOS_DYN_FVM_metric_finalize
    implicit none
    !---------------------------------------------------------------------------

    if ( .not. allocated(RMAPF) ) return

    !$acc exit data delete(RMAPF, F2H_UYZ, F2H_XVZ)
    deallocate( RMAPF   )
    deallocate( F2H_UYZ )
    deallocate( F2H_XVZ )

    !$acc exit data delete(MAPF_M12, MAPF_R12)
    deallocate( MAPF_M12 )
    deallocate( MAPF_R12 )

    !$acc exit data delete(COEF_CF_U, COEF_CF_V)
    deallocate( COEF_CF_U )
    deallocate( COEF_CF_V )

    return
  end subroutine ATMOS_DYN_FVM_metric_finalize

end module scale_atmos_dyn_fvm_metric
