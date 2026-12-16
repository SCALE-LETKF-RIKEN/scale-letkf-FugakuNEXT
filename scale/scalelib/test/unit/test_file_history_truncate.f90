!-------------------------------------------------------------------------------
!> Truncate procedures of the 3-D items of unit_file_history (test_file_history.f90, issue #3830).
!! test_truncate_3D and test_truncate_3D_acc are registered by FILE_HISTORY_Set_Truncate_3D;
!! test_truncate_3D_other does the same on the host as another procedure, which the test assigns
!! directly to the public pointer. They are module procedures, since they are kept after the call.
!! With fill_halo, they fill the column i=1 (all k and j) with FILE_RMISS, as the truncate of cartesC does with the
!! halo (issue #4068), and also the point test_truncate_3D_rmiss_point of dsc when the test sets it (not 0).
!! test_truncate_3D_capture keeps a copy of the arrays put with the dimensions ZHXY, ZXHY and ZXYH (the fluxes of
!! the history of the large step, [ZXY]FLX_RHOT; T45 of test_atmos_dyn_hevi_massflux.f90, issue #3894) and ZXY (one
!! item requested, RHOT_t_comp; T52 (g), issue #4111).
!<
#include "scalelib.h"
module test_file_history_truncate
  use scale_precision
  use scale_file_h, only: &
     RMISS => FILE_RMISS
  implicit none
  private

  public :: test_truncate_3D
  public :: test_truncate_3D_other
  public :: test_truncate_3D_acc
  public :: test_truncate_3D_capture

  integer, public :: test_truncate_3D_calls     = 0 ! of the host procedures
  integer, public :: test_truncate_3D_acc_calls = 0
  ! with fill_halo, the index of dsc also filled with RMISS (0: none)
  integer, public :: test_truncate_3D_rmiss_point = 0
  ! test_truncate_3D_capture: the last arrays put with the dimensions ZHXY, ZXHY, ZXYH, ZXY (1-4), and the number of
  ! their puts
  real(RP), allocatable, public :: test_truncate_3D_captured(:,:,:,:)
  integer,               public :: test_truncate_3D_ncaptured(4) = 0

contains

  !> truncate on the host: zcoord "z" reverses the vertical order; fill_halo fills the column i=1 and the point
  !> test_truncate_3D_rmiss_point with RMISS
  subroutine test_truncate_3D( src, dim_type, zcoord, fill_halo, dsc )
    real(RP),         intent(in)  :: src(:,:,:)
    character(len=*), intent(in)  :: dim_type
    character(len=*), intent(in)  :: zcoord
    logical,          intent(in)  :: fill_halo
    real(DP),         intent(out) :: dsc(:)

    integer :: nk, ni, nj
    integer :: rmiss_point
    integer :: k, i, j
    logical :: rev

    nk = size(src,1)
    ni = size(src,2)
    nj = size(src,3)
    rev = zcoord == "z"
    test_truncate_3D_calls = test_truncate_3D_calls + 1
    rmiss_point = test_truncate_3D_rmiss_point
    do j = 1, nj
    do i = 1, ni
    do k = 1, nk
       if ( fill_halo .and. ( i == 1 .or. (j-1)*ni*nk+(i-1)*nk+k == rmiss_point ) ) then
          dsc((j-1)*ni*nk+(i-1)*nk+k) = RMISS
       else if ( rev ) then
          dsc((j-1)*ni*nk+(i-1)*nk+k) = src(nk-k+1,i,j)
       else
          dsc((j-1)*ni*nk+(i-1)*nk+k) = src(k,i,j)
       end if
    end do
    end do
    end do

    return
  end subroutine test_truncate_3D

  !> the same truncate on the host, as another procedure than the registered one
  subroutine test_truncate_3D_other( src, dim_type, zcoord, fill_halo, dsc )
    real(RP),         intent(in)  :: src(:,:,:)
    character(len=*), intent(in)  :: dim_type
    character(len=*), intent(in)  :: zcoord
    logical,          intent(in)  :: fill_halo
    real(DP),         intent(out) :: dsc(:)

    call test_truncate_3D( src, dim_type, zcoord, fill_halo, dsc )

    return
  end subroutine test_truncate_3D_other

  !> truncate on the device (src and dsc present on the device)
  subroutine test_truncate_3D_acc( src, dim_type, zcoord, fill_halo, dsc )
    real(RP),         intent(in)  :: src(:,:,:)
    character(len=*), intent(in)  :: dim_type
    character(len=*), intent(in)  :: zcoord
    logical,          intent(in)  :: fill_halo
    real(DP),         intent(out) :: dsc(:)

    integer :: nk, ni, nj
    integer :: rmiss_point
    integer :: k, i, j
    logical :: rev

    test_truncate_3D_acc_calls = test_truncate_3D_acc_calls + 1

    nk = size(src,1)
    ni = size(src,2)
    nj = size(src,3)
    rev = zcoord == "z"
    rmiss_point = test_truncate_3D_rmiss_point
    !$acc parallel loop collapse(3) present(src, dsc)
    do j = 1, nj
    do i = 1, ni
    do k = 1, nk
       if ( fill_halo .and. ( i == 1 .or. (j-1)*ni*nk+(i-1)*nk+k == rmiss_point ) ) then
          dsc((j-1)*ni*nk+(i-1)*nk+k) = RMISS
       else if ( rev ) then
          dsc((j-1)*ni*nk+(i-1)*nk+k) = src(nk-k+1,i,j)
       else
          dsc((j-1)*ni*nk+(i-1)*nk+k) = src(k,i,j)
       end if
    end do
    end do
    end do

    return
  end subroutine test_truncate_3D_acc

  !> truncate on the host that keeps a copy of the arrays put with the dimensions ZHXY, ZXHY, ZXYH and ZXY (the
  !! output is zero)
  subroutine test_truncate_3D_capture( src, dim_type, zcoord, fill_halo, dsc )
    real(RP),         intent(in)  :: src(:,:,:)
    character(len=*), intent(in)  :: dim_type
    character(len=*), intent(in)  :: zcoord
    logical,          intent(in)  :: fill_halo
    real(DP),         intent(out) :: dsc(:)

    integer :: n

    select case ( dim_type )
    case ( 'ZHXY' )
       n = 1
    case ( 'ZXHY' )
       n = 2
    case ( 'ZXYH' )
       n = 3
    case ( 'ZXY' )
       n = 4
    case default
       n = 0
    end select
    if ( n > 0 ) then
       if ( .not. allocated(test_truncate_3D_captured) ) &
            allocate( test_truncate_3D_captured(size(src,1),size(src,2),size(src,3),4) )
       test_truncate_3D_captured(:,:,:,n) = src(:,:,:)
       test_truncate_3D_ncaptured(n) = test_truncate_3D_ncaptured(n) + 1
    end if
    dsc(:) = 0.0_DP

    return
  end subroutine test_truncate_3D_capture

end module test_file_history_truncate
