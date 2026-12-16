!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics FVM helper kernels of the short steps
!!
!! @par Description
!!          Kernels shared by the short steps that integrate the new variables of the large step
!!          (issue #3869; D = VOL_XYZ DENS, X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY, Z = J33G AREAZ_XY MOMZ):
!!          FVM-HEVI (scale_atmos_dyn_tstep_short_fvm_hevi), FVM-HEVE (scale_atmos_dyn_tstep_short_fvm_heve),
!!          FVM-HIVI (scale_atmos_dyn_tstep_short_fvm_hivi) and FVM-HEVI-SplitExplicit
!!          (scale_atmos_dyn_tstep_short_fvm_hevi_split_explicit). Each routine is one copy of a kernel that the
!!          cores had in identical text; the kernels that differ between the cores stay in the cores.
!!
!!          - The potential temperature (ATMOS_DYN_FVM_helper_pott), the horizontal mass fluxes with the faces held
!!            at the lateral boundaries (ATMOS_DYN_FVM_helper_mflx_x, ATMOS_DYN_FVM_helper_mflx_y), the right-hand
!!            side of the equation of Z without the pressure gradient and the buoyancy (ATMOS_DYN_FVM_helper_sw,
!!            ATMOS_DYN_FVM_helper_sw_2d) and the updates of X and Y (ATMOS_DYN_FVM_helper_momx,
!!            ATMOS_DYN_FVM_helper_momx_2d, ATMOS_DYN_FVM_helper_momy, ATMOS_DYN_FVM_helper_momy_2d).
!!          - The routines have explicit-shape arguments and use no module variable. The argument aq is the
!!            OpenACC queue of their kernels: ATMOS_DYN_FVM_helper_ASYNC (the default asynchronous queue, as the
!!            clause async without argument; FVM-HEVI, FVM-HEVE, FVM-HEVI-SplitExplicit) or ATMOS_DYN_FVM_helper_SYNC
!!            (synchronous, as no clause async; FVM-HIVI). It does not enter the arithmetic.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_helper
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
#if defined DEBUG || defined QUICKDEBUG
  use scale_debug, only: &
     CHECK
#endif
#ifdef _OPENACC
  use openacc, only: &
     acc_is_present, &
     acc_async_noval, &
     acc_async_sync
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_FVM_helper_pott
  public :: ATMOS_DYN_FVM_helper_mflx_x
  public :: ATMOS_DYN_FVM_helper_mflx_y
  public :: ATMOS_DYN_FVM_helper_sw
  public :: ATMOS_DYN_FVM_helper_sw_2d
  public :: ATMOS_DYN_FVM_helper_momx
  public :: ATMOS_DYN_FVM_helper_momx_2d
  public :: ATMOS_DYN_FVM_helper_momy
  public :: ATMOS_DYN_FVM_helper_momy_2d

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  ! The kernels use the requested queue. A call that maps host arrays waits before returning.
#ifdef _OPENACC
  integer, public, parameter :: ATMOS_DYN_FVM_helper_ASYNC = acc_async_noval
  integer, public, parameter :: ATMOS_DYN_FVM_helper_SYNC  = acc_async_sync
#else
  integer, public, parameter :: ATMOS_DYN_FVM_helper_ASYNC = -1
  integer, public, parameter :: ATMOS_DYN_FVM_helper_SYNC  = -2
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> The potential temperature, Theta / D (FVM-HEVI, FVM-HEVE; the slow terms of
  !! FVM-HEVI-SplitExplicit);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_pott( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO, aq, RHOT, &
       DENS, POTT )
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, IHALO, JHALO
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: RHOT(KA,IA,JA)
    real(RP), intent(in)    :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: POTT(KA,IA,JA)

    integer :: k, i, j
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(POTT) .and. acc_is_present(RHOT) .and. acc_is_present(DENS) )
    end if
#endif

    !$acc data &
    !$acc copy(POTT) &
    !$acc copyin(RHOT, DENS)

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,JHALO,IHALO,RHOT,DENS,POTT)
    !$acc kernels async(aq)
    do j = JJS-JHALO, JJE+JHALO
    do i = IIS-IHALO, IIE+IHALO
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, RHOT(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_pott

  !-----------------------------------------------------------------------------
  !> X + num_diff [kg/s] (mflx_hi) and the mass flux advecting the momenta mfX (3-D; FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_mflx_x( KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE, &
       BND_W, BND_E, BND_N, aq, mfX, mflx_hi, MOMX, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, iss, iee, JJS, JJE, IS, IE, JE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    logical,  intent(in)    :: BND_W, BND_E, BND_N
    real(RP), intent(inout) :: mfX(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    real(RP) :: flx
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(mfX) .and. acc_is_present(mflx_hi) .and. acc_is_present(MOMX) .and. &
                               acc_is_present(num_diff) )
    end if
#endif

    !$acc data &
    !$acc copy(mfX, mflx_hi) &
    !$acc copyin(MOMX, num_diff)

    !$omp parallel do default(none) private(i,j,k,held,flx) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,iss,iee,KS,KE,IS,IE,JE,BND_W,BND_E,BND_N) &
    !$omp shared(mfX,mflx_hi,MOMX,num_diff)
    !$acc kernels async(aq)
    do j = JJS, JJE+1
    do i = IIS-1, IIE+1
    do k = KS, KE
       if ( iss <= i .and. i <= iee .and. j <= JJE ) then
#ifdef DEBUG
          call CHECK( __LINE__, MOMX(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,XDIR) )
#endif
          flx = MOMX(k,i,j) + num_diff(k,i,j,I_DENS,XDIR)
          mflx_hi(k,i,j,XDIR) = flx
          mfX(k,i,j) = flx
       else
          held = ( ( BND_W .and. i == IS-1 ) .or. ( BND_E .and. i == IE ) ) &
               .and. ( j <= JE .or. ( .not. BND_N ) )
          if ( held .or. ( i <= IIE .and. j <= JJE ) ) then
             mfX(k,i,j) = mflx_hi(k,i,j,XDIR)
          else
             mfX(k,i,j) = MOMX(k,i,j) + num_diff(k,i,j,I_DENS,XDIR)
          end if
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_mflx_x

  !-----------------------------------------------------------------------------
  !> Y + num_diff [kg/s] (mflx_hi) and the mass flux advecting the momenta mfY (FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_mflx_y( KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, &
       JE, BND_S, BND_N, BND_E, aq, mfY, mflx_hi, MOMY, num_diff )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR
    use scale_index, only: &
       I_DENS
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, iee1, JJS, JJE, jss, jee, IE, JS, JE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    logical,  intent(in)    :: BND_S, BND_N, BND_E
    real(RP), intent(inout) :: mfY(KA,IA,JA)
    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)

    integer  :: k, i, j
    logical  :: held
    real(RP) :: flx
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(mfY) .and. acc_is_present(mflx_hi) .and. acc_is_present(MOMY) .and. &
                               acc_is_present(num_diff) )
    end if
#endif

    !$acc data &
    !$acc copy(mfY, mflx_hi) &
    !$acc copyin(MOMY, num_diff)

    !$omp parallel do default(none) private(i,j,k,held,flx) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,iee1,jss,jee,KS,KE,IE,JS,JE,BND_S,BND_N,BND_E) &
    !$omp shared(mfY,mflx_hi,MOMY,num_diff)
    !$acc kernels async(aq)
    do j = JJS-1, JJE+1
    do i = IIS, iee1
    do k = KS, KE
       if ( jss <= j .and. j <= jee .and. i <= IIE ) then
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k,i,j) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,YDIR) )
#endif
          flx = MOMY(k,i,j) + num_diff(k,i,j,I_DENS,YDIR)
          mflx_hi(k,i,j,YDIR) = flx
          mfY(k,i,j) = flx
       else
          held = ( ( BND_S .and. j == JS-1 ) .or. ( BND_N .and. j == JE ) ) &
               .and. ( i <= IE .or. ( .not. BND_E ) )
          if ( held .or. ( i <= IIE .and. j <= JJE ) ) then
             mfY(k,i,j) = mflx_hi(k,i,j,YDIR)
          else
             mfY(k,i,j) = MOMY(k,i,j) + num_diff(k,i,j,I_DENS,YDIR)
          end if
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_mflx_y

  !-----------------------------------------------------------------------------
  !> The right-hand side of the momentum equation (z) without the pressure gradient and the buoyancy, Sw
  !! (3-D; FVM-HEVI, FVM-HEVE, FVM-HIVI);
  !! in a routine with explicit-shape arguments.
  !! The Rayleigh damping is - wdamp_coef MOMZ with the momentum of the stage, integrated with the weights of the short
  !! time integrator as the other terms of Sw (issue #4112)
  subroutine ATMOS_DYN_FVM_helper_sw( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, aq, dtrk, divdmp_coef, Sw, &
       qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
       , lhist, hwdmp, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: Sw(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: VOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: wdamp_coef(KA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hwdmp(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, wdmp, div
    real(RP) :: ddmp
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(Sw) .and. acc_is_present(qflx_hi) .and. acc_is_present(DDIV) .and. &
                               acc_is_present(MOMZ) .and. acc_is_present(MOMZ_t) .and. acc_is_present(RVOL_XYW) .and. &
                               acc_is_present(AREAZJ_XY) .and. acc_is_present(VOL_XYW) .and. acc_is_present(wdamp_coef) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hwdmp) .or. .not. acc_is_present(hdiv)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hwdmp, hdiv) &
#endif
    !$acc copy(Sw) &
    !$acc copyin(qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, VOL_XYW, wdamp_coef)

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hwdmp,hdiv) &
#endif
    !$omp private(i,j,k,advc,wdmp,div) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE) &
    !$omp shared(qflx_hi,DDIV,MOMZ,MOMZ_t,Sw,RVOL_XYW,AREAZJ_XY,VOL_XYW) &
    !$omp shared(dtrk,wdamp_coef,ddmp)
    !$acc kernels async(aq)
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DDIV(k  ,i,j) )
       call CHECK( __LINE__, DDIV(k+1,i,j) )
       call CHECK( __LINE__, MOMZ(k,i,j) )
       call CHECK( __LINE__, MOMZ_t(k,i,j) )
#endif
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( AREAZJ_XY(i,j) * RVOL_XYW(k,i,j) )
       wdmp = - wdamp_coef(k) * MOMZ(k,i,j)
       div = ddmp * VOL_XYW(k,i,j) * ( DDIV(k+1,i,j)-DDIV(k,i,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hwdmp(k,i,j) = wdmp
          hdiv(k,i,j) = div
       end if
#endif
       Sw(k,i,j) = advc + wdmp + div + MOMZ_t(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_sw

  !-----------------------------------------------------------------------------
  !> The right-hand side of the momentum equation (z) without the pressure gradient and the buoyancy, Sw
  !! (2-D; FVM-HEVI, FVM-HEVE, FVM-HIVI);
  !! in a routine with explicit-shape arguments.
  !! The Rayleigh damping is - wdamp_coef MOMZ with the momentum of the stage (issue #4112)
  subroutine ATMOS_DYN_FVM_helper_sw_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, aq, dtrk, divdmp_coef, Sw, &
       qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, VOL_XYW, wdamp_coef &
#ifdef HIST_TEND
       , lhist, hwdmp, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: Sw(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in)    :: RVOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: AREAZJ_XY(IA,JA)
    real(RP), intent(in)    :: VOL_XYW(KA,IA,JA)
    real(RP), intent(in)    :: wdamp_coef(KA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hwdmp(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, j
    real(RP) :: advc, wdmp, div
    real(RP) :: ddmp
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(Sw) .and. acc_is_present(qflx_hi) .and. acc_is_present(DDIV) .and. &
                               acc_is_present(MOMZ) .and. acc_is_present(MOMZ_t) .and. acc_is_present(RVOL_XYW) .and. &
                               acc_is_present(AREAZJ_XY) .and. acc_is_present(VOL_XYW) .and. acc_is_present(wdamp_coef) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hwdmp) .or. .not. acc_is_present(hdiv)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hwdmp, hdiv) &
#endif
    !$acc copy(Sw) &
    !$acc copyin(qflx_hi, DDIV, MOMZ, MOMZ_t, RVOL_XYW, AREAZJ_XY, VOL_XYW, wdamp_coef)

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ &
#ifdef HIST_TEND
    !$omp shared(lhist,hwdmp,hdiv) &
#endif
    !$omp private(j,k,advc,wdmp,div) &
    !$omp shared(JJS,JJE,IS,KS,KE) &
    !$omp shared(qflx_hi,DDIV,MOMZ,MOMZ_t,Sw,RVOL_XYW,AREAZJ_XY,VOL_XYW) &
    !$omp shared(dtrk,wdamp_coef,ddmp)
    !$acc kernels async(aq)
    do j = JJS, JJE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, DDIV(k  ,IS,j) )
       call CHECK( __LINE__, DDIV(k+1,IS,j) )
       call CHECK( __LINE__, MOMZ(k,IS,j) )
       call CHECK( __LINE__, MOMZ_t(k,IS,j) )
#endif
       advc = - ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) &
                + qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) * ( AREAZJ_XY(IS,j) * RVOL_XYW(k,IS,j) )
       wdmp = - wdamp_coef(k) * MOMZ(k,IS,j)
       div = ddmp * VOL_XYW(k,IS,j) * ( DDIV(k+1,IS,j)-DDIV(k,IS,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hwdmp(k,IS,j) = wdmp
          hdiv(k,IS,j) = div
       end if
#endif
       Sw(k,IS,j) = advc + wdmp + div + MOMZ_t(k,IS,j)
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_sw_2d

  !-----------------------------------------------------------------------------
  !> The update of MOMX (3-D; FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_momx( KA, KS, KE, IA, JA, IIS, iee, JJS, JJE, aq, dtrk, divdmp_coef, &
       MOMX_RK, DPRES, MOMY, DDIV, MOMX0, MOMX_t, VELX, VELY, VOL_UYZ, qflx_hi, RCDZ, RFDX, CDZ, CDY, MAPF, &
       GSQRT, J13G, COEF_CF_U, RMAPF, F2H_UYZ &
#ifdef HIST_TEND
       , lhist, hpg, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_UY, I_UYW, I_XY_MAX, I_XYZ_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, iee, JJS, JJE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: MOMX_RK(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMX0(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: VOL_UYZ(KA,IA,JA)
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
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, pg, cf, ybar, vbar, div
    real(RP) :: ddmp
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(MOMX_RK) .and. acc_is_present(DPRES) .and. acc_is_present(MOMY) .and. &
                               acc_is_present(DDIV) .and. acc_is_present(MOMX0) .and. acc_is_present(MOMX_t) .and. &
                               acc_is_present(VELX) .and. acc_is_present(VELY) .and. acc_is_present(VOL_UYZ) .and. &
                               acc_is_present(qflx_hi) .and. acc_is_present(RCDZ) .and. acc_is_present(RFDX) .and. &
                               acc_is_present(CDZ) .and. acc_is_present(CDY) .and. acc_is_present(MAPF) .and. &
                               acc_is_present(GSQRT) .and. acc_is_present(J13G) .and. acc_is_present(COEF_CF_U) .and. &
                               acc_is_present(RMAPF) .and. acc_is_present(F2H_UYZ) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hpg) .or. .not. acc_is_present(hcf) .or. .not. acc_is_present(hdiv)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hpg, hcf, hdiv) &
#endif
    !$acc copy(MOMX_RK) &
    !$acc copyin(DPRES, MOMY, DDIV, MOMX0, MOMX_t, VELX, VELY, VOL_UYZ, qflx_hi, RCDZ, RFDX, CDZ, CDY, &
    !$acc        MAPF, GSQRT, J13G, COEF_CF_U, RMAPF, F2H_UYZ)

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hcf,hdiv) &
#endif
    !$omp private(i,j,k,advc,pg,cf,ybar,vbar,div,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,IIS,iee,KS,KE) &
    !$omp shared(MOMX_RK,DPRES,MOMY,DDIV,MOMX0,MOMX_t,VELX,VELY,VOL_UYZ) &
    !$omp shared(qflx_hi,RCDZ,RFDX,CDZ,CDY) &
    !$omp shared(MAPF,GSQRT,J13G,I_UY,I_UYW) &
    !$omp shared(dtrk,COEF_CF_U,RMAPF,ddmp) &
    !$omp shared(F2H_UYZ)
    !$acc kernels async(aq)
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
       call CHECK( __LINE__, DDIV(k,i+1,j) )
       call CHECK( __LINE__, DDIV(k,i  ,j) )
       call CHECK( __LINE__, MOMX0(k,i,j) )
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
       div = ddmp * VOL_UYZ(k,i,j) * ( DDIV(k,i+1,j)-DDIV(k,i,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
          hcf(k,i,j) = cf
          hdiv(k,i,j) = div
       end if
#endif
       MOMX_RK(k,i,j) = MOMX0(k,i,j) &
            + dtrk * ( advc - pg + cf + div + MOMX_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_momx

  !-----------------------------------------------------------------------------
  !> The update of MOMX (2-D; FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_momx_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, aq, dtrk, MOMX_RK, MOMY, MOMX0, &
       MOMX_t, VELX, VELY, AREAX_UYZ, RVOL_UYZ, qflx_hi, CDY, RMAPF, COEF_CF_U &
#ifdef HIST_TEND
       , lhist, hcf &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_UY, I_XY_MAX, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk
    real(RP), intent(inout) :: MOMX_RK(KA,IA,JA)
    real(RP), intent(in)    :: MOMY(KA,IA,JA)
    real(RP), intent(in)    :: MOMX0(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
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
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(MOMX_RK) .and. acc_is_present(MOMY) .and. acc_is_present(MOMX0) .and. &
                               acc_is_present(MOMX_t) .and. acc_is_present(VELX) .and. acc_is_present(VELY) .and. &
                               acc_is_present(AREAX_UYZ) .and. acc_is_present(RVOL_UYZ) .and. acc_is_present(qflx_hi) .and. &
                               acc_is_present(CDY) .and. acc_is_present(RMAPF) .and. acc_is_present(COEF_CF_U) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hcf)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hcf) &
#endif
    !$acc copy(MOMX_RK) &
    !$acc copyin(MOMY, MOMX0, MOMX_t, VELX, VELY, AREAX_UYZ, RVOL_UYZ, qflx_hi, CDY, RMAPF, COEF_CF_U)

    !$omp parallel do default(none) OMP_SCHEDULE_ &
#ifdef HIST_TEND
    !$omp shared(lhist,hcf) &
#endif
    !$omp private(j,k,advc,cf,ybar,tmp) &
    !$omp shared(JJS,JJE,IS,KS,KE,I_UY) &
    !$omp shared(MOMX_RK,MOMY,MOMX0,MOMX_t,VELX,VELY,AREAX_UYZ,RVOL_UYZ) &
    !$omp shared(qflx_hi,CDY,RMAPF,dtrk,COEF_CF_U)
    !$acc kernels async(aq)
    do j = JJS, JJE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, MOMY(k,IS,j  ) )
       call CHECK( __LINE__, MOMY(k,IS,j-1) )
       call CHECK( __LINE__, VELY(k,IS,j  ) )
       call CHECK( __LINE__, VELY(k,IS,j-1) )
       call CHECK( __LINE__, VELX(k,IS,j) )
       call CHECK( __LINE__, MOMX0(k,IS,j) )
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
       MOMX_RK(k,IS,j) = MOMX0(k,IS,j) + dtrk * ( advc + cf + MOMX_t(k,IS,j) )
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_momx_2d

  !-----------------------------------------------------------------------------
  !> The update of MOMY (3-D; FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_momy( KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH, aq, dtrk, divdmp_coef, &
       MOMY_RK, DPRES, MOMX, DDIV, MOMY0, MOMY_t, VELX, VELY, VOL_XVZ, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, &
       GSQRT, J23G, COEF_CF_V, RMAPF, F2H_XVZ &
#ifdef HIST_TEND
       , lhist, hpg, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_XV, I_XVW, I_XY_MAX, I_XYZ_MAX, XDIR, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA, IIS, IIE, JJS, JJE, JEH
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: MOMY_RK(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMY0(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VELY(KA,IA,JA)
    real(RP), intent(in)    :: VOL_XVZ(KA,IA,JA)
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
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, pg, cf, xbar, ubar, div
    real(RP) :: ddmp
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(MOMY_RK) .and. acc_is_present(DPRES) .and. acc_is_present(MOMX) .and. &
                               acc_is_present(DDIV) .and. acc_is_present(MOMY0) .and. acc_is_present(MOMY_t) .and. &
                               acc_is_present(VELX) .and. acc_is_present(VELY) .and. acc_is_present(VOL_XVZ) .and. &
                               acc_is_present(qflx_hi) .and. acc_is_present(RCDZ) .and. acc_is_present(RFDY) .and. &
                               acc_is_present(CDZ) .and. acc_is_present(CDX) .and. acc_is_present(MAPF) .and. &
                               acc_is_present(GSQRT) .and. acc_is_present(J23G) .and. acc_is_present(COEF_CF_V) .and. &
                               acc_is_present(RMAPF) .and. acc_is_present(F2H_XVZ) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hpg) .or. .not. acc_is_present(hcf) .or. .not. acc_is_present(hdiv)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hpg, hcf, hdiv) &
#endif
    !$acc copy(MOMY_RK) &
    !$acc copyin(DPRES, MOMX, DDIV, MOMY0, MOMY_t, VELX, VELY, VOL_XVZ, qflx_hi, RCDZ, RFDY, CDZ, CDX, &
    !$acc        MAPF, GSQRT, J23G, COEF_CF_V, RMAPF, F2H_XVZ)

    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hcf,hdiv) &
#endif
    !$omp private(i,j,k,advc,pg,cf,xbar,ubar,div,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,JEH,IIS,IIE,KS,KE) &
    !$omp shared(MOMY_RK,DPRES,MOMX,DDIV,MOMY0,MOMY_t,VELX,VELY,VOL_XVZ) &
    !$omp shared(qflx_hi,RCDZ,RFDY,CDZ,CDX) &
    !$omp shared(MAPF,GSQRT,J23G) &
    !$omp shared(dtrk,COEF_CF_V,RMAPF,ddmp) &
    !$omp shared(F2H_XVZ)
    !$acc kernels async(aq)
    do j = JJS, min(JJE,JEH)
    do i = IIS, IIE
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
       call CHECK( __LINE__, DPRES(k,i,j  ) )
       call CHECK( __LINE__, DPRES(k,i,j+1) )
       call CHECK( __LINE__, MOMX(k,i  ,j  ) )
       call CHECK( __LINE__, MOMX(k,i  ,j+1) )
       call CHECK( __LINE__, MOMX(k,i-1,j  ) )
       call CHECK( __LINE__, MOMX(k,i-1,j+1) )
       call CHECK( __LINE__, VELX(k,i  ,j  ) )
       call CHECK( __LINE__, VELX(k,i  ,j+1) )
       call CHECK( __LINE__, VELX(k,i-1,j  ) )
       call CHECK( __LINE__, VELX(k,i-1,j+1) )
       call CHECK( __LINE__, VELY(k,i,j) )
       call CHECK( __LINE__, DDIV(k,i,j+1) )
       call CHECK( __LINE__, DDIV(k,i,j  ) )
       call CHECK( __LINE__, MOMY_t(k,i,j) )
       call CHECK( __LINE__, MOMY0(k,i,j) )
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
       xbar = ( MOMX(k,i  ,j  ) + MOMX(k,i-1,j  ) &
              + MOMX(k,i  ,j+1) + MOMX(k,i-1,j+1) ) * 0.25_RP
       ubar = ( VELX(k,i,j) + VELX(k,i-1,j) + VELX(k,i,j+1) + VELX(k,i-1,j+1) ) * 0.25_RP
       cf = - xbar * CDX(i) * RMAPF(i,j,1,I_XV) * ( MAPF(i,j,2,I_XV) * RFDY(j) ) &
            * ( COEF_CF_V(1,i,j) &
              + COEF_CF_V(2,i,j) * ( VELY(k,i,j) * COEF_CF_V(3,i,j) - ubar * COEF_CF_V(4,i,j) ) ) ! metric term
       advc = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) &
                + qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) &
                + qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * ( MAPF(i,j,2,I_XV) * RFDY(j) )
       div = ddmp * VOL_XVZ(k,i,j) * ( DDIV(k,i,j+1)-DDIV(k,i,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,i,j) = - pg
          hcf(k,i,j) = cf
          hdiv(k,i,j) = div
       end if
#endif
       MOMY_RK(k,i,j) = MOMY0(k,i,j) &
                      + dtrk * ( advc - pg + cf + div + MOMY_t(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_momy

  !-----------------------------------------------------------------------------
  !> The update of MOMY (2-D; FVM-HEVI, FVM-HEVE);
  !! in a routine with explicit-shape arguments
  subroutine ATMOS_DYN_FVM_helper_momy_2d( KA, KS, KE, IA, IS, JA, JJS, JJE, JEH, aq, dtrk, divdmp_coef, &
       MOMY_RK, DPRES, MOMX, DDIV, MOMY0, MOMY_t, VELX, VOL_XVZ, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, GSQRT, &
       J23G, RMAPF, COEF_CF_V, F2H_XVZ &
#ifdef HIST_TEND
       , lhist, hpg, hcf, hdiv &
#endif
       )
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, I_XV, I_XVW, I_XY_MAX, I_XYZ_MAX, YDIR, ZDIR
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, IS, JA, JJS, JJE, JEH
    integer,  intent(in)    :: aq ! the queue of the kernels (ATMOS_DYN_FVM_helper_ASYNC or _SYNC)
    real(RP), intent(in)    :: dtrk, divdmp_coef
    real(RP), intent(inout) :: MOMY_RK(KA,IA,JA)
    real(RP), intent(in)    :: DPRES(KA,IA,JA)
    real(RP), intent(in)    :: MOMX(KA,IA,JA)
    real(RP), intent(in)    :: DDIV(KA,IA,JA)
    real(RP), intent(in)    :: MOMY0(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: VELX(KA,IA,JA)
    real(RP), intent(in)    :: VOL_XVZ(KA,IA,JA)
    real(RP), intent(in)    :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RFDY(JA-1)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: J23G(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: COEF_CF_V(4,IA,JA)
    real(RP), intent(in)    :: F2H_XVZ(KA,IA,JA)

#ifdef HIST_TEND
    logical,  intent(in)    :: lhist
    real(RP), intent(inout) :: hpg(KA,IA,JA)
    real(RP), intent(inout) :: hcf(KA,IA,JA)
    real(RP), intent(inout) :: hdiv(KA,IA,JA)
#endif

    integer  :: k, i, j
    real(RP) :: advc, pg, cf, xbar, ubar, div
    real(RP) :: ddmp
    real(RP) :: f2h1, f2h2, f2h1m, f2h2m, dpresm, dpresk, dpresp
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .false.
    if ( aq /= ATMOS_DYN_FVM_helper_SYNC ) then
       wait_for_host = .not. ( acc_is_present(MOMY_RK) .and. acc_is_present(DPRES) .and. acc_is_present(MOMX) .and. &
                               acc_is_present(DDIV) .and. acc_is_present(MOMY0) .and. acc_is_present(MOMY_t) .and. &
                               acc_is_present(VELX) .and. acc_is_present(VOL_XVZ) .and. acc_is_present(qflx_hi) .and. &
                               acc_is_present(RCDZ) .and. acc_is_present(RFDY) .and. acc_is_present(CDZ) .and. &
                               acc_is_present(CDX) .and. acc_is_present(MAPF) .and. acc_is_present(GSQRT) .and. &
                               acc_is_present(J23G) .and. acc_is_present(RMAPF) .and. acc_is_present(COEF_CF_V) .and. &
                               acc_is_present(F2H_XVZ) )
#ifdef HIST_TEND
       wait_for_host = wait_for_host .or. .not. acc_is_present(hpg) .or. .not. acc_is_present(hcf) .or. .not. acc_is_present(hdiv)
#endif
    end if
#endif

    !$acc data &
#ifdef HIST_TEND
    !$acc copy(hpg, hcf, hdiv) &
#endif
    !$acc copy(MOMY_RK) &
    !$acc copyin(DPRES, MOMX, DDIV, MOMY0, MOMY_t, VELX, VOL_XVZ, qflx_hi, RCDZ, RFDY, CDZ, CDX, MAPF, &
    !$acc        GSQRT, J23G, RMAPF, COEF_CF_V, F2H_XVZ)

    i = IS
    ddmp = divdmp_coef / dtrk ! out of the loop: a division at each point is slow on the GPU

    !$omp parallel do default(none) OMP_SCHEDULE_ &
#ifdef HIST_TEND
    !$omp shared(lhist,hpg,hcf,hdiv) &
#endif
    !$omp private(j,k,advc,pg,cf,xbar,ubar,div,f2h1,f2h2,f2h1m,f2h2m,dpresm,dpresk,dpresp) &
    !$omp shared(JJS,JJE,JEH,IS,i,KS,KE) &
    !$omp shared(MOMY_RK,DPRES,MOMX,DDIV,MOMY0,MOMY_t,VELX,VOL_XVZ) &
    !$omp shared(qflx_hi,RCDZ,RFDY,CDZ,CDX) &
    !$omp shared(MAPF,GSQRT,J23G,RMAPF) &
    !$omp shared(dtrk,COEF_CF_V,ddmp) &
    !$omp shared(F2H_XVZ)
    !$acc kernels async(aq)
    do j = JJS, min(JJE,JEH)
    do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
       call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
       call CHECK( __LINE__, DPRES(k,IS,j  ) )
       call CHECK( __LINE__, DPRES(k,IS,j+1) )
       call CHECK( __LINE__, MOMX(k,IS,j  ) )
       call CHECK( __LINE__, MOMX(k,IS,j+1) )
       call CHECK( __LINE__, VELX(k,IS,j  ) )
       call CHECK( __LINE__, VELX(k,IS,j+1) )
       call CHECK( __LINE__, DDIV(k,IS,j+1) )
       call CHECK( __LINE__, DDIV(k,IS,j  ) )
       call CHECK( __LINE__, MOMY_t(k,IS,j) )
       call CHECK( __LINE__, MOMY0(k,IS,j) )
#endif
       advc = - ( qflx_hi(k,IS,j,ZDIR) - qflx_hi(k-1,IS,j  ,ZDIR) &
                + qflx_hi(k,IS,j,YDIR) - qflx_hi(k  ,IS,j-1,YDIR) ) * ( MAPF(IS,j,2,I_XV) * RFDY(j) )
       f2h1  = F2H_XVZ(k,i,j)
       f2h2  = 1.0_RP - f2h1
       f2h1m = F2H_XVZ(k-1,i,j)
       f2h2m = 1.0_RP - f2h1m
       dpresm = 0.5_RP * ( DPRES(k-1,IS,j+1) + DPRES(k-1,IS,j) ) ! [x,y,z->x,v,w]
       dpresk = 0.5_RP * ( DPRES(k  ,IS,j+1) + DPRES(k  ,IS,j) ) ! [x,y,z->x,v,w]
       dpresp = 0.5_RP * ( DPRES(k+1,IS,j+1) + DPRES(k+1,IS,j) ) ! [x,y,z->x,v,w]
       pg = ( ( GSQRT(k,IS,j+1,I_XYZ) * DPRES(k,IS,j+1) & ! [x,y,z]
              - GSQRT(k,IS,j  ,I_XYZ) * DPRES(k,IS,j  ) & ! [x,y,z]
              ) * RFDY(j) &
            + ( J23G(k  ,IS,j,I_XVW) &
              * ( f2h1  * dpresp + f2h2  * dpresk ) & ! [x,v,z->x,v,w]
              - J23G(k-1,IS,j,I_XVW) &
              * ( f2h1m * dpresk + f2h2m * dpresm ) & ! [x,v,z->x,v,w]
              ) * RCDZ(k) ) &
            * MAPF(IS,j,2,I_XV) * ( CDZ(k) * CDX(IS) * RMAPF(IS,j,1,I_XV) )
       xbar = ( MOMX(k,IS,j) + MOMX(k,IS,j+1) ) * 0.5_RP
       ubar = ( VELX(k,IS,j) + VELX(k,IS,j+1) ) * 0.5_RP
       cf = - xbar * CDX(IS) * RMAPF(IS,j,1,I_XV) * ( MAPF(IS,j,2,I_XV) * RFDY(j) ) &
            * ( COEF_CF_V(1,IS,j) &
              + COEF_CF_V(2,IS,j) * ( - ubar * COEF_CF_V(4,IS,j) ) ) ! no d(1/m2)/dx in 2-D
       div = ddmp * VOL_XVZ(k,IS,j) * ( DDIV(k,IS,j+1)-DDIV(k,IS,j) ) ! divergence damping
#ifdef HIST_TEND
       if ( lhist ) then
          hpg(k,IS,j) = - pg
          hcf(k,IS,j) = cf
          hdiv(k,IS,j) = div
       end if
#endif
       MOMY_RK(k,IS,j) = MOMY0(k,IS,j) &
                      + dtrk * ( advc - pg + cf + div + MOMY_t(k,IS,j) )
    enddo
    enddo
    !$acc end kernels

    !$acc wait(aq) if(wait_for_host)
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_helper_momy_2d

end module scale_atmos_dyn_fvm_helper
