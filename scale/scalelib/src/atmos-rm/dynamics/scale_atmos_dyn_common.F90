!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics common
!!
!! @par Description
!!          common subroutines for Atmospheric dynamical process
!!
!! Runtime OpenACC helpers use the default async queue. Callers must wait
!! before host access/transfers or work on another queue. Per-call device
!! temporaries are completed before their data regions are released.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_common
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
  use scale_atmos_dyn_fvm_metric, only: &
     RMAPF, &
     F2H_UYZ, &
     F2H_XVZ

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
  public :: ATMOS_DYN_wdamp_setup
  public :: ATMOS_DYN_fill_halo
  public :: ATMOS_DYN_fill_mass_flux_halo
  public :: ATMOS_DYN_Copy_boundary
  public :: ATMOS_DYN_Copy_boundary_tracer
  public :: ATMOS_DYN_divergence_nv
  public :: ATMOS_DYN_prep_pres_linearization
  public :: ATMOS_DYN_prep_pres_composition
  public :: ATMOS_DYN_store_momflx_nv
  public :: ATMOS_DYN_momflx_widths
  public :: ATMOS_DYN_momflx_to_output
  public :: ATMOS_DYN_accumulate_momflx
  public :: ATMOS_DYN_nstep
  public :: ATMOS_DYN_hist_tend_flux
  public :: ATMOS_DYN_hist_tend_scale
  public :: ATMOS_DYN_hist_tend_put
  public :: ATMOS_DYN_hist_tend_test_request
  public :: ATMOS_DYN_hist_tend_test_get


  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  ! the number of the items of the tendency history of the FVM dynamical cores (HIST_TEND) and their order in the
  ! copy returned by ATMOS_DYN_hist_tend_test_get: DENS, MOMZ, MOMX, MOMY, RHOT _t_advcv (1-5) and _t_advch (6-10),
  ! MOMZ, MOMX, MOMY _t_pg (11-13), MOMZ_t_wdamp (14), MOMZ, MOMX, MOMY _t_ddiv (15-17), MOMX, MOMY _t_cf (18-19)
  integer, public, parameter :: ATMOS_DYN_HIST_TEND_NITEM = 19
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  ! the copy of the items of the next puts for the unit tests (ATMOS_DYN_hist_tend_test_request); never allocated in
  ! the model. Slot 1: the items without suffix, 2: those with the suffix '_se'
  real(RP), private, allocatable :: hist_tend_copy(:,:,:,:,:) ! (KA,IA,JA,ATMOS_DYN_HIST_TEND_NITEM,2)
  integer,  private              :: hist_tend_nput(2) = 0
  !-----------------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_wdamp_setup( &
       wdamp_coef,              &
       wdamp_tau, wdamp_height, &
       FZ                       )
    use scale_const, only: &
       PI  => CONST_PI, &
       EPS => CONST_EPS
    implicit none

    real(RP), intent(out) :: wdamp_coef(KA)
    real(RP), intent(in)  :: wdamp_tau
    real(RP), intent(in)  :: wdamp_height
    real(RP), intent(in)  :: FZ(0:KA)

    real(RP) :: alpha, sw

    integer :: k
    !---------------------------------------------------------------------------

    !$acc data copyout(wdamp_coef) copyin(FZ)

    if ( wdamp_height < 0.0_RP ) then
       !$acc kernels
       wdamp_coef(:) = 0.0_RP
       !$acc end kernels
    elseif( FZ(KE)-wdamp_height < EPS ) then
       !$acc kernels
       wdamp_coef(:) = 0.0_RP
       !$acc end kernels
    else
       alpha = 1.0_RP / wdamp_tau

       !$acc kernels
       do k = KS, KE
          sw = 0.5_RP + sign( 0.5_RP, FZ(k)-wdamp_height )

          wdamp_coef(k) = alpha * sw &
                        * 0.5_RP * ( 1.0_RP - cos( PI * (FZ(k)-wdamp_height) / (FZ(KE)-wdamp_height)) )
       enddo
       !$acc end kernels
       !$acc kernels
       wdamp_coef(   1:KS-1) = wdamp_coef(KS)
       !$acc end kernels
       !$acc kernels
       wdamp_coef(KE+1:KA  ) = wdamp_coef(KE)
       !$acc end kernels

       !$acc update host(wdamp_coef)
       LOG_NEWLINE
       LOG_INFO("ATMOS_DYN_wdamp_setup",*)                          'Setup Rayleigh damping coefficient'
       LOG_INFO_CONT('(1x,A)')                   '|=== Rayleigh Damping Coef ===|'
       LOG_INFO_CONT('(1x,A)')                   '|     k     zh[m]    coef[/s] |'
       do k = KA, KE+1, -1
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZ(k), wdamp_coef(k),' |'
       enddo
       k = KE
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZ(k), wdamp_coef(k),' | KE = TOA'
       do k = KE-1, KS, -1
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZ(k), wdamp_coef(k),' |'
       enddo
       k = KS-1
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZ(k), wdamp_coef(k),' | KS-1 = surface'
       do k = KS-2, 1, -1
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZ(k), wdamp_coef(k),' |'
       enddo
       k = 0
       LOG_INFO_CONT('(1x,A,I5,F10.2,12x,A)')    '| ',k, FZ(k),               ' |'
       LOG_INFO_CONT('(1x,A)')                   '|=============================|'
    endif

    !$acc end data

    return
  end subroutine ATMOS_DYN_wdamp_setup

  !-----------------------------------------------------------------------------
  !> fill the halo of the horizontal mass flux outside the domain boundary
  !!
  !! The horizontal mass flux is not calculated in the halo outside the lateral boundary faces
  !! (x: IS-1 and IE, y: JS-1 and JE) of a non-periodic domain, while flux-corrected
  !! temperature and tracer advection refer to it through the low-order flux. Extend the flux at the boundary faces
  !! with zero gradient, and copy the nearest inner value in the tangential direction.
  !! The fluxes at the boundary faces are not changed.
  !! For the mass fluxes integrated over the faces [kg/s], the callers (the large step and the FCT of FVM-HEVE) then
  !! scale the copied values by the areas of the faces (ATMOS_DYN_FVM_massflux_scale_halo of
  !! scale_atmos_dyn_fvm_metric_massflux).
  subroutine ATMOS_DYN_fill_mass_flux_halo( &
    mflx, BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: mflx(KA,IA,JA,3)
    logical, intent(in) :: BND_W, BND_E, BND_S, BND_N
    logical, intent(in) :: TwoD

    integer :: k, i, j
    !------------------------------------------------------

    !$acc data copy(mflx)

    !--- x-direction flux
    if ( .not. TwoD ) then
       if ( BND_W ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JA
          do i = 1, IS-2
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,IS-1,j,XDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
       if ( BND_E ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JA
          do i = IE+1, IA
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,IE,j,XDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
       if ( BND_S ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JS-1
          do i = 1, IA
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,i,JS,XDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
       if ( BND_N ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = JE+1, JA
          do i = 1, IA
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,i,JE,XDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
    end if

    !--- y-direction flux
    if ( BND_S ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = 1, JS-2
       do i = 1, IA
       do k = KS, KE
          mflx(k,i,j,YDIR) = mflx(k,i,JS-1,YDIR)
       end do
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          mflx(k,i,j,YDIR) = mflx(k,i,JE,YDIR)
       end do
       end do
       end do
       !$acc end kernels
    end if
    if ( .not. TwoD ) then
       if ( BND_W ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JA
          do i = 1, IS-1
          do k = KS, KE
             mflx(k,i,j,YDIR) = mflx(k,IS,j,YDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
       if ( BND_E ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JA
          do i = IE+1, IA
          do k = KS, KE
             mflx(k,i,j,YDIR) = mflx(k,IE,j,YDIR)
          end do
          end do
          end do
          !$acc end kernels
       end if
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_fill_mass_flux_halo

  !-----------------------------------------------------------------------------

  subroutine ATMOS_DYN_fill_halo( var,             &
      fill_constval, lateral_halo, top_bottom_halo )
   implicit none

   real(RP), intent(inout) :: var(KA,IA,JA)
   real(RP), intent(in) :: fill_constval
   logical, intent(in) :: lateral_halo
   logical, intent(in) :: top_bottom_halo

   integer :: i, j, k
   !----------------------------

   !$acc data copy(var)

   if (lateral_halo) then
      !$acc kernels async
!OCL XFILL
      do j = 1, JA
      do i = 1, ISB-1
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      do i = IEB+1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
      !$acc end kernels
      !$acc kernels async
!OCL XFILL
      do j = 1, JSB-1
      do i = 1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
      !$acc end kernels
      !$acc kernels async
!OCL XFILL
      do j = JEB+1, JA
      do i = 1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
      !$acc end kernels
   end if

   if (top_bottom_halo) then
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
         var(   1:KS-1,i,j) = fill_constval
         var(KE+1:KA  ,i,j) = fill_constval
      enddo
      enddo
      !$acc end kernels
   end if

   !$acc end data

   return
  end subroutine ATMOS_DYN_fill_halo

  subroutine ATMOS_DYN_Copy_boundary( &
       DENS,  MOMZ,  MOMX,  MOMY,  RHOT,  PROG, &
       DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, PROG0, &
       BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: DENS (KA,IA,JA)
    real(RP), intent(inout) :: MOMZ (KA,IA,JA)
    real(RP), intent(inout) :: MOMX (KA,IA,JA)
    real(RP), intent(inout) :: MOMY (KA,IA,JA)
    real(RP), intent(inout) :: RHOT (KA,IA,JA)
    real(RP), intent(inout) :: PROG (KA,IA,JA,VA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ0(KA,IA,JA)
    real(RP), intent(in)    :: MOMX0(KA,IA,JA)
    real(RP), intent(in)    :: MOMY0(KA,IA,JA)
    real(RP), intent(in)    :: RHOT0(KA,IA,JA)
    real(RP), intent(in)    :: PROG0(KA,IA,JA,VA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: k, i, j, iv

    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, PROG) &
    !$acc      copyin(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, PROG0)

    if ( BND_W .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,IS,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          !$acc loop seq
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,IE,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          !$acc loop seq
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp parallel do private(j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
!OCL XFILL
       do j = 1, JA
       do k = KS, KE
          MOMX(k,IE,j) = MOMX0(k,IE,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_S ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JS,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          !$acc loop seq
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,JE,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
       !$acc kernels async
!OCL XFILL
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          !$acc loop seq
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp parallel do private(i,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
!OCL XFILL
       do i = 1, IA
       do k = KS, KE
          MOMY(k,i,JE) = MOMY0(k,i,JE)
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_Copy_boundary

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Copy_boundary_tracer( &
       QTRC, QTRC0, &
       BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: QTRC (KA,IA,JA)
    real(RP), intent(in)    :: QTRC0(KA,IA,JA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: k, i, j

    !$acc data copy(QTRC) copyin(QTRC0)

    if ( BND_W .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IS,KS,KE,QTRC,QTRC0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IE,IA,KS,KE,QTRC,QTRC0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_S ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JS,IA,KS,KE,QTRC,QTRC0)
       !$acc kernels async
!OCL XFILL
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,JE,IA,KS,KE,QTRC,QTRC0)
       !$acc kernels async
!OCL XFILL
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_Copy_boundary_tracer

  !-----------------------------------------------------------------------------
  !> 3D divergence of the momenta in the new variables of the large step (the FVM dynamical cores): from Z, X and Y
  !! [kg/s], DDIV = ( mflx_z(k) - mflx_z(k-1) + X(i) - X(i-1) + Y(j) - Y(j-1) ) / VOL_XYZ [kg/m3/s], where mflx_z is
  !! Z plus the parts of J13G and J23G from X and Y as in the short steps of FVM-HEVI and FVM-HEVE (C13A_UYW, ...,
  !! C23B_XVW; 0 at KS-1 and KE): the physical divergence of the momenta, the fluxes of the continuity equation
  !! without numerical diffusion. On j = JS to JE+1, i = IS to IE+1 (i = IS in 2-D), k = KS-1 to KE+1, 0 at KS-1 and
  !! KE+1. The metric is that of scale_atmos_dyn_fvm_metric_massflux and scale_atmos_dyn_fvm_metric (RMAPF), set up
  !! with the grid of the call. The kernels are complete when the routine returns
  subroutine ATMOS_DYN_divergence_nv( &
       DDIV,             &
       MOMZ, MOMX, MOMY, &
       TwoD              )
    use scale_atmos_dyn_fvm_metric, only: &
       RMAPF
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XYZ, &
       C13A_UYW, &
       C13B_UYW, &
       C23A_XVW, &
       C23B_XVW, &
       CDX => MF_CDX, &
       CDY => MF_CDY
    implicit none
    real(RP), intent(out) :: DDIV(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA) !< Z
    real(RP), intent(in)  :: MOMX(KA,IA,JA) !< X
    real(RP), intent(in)  :: MOMY(KA,IA,JA) !< Y
    logical,  intent(in)  :: TwoD

    real(RP) :: mflx_z(KA,IA,JA) ! vertical mass flux at (x,y,w) [kg/s]

    integer :: k, i, j
    !---------------------------------------------------------------------------

    call PROF_rapstart("DYN_divercence", 2)

    !$acc data copyout(DDIV) copyin(MOMZ, MOMX, MOMY) create(mflx_z)

    if ( TwoD ) then

       ! at (x, y, w)
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS, JE+1
       do k = KS-1, KE
          if ( k == KS-1 .or. k == KE ) then
             mflx_z(k,IS,j) = 0.0_RP
          else
             mflx_z(k,IS,j) = CDX(IS) * CDY(j) &
                            * ( C23A_XVW(k,IS,j  ) * MOMY(k+1,IS,j  ) + C23B_XVW(k,IS,j  ) * MOMY(k,IS,j  ) &
                              + C23A_XVW(k,IS,j-1) * MOMY(k+1,IS,j-1) + C23B_XVW(k,IS,j-1) * MOMY(k,IS,j-1) ) &
                            * RMAPF(IS,j,1,I_XY) & ! [{x,v,z->x,y,w}]
                            + MOMZ(k,IS,j)
          end if
       enddo
       enddo
       !$acc end kernels

       ! at (x, y, z)
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS, JE+1
       do k = KS-1, KE+1
          if ( k == KS-1 .or. k == KE+1 ) then
             DDIV(k,IS,j) = 0.0_RP
          else
             DDIV(k,IS,j) = ( ( mflx_z(k,IS,j) - mflx_z(k-1,IS,j) ) &
                            + ( MOMY(k,IS,j) - MOMY(k,IS,j-1) ) ) &
                          * RVOL_XYZ(k,IS,j)
          end if
       enddo
       enddo
       !$acc end kernels

    else

       ! at (x, y, w)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE+1
       do i = IS, IE+1
       do k = KS-1, KE
          if ( k == KS-1 .or. k == KE ) then
             mflx_z(k,i,j) = 0.0_RP
          else
             mflx_z(k,i,j) = CDX(i) * CDY(j) &
                           * ( ( C13A_UYW(k,i  ,j) * MOMX(k+1,i  ,j) + C13B_UYW(k,i  ,j) * MOMX(k,i  ,j) &
                               + C13A_UYW(k,i-1,j) * MOMX(k+1,i-1,j) + C13B_UYW(k,i-1,j) * MOMX(k,i-1,j) ) &
                             * RMAPF(i,j,2,I_XY) & ! [{u,y,z->x,y,w}]
                             + ( C23A_XVW(k,i,j  ) * MOMY(k+1,i,j  ) + C23B_XVW(k,i,j  ) * MOMY(k,i,j  ) &
                               + C23A_XVW(k,i,j-1) * MOMY(k+1,i,j-1) + C23B_XVW(k,i,j-1) * MOMY(k,i,j-1) ) &
                             * RMAPF(i,j,1,I_XY) ) & ! [{x,v,z->x,y,w}]
                           + MOMZ(k,i,j)
          end if
       enddo
       enddo
       enddo
       !$acc end kernels

       ! at (x, y, z)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE+1
       do i = IS, IE+1
       do k = KS-1, KE+1
          if ( k == KS-1 .or. k == KE+1 ) then
             DDIV(k,i,j) = 0.0_RP
          else
             DDIV(k,i,j) = ( ( mflx_z(k,i,j) - mflx_z(k-1,i,j) ) &
                           + ( MOMX(k,i,j) - MOMX(k,i-1,j) ) &
                           + ( MOMY(k,i,j) - MOMY(k,i,j-1) ) ) &
                         * RVOL_XYZ(k,i,j)
          end if
       enddo
       enddo
       enddo
       !$acc end kernels

    end if

    !$acc wait
    !$acc end data

    call PROF_rapend  ("DYN_divercence", 2)

    return
  end subroutine ATMOS_DYN_divergence_nv


   !------------------------------------------------------------------------
   ! prepare thermodynamical data
   !   specific heat
   !   pressure data ( linearization )
   !
   ! pres = P0 * ( R * rhot / P0 )**(CP/CV)
   ! d pres / d rhot ~ CP*R/CV * ( R * rhot / P0 )**(R/CV)
   !                 = CP*R/CV * ( pres / P0 )**(R/CP)
   !                 = CP*R/CV * temp / pott
   !                 = CP/CV * pres / rhot
   ! pres ~ P0 * ( R * rhot0 / P0 ) ** (CP/CV) + CV*R/CP * ( pres / P0 )**(R/CP) * rhot'
   !------------------------------------------------------------------------

  !> DPRES: the pressure deviation from REF_pres (also at KS-1 and KE+1); NV_RT2P: the factor of Theta = VOL RHOT
  !! to the pressure, CP/CV PRES / RHOT / VOL [Pa/(K kg)]; NV_REF_rhot: the reference of Theta, VOL RHOT [K kg]
  !! (KS to KE). VOL and RVOL: the volumes of the cells and their reciprocals (1 for the present form)
  subroutine ATMOS_DYN_prep_pres_linearization( &
   DPRES, NV_RT2P, NV_REF_rhot,                      & ! (out)
   RHOT, QTRC, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS, & ! (in)
   VOL, RVOL                                         ) ! (in)
   use scale_const, only: &
      P0     => CONST_PRE00, &
      Rdry   => CONST_Rdry,  &
      CVdry  => CONST_CVdry, &
      CPdry  => CONST_CPdry    
   implicit none

   real(RP), intent(out) :: DPRES(KA,IA,JA)
   real(RP), intent(out) :: NV_RT2P(KA,IA,JA)
   real(RP), intent(out) :: NV_REF_rhot(KA,IA,JA)
   real(RP), intent(in) :: RHOT(KA,IA,JA)
   real(RP), intent(in) :: QTRC(KA,IA,JA,QA)
   real(RP), intent(in) :: REF_pres(KA,IA,JA)
   real(RP), intent(in) :: AQ_R(QA)
   real(RP), intent(in) :: AQ_CV(QA)
   real(RP), intent(in) :: AQ_CP(QA)
   real(RP), intent(in) :: AQ_MASS(QA)
   real(RP), intent(in) :: VOL (KA,IA,JA)
   real(RP), intent(in) :: RVOL(KA,IA,JA)

   integer :: i, j, k
   integer :: iq    
#ifdef _OPENACC
   integer :: kk, kb
#endif
   real(RP) :: QDRY (KA) ! dry air
   real(RP) :: Rtot (KA) ! total R
   real(RP) :: CVtot(KA) ! total CV
   real(RP) :: CPtot(KA) ! total CP
   real(RP) :: PRES      ! pressure

#ifdef DRY
   real(RP) :: CPovCV
#endif

   !--------------------------------------

#ifdef DRY
   CPovCV = CPdry / CVdry
#endif

!OCL XFILL
   !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
   !$omp shared(JA,IA,KS,KE) &
   !$omp shared(P0,Rdry,RHOT,AQ_R,AQ_CV,AQ_CP,QTRC,AQ_MASS,NV_REF_rhot,REF_pres,CPdry,CVdry,QA,NV_RT2P,DPRES) &
   !$omp shared(VOL,RVOL) &
#ifdef DRY
   !$omp shared(CPovCV) &
#endif
   !$omp private(i,j,k,iq) &
#ifdef _OPENACC
   !$omp private(kk,kb) &
#endif
   !$omp private(PRES,Rtot,CVtot,CPtot,QDRY)
   !$acc kernels copyout(DPRES, NV_RT2P, NV_REF_rhot) copyin(RHOT, QTRC, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS, VOL, RVOL) async
   do j = 1, JA
   !$acc loop private(Rtot, CVtot, CPtot, QDRY)
   do i = 1, IA
      do k = KS, KE
         Rtot (k) = 0.0_RP
         CVtot(k) = 0.0_RP
         CPtot(k) = 0.0_RP
         QDRY (k) = 1.0_RP
      end do
      !$acc loop seq
      do iq = 1, QA
         do k = KS, KE
            Rtot (k) = Rtot (k) + AQ_R (iq) * QTRC(k,i,j,iq)
            CVtot(k) = CVtot(k) + AQ_CV(iq) * QTRC(k,i,j,iq)
            CPtot(k) = CPtot(k) + AQ_CP(iq) * QTRC(k,i,j,iq)
            QDRY (k) = QDRY (k) - QTRC(k,i,j,iq) * AQ_MASS(iq)
         enddo
      end do
      do k = KS, KE
         Rtot (k) = Rtot (k) + Rdry  * QDRY(k)
         CVtot(k) = CVtot(k) + CVdry * QDRY(k)
         CPtot(k) = CPtot(k) + CPdry * QDRY(k)
      end do
#ifdef _OPENACC
      ! DPRES at KS-1 and KE+1 are selected with merge() in the loop for the inner levels,
      ! instead of being set after it from DPRES(KS+1) and DPRES(KE-1) of the other threads.
      ! kb is KS+1 at KS-1, KE-1 at KE+1, and k at the inner levels.
      do k = KS-1, KE+1
        kk = min( max( k, KS ), KE )
        kb = 2 * kk - k
        PRES = P0 * ( Rtot(kb) * RHOT(kb,i,j) / P0 )**( CPtot(kb) / CVtot(kb) )
        DPRES(k,i,j) = merge( PRES - REF_pres(kb,i,j), &
                              ( PRES - REF_pres(kb,i,j) ) + ( REF_pres(kb,i,j) - REF_pres(k,i,j) ), &
                              KS <= k .and. k <= KE )
        if ( KS <= k .and. k <= KE ) then
          NV_RT2P(k,i,j) = ( CPtot(k) / CVtot(k) * PRES / RHOT(k,i,j) ) * RVOL(k,i,j)
          NV_REF_rhot(k,i,j) = VOL(k,i,j) * RHOT(k,i,j)
        end if
      end do
#else
      do k = KS, KE
        PRES = P0 * ( Rtot(k) * RHOT(k,i,j) / P0 )**( CPtot(k) / CVtot(k) )
        NV_RT2P(k,i,j) = ( CPtot(k) / CVtot(k) * PRES / RHOT(k,i,j) ) * RVOL(k,i,j)
        DPRES(k,i,j) = PRES - REF_pres(k,i,j)
        NV_REF_rhot(k,i,j) = VOL(k,i,j) * RHOT(k,i,j)
      end do
      DPRES(KS-1,i,j) = DPRES(KS+1,i,j) + ( REF_pres(KS+1,i,j) - REF_pres(KS-1,i,j) )
      DPRES(KE+1,i,j) = DPRES(KE-1,i,j) + ( REF_pres(KE-1,i,j) - REF_pres(KE+1,i,j) )
#endif
   end do
   end do
   !$acc end kernels

   return
 end subroutine ATMOS_DYN_prep_pres_linearization

  !-----------------------------------------------------------------------------
  !> The tendency of rho*theta equivalent to the change of the pressure by the tendencies of the tracers (issue #4111)
  !!
  !! The short steps see the pressure linearized at the time level n with the tracers of the time level n, while the
  !! tracers receive their tendencies only in the tracer step after the short steps. At fixed rho*theta the
  !! pressure p = P0 ( Rtot rhot / P0 )**( CPtot / CVtot ) changes by the composition change; RHOT_tc is the tendency
  !! of rhot that changes the pressure as much:
  !!   RHOT_tc = ( rhot / kappa ) sum_i dq_i/dt [ kappa R'_i / Rtot + ln( Rtot rhot / P0 ) ( CP'_i - kappa CV'_i ) / CVtot ]
  !! with kappa = CPtot / CVtot, R'_i = AQ_R(i) - Rdry AQ_MASS(i) (CP'_i and CV'_i the same), and
  !! dq_i/dt = ( RHOQ_t_i - q_i ( DENS_tp + DENS_tqd ) ) / DENS. The tracers without mass give zero.
  !! RHOT_tc is set on all the points: the value on the inner cells, zero elsewhere. [K kg/m3/s]
  subroutine ATMOS_DYN_prep_pres_composition( &
   RHOT_tc,                            & ! (out)
   RHOT, QTRC, DENS, DENS_tp, DENS_tqd, & ! (in)
   RHOQ_t, AQ_R, AQ_CV, AQ_CP, AQ_MASS  ) ! (in)
   use scale_const, only: &
      P0     => CONST_PRE00, &
      Rdry   => CONST_Rdry,  &
      CVdry  => CONST_CVdry, &
      CPdry  => CONST_CPdry
   implicit none

   real(RP), intent(out) :: RHOT_tc(KA,IA,JA)    !< the tendency of rho*theta equivalent to the composition change
   real(RP), intent(in)  :: RHOT   (KA,IA,JA)    !< rho*theta of the linearization (time level n)
   real(RP), intent(in)  :: QTRC   (KA,IA,JA,QA) !< the tracers of the linearization (time level n)
   real(RP), intent(in)  :: DENS   (KA,IA,JA)    !< the density of the time level n
   real(RP), intent(in)  :: DENS_tp(KA,IA,JA)    !< the tendency of the density by the physics
   real(RP), intent(in)  :: DENS_tqd(KA,IA,JA)   !< the tendency of the density by the nudging of the mass tracers
   real(RP), intent(in)  :: RHOQ_t (KA,IA,JA,QA) !< the tendencies of the tracers applied in the tracer step
   real(RP), intent(in)  :: AQ_R   (QA)
   real(RP), intent(in)  :: AQ_CV  (QA)
   real(RP), intent(in)  :: AQ_CP  (QA)
   real(RP), intent(in)  :: AQ_MASS(QA)

#ifndef DRY
   real(RP) :: QDRY (KA) ! dry air
   real(RP) :: Rtot (KA) ! total R
   real(RP) :: CVtot(KA) ! total CV
   real(RP) :: CPtot(KA) ! total CP
   real(RP) :: KAPPA(KA) ! CPtot / CVtot
   real(RP) :: FR   (KA) ! the factor of R'_i
   real(RP) :: FL   (KA) ! the factor of CP'_i - kappa CV'_i
   real(RP) :: SUMQ (KA) ! the sum over the tracers
   real(RP) :: qdot

   integer :: iq
#endif
   integer :: i, j, k
   !--------------------------------------

#ifdef DRY
!OCL XFILL
   !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
   !$omp shared(JA,IA,KA,RHOT_tc)
   !$acc kernels copyout(RHOT_tc) async
   do j = 1, JA
   do i = 1, IA
   do k = 1, KA
      RHOT_tc(k,i,j) = 0.0_RP
   end do
   end do
   end do
   !$acc end kernels
#else
   !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
   !$omp shared(JA,IA,KA,JS,JE,IS,IE,KS,KE,QA) &
   !$omp shared(P0,Rdry,CVdry,CPdry,RHOT_tc,RHOT,QTRC,DENS,DENS_tp,DENS_tqd,RHOQ_t,AQ_R,AQ_CV,AQ_CP,AQ_MASS) &
   !$omp private(i,j,k,iq,qdot,QDRY,Rtot,CVtot,CPtot,KAPPA,FR,FL,SUMQ)
   !$acc kernels copyout(RHOT_tc) copyin(RHOT, QTRC, DENS, DENS_tp, DENS_tqd, RHOQ_t, AQ_R, AQ_CV, AQ_CP, AQ_MASS) async
   do j = 1, JA
   !$acc loop private(QDRY, Rtot, CVtot, CPtot, KAPPA, FR, FL, SUMQ)
   do i = 1, IA
      if ( JS <= j .and. j <= JE .and. IS <= i .and. i <= IE ) then
         do k = KS, KE
            Rtot (k) = 0.0_RP
            CVtot(k) = 0.0_RP
            CPtot(k) = 0.0_RP
            QDRY (k) = 1.0_RP
            SUMQ (k) = 0.0_RP
         end do
         ! the same sums as ATMOS_DYN_prep_pres_linearization
         !$acc loop seq
         do iq = 1, QA
            do k = KS, KE
               Rtot (k) = Rtot (k) + AQ_R (iq) * QTRC(k,i,j,iq)
               CVtot(k) = CVtot(k) + AQ_CV(iq) * QTRC(k,i,j,iq)
               CPtot(k) = CPtot(k) + AQ_CP(iq) * QTRC(k,i,j,iq)
               QDRY (k) = QDRY (k) - QTRC(k,i,j,iq) * AQ_MASS(iq)
            enddo
         end do
         do k = KS, KE
            Rtot (k) = Rtot (k) + Rdry  * QDRY(k)
            CVtot(k) = CVtot(k) + CVdry * QDRY(k)
            CPtot(k) = CPtot(k) + CPdry * QDRY(k)
            ! d ln(p) / d q_i at fixed rho*theta: kappa R'_i / Rtot + ln( Rtot rhot / P0 ) ( CP'_i - kappa CV'_i ) / CVtot
            KAPPA(k) = CPtot(k) / CVtot(k)
            FR   (k) = KAPPA(k) / Rtot(k)
            FL   (k) = log( Rtot(k) * RHOT(k,i,j) / P0 ) / CVtot(k)
         end do
         !$acc loop seq
         do iq = 1, QA
            do k = KS, KE
               qdot = ( RHOQ_t(k,i,j,iq) - QTRC(k,i,j,iq) * ( DENS_tp(k,i,j) + DENS_tqd(k,i,j) ) ) / DENS(k,i,j)
               SUMQ(k) = SUMQ(k) + qdot * ( FR(k) * ( AQ_R(iq) - Rdry * AQ_MASS(iq) ) &
                                          + FL(k) * ( ( AQ_CP(iq) - CPdry * AQ_MASS(iq) ) &
                                                    - KAPPA(k) * ( AQ_CV(iq) - CVdry * AQ_MASS(iq) ) ) )
            end do
         end do
         do k = 1, KS-1
            RHOT_tc(k,i,j) = 0.0_RP
         end do
         do k = KS, KE
            ! d rhot / d ln(p) = rhot / kappa
            RHOT_tc(k,i,j) = RHOT(k,i,j) / KAPPA(k) * SUMQ(k)
         end do
         do k = KE+1, KA
            RHOT_tc(k,i,j) = 0.0_RP
         end do
      else
         do k = 1, KA
            RHOT_tc(k,i,j) = 0.0_RP
         end do
      end if
   end do
   end do
   !$acc end kernels
#endif

   return
 end subroutine ATMOS_DYN_prep_pres_composition

  !-----------------------------------------------------------------------------
  !> Store the momentum flux of a block for the history output (the FVM dynamical cores in the new variables)
  !!
  !! qflx is the flux of the momentum I_MOM (ZDIR: MOMZ, XDIR: MOMX, YDIR: MOMY) integrated over the faces of its
  !! cells [N] (ATMOS_DYN_FVM_fluxMF*, the same index convention); it is stored as it is, in [N]
  !! (ATMOS_DYN_momflx_to_output converts the average to the history):
  !! momflx = coef qflx (add = .false.) or momflx + coef qflx (add = .true.), on the ranges of the fluxes that update
  !! the momentum in the block IIS:IIE, JJS:JJE: z on KS-1 to KEZ, x (not in 2-D) on IIS-1 to IIE, y on JJS-1 to JJE;
  !! the other points are not written. The kernels run on the default queue after the work queued there (the
  !! fluxes) and are complete when the routine returns, so that the caller may overwrite qflx and end the data
  !! regions of qflx and momflx at once
  subroutine ATMOS_DYN_store_momflx_nv( &
       momflx, qflx,                 &
       I_MOM, coef, add,             &
       KEZ, TwoD,                    &
       IIS, IIE, JJS, JJE            )
    implicit none
    real(RP), intent(inout) :: momflx(KA,IA,JA,3) !< momentum flux of the momentum I_MOM (z,x,y) [N]
    real(RP), intent(in)    :: qflx  (KA,IA,JA,3) !< flux integrated over the faces [N]
    integer,  intent(in)    :: I_MOM               !< ZDIR (MOMZ), XDIR (MOMX) or YDIR (MOMY)
    real(RP), intent(in)    :: coef
    logical,  intent(in)    :: add
    integer,  intent(in)    :: KEZ                 !< upper end of the vertical flux
    logical,  intent(in)    :: TwoD
    integer,  intent(in)    :: IIS, IIE, JJS, JJE

    integer  :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copy(momflx) copyin(qflx)

    ! z: the face normal to z
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS-1, KEZ
       if ( add ) then
          momflx(k,i,j,ZDIR) = momflx(k,i,j,ZDIR) + coef * qflx(k,i,j,ZDIR)
       else
          momflx(k,i,j,ZDIR) = coef * qflx(k,i,j,ZDIR)
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    ! x: the face normal to x (not in 2-D)
    if ( .not. TwoD ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JJS, JJE
       do i = IIS-1, IIE
       do k = KS, KE
          if ( add ) then
             momflx(k,i,j,XDIR) = momflx(k,i,j,XDIR) + coef * qflx(k,i,j,XDIR)
          else
             momflx(k,i,j,XDIR) = coef * qflx(k,i,j,XDIR)
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    ! y: the face normal to y
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JJS-1, JJE
    do i = IIS, IIE
    do k = KS, KE
       if ( add ) then
          momflx(k,i,j,YDIR) = momflx(k,i,j,YDIR) + coef * qflx(k,i,j,YDIR)
       else
          momflx(k,i,j,YDIR) = coef * qflx(k,i,j,YDIR)
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait

    !$acc end data

    return
  end subroutine ATMOS_DYN_store_momflx_nv

  !-----------------------------------------------------------------------------
  !> The widths of the faces of the cells of the momentum I_MOM (ZDIR: MOMZ, XDIR: MOMX, YDIR: MOMY) in z, x and y:
  !! the computational area of the face normal to z is ai aj, to x ak aj, to y ak ai, at the index of the flux
  !!
  !!   mom \ dir     z            x            y
  !!   MOMZ       CDX CDY      FDZ CDY      FDZ CDX
  !!   MOMX       DXU CDY      CDZ CDY      CDZ DXU
  !!   MOMY       CDX FDY      CDZ FDY      CDZ CDX
  !!
  !! with DXU = FDX in 3-D and CDX(IS) in 2-D (the cell of MOMX is that of DENS in 2-D); FDZ(KA-1), FDX(IA-1) and
  !! FDY(JA-1) at the last index
  subroutine ATMOS_DYN_momflx_widths( &
       I_MOM, TwoD,                  &
       CDZ, FDZ, CDX, FDX, CDY, FDY, &
       ak, ai, aj                    )
    implicit none
    integer,  intent(in)  :: I_MOM
    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: CDZ(KA), FDZ(KA-1)
    real(RP), intent(in)  :: CDX(IA), FDX(IA-1)
    real(RP), intent(in)  :: CDY(JA), FDY(JA-1)
    real(RP), intent(out) :: ak(KA), ai(IA), aj(JA)
    !---------------------------------------------------------------------------

    if ( I_MOM == ZDIR ) then
       ak(1:KA-1) = FDZ(:)
       ak(KA)     = FDZ(KA-1)
    else
       ak(:) = CDZ(:)
    end if
    if ( I_MOM == XDIR ) then
       if ( TwoD ) then
          ai(:) = CDX(IS)
       else
          ai(1:IA-1) = FDX(:)
          ai(IA)     = FDX(IA-1)
       end if
    else
       ai(:) = CDX(:)
    end if
    if ( I_MOM == YDIR ) then
       aj(1:JA-1) = FDY(:)
       aj(JA)     = FDY(JA-1)
    else
       aj(:) = CDY(:)
    end if

    return
  end subroutine ATMOS_DYN_momflx_widths

  !-----------------------------------------------------------------------------
  !> Convert the momentum flux integrated over the faces [N] (ATMOS_DYN_store_momflx_nv; component I_DIR of the
  !! momentum I_MOM) to the history, the flux per unit physical area of the face (rho u_i u_j): out = momflx / A,
  !! A the physical area of the face, the computational area (ATMOS_DYN_momflx_widths, at the index of the flux)
  !! divided by m1 m2 for z, times GSQRT / m2 for x and GSQRT / m1 for y, the metric at the point of the history
  !! (u, v or w). The flux in the direction of the momentum is defined at the cell center and is put at the index
  !! shifted by +1 (out(k) = momflx(k-1) / A for MOMZ in z). out is written on k = KS-1+ko to KE (z, ko = 1 for MOMZ)
  !! or KS to KE, i = max(IS-1, 1+io) to IE and j = max(JS-1, 1+jo) to JE (io, jo = 1 in the direction of the
  !! momentum), and is zero elsewhere. The kernels are complete when the routine returns
  subroutine ATMOS_DYN_momflx_to_output( &
       out, momflx,                  &
       I_DIR, I_MOM,                 &
       CDZ, FDZ, CDX, FDX, CDY, FDY, &
       GSQRT, MAPF, TwoD             )
    implicit none
    real(RP), intent(out) :: out   (KA,IA,JA)
    real(RP), intent(in)  :: momflx(KA,IA,JA)          !< component I_DIR of the momentum flux of I_MOM [N]
    integer,  intent(in)  :: I_DIR                     !< direction of the flux
    integer,  intent(in)  :: I_MOM                     !< component of the momentum
    real(RP), intent(in)  :: CDZ(KA), FDZ(KA-1)
    real(RP), intent(in)  :: CDX(IA), FDX(IA-1)
    real(RP), intent(in)  :: CDY(JA), FDY(JA-1)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in)  :: MAPF (IA,JA,2,I_XY_MAX)
    logical,  intent(in)  :: TwoD

    real(RP) :: ak(KA), ai(IA), aj(JA)
    integer  :: ko, io, jo ! index offset of the stored flux
    integer  :: ksta, ista, jsta
    integer  :: ixy, ixyz  ! position of the flux
    integer  :: i, j, k
    !---------------------------------------------------------------------------

    ko = 0
    io = 0
    jo = 0
    if ( I_DIR == I_MOM ) then
       select case ( I_DIR )
       case ( ZDIR )
          ko = 1
       case ( XDIR )
          io = 1
       case ( YDIR )
          jo = 1
       end select
    end if

    select case ( I_DIR )
    case ( ZDIR )
       select case ( I_MOM )
       case ( ZDIR )
          ixy = I_XY
       case ( XDIR )
          ixy = I_UY
       case default
          ixy = I_XV
       end select
       ixyz = I_XYZ ! not used
       ksta = KS - 1 + ko
    case ( XDIR )
       select case ( I_MOM )
       case ( ZDIR )
          ixy = I_UY; ixyz = I_UYW
       case ( XDIR )
          ixy = I_XY; ixyz = I_XYZ
       case default
          ixy = I_UV; ixyz = I_UVZ
       end select
       ksta = KS
    case default
       select case ( I_MOM )
       case ( ZDIR )
          ixy = I_XV; ixyz = I_XVW
       case ( XDIR )
          ixy = I_UV; ixyz = I_UVZ
       case default
          ixy = I_XY; ixyz = I_XYZ
       end select
       ksta = KS
    end select

    ista = max( IS-1, 1+io ) ! IS-1 = 0 for TwoD
    jsta = max( JS-1, 1+jo )

    call ATMOS_DYN_momflx_widths( I_MOM, TwoD, CDZ, FDZ, CDX, FDX, CDY, FDY, & ! (in)
                                  ak, ai, aj                                 ) ! (out)

    !$acc data copyout(out) copyin(momflx, GSQRT, MAPF, ak, ai, aj)

    !$omp parallel workshare
    !$acc kernels async
    out(:,:,:) = 0.0_RP
    !$acc end kernels
    !$omp end parallel workshare

    ! the computational area does not change along the direction of the flux: the widths at the point of the history
    select case ( I_DIR )
    case ( ZDIR )
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = jsta, JE
       do i = ista, IE
       do k = ksta, KE
          out(k,i,j) = momflx(k-ko,i,j) / ( ai(i) * aj(j) / ( MAPF(i,j,1,ixy) * MAPF(i,j,2,ixy) ) )
       end do
       end do
       end do
       !$acc end kernels
    case ( XDIR )
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = jsta, JE
       do i = ista, IE
       do k = ksta, KE
          out(k,i,j) = momflx(k,i-io,j) / ( ak(k) * aj(j) * GSQRT(k,i,j,ixyz) / MAPF(i,j,2,ixy) )
       end do
       end do
       end do
       !$acc end kernels
    case default
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = jsta, JE
       do i = ista, IE
       do k = ksta, KE
          out(k,i,j) = momflx(k,i,j-jo) / ( ak(k) * ai(i) * GSQRT(k,i,j,ixyz) / MAPF(i,j,1,ixy) )
       end do
       end do
       end do
       !$acc end kernels
    end select

    !$acc wait

    !$acc end data

    return
  end subroutine ATMOS_DYN_momflx_to_output

  !-----------------------------------------------------------------------------
  !> Accumulate the momentum flux with a weight
  !!
  !! momflx_sum = momflx * coef (init) or momflx_sum + momflx * coef
  subroutine ATMOS_DYN_accumulate_momflx( &
       momflx_sum, &
       momflx,     &
       coef,       &
       init        )
    implicit none
    real(RP), intent(inout) :: momflx_sum(KA,IA,JA,3,3)
    real(RP), intent(in)    :: momflx    (KA,IA,JA,3,3)
    real(RP), intent(in)    :: coef
    logical,  intent(in)    :: init

    integer :: k, i, j, n, m
    !---------------------------------------------------------------------------

    !$acc data copy(momflx_sum) copyin(momflx)

    if ( init ) then
       !$omp parallel do private(k,i,j,n,m) collapse(4)
       !$acc kernels async
       do m = 1, 3
       do n = 1, 3
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          momflx_sum(k,i,j,n,m) = momflx(k,i,j,n,m) * coef
       enddo
       enddo
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(k,i,j,n,m) collapse(4)
       !$acc kernels async
       do m = 1, 3
       do n = 1, 3
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          momflx_sum(k,i,j,n,m) = momflx_sum(k,i,j,n,m) + momflx(k,i,j,n,m) * coef
       enddo
       enddo
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_accumulate_momflx

  !-----------------------------------------------------------------------------
  !> The advection terms of the tendency history (HIST_TEND) of a variable from its fluxes integrated over the faces
  !!
  !! advcv = - ( flx(k,ZDIR) - flx(k-1,ZDIR) ) RVOL and advch = - ( flx(i,XDIR) - flx(i-1,XDIR) + flx(j,YDIR)
  !! - flx(j-1,YDIR) ) RVOL (x not in 2-D), times coef (add = .false.) or added to them times coef (add = .true.),
  !! on k = KS_ to KE_, i = IIS to IIE, j = JJS to JJE; the other points are not written. The flux is [kg/s] for D,
  !! [K kg/s] for Theta, [N] for the momenta (the face-integrated fluxes of the new variables), RVOL that of the cell
  !! of the variable (RVOL_XYZ, RVOL_XYW, RVOL_UYZ, RVOL_XVZ of scale_atmos_dyn_fvm_metric_massflux), so that the
  !! terms are tendencies per volume in the units of the model (kg/m3/s, kg/m2/s2, K kg/m3/s): the convergence of the
  !! new variable divided by the coefficient of the variable (e.g. m1 / FDX / AREAX_UYZ = RVOL_UYZ for X).
  !! The kernels are complete when the routine returns (OpenACC).
  subroutine ATMOS_DYN_hist_tend_flux( &
       advcv, advch,        &
       flx, RVOL,           &
       coef, add,           &
       KS_, KE_, TwoD,      &
       IIS, IIE, JJS, JJE   )
    implicit none
    real(RP), intent(inout) :: advcv(KA,IA,JA)
    real(RP), intent(inout) :: advch(KA,IA,JA)
    real(RP), intent(in)    :: flx  (KA,IA,JA,3)
    real(RP), intent(in)    :: RVOL (KA,IA,JA)
    real(RP), intent(in)    :: coef
    logical,  intent(in)    :: add
    integer,  intent(in)    :: KS_, KE_
    logical,  intent(in)    :: TwoD
    integer,  intent(in)    :: IIS, IIE, JJS, JJE

    real(RP) :: v, h
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copy(advcv, advch) copyin(flx, RVOL)

    !$omp parallel do private(i,j,k,v,h) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JJS, JJE
    do i = IIS, IIE
    do k = KS_, KE_
       v = - ( flx(k,i,j,ZDIR) - flx(k-1,i,j,ZDIR) ) * RVOL(k,i,j) * coef
       if ( TwoD ) then
          h = - ( flx(k,i,j,YDIR) - flx(k,i,j-1,YDIR) ) * RVOL(k,i,j) * coef
       else
          h = - ( ( flx(k,i,j,XDIR) - flx(k,i-1,j,XDIR) ) &
                + ( flx(k,i,j,YDIR) - flx(k,i,j-1,YDIR) ) ) * RVOL(k,i,j) * coef
       end if
       if ( add ) then
          advcv(k,i,j) = advcv(k,i,j) + v
          advch(k,i,j) = advch(k,i,j) + h
       else
          advcv(k,i,j) = v
          advch(k,i,j) = h
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait

    !$acc end data

    return
  end subroutine ATMOS_DYN_hist_tend_flux

  !-----------------------------------------------------------------------------
  !> The other terms of the tendency history (HIST_TEND) of the momenta in the units of the model: the terms of the
  !! equations of the new variables Z, X, Y (pressure gradient and buoyancy pg(:,:,:,1-3) = Z, X, Y, Rayleigh damping
  !! wdmp, divergence damping ddiv(:,:,:,1-3), Coriolis force and metric terms cf(:,:,:,1-2) = X, Y) divided by the
  !! coefficients of the variables, J33G AREAZ_XY, AREAX_UYZ and AREAY_XVZ (times RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ),
  !! on k = KS to KE, i = IS to IE, j = JS to JE. The kernel is complete when the routine returns (OpenACC).
  subroutine ATMOS_DYN_hist_tend_scale( &
       pg, wdmp, ddiv, cf,                  &
       RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ    )
    implicit none
    real(RP), intent(inout) :: pg  (KA,IA,JA,3)
    real(RP), intent(inout) :: wdmp(KA,IA,JA)
    real(RP), intent(inout) :: ddiv(KA,IA,JA,3)
    real(RP), intent(inout) :: cf  (KA,IA,JA,2)
    real(RP), intent(in)    :: RAREAZ_XY (IA,JA)
    real(RP), intent(in)    :: RAREAX_UYZ(KA,IA,JA)
    real(RP), intent(in)    :: RAREAY_XVZ(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copy(pg, wdmp, ddiv, cf) copyin(RAREAZ_XY, RAREAX_UYZ, RAREAY_XVZ)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       pg  (k,i,j,1) = pg  (k,i,j,1) * RAREAZ_XY (  i,j)
       wdmp(k,i,j)   = wdmp(k,i,j)   * RAREAZ_XY (  i,j)
       ddiv(k,i,j,1) = ddiv(k,i,j,1) * RAREAZ_XY (  i,j)
       pg  (k,i,j,2) = pg  (k,i,j,2) * RAREAX_UYZ(k,i,j)
       ddiv(k,i,j,2) = ddiv(k,i,j,2) * RAREAX_UYZ(k,i,j)
       cf  (k,i,j,1) = cf  (k,i,j,1) * RAREAX_UYZ(k,i,j)
       pg  (k,i,j,3) = pg  (k,i,j,3) * RAREAY_XVZ(k,i,j)
       ddiv(k,i,j,3) = ddiv(k,i,j,3) * RAREAY_XVZ(k,i,j)
       cf  (k,i,j,2) = cf  (k,i,j,2) * RAREAY_XVZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait

    !$acc end data

    return
  end subroutine ATMOS_DYN_hist_tend_scale

  !-----------------------------------------------------------------------------
  !> Put the items of the tendency history (HIST_TEND) of the FVM dynamical cores, with the suffix sfx ('' or '_se',
  !! the fast step of FVM-HEVI-SplitExplicit): the advection (advcv, advch of DENS, MOMZ, MOMX, MOMY, RHOT, in the
  !! order of I_DENS to I_RHOT), pg, wdmp, ddiv, cf (see ATMOS_DYN_hist_tend_scale), tendencies per volume in the
  !! units of the model. MOMX_t_pg and MOMX_t_ddiv are not put in 2-D.
  !! The arrays may be on the device (FILE_HISTORY_in reads them there).
  !! Called only where the items are those of the history (the last stage of the short time integrator, and for the
  !! slow terms of FVM-HEVI-SplitExplicit the last stage of the large step); the copy for the unit tests is taken
  !! here if requested
  subroutine ATMOS_DYN_hist_tend_put( &
       advcv, advch, pg, wdmp, ddiv, cf, &
       sfx, TwoD                         )
    use scale_file_history, only: &
       FILE_HISTORY_in
    implicit none
    real(RP),         intent(in) :: advcv(KA,IA,JA,5)
    real(RP),         intent(in) :: advch(KA,IA,JA,5)
    real(RP),         intent(in) :: pg   (KA,IA,JA,3)
    real(RP),         intent(in) :: wdmp (KA,IA,JA)
    real(RP),         intent(in) :: ddiv (KA,IA,JA,3)
    real(RP),         intent(in) :: cf   (KA,IA,JA,2)
    character(len=*), intent(in) :: sfx
    logical,          intent(in) :: TwoD

    character(len=*), parameter :: note = ' (w/ HIST_TEND)'
    character(len=16) :: what
    integer :: s
    !---------------------------------------------------------------------------

    what = ''
    if ( sfx /= '' ) what = ', fast step'

    call FILE_HISTORY_in( advcv(:,:,:,I_DENS), 'DENS_t_advcv'//sfx, 'tendency of density    (vert. advection'//trim(what)//')'//note,  'kg/m3/s' )
    call FILE_HISTORY_in( advcv(:,:,:,I_MOMZ), 'MOMZ_t_advcv'//sfx, 'tendency of momentum z (vert. advection'//trim(what)//')'//note,  'kg/m2/s2', dim_type='ZHXY' )
    call FILE_HISTORY_in( advcv(:,:,:,I_MOMX), 'MOMX_t_advcv'//sfx, 'tendency of momentum x (vert. advection'//trim(what)//')'//note,  'kg/m2/s2', dim_type='ZXHY' )
    call FILE_HISTORY_in( advcv(:,:,:,I_MOMY), 'MOMY_t_advcv'//sfx, 'tendency of momentum y (vert. advection'//trim(what)//')'//note,  'kg/m2/s2', dim_type='ZXYH' )
    call FILE_HISTORY_in( advcv(:,:,:,I_RHOT), 'RHOT_t_advcv'//sfx, 'tendency of rho*theta  (vert. advection'//trim(what)//')'//note,  'K kg/m3/s' )

    call FILE_HISTORY_in( advch(:,:,:,I_DENS), 'DENS_t_advch'//sfx, 'tendency of density    (horiz. advection'//trim(what)//')'//note, 'kg/m3/s' )
    call FILE_HISTORY_in( advch(:,:,:,I_MOMZ), 'MOMZ_t_advch'//sfx, 'tendency of momentum z (horiz. advection'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZHXY' )
    call FILE_HISTORY_in( advch(:,:,:,I_MOMX), 'MOMX_t_advch'//sfx, 'tendency of momentum x (horiz. advection'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXHY' )
    call FILE_HISTORY_in( advch(:,:,:,I_MOMY), 'MOMY_t_advch'//sfx, 'tendency of momentum y (horiz. advection'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXYH' )
    call FILE_HISTORY_in( advch(:,:,:,I_RHOT), 'RHOT_t_advch'//sfx, 'tendency of rho*theta  (horiz. advection'//trim(what)//')'//note, 'K kg/m3/s' )

    call FILE_HISTORY_in( pg(:,:,:,1), 'MOMZ_t_pg'//sfx, 'tendency of momentum z (pressure gradient and buoyancy'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZHXY' )
    if ( .not. TwoD ) &
    call FILE_HISTORY_in( pg(:,:,:,2), 'MOMX_t_pg'//sfx, 'tendency of momentum x (pressure gradient'//trim(what)//')'//note,              'kg/m2/s2', dim_type='ZXHY' )
    call FILE_HISTORY_in( pg(:,:,:,3), 'MOMY_t_pg'//sfx, 'tendency of momentum y (pressure gradient'//trim(what)//')'//note,              'kg/m2/s2', dim_type='ZXYH' )

    call FILE_HISTORY_in( wdmp(:,:,:), 'MOMZ_t_wdamp'//sfx, 'tendency of momentum z (Rayleigh damping'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZHXY' )

    call FILE_HISTORY_in( ddiv(:,:,:,1), 'MOMZ_t_ddiv'//sfx, 'tendency of momentum z (divergence damping'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZHXY' )
    if ( .not. TwoD ) &
    call FILE_HISTORY_in( ddiv(:,:,:,2), 'MOMX_t_ddiv'//sfx, 'tendency of momentum x (divergence damping'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXHY' )
    call FILE_HISTORY_in( ddiv(:,:,:,3), 'MOMY_t_ddiv'//sfx, 'tendency of momentum y (divergence damping'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXYH' )

    call FILE_HISTORY_in( cf(:,:,:,1), 'MOMX_t_cf'//sfx, 'tendency of momentum x (Coriolis force and metric terms'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXHY' )
    call FILE_HISTORY_in( cf(:,:,:,2), 'MOMY_t_cf'//sfx, 'tendency of momentum y (Coriolis force and metric terms'//trim(what)//')'//note, 'kg/m2/s2', dim_type='ZXYH' )

    ! the copy for the unit tests
    if ( allocated(hist_tend_copy) ) then
       s = 1
       if ( sfx /= '' ) s = 2
       !$acc update host(advcv, advch, pg, wdmp, ddiv, cf) if_present
       hist_tend_copy(:,:,:, 1: 5,s) = advcv(:,:,:,:)
       hist_tend_copy(:,:,:, 6:10,s) = advch(:,:,:,:)
       hist_tend_copy(:,:,:,11:13,s) = pg   (:,:,:,:)
       hist_tend_copy(:,:,:,14   ,s) = wdmp (:,:,:)
       hist_tend_copy(:,:,:,15:17,s) = ddiv (:,:,:,:)
       hist_tend_copy(:,:,:,18:19,s) = cf   (:,:,:,:)
       hist_tend_nput(s) = hist_tend_nput(s) + 1
    end if

    return
  end subroutine ATMOS_DYN_hist_tend_put

  !-----------------------------------------------------------------------------
  !> Test entry (unit tests only): request a copy of the items of the next puts of ATMOS_DYN_hist_tend_put
  subroutine ATMOS_DYN_hist_tend_test_request
    implicit none
    !---------------------------------------------------------------------------

    if ( allocated(hist_tend_copy) ) deallocate( hist_tend_copy )
    allocate( hist_tend_copy(KA,IA,JA,ATMOS_DYN_HIST_TEND_NITEM,2) )
    hist_tend_copy(:,:,:,:,:) = 0.0_RP
    hist_tend_nput(:) = 0

    return
  end subroutine ATMOS_DYN_hist_tend_test_request

  !-----------------------------------------------------------------------------
  !> Test entry (unit tests only): the copy of the items requested by ATMOS_DYN_hist_tend_test_request (that of the
  !! last put since the request; 0 if none) and the number of the puts since the request, nput(1) without suffix,
  !! nput(2) with '_se'; the copy is released
  subroutine ATMOS_DYN_hist_tend_test_get( &
       terms, nput )
    implicit none
    real(RP), intent(out) :: terms(KA,IA,JA,ATMOS_DYN_HIST_TEND_NITEM,2)
    integer,  intent(out) :: nput(2)
    !---------------------------------------------------------------------------

    if ( allocated(hist_tend_copy) ) then
       terms(:,:,:,:,:) = hist_tend_copy(:,:,:,:,:)
       nput(:) = hist_tend_nput(:)
       deallocate( hist_tend_copy )
    else
       terms(:,:,:,:,:) = 0.0_RP
       nput(:) = 0
    end if
    hist_tend_nput(:) = 0

    return
  end subroutine ATMOS_DYN_hist_tend_test_get

  !-----------------------------------------------------------------------------
  !> Number of the short time steps in a large time step
  !!
  !! The ratio dtl / dts is rounded up to an integer.
  !! A ratio above an integer within the relative tolerance 1e-6 gives that integer,
  !! as dts = dtl / n can give a ratio slightly above n by round-off
  !! (e.g. 600 / ( 600 / 7 ) = 7.000000000000001 in double precision).
  pure function ATMOS_DYN_nstep( &
       dtl, dts ) &
       result( nstep )
    implicit none
    real(RP), intent(in) :: dtl !< large time step
    real(RP), intent(in) :: dts !< short time step
    integer :: nstep
    !---------------------------------------------------------------------------

    nstep = ceiling( dtl / dts * ( 1.0_RP - 1.0E-6_RP ) )

    return
  end function ATMOS_DYN_nstep

end module scale_atmos_dyn_common
