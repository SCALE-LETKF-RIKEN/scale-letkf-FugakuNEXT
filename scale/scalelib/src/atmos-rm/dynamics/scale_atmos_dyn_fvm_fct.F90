!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics common
!!
!! @par Description
!!          Flux-corrected transport (FCT) scheme for Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_fct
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
  public :: ATMOS_DYN_fvm_fct

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: get_fact_fct

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  !-----------------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------------
  !> Setup
 
  !-----------------------------------------------------------------------------
  !> Flux Correction Transport Limiter
  subroutine ATMOS_DYN_fvm_fct( &
       qflx_anti,           &
       phi_in, DENS0, DENS, &
       qflx_hi, qflx_lo,    &
       mflx_hi,             &
       rdz, rdx, rdy,       &
       GSQRT, MAPF,         &
       TwoD, dt,            &
       flag_vect,           &
       stagger              )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       IUNDEF => CONST_UNDEF2, &
       EPSILON => CONST_EPS
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_prc_cartesC, only: &
       PRC_HAS_W, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_N
    implicit none

    real(RP), intent(out) :: qflx_anti(KA,IA,JA,3)

    real(RP), intent(in) :: phi_in(KA,IA,JA) ! physical quantity
    real(RP), intent(in) :: DENS0(KA,IA,JA)
    real(RP), intent(in) :: DENS (KA,IA,JA)

    real(RP), intent(in) :: qflx_hi(KA,IA,JA,3)
    real(RP), intent(in) :: qflx_lo(KA,IA,JA,3)
    real(RP), intent(in) :: mflx_hi(KA,IA,JA,3)

    real(RP), intent(in) :: RDZ(:)
    real(RP), intent(in) :: RDX(:)
    real(RP), intent(in) :: RDY(:)

    real(RP), intent(in) :: GSQRT(KA,IA,JA) !< vertical metrics {G}^1/2
    real(RP), intent(in) :: MAPF(IA,JA,2)   !< map factor

    logical,  intent(in) :: TwoD
    real(RP), intent(in) :: dt

    !> the bounds along the stream: the allowed range of a cell is that of phi_in and phi_lo of the cell and of the
    !! values qa, qb interpolated at the points along the flow on both sides of it (get_fact_fct), instead of that of
    !! the cell and its six face neighbours
    logical, intent(in) :: flag_vect

    !> the direction in which the limited variable is staggered (XDIR, YDIR or ZDIR: a momentum); absent or 0 for a
    !! variable at the centres of the cells (no operation is added then). With XDIR (YDIR), at a lateral boundary
    !! without a neighbour process (not in 2-D for XDIR), the low-order value of the held column at IE (row at JE),
    !! which is not predicted, is replaced by phi_in in every block that computes it, and its limitation factors
    !! are those of the cell IE-1 (JE-1), as those of the halo at the west (south) boundary are those of the cell
    !! IS (JS) (FILL_BND of the exchange); with ZDIR the level KE, a ghost of the cells KS to KE-1, keeps phi_in,
    !! and the faces KS-1 and KE-1, the boundary faces of the cells KS and KE-1 (each has one cell only), are
    !! limited by the factors of that cell (without ZDIR the face KS-1 is closed and the face KE-1 is interior);
    !! with ZDIR and flag_vect the flow of the cell KS is that of both its faces (mflx_hi(KS-1) is read there);
    !! ZDIR requires KMAX >= 2 (with KMAX = 1 the two boundary faces would be the same face)
    integer, intent(in), optional :: stagger

    ! work for FCT
    real(RP) :: phi_lo(KA,IA,JA)
    real(RP) :: pjpls(KA,IA,JA)
    real(RP) :: pjmns(KA,IA,JA)
    real(RP) :: qjpls(KA,IA,JA)
    real(RP) :: qjmns(KA,IA,JA)
    real(RP) :: rjpls(KA,IA,JA)
    real(RP) :: rjmns(KA,IA,JA)

    real(RP) :: qmin, qmax
    real(RP) :: zerosw, dirsw

    real(RP) :: fact(0:1,-1:1,-1:1)
    real(RP) :: rw, ru, rv
    real(RP) :: qa_in, qb_in
    real(RP) :: qa_lo, qb_lo

    integer :: k, i, j, ijs
    integer :: IIS, IIE, JJS, JJE
    integer :: ihs, ihe
    integer :: stg
    integer :: kee
    !---------------------------------------------------------------------------

    stg = 0
    if ( present(stagger) ) stg = stagger

#ifdef DEBUG
    qflx_anti(:,:,:,:) = UNDEF

    pjpls(:,:,:) = UNDEF
    pjmns(:,:,:) = UNDEF
    qjpls(:,:,:) = UNDEF
    qjmns(:,:,:) = UNDEF
    rjpls(:,:,:) = UNDEF
    rjmns(:,:,:) = UNDEF
#endif

    !$acc data copyout(qflx_anti) &
    !$acc      copyin(phi_in,DENS0,DENS,qflx_hi,qflx_lo,mflx_hi,RDZ,RDX,RDY,GSQRT,MAPF) &
    !$acc      create(phi_lo,pjpls,pjmns,qjpls,qjmns,rjpls,rjmns)

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE-1
#ifdef DEBUG
          call CHECK( __LINE__, qflx_hi(k,i,j,ZDIR) )
          call CHECK( __LINE__, qflx_lo(k,i,j,ZDIR) )
#endif
          qflx_anti(k,i,j,ZDIR) = qflx_hi(k,i,j,ZDIR) - qflx_lo(k,i,j,ZDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
          qflx_anti(KS-1,i,j,ZDIR) = 0.0_RP
          qflx_anti(KE  ,i,j,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       if ( stg == ZDIR ) then
          ! the lower face of the staggered cell KS carries a flux
          !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
             qflx_anti(KS-1,i,j,ZDIR) = qflx_hi(KS-1,i,j,ZDIR) - qflx_lo(KS-1,i,j,ZDIR)
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       if ( .not. TwoD ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS  , JJE
          do i = IIS-1, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k,i,j,XDIR) )
             call CHECK( __LINE__, qflx_lo(k,i,j,XDIR) )
#endif
             qflx_anti(k,i,j,XDIR) = qflx_hi(k,i,j,XDIR) - qflx_lo(k,i,j,XDIR)
          enddo
          enddo
          enddo
          !$acc end kernels
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       end if

       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, qflx_hi(k,i,j,YDIR) )
          call CHECK( __LINE__, qflx_lo(k,i,j,YDIR) )
#endif
          qflx_anti(k,i,j,YDIR) = qflx_hi(k,i,j,YDIR) - qflx_lo(k,i,j,YDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !--- update monotone scheme
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS-1, JJE+1
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, phi_in(k,IS,j) )
             call CHECK( __LINE__, qflx_lo(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_lo(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,IS,j-1,YDIR) )
#endif
             phi_lo(k,IS,j) = ( phi_in(k,IS,j) * DENS0(k,IS,j) &
                            + dt * ( - ( ( qflx_lo(k,IS,j,ZDIR)-qflx_lo(k-1,IS,j  ,ZDIR) ) * RDZ(k) &
                                       + ( qflx_lo(k,IS,j,YDIR)-qflx_lo(k  ,IS,j-1,YDIR) ) * RDY(j) &
                                       ) * MAPF(IS,j,1) * MAPF(IS,j,2) / GSQRT(k,IS,j)                  ) &
                             ) / DENS(k,IS,j)
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS-1, JJE+1
          do i = IIS-1, IIE+1
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, phi_in(k,i,j) )
             call CHECK( __LINE__, qflx_lo(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_lo(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_lo(k  ,i  ,j-1,YDIR) )
#endif
             phi_lo(k,i,j) = ( phi_in(k,i,j) * DENS0(k,i,j) &
                             + dt * ( - ( ( qflx_lo(k,i,j,ZDIR)-qflx_lo(k-1,i  ,j  ,ZDIR) ) * RDZ(k) &
                                        + ( qflx_lo(k,i,j,XDIR)-qflx_lo(k  ,i-1,j  ,XDIR) ) * RDX(i) &
                                        + ( qflx_lo(k,i,j,YDIR)-qflx_lo(k  ,i  ,j-1,YDIR) ) * RDY(j) &
                                        ) * MAPF(i,j,1) * MAPF(i,j,2) / GSQRT(k,i,j)                 ) &
                             ) / DENS(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !--- the halo at the physical lateral boundary is not predicted: it keeps phi_in during the step
       !    (ATMOS_DYN_Copy_boundary, ATMOS_DYN_Copy_boundary_tracer), and its DENS is not consistent with
       !    the mass flux, so that the low-order update there is not bounded and must not widen the range
       !    allowed in the neighboring cells (issue #3599).
       !    This covers the halo cells, which include the west and south boundary faces of the staggered
       !    momentum, but not its east and north boundary faces (MOMX at IE, MOMY at JE), which are not
       !    predicted either: those are reset with the argument stagger (below)
       if ( TwoD ) then
          ihs = IS
          ihe = IS
       else
          ihs = IIS-1
          ihe = IIE+1
       end if
       if ( ( .not. PRC_HAS_S ) .and. JJS == JS ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = ihs, ihe
          do k = KS, KE
             phi_lo(k,i,JS-1) = phi_in(k,i,JS-1)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( ( .not. PRC_HAS_N ) .and. JJE == JE ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = ihs, ihe
          do k = KS, KE
             phi_lo(k,i,JE+1) = phi_in(k,i,JE+1)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( ( .not. TwoD ) .and. ( .not. PRC_HAS_W ) .and. IIS == IS ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS-1, JJE+1
          do k = KS, KE
             phi_lo(k,IS-1,j) = phi_in(k,IS-1,j)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( ( .not. TwoD ) .and. ( .not. PRC_HAS_E ) .and. IIE == IE ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS-1, JJE+1
          do k = KS, KE
             phi_lo(k,IE+1,j) = phi_in(k,IE+1,j)
          enddo
          enddo
          !$acc end kernels
       end if
       ! the held column (row) of a momentum at the east (north) boundary: it is computed as the column IIE+1
       ! (row JJE+1) also by the block that ends at IE-1 (JE-1), which limits the cell IE-1 (JE-1) against it
       if ( stg == XDIR .and. ( .not. TwoD ) .and. ( .not. PRC_HAS_E ) .and. IIE+1 >= IE ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS-1, JJE+1
          do k = KS, KE
             phi_lo(k,IE,j) = phi_in(k,IE,j)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( stg == YDIR .and. ( .not. PRC_HAS_N ) .and. JJE+1 >= JE ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels
          do i = ihs, ihe
          do k = KS, KE
             phi_lo(k,i,JE) = phi_in(k,i,JE)
          enddo
          enddo
          !$acc end kernels
       end if
       ! the ghost level KE of a variable at the half levels (cells KS to KE-1)
       if ( stg == ZDIR ) then
          !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS-1, JJE+1
          do i = ihs, ihe
             phi_lo(KE,i,j) = phi_in(KE,i,j)
          enddo
          enddo
          !$acc end kernels
       end if

       !--- calc net incoming quantity change by antidiffusive flux
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,IS,j-1,YDIR) )
#endif
             pjpls(k,IS,j) = dt * ( ( max(0.0_RP,qflx_anti(k-1,IS ,j  ,ZDIR)) - min(0.0_RP,qflx_anti(k,IS,j,ZDIR)) ) * RDZ(k) &
                                  + ( max(0.0_RP,qflx_anti(k  ,IS,j-1,YDIR)) - min(0.0_RP,qflx_anti(k,IS,j,YDIR)) ) * RDY(j) &
                                 ) * MAPF(IS,j,1) * MAPF(IS,j,2) / GSQRT(k,IS,j)
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j-1,YDIR) )
#endif
             pjpls(k,i,j) = dt * ( ( max(0.0_RP,qflx_anti(k-1,i  ,j  ,ZDIR)) - min(0.0_RP,qflx_anti(k,i,j,ZDIR)) ) * RDZ(k) &
                                 + ( max(0.0_RP,qflx_anti(k  ,i-1,j  ,XDIR)) - min(0.0_RP,qflx_anti(k,i,j,XDIR)) ) * RDX(i) &
                                 + ( max(0.0_RP,qflx_anti(k  ,i  ,j-1,YDIR)) - min(0.0_RP,qflx_anti(k,i,j,YDIR)) ) * RDY(j) &
                                 ) * MAPF(i,j,1) * MAPF(i,j,2) / GSQRT(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !--- calc net outgoing quantity change by antidiffusive flux
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,IS,j-1,YDIR) )
#endif
             pjmns(k,IS,j) = dt * ( ( max(0.0_RP,qflx_anti(k,IS,j,ZDIR)) - min(0.0_RP,qflx_anti(k-1,IS,j  ,ZDIR)) ) * RDZ(k) &
                                  + ( max(0.0_RP,qflx_anti(k,IS,j,YDIR)) - min(0.0_RP,qflx_anti(k  ,IS,j-1,YDIR)) ) * RDY(j) &
                                  ) * MAPF(IS,j,1) * MAPF(IS,j,2) / GSQRT(k,IS,j)
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_anti(k  ,i  ,j-1,YDIR) )
#endif
             pjmns(k,i,j) = dt * ( ( max(0.0_RP,qflx_anti(k,i,j,ZDIR)) - min(0.0_RP,qflx_anti(k-1,i  ,j  ,ZDIR)) ) * RDZ(k) &
                                 + ( max(0.0_RP,qflx_anti(k,i,j,XDIR)) - min(0.0_RP,qflx_anti(k  ,i-1,j  ,XDIR)) ) * RDX(i) &
                                 + ( max(0.0_RP,qflx_anti(k,i,j,YDIR)) - min(0.0_RP,qflx_anti(k  ,i  ,j-1,YDIR)) ) * RDY(j) &
                                 ) * MAPF(i,j,1) * MAPF(i,j,2) / GSQRT(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !--- calc allowable range or quantity change by antidiffusive flux

       if (flag_vect) then

          if ( TwoD ) then
             i = IS
             !$omp parallel do private(j,k,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_
             !$acc parallel loop collapse(2) private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
             do k = KS+1, max( KE-1, KS ) ! max(): no negative trip count in the collapsed loop
                rw = (mflx_hi(k,i,j,ZDIR)+mflx_hi(k-1,i  ,j  ,ZDIR)) * RDZ(k) ! 2 * rho * w / dz
                ru = 0.0_RP
                rv = (mflx_hi(k,i,j,YDIR)+mflx_hi(k  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 0, 1) * phi_in(k+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(k+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(k+1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(k  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(k  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(k  ,i  ,j  )
                qb_in = fact(1, 0, 1) * phi_in(k-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(k-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(k-1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(k  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(k  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(k  ,i  ,j  )
                qa_lo = fact(1, 0, 1) * phi_lo(k+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(k+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(k+1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(k  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(k  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(k  ,i  ,j  )
                qb_lo = fact(1, 0, 1) * phi_lo(k-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(k-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(k-1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(k  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(k  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(k  ,i  ,j  )

                qmax = max( &
                     phi_in(k,i,j), qa_in, qb_in, &
                     phi_lo(k,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(k,i,j), qa_in, qb_in, &
                     phi_lo(k,i,j), qa_lo, qb_lo  )
                qjpls(k,i,j) = ( qmax - phi_lo(k,i,j) ) * DENS(k,i,j)
                qjmns(k,i,j) = ( phi_lo(k,i,j) - qmin ) * DENS(k,i,j)
             end do
             end do
             !$acc end parallel loop

             ! k = KS
             !$omp parallel do private(j,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_
             !$acc parallel loop private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
                if ( stg == ZDIR ) then
                   ! the staggered cell KS: its lower face KS-1 carries a flux
                   rw = (mflx_hi(KS,i,j,ZDIR)+mflx_hi(KS-1,i  ,j  ,ZDIR)) * RDZ(KS) ! 2 * rho * w / dz
                else
                   ! the face KS-1 is the ground
                   rw = (mflx_hi(KS,i,j,ZDIR)                           ) * RDZ(KS)! 2 * rho * w / dz
                end if
                ru = 0.0_RP
                rv = (mflx_hi(KS,i,j,YDIR)+mflx_hi(KS  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 0, 1) * phi_in(KS+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(KS+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(KS+1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(KS  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(KS  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(KS  ,i  ,j  )
                qb_in = fact(1, 0, 1) * phi_in(KS  ,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(KS  ,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(KS  ,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(KS  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(KS  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(KS  ,i  ,j  )
                qa_lo = fact(1, 0, 1) * phi_lo(KS+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(KS+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(KS+1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(KS  ,i  ,j  )
                qb_lo = fact(1, 0, 1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(KS  ,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(KS  ,i  ,j  )

                qmax = max( &
                     phi_in(KS,i,j), qa_in, qb_in, &
                     phi_lo(KS,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(KS,i,j), qa_in, qb_in, &
                     phi_lo(KS,i,j), qa_lo, qb_lo  )
                qjpls(KS,i,j) = ( qmax - phi_lo(KS,i,j) ) * DENS(KS,i,j)
                qjmns(KS,i,j) = ( phi_lo(KS,i,j) - qmin ) * DENS(KS,i,j)
             end do
             !$acc end parallel loop

             ! k = KE
             !$omp parallel do private(j,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_
             !$acc parallel loop private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
                rw = (                     mflx_hi(KE-1,i  ,j  ,ZDIR)) * RDZ(KE)! 2 * rho * w / dz
                ru = 0.0_RP
                rv = (mflx_hi(KE,i,j,YDIR)+mflx_hi(KE  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 0, 1) * phi_in(KE  ,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(KE  ,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(KE  ,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(KE  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(KE  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(KE  ,i  ,j  )
                qb_in = fact(1, 0, 1) * phi_in(KE-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(KE-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(KE-1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_in(KE  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(KE  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(KE  ,i  ,j  )
                qa_lo = fact(1, 0, 1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(KE  ,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(KE  ,i  ,j  )
                qb_lo = fact(1, 0, 1) * phi_lo(KE-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(KE-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(KE-1,i  ,j  ) &
                      + fact(0, 0, 1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(KE  ,i  ,j  )

                qmax = max( &
                     phi_in(KE,i,j), qa_in, qb_in, &
                     phi_lo(KE,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(KE,i,j), qa_in, qb_in, &
                     phi_lo(KE,i,j), qa_lo, qb_lo  )
                qjpls(KE,i,j) = ( qmax - phi_lo(KE,i,j) ) * DENS(KE,i,j)
                qjmns(KE,i,j) = ( phi_lo(KE,i,j) - qmin ) * DENS(KE,i,j)
             end do
             !$acc end parallel loop

          else
             !$omp parallel do private(i,j,k,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_ collapse(2)
             !$acc parallel loop collapse(3) private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS+1, max( KE-1, KS ) ! max(): no negative trip count in the collapsed loop
                rw = (mflx_hi(k,i,j,ZDIR)+mflx_hi(k-1,i  ,j  ,ZDIR)) * RDZ(k) ! 2 * rho * w / dz
                ru = (mflx_hi(k,i,j,XDIR)+mflx_hi(k  ,i-1,j  ,XDIR)) * RDX(i) ! 2 * rho * u / dx
                rv = (mflx_hi(k,i,j,YDIR)+mflx_hi(k  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 1, 1) * phi_in(k+1,i+1,j+1) &
                      + fact(1,-1, 1) * phi_in(k+1,i-1,j+1) &
                      + fact(1, 1,-1) * phi_in(k+1,i+1,j-1) &
                      + fact(1,-1,-1) * phi_in(k+1,i-1,j-1) &
                      + fact(1, 1, 0) * phi_in(k+1,i+1,j  ) &
                      + fact(1,-1, 0) * phi_in(k+1,i-1,j  ) &
                      + fact(1, 0, 1) * phi_in(k+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(k+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(k+1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(k  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_in(k  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_in(k  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_in(k  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_in(k  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_in(k  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_in(k  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(k  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(k  ,i  ,j  )
                qb_in = fact(1, 1, 1) * phi_in(k-1,i-1,j-1) &
                      + fact(1,-1, 1) * phi_in(k-1,i+1,j-1) &
                      + fact(1, 1,-1) * phi_in(k-1,i-1,j+1) &
                      + fact(1,-1,-1) * phi_in(k-1,i+1,j+1) &
                      + fact(1, 1, 0) * phi_in(k-1,i-1,j  ) &
                      + fact(1,-1, 0) * phi_in(k-1,i+1,j  ) &
                      + fact(1, 0, 1) * phi_in(k-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(k-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(k-1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(k  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_in(k  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_in(k  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_in(k  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_in(k  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_in(k  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_in(k  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(k  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(k  ,i  ,j  )
                qa_lo = fact(1, 1, 1) * phi_lo(k+1,i+1,j+1) &
                      + fact(1,-1, 1) * phi_lo(k+1,i-1,j+1) &
                      + fact(1, 1,-1) * phi_lo(k+1,i+1,j-1) &
                      + fact(1,-1,-1) * phi_lo(k+1,i-1,j-1) &
                      + fact(1, 1, 0) * phi_lo(k+1,i+1,j  ) &
                      + fact(1,-1, 0) * phi_lo(k+1,i-1,j  ) &
                      + fact(1, 0, 1) * phi_lo(k+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(k+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(k+1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(k  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_lo(k  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_lo(k  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_lo(k  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_lo(k  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_lo(k  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_lo(k  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(k  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(k  ,i  ,j  )
                qb_lo = fact(1, 1, 1) * phi_lo(k-1,i-1,j-1) &
                      + fact(1,-1, 1) * phi_lo(k-1,i+1,j-1) &
                      + fact(1, 1,-1) * phi_lo(k-1,i-1,j+1) &
                      + fact(1,-1,-1) * phi_lo(k-1,i+1,j+1) &
                      + fact(1, 1, 0) * phi_lo(k-1,i-1,j  ) &
                      + fact(1,-1, 0) * phi_lo(k-1,i+1,j  ) &
                      + fact(1, 0, 1) * phi_lo(k-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(k-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(k-1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(k  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_lo(k  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_lo(k  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_lo(k  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_lo(k  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_lo(k  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_lo(k  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(k  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(k  ,i  ,j  )

                qmax = max( &
                     phi_in(k,i,j), qa_in, qb_in, &
                     phi_lo(k,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(k,i,j), qa_in, qb_in, &
                     phi_lo(k,i,j), qa_lo, qb_lo  )
                qjpls(k,i,j) = ( qmax - phi_lo(k,i,j) ) * DENS(k,i,j)
                qjmns(k,i,j) = ( phi_lo(k,i,j) - qmin ) * DENS(k,i,j)
             end do
             end do
             end do
             !$acc end parallel loop

             ! k = KS
             !$omp parallel do private(i,j,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_ collapse(2)
             !$acc parallel loop collapse(2) private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
             do i = IIS, IIE
                if ( stg == ZDIR ) then
                   ! the staggered cell KS: its lower face KS-1 carries a flux
                   rw = (mflx_hi(KS,i,j,ZDIR)+mflx_hi(KS-1,i  ,j  ,ZDIR)) * RDZ(KS) ! 2 * rho * w / dz
                else
                   ! the face KS-1 is the ground
                   rw = (mflx_hi(KS,i,j,ZDIR)                           ) * RDZ(KS)! 2 * rho * w / dz
                end if
                ru = (mflx_hi(KS,i,j,XDIR)+mflx_hi(KS  ,i-1,j  ,XDIR)) * RDX(i) ! 2 * rho * u / dx
                rv = (mflx_hi(KS,i,j,YDIR)+mflx_hi(KS  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 1, 1) * phi_in(KS+1,i+1,j+1) &
                      + fact(1,-1, 1) * phi_in(KS+1,i-1,j+1) &
                      + fact(1, 1,-1) * phi_in(KS+1,i+1,j-1) &
                      + fact(1,-1,-1) * phi_in(KS+1,i-1,j-1) &
                      + fact(1, 1, 0) * phi_in(KS+1,i+1,j  ) &
                      + fact(1,-1, 0) * phi_in(KS+1,i-1,j  ) &
                      + fact(1, 0, 1) * phi_in(KS+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(KS+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(KS+1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(KS  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_in(KS  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_in(KS  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_in(KS  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_in(KS  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_in(KS  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_in(KS  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(KS  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(KS  ,i  ,j  )
                qb_in = fact(1, 1, 1) * phi_in(KS  ,i-1,j-1) &
                      + fact(1,-1, 1) * phi_in(KS  ,i+1,j-1) &
                      + fact(1, 1,-1) * phi_in(KS  ,i-1,j+1) &
                      + fact(1,-1,-1) * phi_in(KS  ,i+1,j+1) &
                      + fact(1, 1, 0) * phi_in(KS  ,i-1,j  ) &
                      + fact(1,-1, 0) * phi_in(KS  ,i+1,j  ) &
                      + fact(1, 0, 1) * phi_in(KS  ,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(KS  ,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(KS  ,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(KS  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_in(KS  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_in(KS  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_in(KS  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_in(KS  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_in(KS  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_in(KS  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(KS  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(KS  ,i  ,j  )
                qa_lo = fact(1, 1, 1) * phi_lo(KS+1,i+1,j+1) &
                      + fact(1,-1, 1) * phi_lo(KS+1,i-1,j+1) &
                      + fact(1, 1,-1) * phi_lo(KS+1,i+1,j-1) &
                      + fact(1,-1,-1) * phi_lo(KS+1,i-1,j-1) &
                      + fact(1, 1, 0) * phi_lo(KS+1,i+1,j  ) &
                      + fact(1,-1, 0) * phi_lo(KS+1,i-1,j  ) &
                      + fact(1, 0, 1) * phi_lo(KS+1,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(KS+1,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(KS+1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(KS  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_lo(KS  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_lo(KS  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_lo(KS  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_lo(KS  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_lo(KS  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(KS  ,i  ,j  )
                qb_lo = fact(1, 1, 1) * phi_lo(KS  ,i-1,j-1) &
                      + fact(1,-1, 1) * phi_lo(KS  ,i+1,j-1) &
                      + fact(1, 1,-1) * phi_lo(KS  ,i-1,j+1) &
                      + fact(1,-1,-1) * phi_lo(KS  ,i+1,j+1) &
                      + fact(1, 1, 0) * phi_lo(KS  ,i-1,j  ) &
                      + fact(1,-1, 0) * phi_lo(KS  ,i+1,j  ) &
                      + fact(1, 0, 1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(KS  ,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(KS  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_lo(KS  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_lo(KS  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_lo(KS  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_lo(KS  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_lo(KS  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_lo(KS  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(KS  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(KS  ,i  ,j  )

                qmax = max( &
                     phi_in(KS,i,j), qa_in, qb_in, &
                     phi_lo(KS,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(KS,i,j), qa_in, qb_in, &
                     phi_lo(KS,i,j), qa_lo, qb_lo  )
                qjpls(KS,i,j) = ( qmax - phi_lo(KS,i,j) ) * DENS(KS,i,j)
                qjmns(KS,i,j) = ( phi_lo(KS,i,j) - qmin ) * DENS(KS,i,j)
             end do
             end do
             !$acc end parallel loop

             ! k = KE
             !$omp parallel do private(i,j,rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin) OMP_SCHEDULE_ collapse(2)
             !$acc parallel loop collapse(2) private(rw,ru,rv,fact,qa_in,qb_in,qa_lo,qb_lo,qmax,qmin)
             do j = JJS, JJE
             do i = IIS, IIE
                rw = (                     mflx_hi(KE-1,i  ,j  ,ZDIR)) * RDZ(KE)! 2 * rho * w / dz
                ru = (mflx_hi(KE,i,j,XDIR)+mflx_hi(KE  ,i-1,j  ,XDIR)) * RDX(i) ! 2 * rho * u / dx
                rv = (mflx_hi(KE,i,j,YDIR)+mflx_hi(KE  ,i  ,j-1,YDIR)) * RDY(j) ! 2 * rho * v / dy

                call get_fact_fct( fact, & ! (out)
                                   rw, ru, rv ) ! (in)

                qa_in = fact(1, 1, 1) * phi_in(KE  ,i+1,j+1) &
                      + fact(1,-1, 1) * phi_in(KE  ,i-1,j+1) &
                      + fact(1, 1,-1) * phi_in(KE  ,i+1,j-1) &
                      + fact(1,-1,-1) * phi_in(KE  ,i-1,j-1) &
                      + fact(1, 1, 0) * phi_in(KE  ,i+1,j  ) &
                      + fact(1,-1, 0) * phi_in(KE  ,i-1,j  ) &
                      + fact(1, 0, 1) * phi_in(KE  ,i  ,j+1) &
                      + fact(1, 0,-1) * phi_in(KE  ,i  ,j-1) &
                      + fact(1, 0, 0) * phi_in(KE  ,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(KE  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_in(KE  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_in(KE  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_in(KE  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_in(KE  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_in(KE  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_in(KE  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_in(KE  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_in(KE  ,i  ,j  )
                qb_in = fact(1, 1, 1) * phi_in(KE-1,i-1,j-1) &
                      + fact(1,-1, 1) * phi_in(KE-1,i+1,j-1) &
                      + fact(1, 1,-1) * phi_in(KE-1,i-1,j+1) &
                      + fact(1,-1,-1) * phi_in(KE-1,i+1,j+1) &
                      + fact(1, 1, 0) * phi_in(KE-1,i-1,j  ) &
                      + fact(1,-1, 0) * phi_in(KE-1,i+1,j  ) &
                      + fact(1, 0, 1) * phi_in(KE-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_in(KE-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_in(KE-1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_in(KE  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_in(KE  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_in(KE  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_in(KE  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_in(KE  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_in(KE  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_in(KE  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_in(KE  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_in(KE  ,i  ,j  )
                qa_lo = fact(1, 1, 1) * phi_lo(KE  ,i+1,j+1) &
                      + fact(1,-1, 1) * phi_lo(KE  ,i-1,j+1) &
                      + fact(1, 1,-1) * phi_lo(KE  ,i+1,j-1) &
                      + fact(1,-1,-1) * phi_lo(KE  ,i-1,j-1) &
                      + fact(1, 1, 0) * phi_lo(KE  ,i+1,j  ) &
                      + fact(1,-1, 0) * phi_lo(KE  ,i-1,j  ) &
                      + fact(1, 0, 1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(1, 0,-1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(1, 0, 0) * phi_lo(KE  ,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(KE  ,i+1,j+1) &
                      + fact(0,-1, 1) * phi_lo(KE  ,i-1,j+1) &
                      + fact(0, 1,-1) * phi_lo(KE  ,i+1,j-1) &
                      + fact(0,-1,-1) * phi_lo(KE  ,i-1,j-1) &
                      + fact(0, 1, 0) * phi_lo(KE  ,i+1,j  ) &
                      + fact(0,-1, 0) * phi_lo(KE  ,i-1,j  ) &
                      + fact(0, 0, 1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(0, 0,-1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(0, 0, 0) * phi_lo(KE  ,i  ,j  )
                qb_lo = fact(1, 1, 1) * phi_lo(KE-1,i-1,j-1) &
                      + fact(1,-1, 1) * phi_lo(KE-1,i+1,j-1) &
                      + fact(1, 1,-1) * phi_lo(KE-1,i-1,j+1) &
                      + fact(1,-1,-1) * phi_lo(KE-1,i+1,j+1) &
                      + fact(1, 1, 0) * phi_lo(KE-1,i-1,j  ) &
                      + fact(1,-1, 0) * phi_lo(KE-1,i+1,j  ) &
                      + fact(1, 0, 1) * phi_lo(KE-1,i  ,j-1) &
                      + fact(1, 0,-1) * phi_lo(KE-1,i  ,j+1) &
                      + fact(1, 0, 0) * phi_lo(KE-1,i  ,j  ) &
                      + fact(0, 1, 1) * phi_lo(KE  ,i-1,j-1) &
                      + fact(0,-1, 1) * phi_lo(KE  ,i+1,j-1) &
                      + fact(0, 1,-1) * phi_lo(KE  ,i-1,j+1) &
                      + fact(0,-1,-1) * phi_lo(KE  ,i+1,j+1) &
                      + fact(0, 1, 0) * phi_lo(KE  ,i-1,j  ) &
                      + fact(0,-1, 0) * phi_lo(KE  ,i+1,j  ) &
                      + fact(0, 0, 1) * phi_lo(KE  ,i  ,j-1) &
                      + fact(0, 0,-1) * phi_lo(KE  ,i  ,j+1) &
                      + fact(0, 0, 0) * phi_lo(KE  ,i  ,j  )

                qmax = max( &
                     phi_in(KE,i,j), qa_in, qb_in, &
                     phi_lo(KE,i,j), qa_lo, qb_lo  )
                qmin = min( &
                     phi_in(KE,i,j), qa_in, qb_in, &
                     phi_lo(KE,i,j), qa_lo, qb_lo  )
                qjpls(KE,i,j) = ( qmax - phi_lo(KE,i,j) ) * DENS(KE,i,j)
                qjmns(KE,i,j) = ( phi_lo(KE,i,j) - qmin ) * DENS(KE,i,j)
             end do
             end do
             !$acc end parallel loop
          end if

       else

          if ( twoD ) then
             i = IS
             !$omp parallel do private(j,k,qmax,qmin) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
             do k = KS+1, max( KE-1, KS ) ! max(): keep the trip count non-negative (as in the collapsed variants)
#ifdef DEBUG
                call CHECK( __LINE__, phi_in(k  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k-1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k+1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(k  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k-1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k+1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j-1) )
#endif
                qmax = max( phi_in(k  ,i  ,j  ), &
                            phi_in(k+1,i  ,j  ), &
                            phi_in(k-1,i  ,j  ), &
                            phi_in(k  ,i  ,j+1), &
                            phi_in(k  ,i  ,j-1), &
                            phi_lo(k  ,i  ,j  ), &
                            phi_lo(k+1,i  ,j  ), &
                            phi_lo(k-1,i  ,j  ), &
                            phi_lo(k  ,i  ,j+1), &
                            phi_lo(k  ,i  ,j-1) )
                qmin = min( phi_in(k  ,i  ,j  ), &
                            phi_in(k+1,i  ,j  ), &
                            phi_in(k-1,i  ,j  ), &
                            phi_in(k  ,i  ,j+1), &
                            phi_in(k  ,i  ,j-1), &
                            phi_lo(k  ,i  ,j  ), &
                            phi_lo(k+1,i  ,j  ), &
                            phi_lo(k-1,i  ,j  ), &
                            phi_lo(k  ,i  ,j+1), &
                            phi_lo(k  ,i  ,j-1) )
                qjpls(k,i,j) = ( qmax - phi_lo(k,i,j) ) * DENS(k,i,j)
                qjmns(k,i,j) = ( phi_lo(k,i,j) - qmin ) * DENS(k,i,j)
             enddo
             enddo
             !$acc end kernels
#ifdef DEBUG
             k = IUNDEF; j = IUNDEF
#endif
             !$omp parallel do private(j,qmax,qmin) OMP_SCHEDULE_
             !$acc kernels
             do j = JJS, JJE
#ifdef DEBUG
                call CHECK( __LINE__, phi_in(KS  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KS+1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KS  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(KS  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KS+1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j-1) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KE-1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KE-1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j-1) )
#endif
                qmax = max( phi_in(KS  ,i  ,j  ), &
                            phi_in(KS+1,i  ,j  ), &
                            phi_in(KS  ,i  ,j+1), &
                            phi_in(KS  ,i  ,j-1), &
                            phi_lo(KS  ,i  ,j  ), &
                            phi_lo(KS+1,i  ,j  ), &
                            phi_lo(KS  ,i  ,j+1), &
                            phi_lo(KS  ,i  ,j-1) )
                qmin = min( phi_in(KS  ,i  ,j  ), &
                            phi_in(KS+1,i  ,j  ), &
                            phi_in(KS  ,i  ,j+1), &
                            phi_in(KS  ,i  ,j-1), &
                            phi_lo(KS  ,i  ,j  ), &
                            phi_lo(KS+1,i  ,j  ), &
                            phi_lo(KS  ,i  ,j+1), &
                            phi_lo(KS  ,i  ,j-1) )
                qjmns(KS,i,j) = ( phi_lo(KS,i,j) - qmin ) * DENS(KS,i,j)
                qjpls(KS,i,j) = ( qmax - phi_lo(KS,i,j) ) * DENS(KS,i,j)

                qmax = max( phi_in(KE  ,i  ,j  ), &
                            phi_in(KE-1,i  ,j  ), &
                            phi_in(KE  ,i  ,j+1), &
                            phi_in(KE  ,i  ,j-1), &
                            phi_lo(KE  ,i  ,j  ), &
                            phi_lo(KE-1,i  ,j  ), &
                            phi_lo(KE  ,i  ,j+1), &
                            phi_lo(KE  ,i  ,j-1) )
                qmin = min( phi_in(KE  ,i  ,j  ), &
                            phi_in(KE-1,i  ,j  ), &
                            phi_in(KE  ,i  ,j+1), &
                            phi_in(KE  ,i  ,j-1), &
                            phi_lo(KE  ,i  ,j  ), &
                            phi_lo(KE-1,i  ,j  ), &
                            phi_lo(KE  ,i  ,j+1), &
                            phi_lo(KE  ,i  ,j-1) )
                qjpls(KE,i,j) = ( qmax - phi_lo(KE,i,j) ) * DENS(KE,i,j)
                qjmns(KE,i,j) = ( phi_lo(KE,i,j) - qmin ) * DENS(KE,i,j)
             enddo
             !$acc end kernels
#ifdef DEBUG
             k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
          else
             !$omp parallel do private(i,j,k,qmax,qmin) OMP_SCHEDULE_ collapse(2)
             !$acc kernels
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS+1, max( KE-1, KS ) ! max(): no negative trip count in the collapsed loop
#ifdef DEBUG
                call CHECK( __LINE__, phi_in(k  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k-1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k+1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(k  ,i-1,j  ) )
                call CHECK( __LINE__, phi_in(k  ,i+1,j  ) )
                call CHECK( __LINE__, phi_in(k  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(k  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k-1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k+1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(k  ,i-1,j  ) )
                call CHECK( __LINE__, phi_lo(k  ,i+1,j  ) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(k  ,i  ,j-1) )
#endif
                qmax = max( phi_in(k  ,i  ,j  ), &
                            phi_in(k+1,i  ,j  ), &
                            phi_in(k-1,i  ,j  ), &
                            phi_in(k  ,i+1,j  ), &
                            phi_in(k  ,i-1,j  ), &
                            phi_in(k  ,i  ,j+1), &
                            phi_in(k  ,i  ,j-1), &
                            phi_lo(k  ,i  ,j  ), &
                            phi_lo(k+1,i  ,j  ), &
                            phi_lo(k-1,i  ,j  ), &
                            phi_lo(k  ,i+1,j  ), &
                            phi_lo(k  ,i-1,j  ), &
                            phi_lo(k  ,i  ,j+1), &
                            phi_lo(k  ,i  ,j-1) )
                qmin = min( phi_in(k  ,i  ,j  ), &
                            phi_in(k+1,i  ,j  ), &
                            phi_in(k-1,i  ,j  ), &
                            phi_in(k  ,i-1,j  ), &
                            phi_in(k  ,i+1,j  ), &
                            phi_in(k  ,i  ,j+1), &
                            phi_in(k  ,i  ,j-1), &
                            phi_lo(k  ,i  ,j  ), &
                            phi_lo(k+1,i  ,j  ), &
                            phi_lo(k-1,i  ,j  ), &
                            phi_lo(k  ,i-1,j  ), &
                            phi_lo(k  ,i+1,j  ), &
                            phi_lo(k  ,i  ,j+1), &
                            phi_lo(k  ,i  ,j-1) )
                qjpls(k,i,j) = ( qmax - phi_lo(k,i,j) ) * DENS(k,i,j)
                qjmns(k,i,j) = ( phi_lo(k,i,j) - qmin ) * DENS(k,i,j)
             enddo
             enddo
             enddo
             !$acc end kernels
#ifdef DEBUG
             k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
             !$omp parallel do private(i,j,qmax,qmin) OMP_SCHEDULE_ collapse(2)
             !$acc kernels
             do j = JJS, JJE
             do i = IIS, IIE
#ifdef DEBUG
                call CHECK( __LINE__, phi_in(KS  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KS+1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KS  ,i-1,j  ) )
                call CHECK( __LINE__, phi_in(KS  ,i+1,j  ) )
                call CHECK( __LINE__, phi_in(KS  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(KS  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KS+1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KS  ,i-1,j  ) )
                call CHECK( __LINE__, phi_lo(KS  ,i+1,j  ) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(KS  ,i  ,j-1) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KE-1,i  ,j  ) )
                call CHECK( __LINE__, phi_in(KE  ,i-1,j  ) )
                call CHECK( __LINE__, phi_in(KE  ,i+1,j  ) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j+1) )
                call CHECK( __LINE__, phi_in(KE  ,i  ,j-1) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KE-1,i  ,j  ) )
                call CHECK( __LINE__, phi_lo(KE  ,i-1,j  ) )
                call CHECK( __LINE__, phi_lo(KE  ,i+1,j  ) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j+1) )
                call CHECK( __LINE__, phi_lo(KE  ,i  ,j-1) )
#endif
                qmax = max( phi_in(KS  ,i  ,j  ), &
                            phi_in(KS+1,i  ,j  ), &
                            phi_in(KS  ,i+1,j  ), &
                            phi_in(KS  ,i-1,j  ), &
                            phi_in(KS  ,i  ,j+1), &
                            phi_in(KS  ,i  ,j-1), &
                            phi_lo(KS  ,i  ,j  ), &
                            phi_lo(KS+1,i  ,j  ), &
                            phi_lo(KS  ,i+1,j  ), &
                            phi_lo(KS  ,i-1,j  ), &
                            phi_lo(KS  ,i  ,j+1), &
                            phi_lo(KS  ,i  ,j-1) )
                qmin = min( phi_in(KS  ,i  ,j  ), &
                            phi_in(KS+1,i  ,j  ), &
                            phi_in(KS  ,i+1,j  ), &
                            phi_in(KS  ,i-1,j  ), &
                            phi_in(KS  ,i  ,j+1), &
                            phi_in(KS  ,i  ,j-1), &
                            phi_lo(KS  ,i  ,j  ), &
                            phi_lo(KS+1,i  ,j  ), &
                            phi_lo(KS  ,i+1,j  ), &
                            phi_lo(KS  ,i-1,j  ), &
                            phi_lo(KS  ,i  ,j+1), &
                            phi_lo(KS  ,i  ,j-1) )
                qjmns(KS,i,j) = ( phi_lo(KS,i,j) - qmin ) * DENS(KS,i,j)
                qjpls(KS,i,j) = ( qmax - phi_lo(KS,i,j) ) * DENS(KS,i,j)

                qmax = max( phi_in(KE  ,i  ,j  ), &
                            phi_in(KE-1,i  ,j  ), &
                            phi_in(KE  ,i+1,j  ), &
                            phi_in(KE  ,i-1,j  ), &
                            phi_in(KE  ,i  ,j+1), &
                            phi_in(KE  ,i  ,j-1), &
                            phi_lo(KE  ,i  ,j  ), &
                            phi_lo(KE-1,i  ,j  ), &
                            phi_lo(KE  ,i+1,j  ), &
                            phi_lo(KE  ,i-1,j  ), &
                            phi_lo(KE  ,i  ,j+1), &
                            phi_lo(KE  ,i  ,j-1) )
                qmin = min( phi_in(KE  ,i  ,j  ), &
                            phi_in(KE-1,i  ,j  ), &
                            phi_in(KE  ,i-1,j  ), &
                            phi_in(KE  ,i+1,j  ), &
                            phi_in(KE  ,i  ,j+1), &
                            phi_in(KE  ,i  ,j-1), &
                            phi_lo(KE  ,i  ,j  ), &
                            phi_lo(KE-1,i  ,j  ), &
                            phi_lo(KE  ,i-1,j  ), &
                            phi_lo(KE  ,i+1,j  ), &
                            phi_lo(KE  ,i  ,j+1), &
                            phi_lo(KE  ,i  ,j-1) )
                qjpls(KE,i,j) = ( qmax - phi_lo(KE,i,j) ) * DENS(KE,i,j)
                qjmns(KE,i,j) = ( phi_lo(KE,i,j) - qmin ) * DENS(KE,i,j)
             enddo
             enddo
             !$acc end kernels
#ifdef DEBUG
             k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
          end if

       end if

       !--- incoming flux limitation factor (0-1)
       !$omp parallel do private(i,j,k,zerosw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, pjpls(k,i,j) )
          call CHECK( __LINE__, qjpls(k,i,j) )
#endif
          ! if pjpls == 0, zerosw = 1 and rjpls = 0
          zerosw = 0.5_RP - sign( 0.5_RP, pjpls(k,i,j)-EPSILON )
          rjpls(k,i,j) = min( 1.0_RP, qjpls(k,i,j) * ( 1.0_RP-zerosw ) / ( pjpls(k,i,j)-zerosw ) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !--- outgoing flux limitation factor (0-1)
       !$omp parallel do private(i,j,k,zerosw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, pjmns(k,i,j) )
          call CHECK( __LINE__, qjmns(k,i,j) )
#endif
          ! if pjmns == 0, zerosw = 1 and rjmns = 0
          zerosw = 0.5_RP - sign( 0.5_RP, pjmns(k,i,j)-EPSILON )
          rjmns(k,i,j) = min( 1.0_RP, qjmns(k,i,j) * ( 1.0_RP-zerosw ) / ( pjmns(k,i,j)-zerosw ) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    enddo
    enddo

    call COMM_vars8( rjpls(:,:,:), 1 )
    call COMM_vars8( rjmns(:,:,:), 2 )
    call COMM_wait ( rjpls(:,:,:), 1 )
    call COMM_wait ( rjmns(:,:,:), 2 )

    ! the factors of the held column (row) of a momentum are those of the cell next to it
    if ( stg == XDIR .and. ( .not. TwoD ) .and. ( .not. PRC_HAS_E ) ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          rjpls(k,IE,j) = rjpls(k,max(IE-1,IS-1),j)
          rjmns(k,IE,j) = rjmns(k,max(IE-1,IS-1),j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( stg == YDIR .and. ( .not. PRC_HAS_N ) ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          rjpls(k,i,JE) = rjpls(k,i,max(JE-1,JS-1))
          rjmns(k,i,JE) = rjmns(k,i,max(JE-1,JS-1))
       enddo
       enddo
       !$acc end kernels
    end if

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !--- update high order flux with antidiffusive flux
       ! (stagger = ZDIR: the face KE-1 is the upper face of the cell KE-1 and has no cell above; below)
       kee = KE-1
       if ( stg == ZDIR ) kee = KE-2
       !$omp parallel do private(i,j,k,dirsw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS , kee
#ifdef DEBUG
          call CHECK( __LINE__, qflx_anti(k,i,j,ZDIR) )
          call CHECK( __LINE__, rjpls(k  ,i,j) )
          call CHECK( __LINE__, rjpls(k+1,i,j) )
          call CHECK( __LINE__, rjmns(k  ,i,j) )
          call CHECK( __LINE__, rjmns(k+1,i,j) )
#endif
          ! if qflx_anti > 0, dirsw = 1
          dirsw = 0.5_RP + sign( 0.5_RP, qflx_anti(k,i,j,ZDIR) )
          qflx_anti(k,i,j,ZDIR) = qflx_anti(k,i,j,ZDIR) &
                 * ( 1.0_RP &
                   - min( rjpls(k+1,i,j),rjmns(k  ,i,j) ) * (          dirsw ) &
                   - min( rjpls(k  ,i,j),rjmns(k+1,i,j) ) * ( 1.0_RP - dirsw ) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JJS, JJE
       do i = IIS, IIE
#ifdef DEBUG
          call CHECK( __LINE__, qflx_anti(KE,i,j,ZDIR) )
          call CHECK( __LINE__, rjpls(KE  ,i,j) )
          call CHECK( __LINE__, rjmns(KE  ,i,j) )
#endif
          qflx_anti(KS-1,i,j,ZDIR) = 0.0_RP ! bottom boundary
          qflx_anti(KE  ,i,j,ZDIR) = 0.0_RP ! top    boundary
       enddo
       enddo
       !$acc end kernels
       if ( stg == ZDIR ) then
          ! the boundary faces of the staggered cells KS and KE-1: limited by the factors of the one cell
          !$omp parallel do private(i,j,dirsw) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = IIS, IIE
             dirsw = 0.5_RP + sign( 0.5_RP, qflx_hi(KS-1,i,j,ZDIR) - qflx_lo(KS-1,i,j,ZDIR) )
             qflx_anti(KS-1,i,j,ZDIR) = ( qflx_hi(KS-1,i,j,ZDIR) - qflx_lo(KS-1,i,j,ZDIR) ) &
                    * ( 1.0_RP - rjpls(KS,i,j) * dirsw - rjmns(KS,i,j) * ( 1.0_RP - dirsw ) )
             dirsw = 0.5_RP + sign( 0.5_RP, qflx_anti(KE-1,i,j,ZDIR) )
             qflx_anti(KE-1,i,j,ZDIR) = qflx_anti(KE-1,i,j,ZDIR) &
                    * ( 1.0_RP - rjmns(KE-1,i,j) * dirsw - rjpls(KE-1,i,j) * ( 1.0_RP - dirsw ) )
          enddo
          enddo
          !$acc end kernels
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       if ( .not. TwoD ) then
          if ( IIS == IS ) then
             ijs = IIS-1
          else
             ijs = IIS
          end if

          !$omp parallel do private(i,j,k,dirsw) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JJS, JJE
          do i = ijs, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_anti(k,i,j,XDIR) )
             call CHECK( __LINE__, rjpls(k,i  ,j) )
             call CHECK( __LINE__, rjpls(k,i+1,j) )
             call CHECK( __LINE__, rjmns(k,i  ,j) )
             call CHECK( __LINE__, rjmns(k,i+1,j) )
#endif
             ! if qflx_anti > 0, dirsw = 1
             dirsw = 0.5_RP + sign( 0.5_RP, qflx_anti(k,i,j,XDIR) )
             qflx_anti(k,i,j,XDIR) = qflx_anti(k,i,j,XDIR) &
                 * ( 1.0_RP &
                   - min( rjpls(k,i+1,j),rjmns(k,i  ,j) ) * (          dirsw ) &
                   - min( rjpls(k,i  ,j),rjmns(k,i+1,j) ) * ( 1.0_RP - dirsw ) )
          enddo
          enddo
          enddo
          !$acc end kernels
#ifdef DEBUG
          k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       end if

       if ( JJS == JS ) then
          ijs = JJS-1
       else
          ijs = JJS
       end if
       !$omp parallel do private(i,j,k,dirsw) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = ijs, JJE
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, qflx_anti(k,i,j,YDIR) )
          call CHECK( __LINE__, rjpls(k,i,j+1) )
          call CHECK( __LINE__, rjpls(k,i,j  ) )
          call CHECK( __LINE__, rjmns(k,i,j  ) )
          call CHECK( __LINE__, rjmns(k,i,j+1) )
#endif
          ! if qflx_anti > 0, dirsw = 1
          dirsw = 0.5_RP + sign( 0.5_RP, qflx_anti(k,i,j,YDIR) )
          qflx_anti(k,i,j,YDIR) = qflx_anti(k,i,j,YDIR) &
                 * ( 1.0_RP &
                   - min( rjpls(k,i,j+1),rjmns(k,i,j  ) ) * (          dirsw ) &
                   - min( rjpls(k,i,j  ),rjmns(k,i,j+1) ) * ( 1.0_RP - dirsw ) )
       enddo
       enddo
       enddo
       !$acc end kernels
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    enddo
    enddo

    !$acc end data

    return
  end subroutine ATMOS_DYN_fvm_fct

  !-----------------------------------------------------------------------------
  ! private procedure
  !> get factor for FCT: the weights of the values qa and qb along the stream (flag_vect).
  !! qa is the value at the point s (ru, rv, rw) / max(|ru|, |rv|, |rw|) from the centre of the cell, s the sign of
  !! rw (the point in the direction of the flow, at the level k+1 when w is dominant), interpolated from the 3x3x3
  !! neighbours; qb is the value at the opposite point. fact(dk,di,dj) is the weight of the neighbour at (k+dk, i+di,
  !! j+dj) in qa and of that at (k-dk, i-di, j-dj) in qb: the horizontal side of every term, at the level k as at
  !! the level k+1, is that of the sign of u (v) relative to w, so that the weights of the mirror image of a flow are
  !! the mirror images of its weights (issue #3889). The side is taken once from the signs of the components, also
  !! for +0 and -0 (sign(1, -0) may be -1 or 1 by the processor: both give the same bounds, as s swaps qa and qb).
  !! In each group of the terms of the same kind (the corners, the edges in x, the edges in y at a level) at most one
  !! weight is not zero, so that the sums in a fixed order of the groups are bitwise mirror symmetric.
  subroutine get_fact_fct( &
       fact, &
       rw, ru, rv )
    use scale_const, only: &
       EPSILON => CONST_EPS
    implicit none
    !$acc routine seq
    real(RP), intent(out) :: fact(0:1,-1:1,-1:1)
    real(RP), intent(in)  :: rw, ru, rv

    real(RP) :: sgnw                      ! the sign of w
    real(RP) :: xp, xm, yp, ym            ! 1 for the side +1 (-1) in x and in y, 0 otherwise
    real(RP) :: ugev, ugew, vgew          ! u>=v, u>=w, v>=w
    real(RP) :: umax, vmax, wmax
    real(RP) :: vu, wu, uv, wv, uw, vw    ! |v/u|, |w/u|, ....
    real(RP) :: uzero, vzero, wzero
    real(RP) :: fx, fy, fxy, fxz, fyz, fxyz
    !---------------------------------------------------------------------------

    ugev = sign(0.5_RP, abs(ru)-abs(rv)) + 0.5_RP ! u >= v
    ugew = sign(0.5_RP, abs(ru)-abs(rw)) + 0.5_RP ! u >= w
    vgew = sign(0.5_RP, abs(rv)-abs(rw)) + 0.5_RP ! v >= w

    uzero = sign(0.5_RP,abs(ru)-EPSILON) - 0.5_RP
    vzero = sign(0.5_RP,abs(rv)-EPSILON) - 0.5_RP
    wzero = sign(0.5_RP,abs(rw)-EPSILON) - 0.5_RP

    ! the sides in x and in y of the point of qa: those of the signs of u and v relative to w
    sgnw = sign(1.0_RP, rw)
    xp = 0.5_RP + sign(0.5_RP, ru) * sgnw
    xm = 1.0_RP - xp
    yp = 0.5_RP + sign(0.5_RP, rv) * sgnw
    ym = 1.0_RP - yp

    wu = abs( rw / ( ru+uzero ) * ( 1.0_RP+uzero ) )
    vu = abs( rv / ( ru+uzero ) * ( 1.0_RP+uzero ) )
    uv = abs( ru / ( rv+vzero ) * ( 1.0_RP+vzero ) )
    wv = abs( rw / ( rv+vzero ) * ( 1.0_RP+vzero ) )
    uw = abs( ru / ( rw+wzero ) * ( 1.0_RP+wzero ) )
    vw = abs( rv / ( rw+wzero ) * ( 1.0_RP+wzero ) )

    umax  = ugev * ugew * ( 1.0_RP+uzero ) ! u == max(u,v,w)
    vmax  = (1.0_RP-ugev) * vgew           ! v == max(u,v,w)
    wmax  = 1.0_RP - ugev * ugew - vmax    ! w == max(u,v,w)

    fact(0, 0, 0) = - ugev * ugew * uzero  ! 1.0 if max(u,v,w) < epsilon

    fact(1, 0, 0) = wmax * (1.0_RP-uw) * (1.0_RP-vw)

    ! the weights of the kinds of the terms: the edge in x and in y at the level k, the corner at the level k, the
    ! edges in x and in y at the level k+1 and the corner at the level k+1
    fx   = umax * (1.0_RP-vu) * (1.0_RP-wu)
    fy   = vmax * (1.0_RP-uv) * (1.0_RP-wv)
    fxy  = (1.0_RP-wmax) * ( ugev * vu * (1.0_RP-wu) + (1.0_RP-ugev) * uv * (1.0_RP-wv) )
    fxz  = (1.0_RP-vmax) * ( ugew * wu * (1.0_RP-vu) + (1.0_RP-ugew) * uw * (1.0_RP-vw) )
    fyz  = (1.0_RP-umax) * ( vgew * wv * (1.0_RP-uv) + (1.0_RP-vgew) * vw * (1.0_RP-uw) )
    fxyz = umax * vu*wu + vmax * uv*wv + wmax * uw*vw

    fact(0, 1, 0) = xp * fx
    fact(0,-1, 0) = xm * fx
    fact(0, 0, 1) = yp * fy
    fact(0, 0,-1) = ym * fy

    fact(0, 1, 1) = xp * yp * fxy
    fact(0,-1, 1) = xm * yp * fxy
    fact(0, 1,-1) = xp * ym * fxy
    fact(0,-1,-1) = xm * ym * fxy

    fact(1, 1, 0) = xp * fxz
    fact(1,-1, 0) = xm * fxz
    fact(1, 0, 1) = yp * fyz
    fact(1, 0,-1) = ym * fyz

    fact(1, 1, 1) = xp * yp * fxyz
    fact(1,-1, 1) = xm * yp * fxyz
    fact(1, 1,-1) = xp * ym * fxyz
    fact(1,-1,-1) = xm * ym * fxyz

    return
  end subroutine get_fact_fct

end module scale_atmos_dyn_fvm_fct
