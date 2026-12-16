!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics / density nudging of the column-mass anomaly
!!
!! @par Description
!!          Nudging of the density in the buffer that acts on the column-integrated mass
!!          minus its domain mean (ATMOS_BOUNDARY_DENS_COLUMN, issue #3725), used with
!!          the relaxation of the total mass (ATMOS_BOUNDARY_DENS_ADJUST_MASS).
!!
!!          The full coefficient a of the density nudging (DAMP_alpha_DENS) is split into
!!          a column part a_c(i,j) = min_k a(k,i,j), constant in each column (the lateral
!!          buffer), and a level-wise part a_l = a - a_c (the upper sponge above the lateral
!!          part). With e = DENS - DAMP_DENS, the column deviation D = sum_k e dz, and the
!!          weight w = REF_dens / sum_k( REF_dens dz ), the tendency is
!!
!!            N = - a_c S[ w ( D - Dbar ) ] - a_l S[ e ],
!!
!!          where S[g] = g - smoother(g) is the operator of the existing density nudging
!!          (BND_SMOOTHER_FACT). Dbar is chosen so that the volume integral of N over the
!!          domain is zero: Dbar = sum( V Rt ) / sum( V R2 ), Rt = a_c S[ w D ] + a_l S[ e ],
!!          R2 = a_c S[ w ], and N = - ( Rt - Dbar R2 ). The sums are reproducible
!!          (STATISTICS_total with reproducible), independent of the process decomposition.
!!          The weight of the mass of the tracers added by their nudging to the density uses only a_l
!!          (ATMOS_DYN_denscol_alpha_level), since the column part does not relax the local density.
!!
!!          The tendency is calculated on the inner cells; the weights and the column deviation
!!          use one halo cell in each horizontal direction. At the boundaries of the domain (not
!!          periodic), where the reference density is not defined in the halo, the weights of the
!!          halo columns are those of the adjacent inner columns.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_denscol
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_denscol_setup
  public :: ATMOS_DYN_denscol_finalize
  public :: ATMOS_DYN_denscol_weight
  public :: ATMOS_DYN_denscol_keep_weight
  public :: ATMOS_DYN_denscol_tend
  public :: ATMOS_DYN_denscol_alpha_level
  public :: ATMOS_DYN_denscol_request_log

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical, public :: ATMOS_DYN_denscol_enabled = .false. !< the density nudging is of the column-mass anomaly

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  real(RP), private, allocatable :: acol(:,:)    !< column part of the coefficient a_c [1/s]
  real(RP), private, allocatable :: dz  (:,:,:)  !< thickness of the cells [m]
  real(RP), private, allocatable :: vol (:,:,:)  !< volume of the cells [m3]
  real(RP), private, allocatable :: wn  (:,:,:)  !< weight w = REF_dens / sum_k( REF_dens dz ) [1/m]
  real(RP), private, allocatable :: r2  (:,:,:)  !< R2 = a_c S[w] [1/m/s]
  real(RP), private, allocatable :: dcol(:,:)    !< column deviation D [kg/m2]
  real(RP), private, allocatable :: csum(:,:)    !< column integral of the reference density sum_k( REF_dens dz ) [kg/m2]

  real(DP), private :: s2        = 0.0_DP  !< sum( V R2 ) [m2/s]
  logical,  private :: log_next  = .false. !< report the sums at the next call of ATMOS_DYN_denscol_tend
  logical,  private :: weight_valid = .false. !< the weights, R2 and s2 have been calculated
  logical,  private :: weight_keep  = .false. !< the next ATMOS_DYN_denscol_weight may keep them (ATMOS_DYN_denscol_keep_weight)

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  !! the coefficient is that of the density nudging (constant in time); its halo must be filled
  subroutine ATMOS_DYN_denscol_setup( &
       alpha, FZ, VOL_in )
    implicit none
    real(RP), intent(in) :: alpha (  KA,IA,JA) !< coefficient of the density nudging [1/s]
    real(RP), intent(in) :: FZ    (0:KA,IA,JA) !< height of the faces [m]
    real(RP), intent(in) :: VOL_in(  KA,IA,JA) !< volume of the cells [m3]

    integer  :: k, i, j
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_denscol_setup",*) 'Setup'
    LOG_INFO("ATMOS_DYN_denscol_setup",*) 'The density nudging acts on the column-mass anomaly (ATMOS_BOUNDARY_DENS_COLUMN)'

    call ATMOS_DYN_denscol_finalize

    allocate( acol(IA,JA) )
    allocate( dz  (KA,IA,JA) )
    allocate( vol (KA,IA,JA) )
    allocate( wn  (KA,IA,JA) )
    allocate( r2  (KA,IA,JA) )
    allocate( dcol(IA,JA) )
    allocate( csum(IA,JA) )

    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    do j = 1, JA
    do i = 1, IA
       acol(i,j) = alpha(KS,i,j)
       dcol(i,j) = 0.0_RP
       csum(i,j) = 0.0_RP
    enddo
    enddo

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    do j = 1, JA
    do i = 1, IA
    do k = KS+1, KE
       acol(i,j) = min( acol(i,j), alpha(k,i,j) )
    enddo
    enddo
    enddo

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       dz  (k,i,j) = 0.0_RP
       vol (k,i,j) = VOL_in(k,i,j)
       wn  (k,i,j) = 0.0_RP
       r2  (k,i,j) = 0.0_RP
    enddo
    enddo
    enddo

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       dz(k,i,j) = FZ(k,i,j) - FZ(k-1,i,j)
    enddo
    enddo
    enddo

    !$acc enter data copyin(acol, dz, vol, wn, r2, dcol, csum)

    s2       = 0.0_DP
    log_next = .true.
    weight_valid = .false.
    weight_keep  = .false.
    ATMOS_DYN_denscol_enabled = .true.

    return
  end subroutine ATMOS_DYN_denscol_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  subroutine ATMOS_DYN_denscol_finalize
    implicit none
    !---------------------------------------------------------------------------

    if ( allocated( acol ) ) then
       !$acc exit data delete(acol, dz, vol, wn, r2, dcol, csum)
       deallocate( acol )
       deallocate( dz )
       deallocate( vol )
       deallocate( wn )
       deallocate( r2 )
       deallocate( dcol )
       deallocate( csum )
    end if

    s2       = 0.0_DP
    log_next = .false.
    weight_valid = .false.
    weight_keep  = .false.
    ATMOS_DYN_denscol_enabled = .false.

    return
  end subroutine ATMOS_DYN_denscol_finalize

  !-----------------------------------------------------------------------------
  !> Report the sums at the next call of ATMOS_DYN_denscol_tend (e.g., after new boundary data);
  !! to be called in all the processes
  subroutine ATMOS_DYN_denscol_request_log
    implicit none
    !---------------------------------------------------------------------------

    log_next = .true.

    return
  end subroutine ATMOS_DYN_denscol_request_log

  !-----------------------------------------------------------------------------
  !> Declare whether the reference density given to the next call of ATMOS_DYN_denscol_weight is the same
  !! as that of its previous call, so that the weights, R2 and its sum s2 (a global sum) may be kept (issue #3727).
  !! The declaration is used only by the next call of ATMOS_DYN_denscol_weight and cleared there:
  !! a caller that does not declare it gets the weights calculated at every call.
  !! To be called in all the processes with the same value
  subroutine ATMOS_DYN_denscol_keep_weight( &
       keep )
    implicit none
    logical, intent(in) :: keep !< the reference density is unchanged since the previous call of ATMOS_DYN_denscol_weight
    !---------------------------------------------------------------------------

    weight_keep = keep

    return
  end subroutine ATMOS_DYN_denscol_keep_weight

  !-----------------------------------------------------------------------------
  !> Weights of the distribution in the columns, from the current reference density,
  !! and R2 = a_c S[w] and its sum; once per call of the large time step.
  !! They are kept when ATMOS_DYN_denscol_keep_weight has declared the reference density unchanged
  subroutine ATMOS_DYN_denscol_weight( &
       REF_dens, fact, TwoD )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_HAS_W, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_N
    use scale_statistics, only: &
       STATISTICS_total
    implicit none
    real(RP), intent(in) :: REF_dens(KA,IA,JA) !< density of the reference state (with halo, except at the boundaries of the domain)
    real(RP), intent(in) :: fact               !< factor of the horizontal smoother (BND_SMOOTHER_FACT)
    logical,  intent(in) :: TwoD

    real(RP) :: wmin
    integer  :: i0, i1, j0, j1
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    ! the reference density is unchanged since the previous call: the weights, R2 and s2 are kept
    if ( weight_keep .and. weight_valid ) then
       weight_keep = .false.
       return
    end if

    call PROF_rapstart("DYN_Denscol", 2)

    ! the columns where the reference density is defined: the inner columns and the halo columns of the neighbours
    if ( TwoD ) then
       i0 = IS
       i1 = IE
    else
       i0 = merge( IS-1, IS, PRC_HAS_W )
       i1 = merge( IE+1, IE, PRC_HAS_E )
    end if
    j0 = merge( JS-1, JS, PRC_HAS_S )
    j1 = merge( JE+1, JE, PRC_HAS_N )

    !$acc wait

    !$acc data copyin(REF_dens)

    ! column integral of the reference density
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = j0, j1
    do i = i0, i1
       csum(i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop collapse(2) independent
    do j = j0, j1
    do i = i0, i1
    !$acc loop seq
    do k = KS, KE
       csum(i,j) = csum(i,j) + REF_dens(k,i,j) * dz(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    wmin = huge(0.0_RP)
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2) reduction(min:wmin)
    !$acc parallel loop collapse(2) reduction(min:wmin)
    do j = j0, j1
    do i = i0, i1
       wmin = min( wmin, csum(i,j) )
    enddo
    enddo

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = j0, j1
    do i = i0, i1
    do k = KS, KE
       if ( csum(i,j) > 0.0_RP ) then
          wn(k,i,j) = REF_dens(k,i,j) / csum(i,j)
       else
          wn(k,i,j) = 0.0_RP
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    ! the halo columns outside the domain: the weights of the adjacent inner columns
    if ( .not. TwoD .and. .not. PRC_HAS_W ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          wn(k,IS-1,j) = wn(k,IS,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( .not. TwoD .and. .not. PRC_HAS_E ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          wn(k,IE+1,j) = wn(k,IE,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( .not. PRC_HAS_S ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          wn(k,i,JS-1) = wn(k,i,JS)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( .not. PRC_HAS_N ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels
       do i = IS, IE
       do k = KS, KE
          wn(k,i,JE+1) = wn(k,i,JE)
       enddo
       enddo
       !$acc end kernels
    end if

    !$acc end data

    if ( wmin <= 0.0_RP ) then
       LOG_ERROR("ATMOS_DYN_denscol_weight",*) 'The column integral of the reference density is not positive: ', wmin
       call PRC_abort
    end if

    if ( TwoD ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          r2(k,IS,j) = acol(IS,j) &
                     * ( wn(k,IS,j) &
                       - ( wn(k,IS,j-1) + wn(k,IS,j+1) - wn(k,IS,j)*2.0_RP ) &
                       * 0.25_RP * fact )
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          r2(k,i,j) = acol(i,j) &
                    * ( wn(k,i,j) &
                      - ( wn(k,i-1,j) + wn(k,i+1,j) + wn(k,i,j-1) + wn(k,i,j+1) - wn(k,i,j)*4.0_RP ) &
                      * 0.125_RP * fact )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                           r2(:,:,:), 'DENS_COLUMN_R2',        & ! (in)
                           vol(:,:,:), 0.0_RP,                 & ! (in)
                           log_suppress = .true.,              & ! (in)
                           global       = .true.,              & ! (in)
                           sum          = s2,                  & ! (out)
                           reproducible = .true.               ) ! (in)

    if ( .not. ( s2 > 0.0_DP ) ) then
       LOG_ERROR("ATMOS_DYN_denscol_weight",*) 'The total of the column part of the density nudging is not positive: ', s2
       LOG_ERROR_CONT(*) 'ATMOS_BOUNDARY_DENS_COLUMN needs the density nudging in the lateral buffer'
       call PRC_abort
    end if

    weight_valid = .true.
    weight_keep  = .false.

    call PROF_rapend  ("DYN_Denscol", 2)

    return
  end subroutine ATMOS_DYN_denscol_weight

  !-----------------------------------------------------------------------------
  !> Tendency of the density nudging of the column-mass anomaly on the inner cells,
  !! N = - ( Rt - Dbar R2 ), whose volume integral over the domain is zero
  subroutine ATMOS_DYN_denscol_tend( &
       tend,                    &
       diff, alpha, fact, TwoD, &
       work,                    &
       dbar                     )
    use scale_statistics, only: &
       STATISTICS_total
    implicit none
    real(RP), intent(out) :: tend (KA,IA,JA) !< tendency of the density [kg/m3/s] (inner cells)
    real(RP), intent(in)  :: diff (KA,IA,JA) !< deviation of the density from the boundary data, DENS - DAMP_DENS (with one halo cell)
    real(RP), intent(in)  :: alpha(KA,IA,JA) !< coefficient of the density nudging [1/s]
    real(RP), intent(in)  :: fact            !< factor of the horizontal smoother (BND_SMOOTHER_FACT)
    logical,  intent(in)  :: TwoD
    real(RP), intent(out) :: work (KA,IA,JA) !< work: Rt
    real(DP), intent(out), optional :: dbar  !< Dbar [kg/m2]

    real(DP) :: s1, s1c, dbar_
    real(RP) :: ac
    integer  :: i0, i1
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    call PROF_rapstart("DYN_Denscol", 2)

    i0 = max(IS-1,1)
    i1 = min(IE+1,IA)

    !$acc wait

    !$acc data copyin(diff, alpha) copyout(tend, work)

    ! column deviation D
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS-1, JE+1
    do i = i0, i1
       dcol(i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    !$acc loop collapse(2) independent
    do j = JS-1, JE+1
    do i = i0, i1
    !$acc loop seq
    do k = KS, KE
       dcol(i,j) = dcol(i,j) + diff(k,i,j) * dz(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    if ( log_next ) then
       ! the column part of s1 alone (tend is used as work)
       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels
          do j = JS, JE
          do k = KS, KE
             tend(k,IS,j) = acol(IS,j) &
                          * ( wn(k,IS,j) * dcol(IS,j) &
                            - ( wn(k,IS,j-1) * dcol(IS,j-1) + wn(k,IS,j+1) * dcol(IS,j+1) - wn(k,IS,j) * dcol(IS,j) * 2.0_RP ) &
                            * 0.25_RP * fact )
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             tend(k,i,j) = acol(i,j) &
                         * ( wn(k,i,j) * dcol(i,j) &
                           - ( wn(k,i-1,j) * dcol(i-1,j) + wn(k,i+1,j) * dcol(i+1,j) &
                             + wn(k,i,j-1) * dcol(i,j-1) + wn(k,i,j+1) * dcol(i,j+1) - wn(k,i,j) * dcol(i,j) * 4.0_RP ) &
                           * 0.125_RP * fact )
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              tend(:,:,:), 'DENS_COLUMN_S1C',     & ! (in)
                              vol(:,:,:), 0.0_RP,                 & ! (in)
                              log_suppress = .true.,              & ! (in)
                              global       = .true.,              & ! (in)
                              sum          = s1c,                 & ! (out)
                              reproducible = .true.               ) ! (in)
    end if

    ! Rt = a_c S[w D] + a_l S[e]
    if ( TwoD ) then
       !$omp parallel do private(j,k,ac) OMP_SCHEDULE_
       !$acc kernels
       do j = JS, JE
       do k = KS, KE
          ac = acol(IS,j)
          work(k,IS,j) = ac &
                       * ( wn(k,IS,j) * dcol(IS,j) &
                         - ( wn(k,IS,j-1) * dcol(IS,j-1) + wn(k,IS,j+1) * dcol(IS,j+1) - wn(k,IS,j) * dcol(IS,j) * 2.0_RP ) &
                         * 0.25_RP * fact ) &
                       + ( alpha(k,IS,j) - ac ) &
                       * ( diff(k,IS,j) &
                         - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
                         * 0.25_RP * fact )
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k,ac) OMP_SCHEDULE_ collapse(2)
       !$acc kernels
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          ac = acol(i,j)
          work(k,i,j) = ac &
                      * ( wn(k,i,j) * dcol(i,j) &
                        - ( wn(k,i-1,j) * dcol(i-1,j) + wn(k,i+1,j) * dcol(i+1,j) &
                          + wn(k,i,j-1) * dcol(i,j-1) + wn(k,i,j+1) * dcol(i,j+1) - wn(k,i,j) * dcol(i,j) * 4.0_RP ) &
                        * 0.125_RP * fact ) &
                      + ( alpha(k,i,j) - ac ) &
                      * ( diff(k,i,j) &
                        - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
                        * 0.125_RP * fact )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                           work(:,:,:), 'DENS_COLUMN_S1',      & ! (in)
                           vol(:,:,:), 0.0_RP,                 & ! (in)
                           log_suppress = .true.,              & ! (in)
                           global       = .true.,              & ! (in)
                           sum          = s1,                  & ! (out)
                           reproducible = .true.               ) ! (in)

    ! s2 > 0 (checked in ATMOS_DYN_denscol_weight)
    dbar_ = s1 / s2

    ! N = - ( Rt - Dbar R2 ), combined in double precision
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       tend(k,i,j) = real( - ( real( work(k,i,j), kind=DP ) - dbar_ * real( r2(k,i,j), kind=DP ) ), kind=RP )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    if ( log_next ) then
       LOG_INFO("ATMOS_DYN_denscol_tend",*) 'Density nudging of the column-mass anomaly (ATMOS_BOUNDARY_DENS_COLUMN):'
       LOG_INFO_CONT('(1x,A,ES24.17)') 'total before the correction, s1          [kg/s] = ', s1
       LOG_INFO_CONT('(1x,A,ES24.17)') '  column part (lateral buffer)           [kg/s] = ', s1c
       LOG_INFO_CONT('(1x,A,ES24.17)') '  level-wise part (upper sponge)         [kg/s] = ', s1 - s1c
       LOG_INFO_CONT('(1x,A,ES24.17)') 'total of the column part of the weight, s2 [m2/s] = ', s2
       LOG_INFO_CONT('(1x,A,ES24.17)') 'domain mean of the column deviation, Dbar [kg/m2] = ', dbar_
       log_next = .false.
    end if

    if ( present(dbar) ) dbar = dbar_

    call PROF_rapend  ("DYN_Denscol", 2)

    return
  end subroutine ATMOS_DYN_denscol_tend

  !-----------------------------------------------------------------------------
  !> Level-wise part of the coefficient, a_l = a - a_c (the same values as in ATMOS_DYN_denscol_tend),
  !! on the inner cells; for the weight of the tendency of the mass of the tracers added to the density
  subroutine ATMOS_DYN_denscol_alpha_level( &
       alpha, &
       alpha_l )
    implicit none
    real(RP), intent(in)  :: alpha  (KA,IA,JA) !< coefficient of the density nudging [1/s]
    real(RP), intent(out) :: alpha_l(KA,IA,JA) !< level-wise part of the coefficient a_l [1/s] (inner cells)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copyin(alpha) copyout(alpha_l)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       alpha_l(k,i,j) = alpha(k,i,j) - acol(i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    return
  end subroutine ATMOS_DYN_denscol_alpha_level

end module scale_atmos_dyn_denscol
