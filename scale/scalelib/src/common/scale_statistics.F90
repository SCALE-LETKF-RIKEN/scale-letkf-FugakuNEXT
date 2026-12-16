!-------------------------------------------------------------------------------
!> module Statistics
!!
!! @par Description
!!          global statistics module
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module scale_statistics
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use mpi ! TODO: to replace functions in scale_comm module
  use scale_precision
  use scale_io
  use scale_prof
  use scale_const, only: &
     EPS => CONST_EPS
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD
#ifdef _OPENACC
  use openacc
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: STATISTICS_setup
  public :: STATISTICS_total
  public :: STATISTICS_detail
  public :: STATISTICS_horizontal_mean
  public :: STATISTICS_horizontal_min
  public :: STATISTICS_horizontal_max

  public :: STATISTICS_summation
  public :: STATISTICS_average
  public :: STATISTICS_variance
  public :: STATISTICS_stddev

  public :: STATISTICS_covariance
  public :: STATISTICS_correlation
  public :: STATISTICS_regression
  public :: STATISTICS_lag_correlation
  public :: STATISTICS_partial_correlation

  public :: STATISTICS_undef_replace
  public :: STATISTICS_undef_embed
  public :: STATISTICS_undef_arraysize

  interface STATISTICS_total
     module procedure STATISTICS_total_2D
     module procedure STATISTICS_total_3D
  end interface STATISTICS_total

  interface STATISTICS_detail
     module procedure STATISTICS_detail_2D
     module procedure STATISTICS_detail_3D
  end interface STATISTICS_detail

  interface STATISTICS_horizontal_mean
     module procedure STATISTICS_horizontal_mean_2D
     module procedure STATISTICS_horizontal_mean_3D
  end interface STATISTICS_horizontal_mean

  interface STATISTICS_horizontal_max
     module procedure STATISTICS_horizontal_max_2D
     module procedure STATISTICS_horizontal_max_3D
  end interface STATISTICS_horizontal_max

  interface STATISTICS_horizontal_min
     module procedure STATISTICS_horizontal_min_2D
     module procedure STATISTICS_horizontal_min_3D
  end interface STATISTICS_horizontal_min

  interface STATISTICS_summation
    module procedure STATISTICS_summation_1D
    module procedure STATISTICS_summation_2D
    module procedure STATISTICS_summation_3D
  end interface STATISTICS_summation

  interface STATISTICS_average
    module procedure STATISTICS_average_1D
    module procedure STATISTICS_average_2D
    module procedure STATISTICS_average_3D
  end interface STATISTICS_average

  interface STATISTICS_variance
    module procedure STATISTICS_variance_1D
    module procedure STATISTICS_variance_2D
    module procedure STATISTICS_variance_3D
  end interface STATISTICS_variance

  interface STATISTICS_stddev
    module procedure STATISTICS_stddev_1D
    module procedure STATISTICS_stddev_2D
    module procedure STATISTICS_stddev_3D
  end interface STATISTICS_stddev

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical, public :: STATISTICS_checktotal = .false. !< calc&report variable totals to logfile?

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: rsum_total_scale
  private :: rsum_total_value
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  logical, private :: STATISTICS_use_globalcomm = .false. !< calculate total with global communication?

  ! Integer accumulator of the sums of STATISTICS_horizontal_mean, which do not depend on the order of the summation:
  ! a term x ( |x| < 2**e, e is common to all the terms and all the processes ) is split into RSUM_NLIMB integers of
  ! RSUM_BITS bits each, x = 2**e * sum_l n_l * 2**(-RSUM_BITS*l) (the rest, below 2**(e-RSUM_NLIMB*RSUM_BITS), is
  ! discarded), and the sums of the integers over the cells and the processes are exact for up to 2**(63-RSUM_BITS)
  ! terms. The value of the sum is then made from the summed integers by a fixed sequence of operations: the
  ! accumulation is exact and the value is deterministic (it is not the correctly rounded sum).
  ! e is not smaller than minexponent, so that 2**(-e) is finite also when the largest term is subnormal.
  ! The largest magnitude of the terms is taken as the maximum of the bits of |x| as integers (RSUM_NONFINITE in the
  ! routines; IEEE binary64): the order of the bits is that of the magnitudes, and NaN and +-Inf are larger than all
  ! the finite numbers. A sum that has a NaN or +-Inf term in any process is thus detected by integer comparisons,
  ! which the options of fast floating-point arithmetic cannot remove (as they can remove `x /= x` or ieee_is_nan)
  ! and which raise no floating-point exception. Such a sum is not split into integers (the conversion of a
  ! non-finite number is undefined), and its mean is NaN in all the processes (a plain sum gave NaN or +-Inf).
  ! STATISTICS_total with reproducible = .true. (issue #3711) uses the same splitting, with two normalisations of
  ! the summed integers into RSUM_NLIMB+1 integers (a carry integer n_0 above n_1): the lower RSUM_NLIMB integers
  ! in [0, 2**RSUM_BITS) and n_0 signed. The first, of the sums of each process before the sum over the processes,
  ! removes the limit of 2**(63-RSUM_BITS) terms for the global sum (the sums of n_1..n_RSUM_NLIMB over the
  ! processes stay below nprocs * 2**RSUM_BITS). The second, after the sum over the processes, makes the integers
  ! a unique representation of the sum (the split of the summed integers among the limbs depends on the process
  ! decomposition), so that the value made from them by the fixed sequence of operations is the same for any
  ! decomposition. The value is made from the integers of the magnitude of the sum, so that a sum of fewer than
  ! 53 bits is exact also when it is negative. A NaN or +-Inf term aborts with the message of a NaN, as the
  ! plain sum of STATISTICS_total does.
  ! The 3-D STATISTICS_total with reproducible can take fixed upper bounds of the magnitudes of the terms (bound,
  ! issue #3727) instead of the largest magnitudes reduced over the processes: the scales are then 2**e with
  ! e = exponent(bound) (the next power of two above the bound), and only the reduction of the sum remains (one
  ! MPI_Allreduce instead of two). A term not below its scale (also NaN and +-Inf) is not converted but counted,
  ! and the count is summed with the integers; when it is not zero in any process, the sum is taken again by the
  ! two reductions above (three reductions in all, also for an invalid bound), so that the result is never
  ! silently wrong. With the bound, the 104 bits kept are those below the scale of the bound instead of that of
  ! the largest term: the sum is still deterministic and independent of the decomposition and the number of the
  ! threads, but the bits of a term more than 51 below the exponent of the bound, if any, are partly discarded,
  ! and the value differs in the last bits from that with the scale of the largest term.
  integer,  private, parameter :: RSUM_NLIMB = 4                   !< number of the integers of an accumulator
  integer,  private, parameter :: RSUM_BITS  = 26                   !< bits of each integer
  real(DP), private, parameter :: RSUM_RADIX = 2.0_DP**RSUM_BITS

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine STATISTICS_setup
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_setup
    implicit none

    namelist / PARAM_STATISTICS / &
       STATISTICS_checktotal, &
       STATISTICS_use_globalcomm

    integer :: ierr
    !---------------------------------------------------------------------------

    call COMM_setup

    LOG_NEWLINE
    LOG_INFO("STATISTICS_setup",*) 'Setup'

    ! reset the namelist items to the default values (given in the declaration, which implies SAVE),
    ! because this routine is called repeatedly in the bulk-job iterations
    STATISTICS_checktotal     = .false.
    STATISTICS_use_globalcomm = .false.

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_STATISTICS,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("STATISTICS_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("STATISTICS_setup",*) 'Not appropriate names in namelist PARAM_STATISTICS. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_STATISTICS)

    LOG_NEWLINE
    LOG_INFO("STATISTICS_setup",*) 'Caluculate total statistics for monitoring? : ', STATISTICS_checktotal
    if ( STATISTICS_use_globalcomm ) then
       LOG_INFO_CONT(*) '=> The total is calculated for the global domain.'
    else
       LOG_INFO_CONT(*) '=> The total is calculated for the local domain.'
    endif

    return
  end subroutine STATISTICS_setup

  !-----------------------------------------------------------------------------
  !> Calc domain sum and area-weighted mean
  subroutine STATISTICS_total_2D( &
       IA, IS, IE, JA, JS, JE, &
       var, varname, &
       area, total,  &
       log_suppress, &
       global,       &
       mean, sum,    &
       reproducible  )
    use iso_fortran_env, only: &
       int64
    use scale_prc, only: &
       PRC_myrank, &
       PRC_abort
    use scale_const, only: &
       EPS   => CONST_EPS, &
       UNDEF => CONST_UNDEF
    implicit none

    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP),         intent(in) :: var(IA,JA)  !< 3D value
    character(len=*), intent(in) :: varname     !< name of item
    real(RP),         intent(in) :: area(IA,JA) !< area of the grid cell
    real(RP),         intent(in) :: total       !< total area (not used with reproducible)

    logical,  intent(in),  optional :: log_suppress !< suppress log output
    logical,  intent(in),  optional :: global       !< global or local sum
    real(RP), intent(out), optional :: mean !< area-weighted mean (with reproducible: sum / summed area of the defined cells)
    real(DP), intent(out), optional :: sum  !< domain sum
    logical,  intent(in),  optional :: reproducible !< sum in integers, independent of the order of the summation (see RSUM_NLIMB)

    real(DP) :: statval
    real(DP) :: undefval ! area of the grid cells of UNDEF
    real(DP) :: defval   ! area of the other grid cells
    real(DP) :: totval   ! total area without the grid cells of UNDEF
    real(DP) :: sendbuf(2), recvbuf(2)
    real(DP) :: sum_, mean_

    ! for reproducible
    integer(int64), parameter :: ABSMASK = huge( 0_int64 ) ! all the bits but the sign
    integer(int64) :: bmax(2)      ! bits of the largest magnitude of the terms (1: area*var, 2: area)
    integer(int64) :: b1, b2
    integer        :: iexp(2)      ! exponents of the scales of the integers
    real(DP)       :: fact(2)      ! 2**(-iexp)
    real(DP)       :: fact1, fact2
    logical        :: nonfinite
    integer(int64) :: isum(RSUM_NLIMB,2)
    real(DP)       :: rsum(2)      ! sums of area*var and of the area of the defined cells
    real(DP)       :: w, v, x1, x2
    integer(int64) :: n1, n2
    integer(int64) :: a11, a12, a13, a14 ! scalars of isum(:,1) for the reductions (RSUM_NLIMB = 4)
    integer(int64) :: a21, a22, a23, a24 ! scalars of isum(:,2)

    logical :: suppress_, global_, reproducible_
    integer :: ierr
    integer :: i, j
    !---------------------------------------------------------------------------

    if ( present(reproducible) ) then
       reproducible_ = reproducible
    else
       reproducible_ = .false.
    end if

    if ( reproducible_ ) then

       if ( present(global) ) then
          global_ = global
       else
          global_ = STATISTICS_use_globalcomm
       end if

       ! 1. the largest magnitudes of the terms, which give the scales of the integers
       b1 = 0_int64
       b2 = 0_int64
       !$omp parallel do private(i,w,v) reduction(max:b1,b2)
       !$acc parallel loop collapse(2) private(w,v) reduction(max:b1,b2) copyin(area, var) if(acc_is_present(var))
       do j = JS, JE
       do i = IS, IE
          if ( var(i,j) /= UNDEF ) then
             w  = real( area(i,j), kind=DP )
             v  = w * real( var(i,j), kind=DP )
             b1 = max( b1, iand( transfer( v, 0_int64 ), ABSMASK ) )
             b2 = max( b2, iand( transfer( w, 0_int64 ), ABSMASK ) )
          endif
       enddo
       enddo
       bmax(1) = b1
       bmax(2) = b2

       call rsum_total_scale( bmax(:), global_, & ! [IN]
                              iexp(:), fact(:), & ! [OUT]
                              nonfinite         ) ! [OUT]
       if ( nonfinite ) then
          LOG_ERROR("STATISTICS_total_2D",*) 'NaN is detected for ', trim(varname), ' in rank ', PRC_myrank
          call PRC_abort
       endif
       fact1 = fact(1)
       fact2 = fact(2)

       ! 2. each term / 2**iexp is split into RSUM_NLIMB (= 4) integers of RSUM_BITS bits, and the integers are summed
       a11 = 0_int64; a12 = 0_int64; a13 = 0_int64; a14 = 0_int64
       a21 = 0_int64; a22 = 0_int64; a23 = 0_int64; a24 = 0_int64
       !$omp parallel do private(i,w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24)
       !$acc parallel loop collapse(2) private(w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24) copyin(area, var) if(acc_is_present(var))
       do j = JS, JE
       do i = IS, IE
          if ( var(i,j) /= UNDEF ) then
             w  = real( area(i,j), kind=DP )
             v  = w * real( var(i,j), kind=DP )
             x1 = v * fact1
             x2 = w * fact2

             x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a11 = a11 + n1;  x1 = x1 - real( n1, kind=DP )
             x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a12 = a12 + n1;  x1 = x1 - real( n1, kind=DP )
             x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a13 = a13 + n1;  x1 = x1 - real( n1, kind=DP )
             x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a14 = a14 + n1

             x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a21 = a21 + n2;  x2 = x2 - real( n2, kind=DP )
             x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a22 = a22 + n2;  x2 = x2 - real( n2, kind=DP )
             x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a23 = a23 + n2;  x2 = x2 - real( n2, kind=DP )
             x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a24 = a24 + n2
          endif
       enddo
       enddo
       isum(:,1) = (/ a11, a12, a13, a14 /)
       isum(:,2) = (/ a21, a22, a23, a24 /)

       ! 3. the values of the sums (the same in all the processes with global)
       call rsum_total_value( isum(:,:), global_, iexp(:), & ! [IN]
                              rsum(:)                      ) ! [OUT]

       sum_ = rsum(1)
       if ( rsum(2) < EPS ) then
          mean_ = UNDEF ! no area
       else
          mean_ = rsum(1) / rsum(2)
       end if

       if ( present(log_suppress) ) then
          suppress_ = log_suppress
       else
          suppress_ = .false.
       end if
       if ( .not. suppress_ ) then
          if ( global_ ) then
             LOG_INFO("STATISTICS_total_2D",'(1x,A,A24,A,ES24.17)') &
                        '[', trim(varname), '] MEAN(global) = ', mean_
          else
             LOG_INFO("STATISTICS_total_2D",'(1x,A,A24,A,ES24.17)') &
                        '[', trim(varname), '] MEAN(local)  = ', mean_
          end if
       end if

       if ( present(mean) ) mean = mean_
       if ( present(sum ) ) sum  = sum_

       return
    end if

    ! the grid cells of UNDEF are excluded from both the sum and the area
    statval  = 0.0_DP
    undefval = 0.0_DP
    defval   = 0.0_DP
#ifdef QUICKDEBUG
    ! In the debug builds, the sum is not parallelized (neither by OpenMP nor by the automatic parallelization),
    ! so that the results do not depend on the number of threads and can be compared between them
!OCL SERIAL
#else
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2) reduction(+:statval,undefval,defval)
#endif
    !$acc kernels copyin(var, area) if(acc_is_present(var))
    !$acc loop reduction(+:statval,undefval,defval)
    do j = JS, JE
    !$acc loop reduction(+:statval,undefval,defval)
    do i = IS, IE
       if ( var(i,j) /= UNDEF ) then
          statval  = statval  + var(i,j) * area(i,j)
          defval   = defval   + area(i,j)
       else
          undefval = undefval + area(i,j)
       end if
    end do
    end do
    !$acc end kernels
    ! the area summed here, not total - undefval, which leaves the rounding of total
    if ( undefval > 0.0_DP ) then
       totval = defval
    else
       totval = total
    end if

    if ( .NOT. ( statval > -1.0_DP .OR. statval < 1.0_DP ) ) then ! must be NaN
       LOG_ERROR("STATISTICS_total_2D",*) 'NaN is detected for ', trim(varname), ' in rank ', PRC_myrank
       call PRC_abort
    endif

    if ( present(log_suppress) ) then
       suppress_ = log_suppress
    else
       suppress_ = .false.
    end if

    if ( present(global) ) then
       global_ = global
    else
       global_ = STATISTICS_use_globalcomm
    end if

    if ( global_ ) then
       call PROF_rapstart('COMM_Allreduce', 2)
       sendbuf(1) = statval
       sendbuf(2) = totval
       ! All reduce
       call MPI_Allreduce( sendbuf(:), recvbuf(:), &
                           2,                      &
                           MPI_DOUBLE_PRECISION,   &
                           MPI_SUM,                &
                           PRC_LOCAL_COMM_WORLD,   &
                           ierr                    )
       call PROF_rapend  ('COMM_Allreduce', 2)

       if ( recvbuf(2) < EPS ) then
          sum_  = recvbuf(1) ! no area: zero
          mean_ = UNDEF
       else
          sum_  = recvbuf(1)
          mean_ = recvbuf(1) / recvbuf(2)
       end if
       ! statistics over the all node
       if ( .not. suppress_ ) then ! if varname is empty, suppress output
          LOG_INFO("STATISTICS_total_2D",'(1x,A,A24,A,ES24.17)') &
                     '[', trim(varname), '] MEAN(global) = ', mean_
       endif
    else
       if ( totval < EPS ) then
          sum_  = statval ! no area: zero
          mean_ = UNDEF
       else
          sum_  = statval
          mean_ = statval / totval
       end if

       ! statistics on each node
       if ( .not. suppress_ ) then ! if varname is empty, suppress output
          LOG_INFO("STATISTICS_total_2D",'(1x,A,A24,A,ES24.17)') &
                     '[', trim(varname), '] MEAN(local)  = ', mean_
       endif
    endif

    if ( present(mean) ) mean = mean_
    if ( present(sum ) ) sum  = sum_

    return
  end subroutine STATISTICS_total_2D

  !-----------------------------------------------------------------------------
  !> Calc domain sum and volume-weighted mean
  subroutine STATISTICS_total_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       var, varname,  &
       vol, total,    &
       log_suppress,  &
       global,        &
       mean, sum,     &
       reproducible,  &
       bound,         &
       bound_exceeded )
    use iso_fortran_env, only: &
       int64
    use scale_prc, only: &
       PRC_myrank, &
       PRC_abort
    use scale_const, only: &
       EPS   => CONST_EPS , &
       UNDEF => CONST_UNDEF
    implicit none

    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP),         intent(in) :: var(KA,IA,JA) !< 3D value
    character(len=*), intent(in) :: varname       !< name of item
    real(RP),         intent(in) :: vol(KA,IA,JA) !< volume of the grid cell
    real(RP),         intent(in) :: total         !< total volume (not used with reproducible)

    logical,  intent(in),  optional :: log_suppress !< suppress log output
    logical,  intent(in),  optional :: global       !< global or local sum
    real(RP), intent(out), optional :: mean !< volume/area-weighted total (with reproducible: sum / summed volume of the defined cells)
    real(DP), intent(out), optional :: sum  !< domain sum
    logical,  intent(in),  optional :: reproducible !< sum in integers, independent of the order of the summation (see RSUM_NLIMB)
    !> upper bounds of |vol*var| and |vol| of the terms, used only with reproducible (issue #3727): the scales of
    !> the integers are fixed at 2**exponent(bound), so that one reduction is saved (see RSUM_NLIMB). A term
    !> between the bound and the next power of two is accepted. A term not below the scale, or a bound that is not
    !> positive and finite, makes the sum be taken again with the scales of the largest terms (three reductions in
    !> all, bound_exceeded). The bounds must be the same in all the processes: different bounds give a wrong
    !> global sum without any message. The value differs in the last bits from that without the bounds
    real(DP), intent(in),  optional :: bound(2)
    logical,  intent(out), optional :: bound_exceeded !< a term was not below the scale of bound, or bound is invalid (the same in all the processes with global)

    real(DP) :: statval
    real(DP) :: undefval ! volume of the grid cells of UNDEF
    real(DP) :: defval   ! volume of the other grid cells
    real(DP) :: totval   ! total volume without the grid cells of UNDEF
    real(DP) :: sendbuf(2), recvbuf(2)
    real(DP) :: mean_, sum_

    ! for reproducible
    integer(int64), parameter :: ABSMASK = huge( 0_int64 ) ! all the bits but the sign
    integer(int64), parameter :: RSUM_NONFINITE = ishft( 2047_int64, 52 ) ! bits of +Inf
    integer(int64) :: bmax(2)      ! bits of the largest magnitude of the terms (1: vol*var, 2: vol)
    integer(int64) :: b1, b2
    integer        :: iexp(2)      ! exponents of the scales of the integers
    real(DP)       :: fact(2)      ! 2**(-iexp)
    real(DP)       :: fact1, fact2
    logical        :: nonfinite
    integer(int64) :: isum(RSUM_NLIMB,2)
    real(DP)       :: rsum(2)      ! sums of vol*var and of the volume of the defined cells
    real(DP)       :: w, v, x1, x2
    integer(int64) :: n1, n2
    integer(int64) :: a11, a12, a13, a14 ! scalars of isum(:,1) for the reductions (RSUM_NLIMB = 4)
    integer(int64) :: a21, a22, a23, a24 ! scalars of isum(:,2)
    integer(int64) :: bbound(2)    ! bits of bound
    integer(int64) :: lim1, lim2   ! bits of the scales 2**iexp: a term is converted only below them
    integer(int64) :: nover        ! number of the terms not below the scales
    logical        :: use_bound    ! the scales are taken from bound in this pass
    logical        :: exceeded

    logical :: suppress_, global_, reproducible_

    real(DP) :: work, work_undef, work_def
    integer :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    if ( present(reproducible) ) then
       reproducible_ = reproducible
    else
       reproducible_ = .false.
    end if

    if ( reproducible_ ) then

       if ( present(global) ) then
          global_ = global
       else
          global_ = STATISTICS_use_globalcomm
       end if

       ! the bounds are valid when they are positive and finite (by the bits, which raises no exception)
       exceeded  = .false.
       use_bound = .false.
       if ( present(bound) ) then
          bbound(:) = transfer( bound(:), bbound(:) )
          use_bound = ( bbound(1) > 0_int64 .and. bbound(1) < RSUM_NONFINITE .and. &
                        bbound(2) > 0_int64 .and. bbound(2) < RSUM_NONFINITE )
          exceeded = .not. use_bound
       end if

       ! the first pass with the scales of the bounds; the second, without them, only when a term is not below them
       do
          if ( use_bound ) then
             ! 1. the scales from the bounds: the next powers of two above them
             iexp(:) = max( exponent( bound(:) ), minexponent( 1.0_DP ) )
             fact(1) = scale( 1.0_DP, -iexp(1) )
             fact(2) = scale( 1.0_DP, -iexp(2) )
          else
             ! 1. the largest magnitudes of the terms, which give the scales of the integers
             b1 = 0_int64
             b2 = 0_int64
             !$omp parallel do collapse(2) private(i,j,k,w,v) reduction(max:b1,b2)
             !$acc parallel loop collapse(3) private(w,v) reduction(max:b1,b2) copyin(vol, var) if(acc_is_present(var))
             do j = JS, JE
             do i = IS, IE
             do k = KS, KE
                if ( var(k,i,j) /= UNDEF ) then
                   w  = real( vol(k,i,j), kind=DP )
                   v  = w * real( var(k,i,j), kind=DP )
                   b1 = max( b1, iand( transfer( v, 0_int64 ), ABSMASK ) )
                   b2 = max( b2, iand( transfer( w, 0_int64 ), ABSMASK ) )
                endif
             enddo
             enddo
             enddo
             bmax(1) = b1
             bmax(2) = b2

             call rsum_total_scale( bmax(:), global_, & ! [IN]
                                    iexp(:), fact(:), & ! [OUT]
                                    nonfinite         ) ! [OUT]
             if ( nonfinite ) then
                LOG_ERROR("STATISTICS_total_3D",*) 'NaN is detected for ', trim(varname), ' in rank ', PRC_myrank
                call PRC_abort
             endif
          end if
          fact1 = fact(1)
          fact2 = fact(2)
          ! bits of 2**iexp (biased exponent iexp+1023; that of +Inf for iexp = 1024), computed in integers
          lim1 = ishft( int( iexp(1) + 1023, kind=int64 ), 52 )
          lim2 = ishft( int( iexp(2) + 1023, kind=int64 ), 52 )

          ! 2. each term / 2**iexp is split into RSUM_NLIMB (= 4) integers of RSUM_BITS bits, and the integers are summed;
          !    a term not below 2**iexp (only with the bounds; also NaN and +-Inf) is counted instead
          a11 = 0_int64; a12 = 0_int64; a13 = 0_int64; a14 = 0_int64
          a21 = 0_int64; a22 = 0_int64; a23 = 0_int64; a24 = 0_int64
          nover = 0_int64
          !$omp parallel do collapse(2) private(i,j,k,w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24,nover)
          !$acc parallel loop collapse(3) private(w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24,nover) copyin(vol, var) if(acc_is_present(var))
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( var(k,i,j) /= UNDEF ) then
                w  = real( vol(k,i,j), kind=DP )
                v  = w * real( var(k,i,j), kind=DP )
                if ( iand( transfer( v, 0_int64 ), ABSMASK ) >= lim1 .or. &
                     iand( transfer( w, 0_int64 ), ABSMASK ) >= lim2 ) then
                   nover = nover + 1_int64
                else
                   x1 = v * fact1
                   x2 = w * fact2

                   x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a11 = a11 + n1;  x1 = x1 - real( n1, kind=DP )
                   x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a12 = a12 + n1;  x1 = x1 - real( n1, kind=DP )
                   x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a13 = a13 + n1;  x1 = x1 - real( n1, kind=DP )
                   x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a14 = a14 + n1

                   x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a21 = a21 + n2;  x2 = x2 - real( n2, kind=DP )
                   x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a22 = a22 + n2;  x2 = x2 - real( n2, kind=DP )
                   x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a23 = a23 + n2;  x2 = x2 - real( n2, kind=DP )
                   x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a24 = a24 + n2
                end if
             endif
          enddo
          enddo
          enddo
          isum(:,1) = (/ a11, a12, a13, a14 /)
          isum(:,2) = (/ a21, a22, a23, a24 /)

          ! 3. the values of the sums (the same in all the processes with global)
          if ( use_bound ) then
             ! the count of the terms not below the scales is summed with the integers
             call rsum_total_value( isum(:,:), global_, iexp(:), & ! [IN]
                                    rsum(:),                     & ! [OUT]
                                    nover = nover                ) ! [INOUT]
             if ( nover == 0_int64 ) exit
             ! a term is not below the scales of the bounds (in any process with global): the sum is taken again
             exceeded  = .true.
             use_bound = .false.
          else
             ! no term is above the scales of the largest terms (nover is zero)
             call rsum_total_value( isum(:,:), global_, iexp(:), & ! [IN]
                                    rsum(:)                      ) ! [OUT]
             exit
          end if
       end do
       if ( present(bound_exceeded) ) bound_exceeded = exceeded

       sum_ = rsum(1)
       if ( rsum(2) < EPS ) then
          mean_ = UNDEF ! no volume
       else
          mean_ = rsum(1) / rsum(2)
       end if

       if ( present(log_suppress) ) then
          suppress_ = log_suppress
       else
          suppress_ = .false.
       end if
       if ( .not. suppress_ ) then
          if ( global_ ) then
             LOG_INFO("STATISTICS_total_3D",'(1x,A,A24,A,ES24.17)') &
                        '[', trim(varname), '] MEAN(global) = ', mean_
          else
             LOG_INFO("STATISTICS_total_3D",'(1x,A,A24,A,ES24.17)') &
                        '[', trim(varname), '] MEAN(local)  = ', mean_
          end if
       end if

       if ( present(mean) ) mean = mean_
       if ( present(sum ) ) sum  = sum_

       return
    end if

    ! the bounds are used only with reproducible
    if ( present(bound_exceeded) ) bound_exceeded = .false.

    ! the grid cells of UNDEF are excluded from both the sum and the volume
    statval  = 0.0_DP
    undefval = 0.0_DP
    defval   = 0.0_DP
#ifdef QUICKDEBUG
    ! In the debug builds, the sum is not parallelized (neither by OpenMP nor by the automatic parallelization),
    ! so that the results do not depend on the number of threads and can be compared between them
!OCL SERIAL
#else
    !$omp parallel do OMP_SCHEDULE_ reduction(+:statval,undefval,defval) &
    !$omp private(work,work_undef,work_def)
#endif
    !$acc kernels copyin(var, vol)  if(acc_is_present(var))
    !$acc loop reduction(+:statval,undefval,defval)
    do j = JE, JS, -1
    !$acc loop reduction(+:statval,undefval,defval)
    do i = IE, IS, -1
#ifdef _OPENACC
       !$acc loop reduction(+:statval,undefval,defval)
       do k = KE, KS, -1
          if ( var(k,i,j) /= UNDEF ) then
             statval  = statval  + var(k,i,j) * vol(k,i,j)
             defval   = defval   + vol(k,i,j)
          else
             undefval = undefval + vol(k,i,j)
          end if
       enddo
#else
       work       = 0.0_RP
       work_undef = 0.0_RP
       work_def   = 0.0_RP
       do k = KE, KS, -1
          if ( var(k,i,j) /= UNDEF ) then
             work       = work       + var(k,i,j) * vol(k,i,j)
             work_def   = work_def   + vol(k,i,j)
          else
             work_undef = work_undef + vol(k,i,j)
          end if
       enddo
       statval  = statval  + work
       undefval = undefval + work_undef
       defval   = defval   + work_def
#endif
    enddo
    enddo
    !$acc end kernels
    ! the volume summed here, not total - undefval, which leaves the rounding of total
    if ( undefval > 0.0_DP ) then
       totval = defval
    else
       totval = total
    end if

    if ( .NOT. ( statval > -1.0_DP .OR. statval < 1.0_DP ) ) then ! must be NaN
       LOG_ERROR("STATISTICS_total_3D",*) 'NaN is detected for ', trim(varname), ' in rank ', PRC_myrank
       call PRC_abort
    endif

    if ( present(log_suppress) ) then
       suppress_ = log_suppress
    else
       suppress_ = .false.
    end if

    if ( present(global) ) then
       global_ = global
    else
       global_ = STATISTICS_use_globalcomm
    end if

    if ( global_ ) then
       call PROF_rapstart('COMM_Allreduce', 2)
       sendbuf(1) = statval
       sendbuf(2) = totval
       ! All reduce
       call MPI_Allreduce( sendbuf(:), recvbuf(:), &
                           2,                      &
                           MPI_DOUBLE_PRECISION,   &
                           MPI_SUM,                &
                           PRC_LOCAL_COMM_WORLD,   &
                           ierr                    )
       call PROF_rapend  ('COMM_Allreduce', 2)

       if ( recvbuf(2) < EPS ) then
          sum_  = recvbuf(1) ! no area: zero
          mean_ = UNDEF
       else
          sum_  = recvbuf(1)
          mean_ = recvbuf(1) / recvbuf(2)
       end if
       ! statistics over the all node
       if ( .not. suppress_ ) then ! if varname is empty, suppress output
          LOG_INFO("STATISTICS_total_3D",'(1x,A,A24,A,ES24.17)') &
                     '[', trim(varname), '] MEAN(global) = ', mean_
       endif
    else
       if ( totval < EPS ) then
          sum_  = statval ! no area: zero
          mean_ = UNDEF
       else
          sum_  = statval
          mean_ = statval / totval
       end if

       ! statistics on each node
       if ( .not. suppress_ ) then ! if varname is empty, suppress output
          LOG_INFO("STATISTICS_total_3D",'(1x,A,A24,A,ES24.17)') &
                     '[', trim(varname), '] MEAN(local)  = ', mean_
       endif
    endif

    if ( present(mean) ) mean = mean_
    if ( present(sum ) ) sum  = sum_

    return
  end subroutine STATISTICS_total_3D

  !-----------------------------------------------------------------------------
  !> Scales of the integers of the sums of STATISTICS_total with reproducible (see RSUM_NLIMB)
  !> from the bits of the largest magnitudes of the terms of this process
  subroutine rsum_total_scale( &
       bmax, global, &
       iexp, fact,   &
       nonfinite     )
    use iso_fortran_env, only: &
       int64
    implicit none
    integer(int64), intent(in)  :: bmax(2)   !< bits of the largest magnitudes of the terms of this process
    logical,        intent(in)  :: global    !< over all the processes
    integer,        intent(out) :: iexp(2)   !< exponents of the scales
    real(DP),       intent(out) :: fact(2)   !< 2**(-iexp)
    logical,        intent(out) :: nonfinite !< a term is NaN or +-Inf (in any process with global)

    integer(int64), parameter :: RSUM_NONFINITE = ishft( 2047_int64, 52 ) ! bits of +Inf
    integer(int64) :: gbmax(2)
    real(DP)       :: gvmax(2)
    integer        :: ierr
    !---------------------------------------------------------------------------

    if ( global ) then
       call PROF_rapstart('COMM_Allreduce', 2)
       call MPI_Allreduce( bmax(:),              &
                           gbmax(:),             &
                           2,                    &
                           MPI_INTEGER8,         &
                           MPI_MAX,              &
                           PRC_LOCAL_COMM_WORLD, &
                           ierr                  )
       call PROF_rapend  ('COMM_Allreduce', 2)
    else
       gbmax(:) = bmax(:)
    end if

    ! no non-finite number is converted to an integer
    nonfinite = ( gbmax(1) >= RSUM_NONFINITE .or. gbmax(2) >= RSUM_NONFINITE )
    if ( nonfinite ) then
       iexp(:) = 0
       fact(:) = 1.0_DP
       return
    end if
    gvmax(:) = transfer( gbmax(:), gvmax(:) )

    ! the exponent is bounded from below, so that 2**(-iexp) does not overflow for subnormal numbers
    iexp(:) = max( exponent( gvmax(:) ), minexponent( 1.0_DP ) )
    fact(1) = scale( 1.0_DP, -iexp(1) )
    fact(2) = scale( 1.0_DP, -iexp(2) )

    return
  end subroutine rsum_total_scale

  !-----------------------------------------------------------------------------
  !> Values of the sums of the integers of STATISTICS_total with reproducible (see RSUM_NLIMB):
  !> the sums of this process are normalised, summed over the processes (global), and normalised again,
  !> and the value is made from the unique representation by a fixed sequence of operations
  subroutine rsum_total_value( &
       isum, global, iexp, &
       val,                &
       nover               )
    use iso_fortran_env, only: &
       int64
    implicit none
    integer(int64), intent(in)  :: isum(RSUM_NLIMB,2) !< sums of the integers of this process
    logical,        intent(in)  :: global             !< over all the processes
    integer,        intent(in)  :: iexp(2)            !< exponents of the scales
    real(DP),       intent(out) :: val(2)             !< values of the sums
    integer(int64), intent(inout), optional :: nover  !< a count of this process, summed over the processes (global) in the same reduction

    integer(int64), parameter :: IRADIX = ishft( 1_int64, RSUM_BITS ) ! 2**RSUM_BITS
    integer,        parameter :: NBUF   = (RSUM_NLIMB+1)*2
    integer(int64) :: nsum(0:RSUM_NLIMB,2) ! 0: carry
    integer(int64) :: gsum(0:RSUM_NLIMB,2)
    integer(int64) :: sbuf(NBUF+1), rbuf(NBUF+1)
    integer        :: nb
    real(DP)       :: s
    logical        :: negative
    integer        :: ierr
    integer        :: l, n
    !---------------------------------------------------------------------------

    do n = 1, 2
       nsum(0,n) = 0_int64
       nsum(1:RSUM_NLIMB,n) = isum(:,n)
       call normalize( nsum(:,n) )
    end do

    if ( global ) then
       sbuf(1:NBUF) = reshape( nsum(:,:), (/ NBUF /) )
       nb = NBUF
       if ( present(nover) ) then
          nb = NBUF + 1
          sbuf(nb) = nover
       end if
       call PROF_rapstart('COMM_Allreduce', 2)
       call MPI_Allreduce( sbuf(:),                &
                           rbuf(:),                &
                           nb,                     &
                           MPI_INTEGER8,           &
                           MPI_SUM,                &
                           PRC_LOCAL_COMM_WORLD,   &
                           ierr                    )
       call PROF_rapend  ('COMM_Allreduce', 2)
       gsum(:,:) = reshape( rbuf(1:NBUF), (/ RSUM_NLIMB+1, 2 /) )
       if ( present(nover) ) nover = rbuf(nb)
    else
       gsum(:,:) = nsum(:,:)
    end if

    do n = 1, 2
       call normalize( gsum(:,n) )
       ! the value is made from the magnitude
       negative = ( gsum(0,n) < 0_int64 )
       if ( negative ) then
          gsum(:,n) = - gsum(:,n)
          call normalize( gsum(:,n) )
       end if
       s = 0.0_DP
       do l = RSUM_NLIMB, 1, -1
          s = ( s + real( gsum(l,n), kind=DP ) ) / RSUM_RADIX
       end do
       s = s + real( gsum(0,n), kind=DP )
       if ( negative ) s = - s
       val(n) = scale( s, iexp(n) )
    end do

    return
  contains
    !> lower integers in [0, 2**RSUM_BITS), the carry to the upper one; the top integer (0) is signed
    subroutine normalize( a )
      use iso_fortran_env, only: &
         int64
      implicit none
      integer(int64), intent(inout) :: a(0:RSUM_NLIMB)

      integer(int64) :: r
      integer        :: l
      !-------------------------------------------------------------------------

      do l = RSUM_NLIMB, 1, -1
         r = modulo( a(l), IRADIX )
         a(l-1) = a(l-1) + ( a(l) - r ) / IRADIX
         a(l) = r
      end do

      return
    end subroutine normalize
  end subroutine rsum_total_value

  !-----------------------------------------------------------------------------
  !> Calc horizontal mean value
  subroutine STATISTICS_horizontal_mean_2D( &
       IA, IS, IE, JA, JS, JE, &
       var, area, &
       varmean    )
    use iso_fortran_env, only: &
       int64
    use, intrinsic :: ieee_arithmetic, only: &
       ieee_value, &
       ieee_quiet_nan
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    real(RP), intent(in)  :: var (IA,JA)
    real(RP), intent(in)  :: area(IA,JA)
    real(RP), intent(out) :: varmean

    ! The sums are accumulated in integers (see RSUM_NLIMB), so that the mean does not depend on the
    ! process decomposition, the number of the threads or the order of the summation (issue #3626).
    ! The largest magnitudes are taken from the bits of the numbers (see RSUM_NONFINITE).
    integer(int64), parameter :: ABSMASK        = huge( 0_int64 )         ! all the bits but the sign
    integer(int64), parameter :: RSUM_NONFINITE = ishft( 2047_int64, 52 ) ! bits of +Inf
    integer(int64) :: bmax (2)       ! bits of the largest magnitude of the terms (1: area*var, 2: area)
    integer(int64) :: gbmax(2)
    integer(int64) :: b1, b2
    real(DP)       :: gvmax(2)
    integer        :: iexp (2)       ! exponent of gvmax
    real(DP)       :: fact1, fact2   ! 2**(-iexp)
    integer(int64) :: isum (RSUM_NLIMB,2)
    integer(int64) :: gsum (RSUM_NLIMB,2)
    real(DP)       :: s1, s2

    real(DP)       :: w, v, x1, x2
    integer(int64) :: n1, n2
    integer(int64) :: a11, a12, a13, a14 ! scalars of isum(:,1) for the reductions (RSUM_NLIMB = 4)
    integer(int64) :: a21, a22, a23, a24 ! scalars of isum(:,2)

    integer :: ierr
    integer :: i, j, l
    !---------------------------------------------------------------------------

    ! 1. the largest magnitude of the terms, which gives the scale of the integers
    b1 = 0_int64
    b2 = 0_int64
    !$omp parallel do private(i,w,v) reduction(max:b1,b2)
    !$acc parallel loop collapse(2) private(w,v) reduction(max:b1,b2) copyin(area, var) if(acc_is_present(var))
    do j = JS, JE
    do i = IS, IE
       if ( var(i,j) /= UNDEF ) then
          w  = real( area(i,j), kind=DP )
          v  = w * real( var(i,j), kind=DP )
          b1 = max( b1, iand( transfer( v, 0_int64 ), ABSMASK ) )
          b2 = max( b2, iand( transfer( w, 0_int64 ), ABSMASK ) )
       endif
    enddo
    enddo
    bmax(1) = b1
    bmax(2) = b2

    call PROF_rapstart('COMM_Allreduce', 2)
    call MPI_Allreduce( bmax(:),              &
                        gbmax(:),             &
                        2,                    &
                        MPI_INTEGER8,         &
                        MPI_MAX,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 2)

    ! a term that is NaN or +-Inf in any process: the mean is NaN in all the processes,
    ! and no non-finite number is converted to an integer
    if ( gbmax(1) >= RSUM_NONFINITE .or. gbmax(2) >= RSUM_NONFINITE ) then
       varmean = ieee_value( 1.0_RP, ieee_quiet_nan )
       return
    end if
    gvmax(:) = transfer( gbmax(:), gvmax(:) )

    ! the exponent is bounded from below, so that 2**(-iexp) does not overflow for subnormal numbers
    iexp(:) = max( exponent( gvmax(:) ), minexponent( 1.0_DP ) )
    fact1   = scale( 1.0_DP, -iexp(1) )
    fact2   = scale( 1.0_DP, -iexp(2) )

    ! 2. each term / 2**iexp is split into RSUM_NLIMB (= 4) integers of RSUM_BITS bits, and the integers are summed;
    !    the multiplications by the powers of two, the truncations and the sums of the integers are exact,
    !    so that the reductions do not depend on the number of the threads
    a11 = 0_int64; a12 = 0_int64; a13 = 0_int64; a14 = 0_int64
    a21 = 0_int64; a22 = 0_int64; a23 = 0_int64; a24 = 0_int64
    !$omp parallel do private(i,w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24)
    !$acc parallel loop collapse(2) private(w,v,x1,x2,n1,n2) reduction(+:a11,a12,a13,a14,a21,a22,a23,a24) copyin(area, var) if(acc_is_present(var))
    do j = JS, JE
    do i = IS, IE
       if ( var(i,j) /= UNDEF ) then
          w  = real( area(i,j), kind=DP )
          v  = w * real( var(i,j), kind=DP )
          x1 = v * fact1
          x2 = w * fact2

          x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a11 = a11 + n1;  x1 = x1 - real( n1, kind=DP )
          x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a12 = a12 + n1;  x1 = x1 - real( n1, kind=DP )
          x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a13 = a13 + n1;  x1 = x1 - real( n1, kind=DP )
          x1 = x1 * RSUM_RADIX;  n1 = int( x1, kind=int64 );  a14 = a14 + n1

          x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a21 = a21 + n2;  x2 = x2 - real( n2, kind=DP )
          x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a22 = a22 + n2;  x2 = x2 - real( n2, kind=DP )
          x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a23 = a23 + n2;  x2 = x2 - real( n2, kind=DP )
          x2 = x2 * RSUM_RADIX;  n2 = int( x2, kind=int64 );  a24 = a24 + n2
       endif
    enddo
    enddo
    isum(:,1) = (/ a11, a12, a13, a14 /)
    isum(:,2) = (/ a21, a22, a23, a24 /)

    call PROF_rapstart('COMM_Allreduce', 2)
    call MPI_Allreduce( isum(:,:),            &
                        gsum(:,:),            &
                        RSUM_NLIMB*2,         &
                        MPI_INTEGER8,         &
                        MPI_SUM,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 2)

    ! 3. the value of the sums of the integers (the same in all the processes)
    s1 = 0.0_DP
    s2 = 0.0_DP
    do l = RSUM_NLIMB, 1, -1
       s1 = ( s1 + real( gsum(l,1), kind=DP ) ) / RSUM_RADIX
       s2 = ( s2 + real( gsum(l,2), kind=DP ) ) / RSUM_RADIX
    enddo
    s1 = scale( s1, iexp(1) )
    s2 = scale( s2, iexp(2) )

    if ( s2 > 0.0_DP ) then
       varmean = s1 / s2
    else
       varmean = UNDEF
    end if

    return
  end subroutine STATISTICS_horizontal_mean_2D

  subroutine STATISTICS_horizontal_mean_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       var, area, &
       varmean    )
    use iso_fortran_env, only: &
       int64
    use, intrinsic :: ieee_arithmetic, only: &
       ieee_value, &
       ieee_quiet_nan
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: var (KA,IA,JA)
    real(RP), intent(in)  :: area(   IA,JA)
    real(RP), intent(out) :: varmean(KA)

    ! The sums are accumulated in integers (see RSUM_NLIMB), so that the mean does not depend on the
    ! process decomposition, the number of the threads or the order of the summation (issue #3626).
    ! The sum of the area of a level is that of all the columns minus that of the undefined cells.
    ! The largest magnitudes are taken from the bits of the numbers (see RSUM_NONFINITE).
    integer(int64), parameter :: ABSMASK        = huge( 0_int64 )         ! all the bits but the sign
    integer(int64), parameter :: RSUM_NONFINITE = ishft( 2047_int64, 52 ) ! bits of +Inf
    integer(int64) :: bmax (KS:KE+1)            ! bits of the largest magnitude of area*var of each level (KS:KE) and of the area (KE+1)
    integer(int64) :: gbmax(KS:KE+1)
    logical        :: finite(KS:KE)             ! all the terms of the level (and all the areas) are finite in all the processes
    real(DP)       :: gvmax
    integer        :: iexp (KS:KE+1)            ! exponent of gvmax
    real(DP)       :: fact (KS:KE+1)            ! 2**(-iexp)
    integer(int64) :: ibuf (RSUM_NLIMB,KS:KE,2) ! sums of the integers (1: area*var, 2: area of the defined cells)
    integer(int64) :: gbuf (RSUM_NLIMB,KS:KE,2)
    real(DP)       :: s1, s2
    real(DP)       :: w

    integer :: ierr
    integer :: k, i, j, l
#ifdef _OPENACC
    integer(int64) :: pmax(KS:KE,JS:JE)
    integer(int64) :: part(RSUM_NLIMB,KS:KE,JS:JE,2)
    integer(int64) :: m1, amax
    real(DP)       :: x1, x2
    integer(int64) :: n1, n2
#else
    integer(int64) :: isum(RSUM_NLIMB,KS:KE+1) ! KS:KE: area*var, KE+1: area of all the columns
    integer(int64) :: iund(RSUM_NLIMB,KS:KE)   ! area of the undefined cells
    real(DP)       :: x
    integer(int64) :: n, nw(RSUM_NLIMB)
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    !$acc data copyin(var, area) copyout(varmean) create(bmax, fact, finite, ibuf, pmax, part) if(acc_is_present(var))
#endif

    ! 1. the largest magnitude of the terms of each level and of the area, which give the scales of the integers
#ifdef _OPENACC
    !$acc parallel loop gang vector collapse(2) private(m1,w) if(acc_is_present(var))
    do j = JS, JE
    do k = KS, KE
       m1 = 0_int64
       !$acc loop seq
       do i = IS, IE
          if ( var(k,i,j) /= UNDEF ) then
             w  = real( area(i,j), kind=DP )
             m1 = max( m1, iand( transfer( w * real( var(k,i,j), kind=DP ), 0_int64 ), ABSMASK ) )
          endif
       enddo
       pmax(k,j) = m1
    enddo
    enddo

    !$acc parallel loop gang vector private(m1) if(acc_is_present(var))
    do k = KS, KE
       m1 = 0_int64
       !$acc loop seq
       do j = JS, JE
          m1 = max( m1, pmax(k,j) )
       enddo
       bmax(k) = m1
    enddo

    amax = 0_int64
    !$acc parallel loop collapse(2) private(w) reduction(max:amax) if(acc_is_present(var))
    do j = JS, JE
    do i = IS, IE
       w    = real( area(i,j), kind=DP )
       amax = max( amax, iand( transfer( w, 0_int64 ), ABSMASK ) )
    enddo
    enddo
    !$acc update host(bmax(KS:KE)) if(acc_is_present(var))
    bmax(KE+1) = amax
#else
    bmax(:) = 0_int64
    !$omp parallel do private(i,k,w) reduction(max:bmax)
    do j = JS, JE
    do i = IS, IE
       w = real( area(i,j), kind=DP )
       bmax(KE+1) = max( bmax(KE+1), iand( transfer( w, 0_int64 ), ABSMASK ) )
       do k = KS, KE
          if ( var(k,i,j) /= UNDEF ) then
             bmax(k) = max( bmax(k), iand( transfer( w * real( var(k,i,j), kind=DP ), 0_int64 ), ABSMASK ) )
          endif
       enddo
    enddo
    enddo
#endif

    call PROF_rapstart('COMM_Allreduce', 2)
    call MPI_Allreduce( bmax (:),             &
                        gbmax(:),             &
                        KE-KS+2,              &
                        MPI_INTEGER8,         &
                        MPI_MAX,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 2)

    ! a level with a term that is NaN or +-Inf in any process (or any area that is not finite) is not summed,
    ! so that no non-finite number is converted to an integer; its mean is NaN in all the processes
    do k = KS, KE
       finite(k) = ( gbmax(k) < RSUM_NONFINITE .and. gbmax(KE+1) < RSUM_NONFINITE )
    enddo
    do k = KS, KE+1
       if ( gbmax(k) < RSUM_NONFINITE ) then
          gvmax = transfer( gbmax(k), gvmax )
       else
          gvmax = 0.0_DP
       end if
       ! the exponent is bounded from below, so that 2**(-iexp) does not overflow for subnormal numbers
       iexp(k) = max( exponent( gvmax ), minexponent( 1.0_DP ) )
       fact(k) = scale( 1.0_DP, -iexp(k) )
    enddo

    ! 2. each term / 2**iexp is split into RSUM_NLIMB integers of RSUM_BITS bits, and the integers are summed;
    !    the multiplications by the powers of two, the truncations and the sums of the integers are exact
#ifdef _OPENACC
    !$acc update device(fact, finite) if(acc_is_present(var))
    !$acc parallel loop gang vector collapse(2) private(w,x1,x2,n1,n2) if(acc_is_present(var))
    do j = JS, JE
    do k = KS, KE
       !$acc loop seq
       do l = 1, RSUM_NLIMB
          part(l,k,j,1) = 0_int64
          part(l,k,j,2) = 0_int64
       enddo
       !$acc loop seq
       do i = IS, IE
          if ( finite(k) .and. var(k,i,j) /= UNDEF ) then
             w  = real( area(i,j), kind=DP )
             x1 = w * real( var(k,i,j), kind=DP ) * fact(k)
             x2 = w * fact(KE+1)
             !$acc loop seq
             do l = 1, RSUM_NLIMB
                x1 = x1 * RSUM_RADIX
                x2 = x2 * RSUM_RADIX
                n1 = int( x1, kind=int64 )
                n2 = int( x2, kind=int64 )
                part(l,k,j,1) = part(l,k,j,1) + n1
                part(l,k,j,2) = part(l,k,j,2) + n2
                x1 = x1 - real( n1, kind=DP )
                x2 = x2 - real( n2, kind=DP )
             enddo
          endif
       enddo
    enddo
    enddo

    !$acc parallel loop gang vector collapse(2) private(n1,n2) if(acc_is_present(var))
    do k = KS, KE
    do l = 1, RSUM_NLIMB
       n1 = 0_int64
       n2 = 0_int64
       !$acc loop seq
       do j = JS, JE
          n1 = n1 + part(l,k,j,1)
          n2 = n2 + part(l,k,j,2)
       enddo
       ibuf(l,k,1) = n1
       ibuf(l,k,2) = n2
    enddo
    enddo
    !$acc update host(ibuf) if(acc_is_present(var))
#else
    isum(:,:) = 0_int64
    iund(:,:) = 0_int64
    if ( any( finite(:) ) ) then ! none of the levels is summed, if an area is not finite
    !$omp parallel do private(i,k,l,w,x,n,nw) reduction(+:isum,iund)
    do j = JS, JE
    do i = IS, IE
       w = real( area(i,j), kind=DP )

       ! area of the column
       x = w * fact(KE+1)
       do l = 1, RSUM_NLIMB
          x     = x * RSUM_RADIX
          nw(l) = int( x, kind=int64 )
          x     = x - real( nw(l), kind=DP )
          isum(l,KE+1) = isum(l,KE+1) + nw(l)
       enddo

       do k = KS, KE
          if ( .not. finite(k) ) cycle
          if ( var(k,i,j) /= UNDEF ) then
             x = w * real( var(k,i,j), kind=DP ) * fact(k)
             do l = 1, RSUM_NLIMB
                x = x * RSUM_RADIX
                n = int( x, kind=int64 )
                isum(l,k) = isum(l,k) + n
                x = x - real( n, kind=DP )
             enddo
          else
             do l = 1, RSUM_NLIMB
                iund(l,k) = iund(l,k) + nw(l)
             enddo
          endif
       enddo
    enddo
    enddo
    end if

    do k = KS, KE
    do l = 1, RSUM_NLIMB
       ibuf(l,k,1) = isum(l,k)
       ibuf(l,k,2) = isum(l,KE+1) - iund(l,k) ! area of the defined cells
    enddo
    enddo
#endif

    call PROF_rapstart('COMM_Allreduce', 2)
    call MPI_Allreduce( ibuf(:,:,:),            &
                        gbuf(:,:,:),            &
                        RSUM_NLIMB*(KE-KS+1)*2, &
                        MPI_INTEGER8,           &
                        MPI_SUM,                &
                        PRC_LOCAL_COMM_WORLD,   &
                        ierr                    )
    call PROF_rapend  ('COMM_Allreduce', 2)

    ! 3. the value of the sums of the integers (the same in all the processes)
    do k = KS, KE
       s1 = 0.0_DP
       s2 = 0.0_DP
       do l = RSUM_NLIMB, 1, -1
          s1 = ( s1 + real( gbuf(l,k,1), kind=DP ) ) / RSUM_RADIX
          s2 = ( s2 + real( gbuf(l,k,2), kind=DP ) ) / RSUM_RADIX
       enddo
       s1 = scale( s1, iexp(k)    )
       s2 = scale( s2, iexp(KE+1) )

       if ( .not. finite(k) ) then
          varmean(k) = ieee_value( 1.0_RP, ieee_quiet_nan )
       else if ( s2 > 0.0_DP ) then
          varmean(k) = s1 / s2
       else
          varmean(k) = UNDEF
       end if
    enddo
    do k = 1, KS-1
       varmean(k) = UNDEF
    end do
    do k = KE+1, KA
       varmean(k) = UNDEF
    end do

#ifdef _OPENACC
    !$acc update device(varmean) if(acc_is_present(var))
    !$acc end data
#endif

    return
  end subroutine STATISTICS_horizontal_mean_3D

  !-----------------------------------------------------------------------------
  !> Calc horizontal minimum value
  subroutine STATISTICS_horizontal_min_2D( &
       IA, IS, IE, JA, JS, JE, &
       var, &
       varmin )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       HUGE  => CONST_HUGE
    use scale_comm_cartesC, only: &
       COMM_datatype
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: var(IA,JA)
    real(RP), intent(out) :: varmin

    real(RP) :: statval
    real(RP) :: allstatval

    integer :: ierr
    integer :: i, j
    !---------------------------------------------------------------------------

    statval = HUGE
    !$omp parallel do reduction(min:statval)
    !$acc kernels copyin(var) if(acc_is_present(var))
    !$acc loop reduction(min:statval)
    do j = JS, JE
    !$acc loop reduction(min:statval)
    do i = IS, IE
       if ( var(i,j) /= UNDEF .and. var(i,j) < statval ) then
          statval = var(i,j)
       endif
    enddo
    enddo
    !$acc end kernels

    call PROF_rapstart('COMM_Allreduce', 2)
    ! All reduce
    call MPI_Allreduce( statval,              &
                        allstatval,           &
                        1,                    &
                        COMM_datatype,        &
                        MPI_MIN,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 2)

    if ( allstatval < HUGE ) then
       varmin = allstatval
    else
       varmin = UNDEF
    end if

    return
  end subroutine STATISTICS_horizontal_min_2D

  subroutine STATISTICS_horizontal_min_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       var, &
       varmin )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       HUGE  => CONST_HUGE
    use scale_comm_cartesC, only: &
       COMM_datatype
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: var(KA,IA,JA)
    real(RP), intent(out) :: varmin(KA)

    real(RP) :: statval   (KA)
    real(RP) :: allstatval(KA)

    integer :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copyin(var) copyout(varmin) create(statval, allstatval) if(acc_is_present(var))

    !$acc kernels if(acc_is_present(var))
    statval(:) = HUGE
    !$acc end kernels

!    !$omp parallel do reduction(min:statval)
    !$acc kernels if(acc_is_present(var))
    !$acc loop independent
    do j = JS, JE
    !$acc loop independent
    do i = IS, IE
    !$acc loop independent
    do k = KS, KE
#ifdef _OPENACC
       if ( var(k,i,j) /= UNDEF )then
          !$acc atomic update
          statval(k) = min( var(k,i,j), statval(k) )
          !$acc end atomic
       endif
#else
       if ( var(k,i,j) /= UNDEF .and. var(k,i,j) < statval(k) ) then
          statval(k) = var(k,i,j)
       endif
#endif
    enddo
    enddo
    enddo
    !$acc end kernels

    call PROF_rapstart('COMM_Allreduce', 2)
    ! All reduce
    !$acc host_data use_device(statval, allstatval) if(acc_is_present(var))
    call MPI_Allreduce( statval   (KS:KE),    &
                        allstatval(KS:KE),    &
                        KE-KS+1,              &
                        COMM_datatype,        &
                        MPI_MIN,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    !$acc end host_data
    call PROF_rapend  ('COMM_Allreduce', 2)

    !$acc kernels if(acc_is_present(var))
    do k = KS, KE
       if ( allstatval(k) < HUGE ) then
          varmin(k) = allstatval(k)
       else
          varmin(k) = UNDEF
       end if
    enddo
    !$acc end kernels
    !$acc kernels if(acc_is_present(var))
    do k = 1, KS-1
       varmin(k) = UNDEF
    end do
    !$acc end kernels
    !$acc kernels if(acc_is_present(var))
    do k = KE+1, KA
       varmin(k) = UNDEF
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine STATISTICS_horizontal_min_3D

  !-----------------------------------------------------------------------------
  !> Calc horizontal maximum value
  subroutine STATISTICS_horizontal_max_2D( &
       IA, IS, IE, JA, JS, JE, &
       var, &
       varmax )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       HUGE  => CONST_HUGE
    use scale_comm_cartesC, only: &
       COMM_datatype
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: var(IA,JA)
    real(RP), intent(out) :: varmax

    real(RP) :: statval
    real(RP) :: allstatval

    integer :: ierr
    integer :: i, j
    !---------------------------------------------------------------------------

    statval = - HUGE
    !$omp parallel do reduction(max:statval)
    !$acc kernels copyin(var) if(acc_is_present(var))
    !$acc loop reduction(max:statval)
    do j = JS, JE
    !$acc loop reduction(max:statval)
    do i = IS, IE
       if ( var(i,j) /= UNDEF .and. var(i,j) > statval ) then
          statval = var(i,j)
       endif
    enddo
    enddo
    !$acc end kernels

    call PROF_rapstart('COMM_Allreduce', 2)
    ! All reduce
    call MPI_Allreduce( statval,              &
                        allstatval,           &
                        1,                    &
                        COMM_datatype,        &
                        MPI_MAX,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 2)

    if ( allstatval > - HUGE ) then
       varmax = allstatval
    else
       varmax = UNDEF
    end if

    return
  end subroutine STATISTICS_horizontal_max_2D

  subroutine STATISTICS_horizontal_max_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       var, &
       varmax )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       HUGE  => CONST_HUGE
    use scale_comm_cartesC, only: &
       COMM_datatype
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: var(KA,IA,JA)
    real(RP), intent(out) :: varmax(KA)

    real(RP) :: statval   (KA)
    real(RP) :: allstatval(KA)

    integer :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copyin(var) copyout(varmax) create(statval, allstatval) if(acc_is_present(var))

    !$acc kernels if(acc_is_present(var))
    statval(:) = - HUGE
    !$acc end kernels

!    !$omp parallel do reduction(max:statval)
    !$acc kernels if(acc_is_present(var))
    !$acc loop independent
    do j = JS, JE
    !$acc loop independent
    do i = IS, IE
    !$acc loop independent
    do k = KS, KE
#ifdef _OPENACC
       if ( var(k,i,j) /= UNDEF ) then
          !$acc atomic update
          statval(k) = max( var(k,i,j), statval(k) )
          !$acc end atomic
       endif
#else
       if ( var(k,i,j) /= UNDEF .and. var(k,i,j) > statval(k) ) then
          statval(k) = var(k,i,j)
       endif
#endif
    enddo
    enddo
    enddo
    !$acc end kernels

    call PROF_rapstart('COMM_Allreduce', 2)
    ! All reduce
    !$acc host_data use_device(statval, allstatval) if(acc_is_present(var))
    call MPI_Allreduce( statval   (KS:KE),    &
                        allstatval(KS:KE),    &
                        KE-KS+1,              &
                        COMM_datatype,        &
                        MPI_MAX,              &
                        PRC_LOCAL_COMM_WORLD, &
                        ierr                  )
    !$acc end host_data
    call PROF_rapend  ('COMM_Allreduce', 2)

    !$acc kernels if(acc_is_present(var))
    do k = KS, KE
       if ( allstatval(k) > - HUGE ) then
          varmax(k) = allstatval(k)
       else
          varmax(k) = UNDEF
       end if
    enddo
    !$acc end kernels
    !$acc kernels if(acc_is_present(var))
    do k = 1, KS-1
       varmax(k) = UNDEF
    end do
    !$acc end kernels
    !$acc kernels if(acc_is_present(var))
    do k = KE+1, KA
       varmax(k) = UNDEF
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine STATISTICS_horizontal_max_3D

  !-----------------------------------------------------------------------------
  !> Search global maximum & minimum value
  subroutine STATISTICS_detail_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, VA, &
       varname, var, &
       local         )
    use iso_fortran_env, only: &
       int64
    use scale_prc, only: &
       PRC_nprocs
    use scale_comm_cartesC, only: &
       COMM_datatype
    implicit none

    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: VA

    character(len=*), intent(in) :: varname(VA)      !< name of item
    real(RP),         intent(in) :: var(KA,IA,JA,VA) !< values

    logical,          intent(in), optional :: local  !< calc in local node

    real(RP) :: statval_l (  VA,2)
    integer  :: statidx_l (3,VA,2)
    real(RP) :: statval   (  VA,2,0:PRC_nprocs-1)
    integer  :: statidx   (3,VA,2,0:PRC_nprocs-1)
    real(RP) :: allstatval(VA,2)
    integer  :: allstatidx(VA,2)
    logical :: do_globalcomm

    real(RP) :: vmax, vmin
    integer(int64) :: pmax, pmin, idx
    integer  :: kmax, imax, jmax
    integer  :: kmin, imin, jmin
    integer(int64) :: nk, ni
    logical  :: on_device

    integer :: k, i, j
    integer :: ierr
    integer :: v, p
    !---------------------------------------------------------------------------

    do_globalcomm = STATISTICS_use_globalcomm
    if ( present(local) ) do_globalcomm = ( .not. local )

    LOG_NEWLINE
    LOG_INFO("STATISTICS_detail_3D",*) 'Variable Statistics '

    on_device = .false.
#ifdef _OPENACC
    on_device = acc_is_present(var)
#endif

    if ( on_device ) then
       ! Same result as the host loop below: the reported point is the first one
       ! in (k,i,j) storage order whose value equals the max (min).
       nk = int( KE - KS + 1, kind=int64 )
       ni = int( IE - IS + 1, kind=int64 )
       do v = 1, VA
          vmax = -huge(vmax)
          vmin =  huge(vmin)
          !$acc parallel loop collapse(3) reduction(max:vmax) reduction(min:vmin) copyin(var)
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             vmax = max( vmax, var(k,i,j,v) )
             vmin = min( vmin, var(k,i,j,v) )
          end do
          end do
          end do

          pmax = huge(pmax)
          pmin = huge(pmin)
          !$acc parallel loop collapse(3) reduction(min:pmax,pmin) private(idx) copyin(var)
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             idx = int( k - KS, kind=int64 ) &
                 + nk * ( int( i - IS, kind=int64 ) + ni * int( j - JS, kind=int64 ) )
             if ( var(k,i,j,v) == vmax ) pmax = min( pmax, idx )
             if ( var(k,i,j,v) == vmin ) pmin = min( pmin, idx )
          end do
          end do
          end do

          ! no match (e.g. all values are -Inf/+Inf): the host loop keeps the first point
          if ( pmax == huge(pmax) ) pmax = 0_int64
          if ( pmin == huge(pmin) ) pmin = 0_int64

          kmax = KS + int( mod( pmax, nk ) )
          imax = IS + int( mod( pmax / nk, ni ) )
          jmax = JS + int( pmax / ( nk * ni ) )
          kmin = KS + int( mod( pmin, nk ) )
          imin = IS + int( mod( pmin / nk, ni ) )
          jmin = JS + int( pmin / ( nk * ni ) )

          !$acc serial copyin(var) copyout(vmax, vmin)
          vmax = var(kmax,imax,jmax,v)
          vmin = var(kmin,imin,jmin,v)
          !$acc end serial

          statval_l(  v,1) = vmax
          statidx_l(1,v,1) = kmax
          statidx_l(2,v,1) = imax
          statidx_l(3,v,1) = jmax
          statval_l(  v,2) = vmin
          statidx_l(1,v,2) = kmin
          statidx_l(2,v,2) = imin
          statidx_l(3,v,2) = jmin
       enddo
    else
       do v = 1, VA
          statval_l(  v,:) = var(KS,IS,JS,v)
          statidx_l(1,v,:) = KS
          statidx_l(2,v,:) = IS
          statidx_l(3,v,:) = JS
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             if ( var(k,i,j,v) > statval_l(v,1) ) then
                statval_l(  v,1) = var(k,i,j,v)
                statidx_l(1,v,1) = k
                statidx_l(2,v,1) = i
                statidx_l(3,v,1) = j
             end if
             if ( var(k,i,j,v) < statval_l(v,2) ) then
                statval_l(  v,2) = var(k,i,j,v)
                statidx_l(1,v,2) = k
                statidx_l(2,v,2) = i
                statidx_l(3,v,2) = j
             end if
          end do
          end do
          end do
       enddo
    end if

    if ( do_globalcomm ) then
       call PROF_rapstart('COMM_Bcast', 2)

       call MPI_AllGather( statval_l(:,:),       &
                           VA*2,                 &
                           COMM_datatype,        &
                           statval(:,:,:),       &
                           VA*2,                 &
                           COMM_datatype,        &
                           PRC_LOCAL_COMM_WORLD, &
                           ierr )

       call MPI_AllGather( statidx_l(:,:,:),     &
                           3*VA*2,               &
                           MPI_INTEGER,          &
                           statidx(:,:,:,:),     &
                           3*VA*2,               &
                           MPI_INTEGER,          &
                           PRC_LOCAL_COMM_WORLD, &
                           ierr )

       call PROF_rapend  ('COMM_Bcast', 2)

       do v = 1, VA
          allstatval(v,1) = statval(v,1,0)
          allstatval(v,2) = statval(v,2,0)
          allstatidx(v,:) = 0
          do p = 1, PRC_nprocs-1
             if ( statval(v,1,p) > allstatval(v,1) ) then
                allstatval(v,1) = statval(v,1,p)
                allstatidx(v,1) = p
             end if
             if ( statval(v,2,p) < allstatval(v,2) ) then
                allstatval(v,2) = statval(v,2,p)
                allstatidx(v,2) = p
             end if
          end do
          LOG_INFO_CONT(*) '[', trim(varname(v)), ']'
          LOG_INFO_CONT('(1x,A,ES17.10,A,4(I5,A))') '  MAX =', &
                                                       allstatval(v,1), ' (rank=', &
                                                       allstatidx(v,1), '; ', &
                                         statidx(1,v,1,allstatidx(v,1)),',', &
                                         statidx(2,v,1,allstatidx(v,1)),',', &
                                         statidx(3,v,1,allstatidx(v,1)),')'
          LOG_INFO_CONT('(1x,A,ES17.10,A,4(I5,A))') '  MIN =', &
                                                       allstatval(v,2), ' (rank=', &
                                                       allstatidx(v,2), '; ', &
                                         statidx(1,v,2,allstatidx(v,2)),',', &
                                         statidx(2,v,2,allstatidx(v,2)),',', &
                                         statidx(3,v,2,allstatidx(v,2)),')'
       enddo
    else
       ! statistics on each node
       do v = 1, VA
          LOG_INFO_CONT(*) '[', trim(varname(v)), ']'
          LOG_INFO_CONT('(1x,A,ES17.10,A,3(I5,A))') 'MAX = ', &
                                                statval_l(  v,1),' (', &
                                                statidx_l(1,v,1),',', &
                                                statidx_l(2,v,1),',', &
                                                statidx_l(3,v,1),')'
          LOG_INFO_CONT('(1x,A,ES17.10,A,3(I5,A))') 'MIN = ', &
                                                statval_l(  v,2),' (', &
                                                statidx_l(1,v,2),',', &
                                                statidx_l(2,v,2),',', &
                                                statidx_l(3,v,2),')'
       enddo
    endif

    LOG_NEWLINE

    return
  end subroutine STATISTICS_detail_3D

  subroutine STATISTICS_detail_2D( &
       IA, IS, IE, JA, JS, JE, VA, &
       varname, var, &
       local         )
    use scale_prc, only: &
       PRC_nprocs
    use scale_comm_cartesC, only: &
       COMM_datatype
    implicit none

    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: VA

    character(len=*), intent(in) :: varname(VA)   !< name of item
    real(RP),         intent(in) :: var(IA,JA,VA) !< values

    logical,          intent(in), optional :: local ! calc in local node

    real(RP) :: statval_l (  VA,2)
    integer  :: statidx_l (2,VA,2)
    real(RP) :: statval   (  VA,2,0:PRC_nprocs-1)
    integer  :: statidx   (2,VA,2,0:PRC_nprocs-1)
    real(RP) :: allstatval(VA,2)
    integer  :: allstatidx(VA,2)
    logical :: do_globalcomm

    integer :: i, j
    integer :: ierr
    integer :: v, p
    !---------------------------------------------------------------------------

    do_globalcomm = STATISTICS_use_globalcomm
    if ( present(local) ) do_globalcomm = ( .not. local )

    !$acc update host(var) if ( acc_is_present(var) )

    LOG_NEWLINE
    LOG_INFO("STATISTICS_detail_2D",*) 'Variable Statistics '
    do v = 1, VA
       statval_l(  v,:) = var(IS,JS,v)
       statidx_l(1,v,:) = IS
       statidx_l(2,v,:) = JS
       do j = JS, JE
       do i = IS, IE
          if ( var(i,j,v) > statval_l(v,1) ) then
             statval_l(  v,1) = var(i,j,v)
             statidx_l(1,v,1) = i
             statidx_l(2,v,1) = j
          end if
          if ( var(i,j,v) < statval_l(v,2) ) then
             statval_l(  v,2) = var(i,j,v)
             statidx_l(1,v,2) = i
             statidx_l(2,v,2) = j
          end if
       end do
       end do
    enddo

    if ( do_globalcomm ) then
       call PROF_rapstart('COMM_Bcast', 2)

       call MPI_AllGather( statval_l(:,:),       &
                           VA*2,                 &
                           COMM_datatype,        &
                           statval(:,:,:),       &
                           VA*2,                 &
                           COMM_datatype,        &
                           PRC_LOCAL_COMM_WORLD, &
                           ierr )

       call MPI_AllGather( statidx_l(:,:,:),     &
                           2*VA*2,               &
                           MPI_INTEGER,          &
                           statidx(:,:,:,:),     &
                           2*VA*2,               &
                           MPI_INTEGER,          &
                           PRC_LOCAL_COMM_WORLD, &
                           ierr )

       call PROF_rapend  ('COMM_Bcast', 2)

       do v = 1, VA
          allstatval(v,1) = statval(v,1,0)
          allstatval(v,2) = statval(v,2,0)
          allstatidx(v,:) = 0
          do p = 1, PRC_nprocs-1
             if ( statval(v,1,p) > allstatval(v,1) ) then
                allstatval(v,1) = statval(v,1,p)
                allstatidx(v,1) = p
             end if
             if ( statval(v,2,p) < allstatval(v,2) ) then
                allstatval(v,2) = statval(v,2,p)
                allstatidx(v,2) = p
             end if
          end do
          LOG_INFO_CONT(*) '[', trim(varname(v)), ']'
          LOG_INFO_CONT('(1x,A,ES17.10,A,3(I5,A))') '  MAX =', &
                                                       allstatval(v,1), ' (rank=', &
                                                       allstatidx(v,1), '; ', &
                                         statidx(1,v,1,allstatidx(v,1)),',', &
                                         statidx(2,v,1,allstatidx(v,1)),')'
          LOG_INFO_CONT('(1x,A,ES17.10,A,3(I5,A))') '  MIN =', &
                                                       allstatval(v,2), ' (rank=', &
                                                       allstatidx(v,2), '; ', &
                                         statidx(1,v,2,allstatidx(v,2)),',', &
                                         statidx(2,v,2,allstatidx(v,2)),')'
       enddo
    else
       ! statistics on each node
       do v = 1, VA
          LOG_INFO_CONT(*) '[', trim(varname(v)), ']'
          LOG_INFO_CONT('(1x,A,ES17.10,A,2(I5,A))') 'MAX = ', &
                                                statval_l(  v,1),' (', &
                                                statidx_l(1,v,1),',', &
                                                statidx_l(2,v,1),')'
          LOG_INFO_CONT('(1x,A,ES17.10,A,2(I5,A))') 'MIN = ', &
                                                statval_l(  v,2),' (', &
                                                statidx_l(1,v,2),',', &
                                                statidx_l(2,v,2),')'
       enddo
    endif

    LOG_NEWLINE

    return
  end subroutine STATISTICS_detail_2D

  !-----------------------------------------------------------------------------
  !
  ! Summation (1D):
  !   Compenstaed summation of ARRAY (1D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_summation_1D( &
      IA,    & ! (in)
      ARRAY, & ! (in)
      UNDEF  ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    real(RP), intent(in) :: ARRAY(IA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_summation_1D

    ! work
    integer :: i

    real(RP) :: tmp_ARRAY(IA)
    real(RP) :: tmp
    real(RP) :: res
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:) - UNDEF ) > EPS ) ) then
        where( abs( ARRAY(:) - UNDEF ) > EPS )
          tmp_ARRAY(:) = ARRAY(:)
        else where
          tmp_ARRAY(:) = 0.0_RP
        end where
      else
        STATISTICS_summation_1D = UNDEF
        return ! end function
      end if
    else
      tmp_ARRAY(:) = ARRAY(:)
    end if

    STATISTICS_summation_1D = 0.0_RP

    tmp = 0.0_RP
    res = 0.0_RP

    ! Kahan's Compensated Summation (Kahan 1965)
    do i = 1, IA
      tmp = STATISTICS_summation_1D + ( tmp_ARRAY(i) + res )
      res = ( tmp_ARRAY(i) + res ) - ( tmp - STATISTICS_summation_1D )
      STATISTICS_summation_1D = tmp
    end do

    return
  end function STATISTICS_summation_1D

  !-----------------------------------------------------------------------------
  !
  ! Summation (2D):
  !   Compenstaed summation of ARRAY (2D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_summation_2D( &
      IA, JA, & ! (in)
      ARRAY,  & ! (in)
      UNDEF   ) ! (in)
    implicit none

    ! arguments
    integer , intent(in) :: IA
    integer , intent(in) :: JA
    real(RP), intent(in) :: ARRAY(IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_summation_2D

    ! work
    integer :: i, j

    real(RP) :: tmp_ARRAY(IA,JA)
    real(RP) :: tmp
    real(RP) :: res
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:,:) - UNDEF ) > EPS ) ) then
        where( abs( ARRAY(:,:) - UNDEF ) > EPS )
          tmp_ARRAY(:,:) = ARRAY(:,:)
        else where
          tmp_ARRAY(:,:) = 0.0_RP
        end where
      else
        STATISTICS_summation_2D = UNDEF
        return ! end function
      end if
    else
      tmp_ARRAY(:,:) = ARRAY(:,:)
    end if

    STATISTICS_summation_2D = 0.0_RP

    tmp = 0.0_RP
    res = 0.0_RP

    ! Kahan's Compensated Summation (Kahan 1965)
    do j = 1, JA
    do i = 1, IA
      tmp = STATISTICS_summation_2D + ( tmp_ARRAY(i,j) + res )
      res = ( tmp_ARRAY(i,j) + res ) - ( tmp - STATISTICS_summation_2D )
      STATISTICS_summation_2D = tmp
    end do
    end do

    return
  end function STATISTICS_summation_2D

  !-----------------------------------------------------------------------------
  !
  ! Summation (3D):
  !   Compenstaed summation of ARRAY (3D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_summation_3D( &
      KA, IA, JA, & ! (in)
      ARRAY,      & ! (in)
      UNDEF       ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: KA
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(KA,IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_summation_3D

    ! work
    integer :: i, j, k

    real(RP) :: tmp_ARRAY(KA,IA,JA)
    real(RP) :: tmp
    real(RP) :: res
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:,:,:) - UNDEF ) > EPS ) ) then
        where( abs( ARRAY(:,:,:) - UNDEF ) > EPS )
          tmp_ARRAY(:,:,:) = ARRAY(:,:,:)
        else where
          tmp_ARRAY(:,:,:) = 0.0_RP
        end where
      else
        STATISTICS_summation_3D = UNDEF
        return ! end function
      end if
    else
      tmp_ARRAY(:,:,:) = ARRAY(:,:,:)
    end if

    STATISTICS_summation_3D = 0.0_RP

    tmp = 0.0_RP
    res = 0.0_RP

    ! Kahan's Compensated Summation (Kahan 1965)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      tmp = STATISTICS_summation_3D + ( tmp_ARRAY(i,j,k) + res )
      res = ( tmp_ARRAY(i,j,k) + res ) - ( tmp - STATISTICS_summation_3D )
      STATISTICS_summation_3D = tmp
    end do
    end do
    end do

    return
  end function STATISTICS_summation_3D

  !-----------------------------------------------------------------------------
  !
  ! Average (1D):
  !   average of ARRAY (1D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_average_1D( &
      IA,    & ! (in)
      ARRAY, & ! (in)
      UNDEF  ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    real(RP), intent(in) :: ARRAY(IA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_average_1D
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:) - UNDEF ) > EPS ) ) then
        STATISTICS_average_1D = STATISTICS_summation( IA, ARRAY(:), UNDEF ) &
                              / real( count( abs( ARRAY(:) - UNDEF ) > EPS ), kind=RP )
      else
        STATISTICS_average_1D = UNDEF
      end if
    else
      STATISTICS_average_1D = STATISTICS_summation( IA, ARRAY(:) ) &
                            / real( IA, kind=RP )
    end if

    return
  end function STATISTICS_average_1D

  !-----------------------------------------------------------------------------
  !
  ! Average (2D):
  !   average of ARRAY (2D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_average_2D( &
      IA, JA, & ! (in)
      ARRAY,  & ! (in)
      UNDEF   ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_average_2D
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:,:) - UNDEF ) > EPS ) ) then
        STATISTICS_average_2D = STATISTICS_summation( IA, JA, ARRAY(:,:), UNDEF ) &
                              / real( count( abs( ARRAY(:,:) - UNDEF ) > EPS ), kind=RP )
      else
        STATISTICS_average_2D = UNDEF
      end if
    else
      STATISTICS_average_2D = STATISTICS_summation( IA, JA, ARRAY(:,:) ) &
                            / real( IA*JA, kind=RP )
    end if

    return
  end function STATISTICS_average_2D

  !-----------------------------------------------------------------------------
  !
  ! Average (3D):
  !   average of ARRAY (3D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_average_3D( &
      KA, IA, JA, & ! (in)
      ARRAY,      & ! (in)
      UNDEF       ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: KA
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(KA,IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_average_3D
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( any( abs( ARRAY(:,:,:) - UNDEF ) > EPS ) ) then
        STATISTICS_average_3D = STATISTICS_summation( KA, IA, JA, ARRAY(:,:,:), UNDEF ) &
                              / real( count( abs( ARRAY(:,:,:) - UNDEF ) > EPS ), kind=RP )
      else
        STATISTICS_average_3D = UNDEF
      end if
    else
      STATISTICS_average_3D = STATISTICS_summation( KA, IA, JA, ARRAY(:,:,:) ) &
                            / real( KA*IA*JA, kind=RP )
    end if

    return
  end function STATISTICS_average_3D

  !-----------------------------------------------------------------------------
  !
  ! Variance (1D):
  !   variance of ARRAY (1D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_variance_1D( &
      IA,    & ! (in)
      ARRAY, & ! (in)
      UNDEF  ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    real(RP), intent(in) :: ARRAY(IA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_variance_1D

    ! work
    real(RP) :: tmp_ARRAY(IA)
    real(RP) :: tmp
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( count( abs( ARRAY(:) - UNDEF ) > EPS ) > 1 ) then
        tmp = STATISTICS_average( IA, ARRAY(:), UNDEF )

        where( abs( ARRAY(:) - UNDEF ) > EPS )
          tmp_ARRAY(:) = ( ARRAY(:) - tmp )**2
        else where
          tmp_ARRAY(:) = UNDEF
        end where

        STATISTICS_variance_1D = STATISTICS_summation( IA, tmp_ARRAY(:), UNDEF ) &
                               / real( count( abs( ARRAY(:) - UNDEF ) > EPS ) - 1, kind=RP )
      else
        STATISTICS_variance_1D = UNDEF
      end if
    else
      STATISTICS_variance_1D = STATISTICS_summation( IA, ( ARRAY(:) - STATISTICS_average( IA, ARRAY(:) ) )**2 ) &
                             / real( IA - 1, kind=RP )
    end if

    return
  end function STATISTICS_variance_1D

  !-----------------------------------------------------------------------------
  !
  ! Variance (2D):
  !   variance of ARRAY (2D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_variance_2D( &
      IA, JA, & ! (in)
      ARRAY,  & ! (in)
      UNDEF   ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_variance_2D

    ! work
    real(RP) :: tmp_ARRAY(IA,JA)
    real(RP) :: tmp
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( count( abs( ARRAY(:,:) - UNDEF ) > EPS ) > 1 ) then
        tmp = STATISTICS_average( IA, JA, ARRAY(:,:), UNDEF )

        where( abs( ARRAY(:,:) - UNDEF ) > EPS )
          tmp_ARRAY(:,:) = ( ARRAY(:,:) - tmp )**2
        else where
          tmp_ARRAY(:,:) = UNDEF
        end where

        STATISTICS_variance_2D = STATISTICS_summation( IA, JA, tmp_ARRAY(:,:), UNDEF ) &
                               / real( count( abs( ARRAY(:,:) - UNDEF ) > EPS ) - 1, kind=RP )
      else
        STATISTICS_variance_2D = UNDEF
      end if
    else
      STATISTICS_variance_2D = STATISTICS_summation( IA, JA, ( ARRAY(:,:) - STATISTICS_average( IA, JA, ARRAY(:,:) ) )**2 ) &
                             / real( IA*JA - 1, kind=RP )
    end if

    return
  end function STATISTICS_variance_2D

  !-----------------------------------------------------------------------------
  !
  ! Variance (3D):
  !   variance of ARRAY (3D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_variance_3D( &
      KA, IA, JA, & ! (in)
      ARRAY,      & ! (in)
      UNDEF       ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: KA
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(KA,IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_variance_3D

    ! work
    real(RP) :: tmp_ARRAY(KA,IA,JA)
    real(RP) :: tmp
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( count( abs( ARRAY(:,:,:) - UNDEF ) > EPS ) > 1 ) then
        tmp = STATISTICS_average( KA, IA, JA, ARRAY(:,:,:), UNDEF )

        where( abs( ARRAY(:,:,:) - UNDEF ) > EPS )
          tmp_ARRAY(:,:,:) = ( ARRAY(:,:,:) - tmp )**2
        else where
          tmp_ARRAY(:,:,:) = UNDEF
        end where

        STATISTICS_variance_3D = STATISTICS_summation(  KA, IA, JA, tmp_ARRAY(:,:,:), UNDEF ) &
                               / real( count( abs( ARRAY(:,:,:) - UNDEF ) > EPS ) - 1, kind=RP )
      else
        STATISTICS_variance_3D = UNDEF
      end if
    else
      STATISTICS_variance_3D = STATISTICS_summation( KA, IA, JA, ( ARRAY(:,:,:) - STATISTICS_average( KA, IA, JA, ARRAY(:,:,:) ) )**2 ) &
                             / real( KA*IA*JA - 1, kind=RP )
    end if

    return
  end function STATISTICS_variance_3D

  !-----------------------------------------------------------------------------
  !
  ! Standard deviation (1D):
  !   standard deviation of ARRAY (1D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_stddev_1D( &
      IA,    & ! (in)
      ARRAY, & ! (in)
      UNDEF  ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    real(RP), intent(in) :: ARRAY(IA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_stddev_1D
    !---------------------------------------------------------------------------

    STATISTICS_stddev_1D = sqrt( STATISTICS_variance( IA, ARRAY(:), UNDEF ) )

    return
  end function STATISTICS_stddev_1D

  !-----------------------------------------------------------------------------
  !
  ! Standard deviation (2D):
  !   standard deviation of ARRAY (2D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_stddev_2D( &
      IA, JA, & ! in)
      ARRAY,  & ! (in)
      UNDEF   ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_stddev_2D
    !---------------------------------------------------------------------------

    STATISTICS_stddev_2D = sqrt( STATISTICS_variance( IA, JA, ARRAY(:,:), UNDEF ) )

    return
  end function STATISTICS_stddev_2D

  !-----------------------------------------------------------------------------
  !
  ! Standard deviation (3D):
  !   standard deviation of ARRAY (3D)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_stddev_3D( &
      KA, IA, JA, & ! (in)
      ARRAY,      & ! (in)
      UNDEF       ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: KA
    integer,  intent(in) :: IA
    integer,  intent(in) :: JA
    real(RP), intent(in) :: ARRAY(KA,IA,JA)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_stddev_3D
    !---------------------------------------------------------------------------

    STATISTICS_stddev_3D = sqrt( STATISTICS_variance( KA, IA, JA, ARRAY(:,:,:), UNDEF ) )

    return
  end function STATISTICS_stddev_3D

  !-----------------------------------------------------------------------------
  !
  ! Covariance:
  !   covariance between ARRAY1 and ARRAY2
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_covariance( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! argument
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_covariance

    ! works
    real(RP) :: tmp_ARRAY1(IA1)
    real(RP) :: tmp_ARRAY2(IA2)

    real(RP), allocatable :: fixed_ARRAY1(:)
    real(RP), allocatable :: fixed_ARRAY2(:)

    integer :: n
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      n = STATISTICS_undef_arraysize( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF )

      if( n > 1 ) then
        ! embed undefined value each other
        tmp_ARRAY1 = STATISTICS_undef_embed( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF )
        tmp_ARRAY2 = STATISTICS_undef_embed( IA2, IA1, ARRAY2(:), ARRAY1(:), UNDEF )

        allocate( fixed_ARRAY1(n) )
        allocate( fixed_ARRAY2(n) )

        ! generate arrays without undefined value
        fixed_ARRAY1(:) = pack( tmp_ARRAY1(:), abs( tmp_ARRAY1(:) - UNDEF ) > EPS )
        fixed_ARRAY2(:) = pack( tmp_ARRAY2(:), abs( tmp_ARRAY2(:) - UNDEF ) > EPS )

        STATISTICS_covariance = STATISTICS_summation( n, ( fixed_ARRAY1(:) - STATISTICS_average( n, ARRAY1(:), UNDEF ) ) &
                                                       * ( fixed_ARRAY2(:) - STATISTICS_average( n, ARRAY2(:), UNDEF ) ) ) &
                              / real( n-1, kind=RP )

        deallocate( fixed_ARRAY1 )
        deallocate( fixed_ARRAY2 )
      else
        STATISTICS_covariance = UNDEF
      end if
    else
      n = STATISTICS_undef_arraysize( IA1, IA2, ARRAY1(:), ARRAY2(:) )
      ! simple covariance
      STATISTICS_covariance = STATISTICS_summation( n, ( ARRAY1(:) - STATISTICS_average( n, ARRAY1(:) ) ) &
                                                     * ( ARRAY2(:) - STATISTICS_average( n, ARRAY2(:) ) ) ) &
                            / real( n-1, kind=RP )
    end if

    return
  end function STATISTICS_covariance

  !-----------------------------------------------------------------------------
  !
  ! Correlation coefficient:
  !   correlation coffiecient between ARRAY1 and ARRAY2
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_correlation( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_correlation
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( abs( STATISTICS_covariance( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF ) - UNDEF ) > EPS .and. &
          abs( STATISTICS_stddev( IA1, ARRAY1(:), UNDEF ) - UNDEF ) > EPS                     .and. &
          abs( STATISTICS_stddev( IA2, ARRAY2(:), UNDEF ) - UNDEF ) > EPS                     .and. &
          abs( STATISTICS_stddev( IA1, ARRAY1(:), UNDEF )         ) > 0.0_RP                  .and. &
          abs( STATISTICS_stddev( IA2, ARRAY2(:), UNDEF )         ) > 0.0_RP                        ) then
        ! correlation coefficient without undefined value
        STATISTICS_correlation = STATISTICS_covariance( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF ) &
                               / ( STATISTICS_stddev( IA1, ARRAY1(:), UNDEF ) &
                                 * STATISTICS_stddev( IA2, ARRAY2(:), UNDEF ) )
      else
        STATISTICS_correlation = UNDEF
      end if
    else
      ! simple correlation coefficient
      STATISTICS_correlation = STATISTICS_covariance( IA1, IA2, ARRAY1(:), ARRAY2(:) ) &
                             / ( STATISTICS_stddev( IA1, ARRAY1(:) ) &
                               * STATISTICS_stddev( IA2, ARRAY2(:) ) )
    end if

    return
  end function STATISTICS_correlation

  !-----------------------------------------------------------------------------
  !
  ! Regression coefficient:
  !   regression coffiecient of ARRAY1 to ARRAY2
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_regression( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real :: STATISTICS_regression
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      if( abs( STATISTICS_correlation( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF ) - UNDEF ) > EPS .and. &
          abs( STATISTICS_stddev( IA1, ARRAY1(:), UNDEF ) - UNDEF ) > EPS                      .and. &
          abs( STATISTICS_stddev( IA2, ARRAY2(:), UNDEF ) - UNDEF ) > EPS                      .and. &
          abs( STATISTICS_stddev( IA2, ARRAY2(:), UNDEF )         ) > 0.0_RP                         ) then
        ! regression coefficient without undefined value
        STATISTICS_regression = STATISTICS_correlation( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF ) &
                              * STATISTICS_stddev( IA1, ARRAY1(:), UNDEF ) &
                              / STATISTICS_stddev( IA2, ARRAY2(:), UNDEF )
      else
        STATISTICS_regression = UNDEF
      end if
    else
      ! simple regression coefficient
      STATISTICS_regression = STATISTICS_correlation( IA1, IA2, ARRAY1(:), ARRAY2(:) ) &
                            * STATISTICS_stddev( IA1, ARRAY1(:) ) &
                            / STATISTICS_stddev( IA2, ARRAY2(:) )
    end if

    return
  end function STATISTICS_regression

  !-----------------------------------------------------------------------------
  !
  ! Lag correlation coefficient:
  !   correlation between ARRAY1(t) and ARRAY2(t+LAG)
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_lag_correlation( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      LAG,      & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    integer,  intent(in) :: LAG

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_lag_correlation

    ! works
    real(RP) :: tmp(IA2)
    !---------------------------------------------------------------------------

    tmp(:) = eoshift( ARRAY2(:), LAG, UNDEF )

    STATISTICS_lag_correlation = STATISTICS_correlation( IA1, IA2, ARRAY1(:), tmp(:), UNDEF )

    return
  end function STATISTICS_lag_correlation

  !-----------------------------------------------------------------------------
  !
  ! Partial correlation coefficient:
  !   correlation between ARRAY1 and ARRAY2 excepting influence of ARRAY3
  !
  !-----------------------------------------------------------------------------
  function STATISTICS_partial_correlation( &
      IA1, IA2, IA3, & ! (in)
      ARRAY1,        & ! (in)
      ARRAY2,        & ! (in)
      ARRAY3,        & ! (in)
      UNDEF          ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2, IA3
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)
    real(RP), intent(in) :: ARRAY3(IA3)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_partial_correlation

    ! works
    real(RP) :: corr12
    real(RP) :: corr13
    real(RP) :: corr23
    !---------------------------------------------------------------------------

    if( present( UNDEF ) ) then
      corr12 = STATISTICS_correlation( IA1, IA2, ARRAY1(:), ARRAY2(:), UNDEF )
      corr13 = STATISTICS_correlation( IA1, IA3, ARRAY1(:), ARRAY3(:), UNDEF )
      corr23 = STATISTICS_correlation( IA2, IA3, ARRAY2(:), ARRAY3(:), UNDEF )

      if( corr12 == UNDEF .or. &
          corr13 == UNDEF .or. &
          corr23 == UNDEF      ) then
        ! return undefined value if correlation can't calculate
        STATISTICS_partial_correlation = UNDEF
      else if( corr12 >= 1.0_RP .or. &
               corr13 >= 1.0_RP .or. &
               corr23 >= 1.0_RP      ) then
        ! return undefined value if correlation is 1
        STATISTICS_partial_correlation = UNDEF
      else
        ! partial correlation without undefined value
        STATISTICS_partial_correlation = ( corr12 - ( corr13 * corr23 ) ) &
                                       / sqrt( ( 1.0_RP - corr13**2 ) * ( 1.0_RP - corr23**2 ) )
      endif
    else
      corr12 = STATISTICS_correlation( IA1, IA2, ARRAY1(:), ARRAY2(:) )
      corr13 = STATISTICS_correlation( IA1, IA3, ARRAY1(:), ARRAY3(:) )
      corr23 = STATISTICS_correlation( IA2, IA3, ARRAY2(:), ARRAY3(:) )

      ! simple partial correlation
      STATISTICS_partial_correlation = ( corr12 - ( corr13 * corr23 ) ) &
                                     / sqrt( ( 1.0_RP - corr13**2 ) * ( 1.0_RP - corr23**2 ) )
    end if

    return
  end function STATISTICS_partial_correlation

  !-----------------------------------------------------------------------------
  function STATISTICS_undef_replace( &
      IA,     & ! (in)
      ARRAY,  & ! (in)
      UNDEF1, & ! (in)
      UNDEF2  ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA
    real(RP), intent(in) :: ARRAY(IA)
    real(RP), intent(in) :: UNDEF1
    real(RP), intent(in) :: UNDEF2

    ! function result
    real(RP) :: STATISTICS_undef_replace(IA)

    ! works
    integer :: i
    !---------------------------------------------------------------------------

    do i = 1, IA
      if( abs( ARRAY(i) - UNDEF2 ) > EPS ) then
        STATISTICS_undef_replace(i) = ARRAY(i)
      else
        STATISTICS_undef_replace(i) = UNDEF1
      end if
    end do

    return
  end function STATISTICS_undef_replace

  !-----------------------------------------------------------------------------
  function STATISTICS_undef_embed( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    real(RP) :: STATISTICS_undef_embed(IA1)

    ! works
    integer :: i
    !---------------------------------------------------------------------------

    ! check the length of input arrays
    if( IA1 /= IA2 ) then
      write(*,*) "Error: different array size !!"
      stop
    end if

    do i = 1, IA1
      if( abs( ARRAY2(i) - UNDEF ) > EPS ) then
        STATISTICS_undef_embed(i) = ARRAY1(i)
      else
        STATISTICS_undef_embed(i) = UNDEF
      end if
    end do
  end function STATISTICS_undef_embed

  !-----------------------------------------------------------------------------
  function STATISTICS_undef_arraysize( &
      IA1, IA2, & ! (in)
      ARRAY1,   & ! (in)
      ARRAY2,   & ! (in)
      UNDEF     ) ! (in)
    implicit none

    ! arguments
    integer,  intent(in) :: IA1, IA2
    real(RP), intent(in) :: ARRAY1(IA1)
    real(RP), intent(in) :: ARRAY2(IA2)

    real(RP), intent(in), optional :: UNDEF

    ! function result
    integer :: STATISTICS_undef_arraysize

    ! works
    integer :: i, cnt
    !---------------------------------------------------------------------------

    ! check the length of input arrays
    if( IA1 /= IA2 ) then
      write(*,*) "Error: different array size !!"
      stop
    end if

    if( present( UNDEF ) ) then
      cnt = 0
      do i = 1, IA1
        if( abs( ARRAY1(i) - UNDEF ) > EPS .and. &
            abs( ARRAY2(i) - UNDEF ) > EPS       ) then
          cnt = cnt + 1
        end if
      end do
      ! array size excepting number of undefined values
      STATISTICS_undef_arraysize = cnt
    else
      ! simple array size
      STATISTICS_undef_arraysize = IA1
    end if

    return
  end function STATISTICS_undef_arraysize

end module scale_statistics
