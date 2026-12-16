!-------------------------------------------------------------------------------
!> The momentum fluxes in the mass-flux form and their metric (issue #3869, stage 1).
!!
!! Run on one process with the halo of the widest stencil (IHALO = JHALO = 4), with the
!! configuration file as the first argument: run_dyn_massflux.conf (3-D, KMAX = 12), run_dyn_massflux_2d.conf
!! (2-D, IMAX = 1), run_dyn_massflux_k{3,4,5,6,7,8}.conf (KMAX = 3 to 8: the columns shorter than the
!! stencils of some schemes, issue #3871; T6 with KMAX = 5),
!! run_dyn_massflux_k2.conf and run_dyn_massflux_k1.conf (KMAX = 2 and 1, see T5),
!! and run_dyn_massflux_2d_k2.conf (2-D with KMAX = 2).
!! The grid is stretched in z (FZ; not with KMAX = 1) and, in 3-D, in x and y (the buffers). The configurations are
!! not periodic: the fields of the test are not, and the setup of the metric exchanges its halos.
!! (T1) The metric of ATMOS_DYN_FVM_metric_massflux_setup against the areas and the volumes of
!!      ATMOS_GRID_CARTESC_REAL, with a hill and analytic map factors (+-15 %); the reciprocals; the
!!      setup again with other map factors and the finalize (twice).
!! (T2) With a uniform velocity U and random mass fluxes (Z = 0 at KS-1 and KE), every flux of the nine
!!      routines is U times the mean of its two mass fluxes, and the convergence of the fluxes of each
!!      momentum is U times the mean of the convergences of the mass fluxes of its two cells at XYZ;
!!      the points outside the range written are not changed, and the fluxes computed in four blocks
!!      are those computed in one. All the schemes, through the pointers of ATMOS_DYN_FVM_flux_setup.
!! (T4) The pointers set by ATMOS_DYN_FVM_flux_setup give the results of the routines of each scheme
!!      called directly, and ATMOS_DYN_FVM_flux_nhalo is the halo width of the scheme.
!! (T5) With KMAX < 3, the vertical fluxes (fluxMFZ_*) of all the schemes, with UNDEF at all the points
!!      that they must not read (all of them for fluxMFZ_XYW, and with KMAX = 1 for all the routines):
!!      the fluxes of MOMZ are zero, and those of MOMX and MOMY are zero at KS-1 and KE and, with
!!      KMAX = 2, of the second order (UD1: the first) at KS. In T2, the fluxes of MOMZ are then zero,
!!      and the convergence of the fluxes of MOMZ is not checked.
!! (T3, the comparison with the routines of the momentum form, was removed with them; T6 replaces it.)
!! (T6) The frozen reference of the nine routines of all the schemes (double precision only; with
!!      run_dyn_massflux.conf, run_dyn_massflux_2d.conf and run_dyn_massflux_k5.conf), in
!!      test_atmos_dyn_massflux_t6_{3d,2d,k5}_dp.txt: on inputs given by an integer hash, exact in double
!!      precision (the same with every compiler), with CDZ uniform and stretched, the fluxes of three full
!!      columns of each routine (all the levels written) within T6TOL epsilon of the scale of the routine,
!!      and two sums over all the points written of the fluxes quantized to 2^-40 of the scale (integers:
!!      independent of the order of the summation) within one unit per point. It was written, with the
!!      second argument "freeze_t6=<commit>" (the DEBUG build with gfortran), by the library of develop
!!      7a1343891, where a test (T3, removed with them) compared the routines with the routines of the
!!      momentum form times the areas of the faces; write it again only for a reviewed change of the
!!      results. The records of fluxMFZ_XYW of UD5 and UD7 and of fluxMFZ_UYZ and fluxMFZ_XVZ of UD7 and CD8
!!      of the k5 file were written again for issue #3871 (the short columns: the routines call those of
!!      the lower scheme), and are equal to those of UD3 and of UD5 and CD6 (T9 checks them). The control: the
!!      velocity at KS+1 times 1 + 2^-16 moves the fluxes of the columns of every record beyond 1E3
!!      times the tolerance (the second column, (IS, JS+7), is chosen so), and the sums are printed.
!! (T7) The vertical flux of MOMZ (fluxMFZ_XYW) is mirror-symmetric between the bottom and the top: the
!!      column mirrored about the middle of the domain (mflx and val negated, num_diff and CDZ mirrored)
!!      gives the mirrored fluxes within 100 epsilon of the largest flux, for mass fluxes all upward, all
!!      downward and of both signs, on a uniform and a stretched grid, for all the schemes with KMAX >= 3
!!      (in a column shorter than its stencils, a scheme calls the lower one, issue #3871); and neither
!!      val nor mflx is read at KS-1 and KE (UNDEF there: the CHECK of the
!!      DEBUG build, and the same fluxes). The control: on the stretched grid, the mirrored column on
!!      the grid not mirrored breaks the symmetry (all but UD1, which does not extrapolate the face
!!      values). (Port of check_fluxw_mirror of test_atmos_dyn.f90, issues #3732 and #3744.)
!! (T8) With KMAX >= 3, fluxMFZ_XYW of all the schemes, in both precisions, with a uniform mass flux
!!      (upward and downward) and num_diff = 0, and with other values (1000) at all the points that
!!      must not be used (mflx, val and num_diff at KS-1 and KE and beyond, num_diff at KS):
!!      on the uniform and the stretched grid, for val (w) linear in z, zero at the bottom or the top
!!      boundary face, the fluxes at KS and KE are 0.5 mflx times the value of the profile at the full
!!      level (the face values extrapolated linearly from KS and KS+1, KE-1 and KE-2, by the weights of
!!      bnd_face_weights; UD1: 0.5 mflx val(KS) and 0.5 mflx val(KE-1)), and for val quadratic they
!!      are 0.5 mflx times the value of the profile minus the remainder of the linear interpolation
!!      through the two half levels (the extrapolation is of the second order); with the linear
!!      profile the inner fluxes are mflx times the value of the profile at the full level on the
!!      uniform grid, and with CD2 also on the stretched grid (UD1: mflx times the upwind val, on both).
!!      The fluxes at KE+1 are zero. The controls (linear profiles, all but UD1): CDZ at KS and KE, or at KS+1 and
!!      KE-1, times 1.25 (the weights of bnd_face_weights) move the flux next to the face of the anchor
!!      beyond 1E3 times the tolerance. (Port of check_fluxw_linear and check_fluxw_bnd of
!!      test_atmos_dyn.f90, issue #3744; tolerance 100 epsilon of the scale of each flux.)
!! (T9) The vertical interpolations and fluxes of all the schemes in short columns (issue #3871), with every
!!      KMAX of the configurations, in both precisions: ATMOS_DYN_FVM_flux_valueW_Z (called in a kernel in the
!!      OpenACC builds), ATMOS_DYN_FVM_fluxMFZ_XYZ with and without FLAG_NUM_DIFF, fluxMFZ_XYW (KMAX < 3: zero),
!!      fluxMFZ_UYZ and fluxMFZ_XVZ (in 2-D, its TwoD branch), through the pointers, on the uniform and the
!!      stretched grid. The inputs are UNDEF outside the levels that may be read (mflx outside KS to KE-1,
!!      val outside KS to KE (KS to KE-1 for w), num_diff outside KS to KE-1 (KS+1 to KE-1 for fluxMFZ_XYW;
!!      everywhere without FLAG_NUM_DIFF), GSQRT everywhere): the CHECK of the DEBUG build, and the results
!!      are the same (bitwise) with other values there. The oracle: at each face the highest order of the
!!      family of the scheme whose stencil lies inside the column (KS to KE, KS to KE-1 for w), with the upwind
!!      and the downwind side chosen separately for the upwind schemes, down to the second order (CD2; UD1
!!      keeps the first), with the weights of the scheme (Koren (1993) with its limiter), times the mean mass
!!      flux, plus num_diff (not UD1), within 16 epsilon of the scale; fluxMFZ_XYW at KS and KE as in T8.
!!      The fluxes at KS-1 (not fluxMFZ_XYW) and KE are zero, and the points outside the range written are
!!      not changed. The control (all but UD1 and CD2): the order of the scheme at every face (on the second
!!      inputs, at the faces whose stencil lies in 1:KA) differs from the results beyond 1E3 times the tolerance.
!! The largest errors are printed in units of epsilon times their scales.
!! In 2-D the fluxes in x (fluxMFX_*) are not called (they are not used in 2-D).
!<
#include "scalelib.h"
program test_atmos_dyn_massflux
  use scale
  use scale_precision
  use scale_io
  use scale_prc, only: PRC_myrank
  use scale_prc_cartesC, only: PRC_CARTESC_setup, PRC_TwoD
  use scale_const, only: UNDEF => CONST_UNDEF, PI => CONST_PI
  use scale_file, only: FILE_setup
  use scale_file_cartesC, only: FILE_CARTESC_setup
  use scale_comm_cartesC, only: COMM_setup, COMM_regist
  use scale_atmos_grid_cartesC_index
  use scale_ocean_grid_cartesC_index, only: OKMAX, OKA
  use scale_land_grid_cartesC_index, only: LKMAX, LKA
  use scale_urban_grid_cartesC_index, only: UKMAX, UKA
  use scale_atmos_grid_cartesC, only: &
     ATMOS_GRID_CARTESC_setup, &
     CDZ => ATMOS_GRID_CARTESC_CDZ, FDZ => ATMOS_GRID_CARTESC_FDZ, &
     CDX => ATMOS_GRID_CARTESC_CDX, FDX => ATMOS_GRID_CARTESC_FDX, &
     CDY => ATMOS_GRID_CARTESC_CDY, FDY => ATMOS_GRID_CARTESC_FDY, &
     RCDX => ATMOS_GRID_CARTESC_RCDX, RFDX => ATMOS_GRID_CARTESC_RFDX, &
     RCDY => ATMOS_GRID_CARTESC_RCDY, RFDY => ATMOS_GRID_CARTESC_RFDY, &
     CX  => ATMOS_GRID_CARTESC_CX,  FX  => ATMOS_GRID_CARTESC_FX,  &
     CY  => ATMOS_GRID_CARTESC_CY,  FY  => ATMOS_GRID_CARTESC_FY,  &
     DOMAIN_CENTER_X => ATMOS_GRID_CARTESC_DOMAIN_CENTER_X, &
     DOMAIN_CENTER_Y => ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y
  use scale_atmos_grid_cartesC_real, only: &
     ATMOS_GRID_CARTESC_REAL_setup, ATMOS_GRID_CARTESC_REAL_calc_areavol, &
     REAL_VOL => ATMOS_GRID_CARTESC_REAL_VOL, REAL_VOLWXY => ATMOS_GRID_CARTESC_REAL_VOLWXY, &
     REAL_VOLZUY => ATMOS_GRID_CARTESC_REAL_VOLZUY, REAL_VOLZXV => ATMOS_GRID_CARTESC_REAL_VOLZXV, &
     REAL_AREA => ATMOS_GRID_CARTESC_REAL_AREA, &
     REAL_AREAZUY_X => ATMOS_GRID_CARTESC_REAL_AREAZUY_X, REAL_AREAZXV_Y => ATMOS_GRID_CARTESC_REAL_AREAZXV_Y
  use scale_atmos_grid_cartesC_metric, only: &
     ATMOS_GRID_CARTESC_METRIC_setup, &
     MAPF => ATMOS_GRID_CARTESC_METRIC_MAPF, GSQRT => ATMOS_GRID_CARTESC_METRIC_GSQRT, &
     J33G => ATMOS_GRID_CARTESC_METRIC_J33G, J13G => ATMOS_GRID_CARTESC_METRIC_J13G, &
     J23G => ATMOS_GRID_CARTESC_METRIC_J23G
  use scale_topography, only: TOPOGRAPHY_setup, TOPOGRAPHY_Zsfc
  use scale_landuse, only: LANDUSE_setup
  use scale_atmos_dyn_fvm_metric, only: ATMOS_DYN_FVM_metric_setup, ATMOS_DYN_FVM_metric_finalize
  use scale_atmos_dyn_fvm_metric_massflux
  use scale_atmos_dyn_fvm_flux
  use dc_test, only: AssertEqual, AssertLessThan, AssertGreaterThan
  implicit none

  integer, parameter :: NSCHEME = 9
  character(len=12), parameter :: SCHEMES(NSCHEME) = &
       [character(len=12) :: "UD1", "CD2", "UD3", "UD3KOREN1993", "CD4", "UD5", "CD6", "UD7", "CD8"]
  integer, parameter :: NHALO(NSCHEME) = [ 1, 1, 2, 2, 2, 3, 3, 4, 4 ]

  ! the nine routines: fluxMF<d>_<p>
  integer, parameter :: NRT = 9
  character(len=7), parameter :: RT_NAME(NRT) = &
       [ "MFZ_XYW", "MFX_XYW", "MFY_XYW", "MFZ_UYZ", "MFX_UYZ", "MFY_UYZ", "MFZ_XVZ", "MFX_XVZ", "MFY_XVZ" ]
  ! the mass flux used (1: X, 2: Y, 3: Z), the momentum (1: MOMZ, 2: MOMX, 3: MOMY), the direction (1: z, 2: x, 3: y)
  integer, parameter :: RT_MF (NRT) = [ 3, 1, 2, 3, 1, 2, 3, 1, 2 ]
  integer, parameter :: RT_MOM(NRT) = [ 1, 1, 1, 2, 2, 2, 3, 3, 3 ]
  ! the face of the flux stored at (k,i,j) is made up of the faces of the mass flux at (k,i,j) and
  ! at (k,i,j) + RT_OFF (in 2-D, (0,0,0) for the routines at UYZ whose second point is in x)
  integer, parameter :: RT_OFF(3,NRT) = reshape( [ 1,0,0, 1,0,0, 1,0,0, 0,1,0, 0,1,0, 0,1,0, 0,0,1, 0,0,1, 0,0,1 ], [3,NRT] )
  ! the range written: KS+RT_KLO:KE, IIS+RT_ILO:IIE, JJS+RT_JLO:JJE
  integer, parameter :: RT_KLO(NRT) = [ -1, 0, 0, -1, 0, 0, -1, 0, 0 ]
  integer, parameter :: RT_ILO(NRT) = [ 0, -1, 0, 0, -1, 0, 0, -1, 0 ]
  integer, parameter :: RT_JLO(NRT) = [ 0, 0, -1, 0, 0, -1, 0, 0, -1 ]

  ! value of the points not written
  real(RP), parameter :: SENTINEL = -987.0_RP

  ! T6: the tolerance in epsilon times the scale of the routine
  real(DP), parameter :: T6TOL = 64.0_DP
  character(len=*), parameter :: T6_MAGIC = 'T6 of test_atmos_dyn_massflux (issue #3869), format 1'

  character(len=H_LONG) :: conf, arg2
  integer :: gid
  logical :: twod

  call SCALE_init('momentum fluxes in the mass-flux form')
  call get_command_argument(1, conf)
  call get_command_argument(2, arg2)
  call PRC_CARTESC_setup
  call FILE_setup( PRC_myrank )
  call ATMOS_GRID_CARTESC_INDEX_setup
  ! This fixture has no surface components.
  OKMAX = 0
  OKA = 0
  LKMAX = 0
  LKA = 0
  UKMAX = 0
  UKA = 0
  call FILE_CARTESC_setup
  call COMM_setup
  call COMM_regist( KA, IA, JA, IHALO, JHALO, gid )
  call ATMOS_GRID_CARTESC_setup

  twod = PRC_TwoD
  write(*,*) "test_atmos_dyn_massflux: ", trim(conf), ", KMAX = ", KMAX, ", IMAX = ", IMAX, ", JMAX = ", JMAX, &
             ", 2-D: ", twod
  call AssertEqual('the halo for the widest stencil (JHALO)', .true., JHALO >= 4)
  if ( .not. twod ) call AssertEqual('the halo for the widest stencil (IHALO)', .true., IHALO >= 4)

  call test_metric
  call test_uniform
  call test_dispatch
  if ( KMAX < 3 ) call test_small_kmax
  call test_frozen( arg2 )
  call test_mirror
  if ( KMAX >= 3 ) call test_profile
  call test_short_columns

  call ATMOS_DYN_FVM_metric_massflux_finalize
  call ATMOS_DYN_FVM_metric_finalize
  write(*,*) "test_atmos_dyn_massflux: passed (", trim(conf), ")"

  call SCALE_finalize

contains

  !-----------------------------------------------------------------------------
  !> the seed of the random numbers
  subroutine set_seed( s )
    integer, intent(in) :: s
    integer, allocatable :: seed(:)
    integer :: n, m
    call random_seed( size = n )
    allocate( seed(n) )
    do m = 1, n
       seed(m) = s * 7919 + m * 104729
    end do
    call random_seed( put = seed )
  end subroutine set_seed

  !-----------------------------------------------------------------------------
  !> random values a + b * r, r uniform in [-1,1)
  subroutine fill_random( var, a, b )
    real(RP), intent(out) :: var(:,:,:)
    real(RP), intent(in)  :: a, b
    call random_number( var )
    var(:,:,:) = a + b * ( 2.0_RP * var(:,:,:) - 1.0_RP )
  end subroutine fill_random

  !-----------------------------------------------------------------------------
  !> analytic map factors (+-15 %; amp scales them) at the four positions, with different phases for m1 and m2
  subroutine set_mapf( amp, ph )
    real(RP), intent(in) :: amp, ph
    real(RP) :: lx, ly, x, y
    integer  :: i, j, n
    lx = 8.0_RP * DOMAIN_CENTER_X + 1.0_RP
    ly = 8.0_RP * DOMAIN_CENTER_Y + 1.0_RP
    do n = 1, 4
    do j = 1, JA
    do i = 1, IA
       if ( n == I_UY .or. n == I_UV ) then
          x = FX(i)
       else
          x = CX(i)
       end if
       if ( n == I_XV .or. n == I_UV ) then
          y = FY(j)
       else
          y = CY(j)
       end if
       if ( twod ) x = 0.0_RP
       MAPF(i,j,1,n) = 1.0_RP + amp * sin( 2.0_RP * PI * ( 3.0_RP * x / lx + 2.0_RP * y / ly ) + ph )
       MAPF(i,j,2,n) = 1.0_RP + amp * cos( 2.0_RP * PI * ( 2.0_RP * x / lx + 3.0_RP * y / ly ) + 0.7_RP + ph )
    end do
    end do
    end do
    !$acc update device(MAPF)
  end subroutine set_mapf

  !-----------------------------------------------------------------------------
  !> the metric of the mass-flux form with the grid and the map factors of the module, as ATMOS_DYN_setup: the
  !! metric of the FVM (F2H) first, without the Coriolis force (not used here)
  subroutine mm_setup
    real(RP), allocatable :: coriolis(:,:)
    allocate( coriolis(IA,JA) )
    coriolis(:,:) = 0.0_RP
    call ATMOS_DYN_FVM_metric_finalize
    call ATMOS_DYN_FVM_metric_setup( coriolis, MAPF, GSQRT, CDZ, RCDX, RCDY, RFDX, RFDY )
    call ATMOS_DYN_FVM_metric_massflux_setup( GSQRT, MAPF, CDZ, CDX, CDY, FDZ, FDX, FDY, twod, J33G, J13G, J23G )
    deallocate( coriolis )
  end subroutine mm_setup

  !-----------------------------------------------------------------------------
  !> (T1) the metric
  subroutine test_metric
    real(RP), allocatable :: vol_save(:,:,:)
    real(RP) :: err(7), rerr
    real(RP) :: hgt, x0, y0, a
    integer  :: k, i, j, nchanged
    integer  :: kmx

    write(*,*) "(T1) the metric of the mass-flux form"

    ! (a) nothing is allocated before the setup
    call AssertEqual('metric not allocated before the setup', .false., &
         allocated(VOL_XYZ) .or. allocated(AREAX_UYZ) .or. allocated(RVOL_XYW) .or. allocated(AREAZ_XY))

    ! a hill under the top of the domain (about 5700 m; 2500 m with KMAX = 5, 700 m and 300 m with KMAX = 2 and 1)
    call TOPOGRAPHY_setup
    hgt = merge( 400.0_RP, 1200.0_RP, KMAX <= 5 )
    if ( KMAX < 3 ) hgt = 100.0_RP
    x0 = DOMAIN_CENTER_X
    y0 = DOMAIN_CENTER_Y
    a  = 0.3_RP * max( DOMAIN_CENTER_X, DOMAIN_CENTER_Y )
    do j = 1, JA
    do i = 1, IA
       if ( twod ) then
          TOPOGRAPHY_Zsfc(i,j) = hgt * exp( - ( ( CY(j) - y0 ) / a )**2 )
       else
          TOPOGRAPHY_Zsfc(i,j) = hgt * exp( - ( ( CX(i) - x0 )**2 + ( CY(j) - y0 )**2 ) / a**2 )
       end if
    end do
    end do
    !$acc update device(TOPOGRAPHY_Zsfc)
    call LANDUSE_setup( .false., .false., .false. )
    call ATMOS_GRID_CARTESC_REAL_setup
    call ATMOS_GRID_CARTESC_METRIC_setup
    call set_mapf( 0.15_RP, 0.0_RP )
    call ATMOS_GRID_CARTESC_REAL_calc_areavol( MAPF(:,:,:,:) )

    call mm_setup
    call AssertEqual('metric allocated after the setup', .true., &
         allocated(VOL_XYZ) .and. allocated(VOL_UYZ) .and. allocated(VOL_XVZ) .and. allocated(VOL_XYW) .and. &
         allocated(AREAX_UYZ) .and. allocated(AREAY_XVZ) .and. allocated(AREAZ_XY) .and. &
         allocated(RVOL_XYZ) .and. allocated(RVOL_UYZ) .and. allocated(RVOL_XVZ) .and. allocated(RVOL_XYW))

    ! (b) against the areas and the volumes of ATMOS_GRID_CARTESC_REAL (relative errors)
    err(:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
       err(7) = max( err(7), abs( J33G * AREAZ_XY(i,j) / REAL_AREA(i,j) - 1.0_RP ) )
       do k = KS, KE
          err(1) = max( err(1), abs( VOL_XYZ  (k,i,j) / REAL_VOL      (k,i,j) - 1.0_RP ) )
          err(2) = max( err(2), abs( AREAX_UYZ(k,i,j) / REAL_AREAZUY_X(k,i,j) - 1.0_RP ) )
          err(3) = max( err(3), abs( AREAY_XVZ(k,i,j) / REAL_AREAZXV_Y(k,i,j) - 1.0_RP ) )
          err(4) = max( err(4), abs( VOL_UYZ  (k,i,j) / REAL_VOLZUY   (k,i,j) - 1.0_RP ) )
          err(5) = max( err(5), abs( VOL_XVZ  (k,i,j) / REAL_VOLZXV   (k,i,j) - 1.0_RP ) )
       end do
       do k = KS, KE-1
          err(6) = max( err(6), abs( VOL_XYW  (k,i,j) / REAL_VOLWXY   (k,i,j) - 1.0_RP ) )
       end do
    end do
    end do
    err(:) = err(:) / epsilon(1.0_RP)
    write(*,'(1x,a,7es10.2)') "(T1b) relative errors / eps (VOL_XYZ AREAX_UYZ AREAY_XVZ VOL_UYZ VOL_XVZ VOL_XYW AREAZ_XY): ", err(:)
    call AssertLessThan('T1b VOL_XYZ',   16.0_RP, err(1))
    call AssertLessThan('T1b AREAX_UYZ', 16.0_RP, err(2))
    call AssertLessThan('T1b AREAY_XVZ', 16.0_RP, err(3))
    call AssertLessThan('T1b VOL_UYZ',   16.0_RP, err(4))
    call AssertLessThan('T1b VOL_XVZ',   16.0_RP, err(5))
    call AssertLessThan('T1b VOL_XYW',   16.0_RP, err(6))
    call AssertLessThan('T1b AREAZ_XY',  16.0_RP, err(7))
    ! the grid must not be uniform, nor the terrain flat, for the comparison to mean something
    call AssertGreaterThan('T1b terrain', 0.1_RP * hgt, maxval(TOPOGRAPHY_Zsfc(IS:IE,JS:JE)) - minval(TOPOGRAPHY_Zsfc(IS:IE,JS:JE)))
    if ( KMAX > 1 ) then
       call AssertGreaterThan('T1b stretched z', 1.1_RP * minval(CDZ(KS:KE)), maxval(CDZ(KS:KE)))
    else
       write(*,*) "(T1b) KMAX = 1: the grid in z is not stretched"
    end if

    ! (c) the reciprocals of the volumes (not at the entries UNDEF)
    rerr = 0.0_RP
    kmx = 0
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       rerr = max( rerr, abs( VOL_XYZ(k,i,j) * RVOL_XYZ(k,i,j) - 1.0_RP ) )
       if ( VOL_UYZ(k,i,j) /= UNDEF ) then
          rerr = max( rerr, abs( VOL_UYZ(k,i,j) * RVOL_UYZ(k,i,j) - 1.0_RP ) )
       else
          call AssertEqual('T1c RVOL_UYZ UNDEF', .true., RVOL_UYZ(k,i,j) == UNDEF)
          kmx = kmx + 1
       end if
       if ( VOL_XVZ(k,i,j) /= UNDEF ) then
          rerr = max( rerr, abs( VOL_XVZ(k,i,j) * RVOL_XVZ(k,i,j) - 1.0_RP ) )
       else
          call AssertEqual('T1c RVOL_XVZ UNDEF', .true., RVOL_XVZ(k,i,j) == UNDEF)
          kmx = kmx + 1
       end if
       if ( VOL_XYW(k,i,j) /= UNDEF ) then
          rerr = max( rerr, abs( VOL_XYW(k,i,j) * RVOL_XYW(k,i,j) - 1.0_RP ) )
       else
          call AssertEqual('T1c RVOL_XYW UNDEF', .true., RVOL_XYW(k,i,j) == UNDEF)
          kmx = kmx + 1
       end if
    end do
    end do
    end do
    rerr = rerr / epsilon(1.0_RP)
    write(*,*) "(T1c) |VOL * RVOL - 1| / eps: ", rerr, ", entries UNDEF: ", kmx
    call AssertLessThan('T1c VOL * RVOL', 2.0_RP, rerr)
    ! UNDEF only at i = IA (3-D), j = JA and k = KA
    call AssertEqual('T1c number of UNDEF', merge(0, KA*JA, twod) + KA*IA + IA*JA, kmx)

    ! (d) 2-D: the cell at (u,y,z) is that at (x,y,z)
    if ( twod ) then
       call AssertEqual('T1d VOL_UYZ = VOL_XYZ in 2-D', .true., all( VOL_UYZ(:,:,:) == VOL_XYZ(:,:,:) ))
    end if

    ! (e) the setup again with other map factors replaces the arrays; the finalize twice
    allocate( vol_save(KA,IA,JA) )
    vol_save(:,:,:) = VOL_XYZ(:,:,:)
    call set_mapf( 0.1_RP, 1.3_RP )
    call mm_setup
    nchanged = count( VOL_XYZ(:,:,:) /= vol_save(:,:,:) )
    write(*,*) "(T1e) points of VOL_XYZ changed by the setup again: ", nchanged, " of ", KA*IA*JA
    call AssertGreaterThan('T1e setup again', KA*IA*JA/2, nchanged)
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call ATMOS_DYN_FVM_metric_massflux_finalize
    call AssertEqual('T1e metric not allocated after the finalize', .false., &
         allocated(VOL_XYZ) .or. allocated(VOL_UYZ) .or. allocated(VOL_XVZ) .or. allocated(VOL_XYW) .or. &
         allocated(AREAX_UYZ) .or. allocated(AREAY_XVZ) .or. allocated(AREAZ_XY) .or. &
         allocated(RVOL_XYZ) .or. allocated(RVOL_UYZ) .or. allocated(RVOL_XVZ) .or. allocated(RVOL_XYW))
    call set_mapf( 0.15_RP, 0.0_RP )
    call mm_setup
    call AssertEqual('T1e setup again after the finalize', .true., all( VOL_XYZ(:,:,:) == vol_save(:,:,:) ))
    deallocate( vol_save )

  end subroutine test_metric

  !-----------------------------------------------------------------------------
  !> call one of the nine routines through the pointer
  subroutine mf_run( rt, flux, mflx, val, nd, CDZ_l, IIS, IIE, JJS, JJE )
    integer,  intent(in)    :: rt
    real(RP), intent(inout) :: flux(KA,IA,JA)
    real(RP), intent(in)    :: mflx(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA)
    real(RP), intent(in)    :: CDZ_l(KA)
    integer,  intent(in)    :: IIS, IIE, JJS, JJE

    !$acc data copyin(mflx, val, nd, CDZ_l) copy(flux)
    select case( rt )
    case( 1 )
       call ATMOS_DYN_FVM_fluxMFZ_XYW( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 2 )
       call ATMOS_DYN_FVM_fluxMFX_XYW( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 3 )
       call ATMOS_DYN_FVM_fluxMFY_XYW( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 4 )
       call ATMOS_DYN_FVM_fluxMFZ_UYZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 5 )
       call ATMOS_DYN_FVM_fluxMFX_UYZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 6 )
       call ATMOS_DYN_FVM_fluxMFY_UYZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 7 )
       call ATMOS_DYN_FVM_fluxMFZ_XVZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 8 )
       call ATMOS_DYN_FVM_fluxMFX_XVZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    case( 9 )
       call ATMOS_DYN_FVM_fluxMFY_XVZ( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
    end select
    !$acc wait
    !$acc end data

  end subroutine mf_run

  !-----------------------------------------------------------------------------
  !> the routine is called in this configuration (the fluxes in x are not used in 2-D)
  logical function rt_used( rt )
    integer, intent(in) :: rt
    rt_used = .not. ( twod .and. ( rt == 2 .or. rt == 5 .or. rt == 8 ) )
  end function rt_used

  !-----------------------------------------------------------------------------
  !> the second point of the face of the flux stored at (k,i,j)
  subroutine rt_second( rt, k, i, j, k2, i2, j2 )
    integer, intent(in)  :: rt, k, i, j
    integer, intent(out) :: k2, i2, j2
    k2 = k + RT_OFF(1,rt)
    i2 = i + RT_OFF(2,rt)
    j2 = j + RT_OFF(3,rt)
    if ( twod ) i2 = i ! the routines at UYZ in 2-D take the mass flux of the column itself
  end subroutine rt_second

  !-----------------------------------------------------------------------------
  !> the point (k,i,j) is in the range written by the routine, with the block IIS:IIE, JJS:JJE
  logical function in_range( rt, k, i, j, IIS, IIE, JJS, JJE )
    integer, intent(in) :: rt, k, i, j, IIS, IIE, JJS, JJE
    in_range = k >= KS + RT_KLO(rt) .and. k <= KE &
         .and. i >= IIS + RT_ILO(rt) .and. i <= IIE &
         .and. j >= JJS + RT_JLO(rt) .and. j <= JJE
  end function in_range

  !-----------------------------------------------------------------------------
  !> (T2) uniform velocity: the fluxes are U times the face mass fluxes, and the convergence of the
  !! fluxes of a momentum is U times the mean of the convergences of the mass fluxes of its two cells
  subroutine test_uniform
    real(RP) :: mf(KA,IA,JA,3)       ! X, Y, Z
    real(RP) :: val(KA,IA,JA), nd(KA,IA,JA)
    real(RP) :: flux(KA,IA,JA,NRT), flux_b(KA,IA,JA)
    real(RP) :: dm(KA,IA,JA), am(KA,IA,JA) ! the convergence of the mass fluxes of the cells at XYZ, and its scale
    real(RP) :: U, mm, sc, df, ex, err_face, err_div, errmax_face, errmax_div
    integer  :: n, iu, rt, k, i, j, k2, i2, j2, nout, ib, jb, IM, JM
    integer  :: iis_b(2), iie_b(2), jjs_b(2), jje_b(2), nbi, nbj
    integer  :: d
    real(RP), parameter :: USET(2) = [ 7.25_RP, -4.5_RP ]
    character(len=64) :: lab

    write(*,*) "(T2) uniform velocity"

    ! the blocks of the tiling
    IM = IS + ( IE - IS ) / 2
    JM = JS + ( JE - JS ) / 2
    if ( IE > IS ) then
       nbi = 2
       iis_b = [ IS, IM+1 ]
       iie_b = [ IM, IE ]
    else
       nbi = 1
       iis_b = [ IS, IS ]
       iie_b = [ IE, IE ]
    end if
    nbj = 2
    jjs_b = [ JS, JM+1 ]
    jje_b = [ JM, JE ]

    errmax_face = 0.0_RP
    errmax_div  = 0.0_RP
    do n = 1, NSCHEME
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
    do iu = 1, 2
       U = USET(iu)
       call set_seed( 10 * n + iu )
       call fill_random( mf(:,:,:,1), 0.3E6_RP, 2.5E6_RP )
       call fill_random( mf(:,:,:,2), -0.2E6_RP, 2.5E6_RP )
       call fill_random( mf(:,:,:,3), 0.1E6_RP, 1.0E6_RP )
       mf(KS-1,:,:,3) = 0.0_RP
       mf(KE  ,:,:,3) = 0.0_RP
       val(:,:,:) = U
       nd (:,:,:) = 0.0_RP

       do rt = 1, NRT
          if ( .not. rt_used(rt) ) cycle
          write(lab,'(a,a,a,a,f6.2)') trim(SCHEMES(n)), " ", RT_NAME(rt), " U ", U
          flux(:,:,:,rt) = SENTINEL
          call mf_run( rt, flux(:,:,:,rt), mf(:,:,:,RT_MF(rt)), val, nd, CDZ, IS, IE, JS, JE )

          ! each flux is U times the mean of the two face mass fluxes; zero at KE at XYW,
          ! and everywhere for the vertical flux of MOMZ with KMAX < 3
          err_face = 0.0_RP
          nout = 0
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
             if ( in_range(rt, k, i, j, IS, IE, JS, JE) ) then
                if ( RT_MOM(rt) == 1 .and. ( k == KE .or. ( rt == 1 .and. KMAX < 3 ) ) ) then
                   call AssertEqual('T2 zero flux at KE '//trim(lab), .true., flux(k,i,j,rt) == 0.0_RP)
                else
                   call rt_second( rt, k, i, j, k2, i2, j2 )
                   mm = 0.5_RP * ( mf(k,i,j,RT_MF(rt)) + mf(k2,i2,j2,RT_MF(rt)) )
                   sc = abs(U) * 0.5_RP * ( abs(mf(k,i,j,RT_MF(rt))) + abs(mf(k2,i2,j2,RT_MF(rt))) )
                   if ( sc > 0.0_RP ) then
                      err_face = max( err_face, abs( flux(k,i,j,rt) - U * mm ) / ( epsilon(1.0_RP) * sc ) )
                   else
                      call AssertEqual('T2 zero flux '//trim(lab), .true., flux(k,i,j,rt) == 0.0_RP)
                   end if
                end if
             else
                if ( flux(k,i,j,rt) /= SENTINEL ) nout = nout + 1
             end if
          end do
          end do
          end do
          errmax_face = max( errmax_face, err_face )
          call AssertLessThan('T2 face flux '//trim(lab), 64.0_RP, err_face)
          call AssertEqual('T2 points outside the range written '//trim(lab), 0, nout)

          ! the same in four blocks
          flux_b(:,:,:) = SENTINEL
          do jb = 1, nbj
          do ib = 1, nbi
             call mf_run( rt, flux_b, mf(:,:,:,RT_MF(rt)), val, nd, CDZ, iis_b(ib), iie_b(ib), jjs_b(jb), jje_b(jb) )
          end do
          end do
          call AssertEqual('T2 blocks '//trim(lab), .true., all( flux_b(:,:,:) == flux(:,:,:,rt) ))
       end do

       ! the convergence of the mass fluxes of the cells at XYZ, and its scale
       do j = 2, JA
       do i = 1, IA
       do k = 2, KA
          dm(k,i,j) = mf(k,i,j,2) - mf(k,i,j-1,2) + mf(k,i,j,3) - mf(k-1,i,j,3)
          am(k,i,j) = abs(mf(k,i,j,2)) + abs(mf(k,i,j-1,2)) + abs(mf(k,i,j,3)) + abs(mf(k-1,i,j,3))
          if ( .not. twod ) then
             if ( i >= 2 ) then
                dm(k,i,j) = dm(k,i,j) + mf(k,i,j,1) - mf(k,i-1,j,1)
                am(k,i,j) = am(k,i,j) + abs(mf(k,i,j,1)) + abs(mf(k,i-1,j,1))
             end if
          end if
       end do
       end do
       end do

       ! the convergence of the fluxes of each momentum
       do d = 1, 3 ! MOMZ, MOMX, MOMY
          ! with KMAX < 3 the vertical fluxes of MOMZ are zero (not those of the mass)
          if ( d == 1 .and. KMAX < 3 ) then
             if ( n == 1 .and. iu == 1 ) write(*,*) "(T2) KMAX < 3: the convergence of the fluxes of MOMZ is not checked"
             cycle
          end if
          err_div = 0.0_RP
          do j = JS, JE
          do i = IS, IE
          do k = KS, merge( KE-1, KE, d == 1 )
             ! fluxes of the routines rt = 3*(d-1) + 1 (z), + 2 (x), + 3 (y)
             rt = 3 * ( d - 1 )
             df = flux(k,i,j,rt+1) - flux(k-1,i,j,rt+1)
             df = df + flux(k,i,j,rt+3) - flux(k,i,j-1,rt+3)
             if ( .not. twod ) df = df + flux(k,i,j,rt+2) - flux(k,i-1,j,rt+2)
             select case( d )
             case( 1 )
                ex = U * 0.5_RP * ( dm(k,i,j) + dm(k+1,i,j) )
                sc = abs(U) * ( am(k,i,j) + am(k+1,i,j) )
             case( 2 )
                if ( twod ) then
                   ex = U * dm(k,i,j)
                   sc = abs(U) * 2.0_RP * am(k,i,j)
                else
                   ex = U * 0.5_RP * ( dm(k,i,j) + dm(k,i+1,j) )
                   sc = abs(U) * ( am(k,i,j) + am(k,i+1,j) )
                end if
             case( 3 )
                ex = U * 0.5_RP * ( dm(k,i,j) + dm(k,i,j+1) )
                sc = abs(U) * ( am(k,i,j) + am(k,i,j+1) )
             end select
             err_div = max( err_div, abs( df - ex ) / ( epsilon(1.0_RP) * sc ) )
          end do
          end do
          end do
          write(lab,'(a,a,i1,a,f6.2)') trim(SCHEMES(n)), " momentum ", d, " U ", U
          errmax_div = max( errmax_div, err_div )
          call AssertLessThan('T2 convergence '//trim(lab), 64.0_RP, err_div)
       end do

    end do
    end do
    write(*,*) "(T2) largest error / eps: face fluxes ", errmax_face, ", convergences ", errmax_div

  end subroutine test_uniform

  !-----------------------------------------------------------------------------
  !> (T4) the pointers give the routines of the scheme; the halo width
  subroutine test_dispatch
    integer, parameter :: NDIRECT = 6
    integer, parameter :: DIRECT(NDIRECT) = [ 1, 3, 4, 5, 8, 9 ] ! UD1, UD3, UD3KOREN1993, CD4, UD7, CD8
    real(RP) :: mf(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA)
    real(RP) :: flux_p(KA,IA,JA), flux_d(KA,IA,JA)
    integer  :: n, m, rt

    write(*,*) "(T4) the dispatch"

    do n = 1, NSCHEME
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
       call AssertEqual('T4 ATMOS_DYN_FVM_flux_nhalo '//trim(SCHEMES(n)), NHALO(n), ATMOS_DYN_FVM_flux_nhalo)
    end do

    do m = 1, NDIRECT
       n = DIRECT(m)
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
       call set_seed( 200 + n )
       call fill_random( mf, 0.2E6_RP, 1.0E6_RP )
       call fill_random( val, 1.0_RP, 8.0_RP )
       call fill_random( nd, 0.0_RP, 1.0E5_RP )
       do rt = 1, NRT
          if ( .not. rt_used(rt) ) cycle
          if ( RT_MF(rt) == 3 ) then
             mf(KS-1,:,:) = 0.0_RP
             mf(KE  ,:,:) = 0.0_RP
          end if
          flux_p(:,:,:) = SENTINEL
          flux_d(:,:,:) = SENTINEL
          call mf_run( rt, flux_p, mf, val, nd, CDZ, IS, IE, JS, JE )
          call mf_direct_run( n, rt, flux_d, mf, val, nd, CDZ, IS, IE, JS, JE )
          call AssertEqual('T4 pointer = direct '//trim(SCHEMES(n))//' '//RT_NAME(rt), .true., &
                           all( flux_p(:,:,:) == flux_d(:,:,:) ))
       end do
    end do
    write(*,*) "(T4) passed"

  end subroutine test_dispatch

  !-----------------------------------------------------------------------------
  !> (T5) the vertical fluxes with KMAX < 3: UNDEF at the points not to be read
  subroutine test_small_kmax
    integer, parameter :: NRTZ = 3
    integer, parameter :: RTZ(NRTZ) = [ 1, 4, 7 ] ! MFZ_XYW, MFZ_UYZ, MFZ_XVZ
    real(RP) :: mf(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA), flux(KA,IA,JA)
    real(RP) :: r(KA,IA,JA)
    real(RP) :: mm, ex, sc, err, errmax
    integer  :: n, m, rt, k, i, j, k2, i2, j2, nout
    character(len=64) :: lab

    write(*,*) "(T5) the vertical fluxes with KMAX = ", KMAX

    errmax = 0.0_RP
    do n = 1, NSCHEME
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
    do m = 1, NRTZ
       rt = RTZ(m)
       write(lab,'(a,a,a)') trim(SCHEMES(n)), " ", RT_NAME(rt)
       call set_seed( 300 + 10 * n + m )
       mf (:,:,:) = UNDEF
       val(:,:,:) = UNDEF
       nd (:,:,:) = UNDEF
       ! with KMAX = 2, the routines at UYZ and XVZ read the mass flux at KS, the velocity at KS and KS+1,
       ! and num_diff (not UD1) at KS
       if ( rt /= 1 .and. KMAX == 2 ) then
          call fill_random( r, 0.1E6_RP, 1.0E6_RP )
          mf(KS,:,:) = r(KS,:,:)
          call fill_random( r, 1.0_RP, 8.0_RP )
          val(KS:KS+1,:,:) = r(KS:KS+1,:,:)
          if ( n /= 1 ) then
             call fill_random( r, 0.0_RP, 1.0E5_RP )
             nd(KS,:,:) = r(KS,:,:)
          end if
       end if
       flux(:,:,:) = SENTINEL
       call mf_run( rt, flux, mf, val, nd, CDZ, IS, IE, JS, JE )

       err = 0.0_RP
       nout = 0
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          if ( .not. in_range(rt, k, i, j, IS, IE, JS, JE) ) then
             if ( flux(k,i,j) /= SENTINEL ) nout = nout + 1
          else if ( rt == 1 .or. k /= KS .or. KMAX == 1 ) then
             call AssertEqual('T5 zero flux '//trim(lab), .true., flux(k,i,j) == 0.0_RP)
          else
             call rt_second( rt, k, i, j, k2, i2, j2 )
             mm = 0.5_RP * ( mf(k,i,j) + mf(k2,i2,j2) )
             if ( n == 1 ) then ! UD1
                ex = mm * merge( val(KS,i,j), val(KS+1,i,j), mm >= 0.0_RP )
                sc = abs(mm) * max( abs(val(KS,i,j)), abs(val(KS+1,i,j)) )
             else
                ex = mm * 0.5_RP * ( val(KS,i,j) + val(KS+1,i,j) ) + nd(KS,i,j)
                sc = abs(mm) * max( abs(val(KS,i,j)), abs(val(KS+1,i,j)) ) + abs(nd(KS,i,j))
             end if
             err = max( err, abs( flux(k,i,j) - ex ) / ( epsilon(1.0_RP) * sc ) )
          end if
       end do
       end do
       end do
       errmax = max( errmax, err )
       call AssertLessThan('T5 flux at KS '//trim(lab), 16.0_RP, err)
       call AssertEqual('T5 points outside the range written '//trim(lab), 0, nout)
    end do
    end do
    write(*,*) "(T5) largest error / eps: ", errmax

  end subroutine test_small_kmax

  !-----------------------------------------------------------------------------
  !> a deterministic value a + b x, x in [-1,1) on a grid of 2^-20, from an integer hash of (s,k,i,j);
  !! exact in double precision for integer a and b (|a| < 2^31, |b| < 2^30): the same inputs with every compiler
  real(RP) function hval( s, k, i, j, a, b )
    use iso_fortran_env, only: int64
    integer,  intent(in) :: s, k, i, j
    real(RP), intent(in) :: a, b
    integer(int64), parameter :: M31 = 2147483648_int64
    integer(int64) :: h
    integer :: n
    h = mod( int(s,int64) * 1000003_int64 + int(k,int64) * 7919_int64 + int(i,int64) * 104729_int64 &
             + int(j,int64) * 1299709_int64, M31 )
    do n = 1, 3
       h = mod( h * 1103515245_int64 + 12345_int64, M31 )
    end do
    h = h / 2048_int64 ! 20 bits
    hval = a + b * ( real( 2_int64 * h - 1048576_int64, RP ) / 1048576.0_RP )
  end function hval

  !-----------------------------------------------------------------------------
  !> fill var with hval( s, k, i, j, a, b )
  subroutine fill_hash( var, s, a, b )
    real(RP), intent(out) :: var(KA,IA,JA)
    integer,  intent(in)  :: s
    real(RP), intent(in)  :: a, b
    integer :: k, i, j
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       var(k,i,j) = hval( s, k, i, j, a, b )
    end do
    end do
    end do
  end subroutine fill_hash

  !-----------------------------------------------------------------------------
  !> the vertical grid g: 1 uniform, 2 stretched (exact values)
  subroutine grid_z( g, CDZ_l )
    integer,  intent(in)  :: g
    real(RP), intent(out) :: CDZ_l(KA)
    integer :: k
    do k = 1, KA
       if ( g == 1 ) then
          CDZ_l(k) = 300.0_RP
       else
          CDZ_l(k) = real( 80 + 20 * k + 4 * k * k, RP )
       end if
    end do
  end subroutine grid_z

  !-----------------------------------------------------------------------------
  !> T6: stop with a message unless cond
  subroutine t6_require( cond, msg )
    logical,          intent(in) :: cond
    character(len=*), intent(in) :: msg
    if ( .not. cond ) write(*,'(1x,A,A)') 'test_atmos_dyn_massflux: T6 ERROR: ', trim(msg)
    call AssertEqual( 'T6 '//trim(msg), .true., cond )
  end subroutine t6_require

  !-----------------------------------------------------------------------------
  !> T6: the next line of the file that is not a comment
  subroutine t6_line( fid, fname, line )
    integer,          intent(in)  :: fid
    character(len=*), intent(in)  :: fname
    character(len=*), intent(out) :: line
    integer :: ios
    do
       read(fid,'(A)',iostat=ios) line
       call t6_require( ios == 0, 'unexpected end of '//trim(fname) )
       if ( line(1:1) /= '#' ) exit
    end do
  end subroutine t6_line

  !-----------------------------------------------------------------------------
  !> T6: the inputs of the grid g: the mass fluxes X, Y, Z, the velocities at XYW, UYZ, XVZ and num_diff
  subroutine t6_inputs( g, mf, val, nd )
    integer,  intent(in)  :: g
    real(RP), intent(out) :: mf(KA,IA,JA,3), val(KA,IA,JA,3), nd(KA,IA,JA)
    call fill_hash( mf(:,:,:,1), 10*g+1,  300000.0_RP, 2500000.0_RP )
    call fill_hash( mf(:,:,:,2), 10*g+2, -200000.0_RP, 2500000.0_RP )
    call fill_hash( mf(:,:,:,3), 10*g+3,  100000.0_RP, 1000000.0_RP )
    mf(KS-1,:,:,3) = 0.0_RP
    mf(KE  ,:,:,3) = 0.0_RP
    call fill_hash( val(:,:,:,1), 10*g+4,  0.0_RP,  3.0_RP )
    call fill_hash( val(:,:,:,2), 10*g+5,  2.0_RP, 15.0_RP )
    call fill_hash( val(:,:,:,3), 10*g+6, -1.0_RP, 15.0_RP )
    call fill_hash( nd, 10*g+7, 0.0_RP, 2000000.0_RP )
  end subroutine t6_inputs

  !-----------------------------------------------------------------------------
  !> T6: the record of the routine rt from its fluxes: the values of three columns (all the levels written)
  !! and two sums over all the points written of the fluxes quantized to 2^-40 of the scale sc
  subroutine t6_record( rt, flux, sc, ic, jc, nv, vals, npts, qs )
    use iso_fortran_env, only: int64
    integer,        intent(in)  :: rt
    real(RP),       intent(in)  :: flux(KA,IA,JA)
    real(DP),       intent(in)  :: sc
    integer,        intent(out) :: ic(3), jc(3), nv, npts
    real(DP),       intent(out) :: vals(:)
    integer(int64), intent(out) :: qs(2)
    integer(int64) :: q
    integer :: c, k, i, j
    ic(1) = IS + RT_ILO(rt)
    jc(1) = JS + RT_JLO(rt)
    ! (IS, JS+7): there the control (val at KS+1) changes the fluxes of every routine and scheme (UD1
    ! MFZ_XVZ is upwind: not in the other two columns) in 3-D, 2-D and with KMAX = 5
    ic(2) = IS
    jc(2) = min( JS + 7, JE )
    ic(3) = IE
    jc(3) = JE
    if ( twod ) ic(:) = IS
    nv = 0
    do c = 1, 3
       do k = KS + RT_KLO(rt), KE
          nv = nv + 1
          vals(nv) = real( flux(k,ic(c),jc(c)), DP )
       end do
    end do
    qs(:) = 0_int64
    npts = 0
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( .not. in_range(rt, k, i, j, IS, IE, JS, JE) ) cycle
       npts = npts + 1
       q = nint( real( flux(k,i,j), DP ) / sc * 1099511627776.0_DP, int64 )
       qs(1) = qs(1) + q
       qs(2) = qs(2) + q * int( 1 + mod( k + 3 * i + 5 * j, 7 ), int64 )
    end do
    end do
    end do
  end subroutine t6_record

  !-----------------------------------------------------------------------------
  !> (T6) the frozen reference of the nine routines of all the schemes; mode: '' (compare) or
  !! 'freeze_t6=<commit>' (write the file)
  subroutine test_frozen( mode )
    use iso_fortran_env, only: int64, compiler_version
    character(len=*), intent(in) :: mode
    real(RP) :: mf(KA,IA,JA,3), val(KA,IA,JA,3), nd(KA,IA,JA), valc(KA,IA,JA,3)
    real(RP) :: flux(KA,IA,JA), CDZ_l(KA)
    real(DP) :: vals(3*KA), refv(3*KA), sc, d, dmax, dctl, dctl_min
    integer(int64) :: qs(2), qr(2), qc(2), xin
    integer  :: ic(3), jc(3), icr(6), nv, npts, nvr, nptsr, v(3)
    integer  :: n, g, rt, m, fid, ios, nrec, nsum
    logical  :: freeze, detected
    character(len=H_LONG)  :: fname, commit
    character(len=1024)    :: line
    character(len=H_SHORT) :: key, s1, s2
    character(len=8) :: tag

    write(*,*) "(T6) the frozen reference"
    if ( RP /= DP ) then
       write(*,*) "(T6) skipped: double precision only"
       return
    end if
    if ( KMAX == 12 .and. .not. twod ) then
       tag = '3d'
    else if ( KMAX == 12 .and. twod ) then
       tag = '2d'
    else if ( KMAX == 5 .and. .not. twod ) then
       tag = 'k5'
    else
       write(*,*) "(T6) skipped: no reference for this configuration"
       return
    end if
    fname = 'test_atmos_dyn_massflux_t6_'//trim(tag)//'_dp.txt'

    freeze = index( mode, 'freeze_t6=' ) == 1
    if ( freeze ) then
       commit = mode(11:)
       call t6_require( commit /= '', 'freeze_t6 needs the commit (freeze_t6=<commit>)' )
    else
       call t6_require( mode == '', 'unknown argument '//trim(mode) )
    end if

    ! the checksum of the inputs (exact: the same with every compiler)
    xin = 0_int64
    do g = 1, 2
       call t6_inputs( g, mf, val, nd )
       call grid_z( g, CDZ_l )
       xin = ieor( xin, t6_xor( reshape( mf, [ KA*IA*JA*3 ] ) ) )
       xin = ieor( xin, ishftc( t6_xor( reshape( val, [ KA*IA*JA*3 ] ) ), 7 ) )
       xin = ieor( xin, ishftc( t6_xor( reshape( nd, [ KA*IA*JA ] ) ), 13 ) )
       xin = ieor( xin, ishftc( t6_xor( CDZ_l ), 19 ) )
    end do

    if ( freeze ) then
       open( newunit=fid, file=trim(fname), form='formatted', status='replace', action='write', iostat=ios )
       call t6_require( ios == 0, 'cannot write '//trim(fname) )
       write(fid,'(A)') '# Frozen reference T6 of test_atmos_dyn_massflux.f90 (issue #3869), double precision: the momentum'
       write(fid,'(A)') '# fluxes in the mass-flux form (the nine routines fluxMF*, all the schemes), written with'
       write(fid,'(A)') '# "freeze_t6=<commit>" at the commit below, the DEBUG build of the unit tests with gfortran'
       write(fid,'(A)') '# (Linux64-gnu-ompi), where T3 compared the routines with those of the momentum form.'
       write(fid,'(A)') '# Regenerate it only for a reviewed change of the results, with the commit given.'
       write(fid,'(A)') '# record: the scheme, the grid, the routine, the columns (i j), the number of the points written,'
       write(fid,'(A)') '# the two quantized sums and the number of the values; values Z16.16 of transfer(x, 0_int64).'
       write(fid,'(A,A)') 'magic ', T6_MAGIC
       write(fid,'(A,3(1x,I0))') 'grid', KMAX, IMAX, JMAX
       write(fid,'(A,Z16.16)') 'input ', xin
       write(fid,'(A,A)') 'commit ', trim(commit)
       write(fid,'(A,A)') 'compiler ', compiler_version()
    else
       open( newunit=fid, file=trim(fname), form='formatted', status='old', action='read', iostat=ios )
       call t6_require( ios == 0, 'the reference file '//trim(fname)//' is missing' )
       call t6_line( fid, fname, line )
       call t6_require( trim(line) == 'magic '//T6_MAGIC, trim(fname)//': not a T6 reference (magic)' )
       call t6_line( fid, fname, line )
       read(line,*,iostat=ios) key, v(1:3)
       call t6_require( ios == 0 .and. key == 'grid' .and. all( v(1:3) == [ KMAX, IMAX, JMAX ] ), &
            trim(fname)//': the grid differs' )
       call t6_line( fid, fname, line )
       read(line,*,iostat=ios) key, s1
       if ( ios == 0 ) read(s1,'(Z16)',iostat=ios) qr(1)
       call t6_require( ios == 0 .and. key == 'input' .and. qr(1) == xin, &
            trim(fname)//': the inputs differ from those of the reference (checksum)' )
       call t6_line( fid, fname, line )
       call t6_require( line(1:7) == 'commit ', trim(fname)//': no commit' )
       write(*,*) "(T6) ", trim(fname), ": ", trim(line)
       call t6_line( fid, fname, line )
       call t6_require( line(1:9) == 'compiler ', trim(fname)//': no compiler' )
    end if

    dmax = 0.0_DP
    dctl_min = huge(1.0_DP)
    nrec = 0
    nsum = 0
    do g = 1, 2
       call t6_inputs( g, mf, val, nd )
       call grid_z( g, CDZ_l )
       ! the control: the velocity at KS+1 times 1 + 2^-16
       valc(:,:,:,:) = val(:,:,:,:)
       valc(KS+1,:,:,:) = val(KS+1,:,:,:) * ( 1.0_RP + 2.0_RP**(-16) )
    do n = 1, NSCHEME
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
    do rt = 1, NRT
       if ( .not. rt_used(rt) ) cycle
       nrec = nrec + 1
       sc = real( maxval( abs( mf(:,:,:,RT_MF(rt)) ) ), DP ) * real( maxval( abs( val(:,:,:,RT_MOM(rt)) ) ), DP ) &
          + real( maxval( abs( nd(:,:,:) ) ), DP )
       flux(:,:,:) = SENTINEL
       call mf_run( rt, flux, mf(:,:,:,RT_MF(rt)), val(:,:,:,RT_MOM(rt)), nd, CDZ_l, IS, IE, JS, JE )
       call t6_record( rt, flux, sc, ic, jc, nv, vals, npts, qs )
       if ( freeze ) then
          write(fid,'(A,1x,A,1x,I0,1x,A,6(1x,I0),1x,I0,2(1x,I0),1x,I0)') 'record', trim(SCHEMES(n)), g, RT_NAME(rt), &
               ( ic(m), jc(m), m = 1, 3 ), npts, qs(1), qs(2), nv
          write(fid,'(4(Z16.16,1x))') ( transfer( vals(m), 0_int64 ), m = 1, nv )
       else
          call t6_line( fid, fname, line )
          read(line,*,iostat=ios) key, s1, v(1), s2
          call t6_require( ios == 0 .and. key == 'record' .and. s1 == SCHEMES(n) .and. v(1) == g .and. &
               s2 == RT_NAME(rt), trim(fname)//': the records differ' )
          read(line,*,iostat=ios) key, s1, v(1), s2, icr(:), nptsr, qr(1), qr(2), nvr
          call t6_require( ios == 0 .and. nptsr == npts .and. nvr == nv .and. &
               all( icr(:) == [ ic(1), jc(1), ic(2), jc(2), ic(3), jc(3) ] ), &
               trim(fname)//': the points of a record differ' )
          call t6_values( fid, fname, nv, refv )
          ! the fluxes
          d = maxval( abs( vals(1:nv) - refv(1:nv) ) ) / ( epsilon(1.0_DP) * sc )
          if ( .not. ( d <= huge(1.0_DP) ) ) d = huge(1.0_DP)
          dmax = max( dmax, d )
          write(line,'(A,1x,A,1x,A,I0)') trim(SCHEMES(n)), RT_NAME(rt), 'grid ', g
          call AssertLessThan('T6 the fluxes '//trim(line), T6TOL, d)
          call AssertEqual('T6 the sums '//trim(line), .true., &
               abs( qs(1) - qr(1) ) <= int( npts, int64 ) .and. abs( qs(2) - qr(2) ) <= 7_int64 * npts )
          ! the control
          flux(:,:,:) = SENTINEL
          call mf_run( rt, flux, mf(:,:,:,RT_MF(rt)), valc(:,:,:,RT_MOM(rt)), nd, CDZ_l, IS, IE, JS, JE )
          call t6_record( rt, flux, sc, ic, jc, nv, vals, npts, qc )
          dctl = maxval( abs( vals(1:nv) - refv(1:nv) ) ) / ( epsilon(1.0_DP) * sc )
          detected = abs( qc(1) - qr(1) ) > 1000_int64 * npts .or. abs( qc(2) - qr(2) ) > 7000_int64 * npts
          dctl_min = min( dctl_min, dctl )
          if ( .not. detected ) then
             nsum = nsum + 1
             write(*,*) "(T6) control not detected by the sums: ", trim(line)
          end if
          call AssertGreaterThan('T6 control the velocity at KS+1 '//trim(line), 1.0E3_DP * T6TOL, dctl)
       end if
    end do
    end do
    end do

    if ( freeze ) then
       write(fid,'(A,1x,I0)') 'end', nrec
       close( fid )
       write(*,*) "(T6) written: ", trim(fname), ", records: ", nrec
    else
       call t6_line( fid, fname, line )
       read(line,*,iostat=ios) key, v(1)
       call t6_require( ios == 0 .and. key == 'end' .and. v(1) == nrec, trim(fname)//': the number of the records' )
       close( fid )
       write(*,*) "(T6) records: ", nrec, ", largest difference / eps scale: ", dmax, &
                  ", the smallest control in the columns / eps scale: ", dctl_min, &
                  ", the controls not detected by the sums: ", nsum
    end if

  end subroutine test_frozen

  !-----------------------------------------------------------------------------
  !> T6: read nv values (Z16, four per line)
  subroutine t6_values( fid, fname, nv, refv )
    use iso_fortran_env, only: int64
    integer,          intent(in)  :: fid, nv
    character(len=*), intent(in)  :: fname
    real(DP),         intent(out) :: refv(:)
    integer(int64) :: x(4)
    integer :: m, l, ios
    m = 0
    do while ( m < nv )
       read(fid,'(4(Z16,1x))',iostat=ios) x(1:min(4,nv-m))
       call t6_require( ios == 0, 'unexpected end of the values in '//trim(fname) )
       do l = 1, min( 4, nv - m )
          refv(m+l) = transfer( x(l), 1.0_DP )
       end do
       m = m + min( 4, nv - m )
    end do
  end subroutine t6_values

  !-----------------------------------------------------------------------------
  !> T6: the xor of the bits of the values (in double precision), rotated by their positions
  function t6_xor( a ) result( x )
    use iso_fortran_env, only: int64
    real(RP), intent(in) :: a(:)
    integer(int64) :: x
    integer :: m
    x = 0_int64
    do m = 1, size(a)
       x = ieor( x, ishftc( transfer( real( a(m), DP ), 0_int64 ), mod( m, 61 ) ) )
    end do
  end function t6_xor

  !-----------------------------------------------------------------------------
  !> (T7) the mirror symmetry of the vertical flux of MOMZ (fluxMFZ_XYW), and the boundary values not read
  subroutine test_mirror
    integer, parameter :: NSEQ = 3
    character(len=8), parameter :: SEQNAME(NSEQ) = [ "upward  ", "downward", "mixed   " ]
    real(RP), parameter :: MFA(NSEQ) = [ 600000.0_RP, -600000.0_RP, 0.0_RP ]
    real(RP), parameter :: MFB(NSEQ) = [ 500000.0_RP,  500000.0_RP, 1000000.0_RP ]
    real(RP) :: mf(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA)
    real(RP) :: mf_m(KA,IA,JA), val_m(KA,IA,JA), nd_m(KA,IA,JA)
    real(RP) :: mf_u(KA,IA,JA), val_u(KA,IA,JA), nd_u(KA,IA,JA)
    real(RP) :: flux(KA,IA,JA), flux_m(KA,IA,JA), flux_u(KA,IA,JA)
    real(RP) :: CDZ_l(KA), CDZ_m(KA)
    real(RP) :: err, scl, errmax, ctlmin
    integer  :: n, s, g, k, i, j
    character(len=64) :: lab

    write(*,*) "(T7) the mirror symmetry of fluxMFZ_XYW"
    errmax = 0.0_RP
    ctlmin = huge(1.0_RP)
    do s = 1, NSEQ
       call fill_hash( mf, 100+s, MFA(s), MFB(s) )
       mf(:KS-1,:,:) = 0.0_RP
       mf(KE:  ,:,:) = 0.0_RP
       call fill_hash( val, 110+s, 1.0_RP, 3.0_RP )
       call fill_hash( nd, 120+s, 0.0_RP, 2000000.0_RP )
       ! the mirrored column
       mf_m(:,:,:) = 0.0_RP
       val_m(:,:,:) = 0.0_RP
       nd_m(:,:,:) = 0.0_RP
       do j = 1, JA
       do i = 1, IA
          do k = KS-1, KE
             mf_m (k,i,j) = - mf (KS+KE-1-k,i,j)
             val_m(k,i,j) = - val(KS+KE-1-k,i,j)
          end do
          do k = KS, KE
             nd_m(k,i,j) = nd(KS+KE-k,i,j)
          end do
       end do
       end do
       ! UNDEF at the points not to be read
       mf_u(:,:,:) = mf(:,:,:)
       val_u(:,:,:) = val(:,:,:)
       nd_u(:,:,:) = nd(:,:,:)
       mf_u(:KS-1,:,:) = UNDEF
       mf_u(KE:  ,:,:) = UNDEF
       val_u(:KS-1,:,:) = UNDEF
       val_u(KE:  ,:,:) = UNDEF
       nd_u(:KS,:,:) = UNDEF
       nd_u(KE:,:,:) = UNDEF

       do g = 1, 2
          call grid_z( g, CDZ_l )
          do k = 1, KA
             CDZ_m(k) = CDZ_l(KS+KE-k)
          end do
       do n = 1, NSCHEME
          if ( KMAX < 3 ) cycle
          call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
          write(lab,'(a,a,a,a,i1)') trim(SCHEMES(n)), " ", trim(SEQNAME(s)), " grid ", g
          flux(:,:,:) = SENTINEL
          flux_m(:,:,:) = SENTINEL
          flux_u(:,:,:) = SENTINEL
          call mf_run( 1, flux,   mf,   val,   nd,   CDZ_l, IS, IE, JS, JE )
          call mf_run( 1, flux_m, mf_m, val_m, nd_m, CDZ_m, IS, IE, JS, JE )
          ! (the CHECK of the DEBUG build aborts if an undefined value is read)
          call mf_run( 1, flux_u, mf_u, val_u, nd_u, CDZ_l, IS, IE, JS, JE )
          err = 0.0_RP
          scl = 0.0_RP
          do j = JS, JE
          do i = IS, IE
          do k = KS-1, KE-1
             err = max( err, abs( flux(k,i,j) - flux_m(KS+KE-2-k,i,j) ) )
             scl = max( scl, abs( flux(k,i,j) ) )
          end do
          end do
          end do
          errmax = max( errmax, err / ( epsilon(1.0_RP) * scl ) )
          ! the same operations on the mirrored values: the rounding of the order of the operations only
          call AssertLessThan('T7 mirror '//trim(lab), 100.0_RP * epsilon(1.0_RP) * scl, err)
          call AssertEqual('T7 the boundary values not read '//trim(lab), .true., &
               all( flux_u(KS-1:KE,IS:IE,JS:JE) == flux(KS-1:KE,IS:IE,JS:JE) ))
          ! the control: on the stretched grid, the mirrored column on the grid not mirrored moves the fluxes at
          ! KS and KE (the extrapolation of the face values, all but UD1) beyond 1E3 times the tolerance
          if ( g == 2 .and. n >= 2 ) then
             flux_m(:,:,:) = SENTINEL
             call mf_run( 1, flux_m, mf_m, val_m, nd_m, CDZ_l, IS, IE, JS, JE )
             err = 0.0_RP
             do j = JS, JE
             do i = IS, IE
             do k = KS-1, KE-1
                err = max( err, abs( flux(k,i,j) - flux_m(KS+KE-2-k,i,j) ) )
             end do
             end do
             end do
             ctlmin = min( ctlmin, err / ( 100.0_RP * epsilon(1.0_RP) * scl ) )
             call AssertGreaterThan('T7 control the grid not mirrored '//trim(lab), &
                                    1.0E3_RP * 100.0_RP * epsilon(1.0_RP) * scl, err)
          end if
       end do
       end do
    end do
    write(*,*) "(T7) largest mirror error / eps scale: ", errmax, &
               ", the smallest control / tolerance: ", ctlmin

  end subroutine test_mirror

  !-----------------------------------------------------------------------------
  !> (T8) fluxMFZ_XYW on linear and quadratic profiles: the face values at KS and KE against their definition
  subroutine test_profile
    real(RP), parameter :: MS(2) = [ 200000.0_RP, -200000.0_RP ] ! the mass flux [kg/s]
    real(RP), parameter :: BL = 0.01_RP   ! dw/dz of the linear profile [1/s]
    real(RP), parameter :: CQ = 1.0E-6_RP ! d2w/dz2 / 2 of the quadratic profile [1/m/s]
    real(RP), parameter :: GARB = 1000.0_RP ! the values at the points that must not be used
    real(RP) :: mf(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA)
    real(RP) :: flux(KA,IA,JA)
    real(RP) :: CDZ_l(KA), CDZ_c(KA), zf(KA), zc(KA), w(KA)
    real(RP) :: fex(KA), fsc(KA)
    real(RP) :: err, errmax, ctlmin, tol, vmax, z0, fb, ft
    logical  :: chk(KA)
    integer  :: n, g, ip, it, im, c, k, kc, i, j
    character(len=80) :: lab

    write(*,*) "(T8) fluxMFZ_XYW on linear and quadratic profiles"
    errmax = 0.0_RP
    ctlmin = huge(1.0_RP)
    do g = 1, 2
       call grid_z( g, CDZ_l )
       ! the half levels (zf, of val) and the full levels (zc, of the fluxes), zf(KS-1) = 0
       zf(KS-1) = 0.0_RP
       do k = KS, KA
          zf(k) = zf(k-1) + CDZ_l(k)
       end do
       do k = KS-2, 1, -1
          zf(k) = zf(k+1) - CDZ_l(k+1)
       end do
       do k = 1, KA
          zc(k) = zf(k) - 0.5_RP * CDZ_l(k)
       end do
    do ip = 1, 2 ! linear, quadratic
    do it = 1, 2 ! zero at the bottom, top boundary face
       z0 = merge( zf(KS-1), zf(KE), it == 1 )
       do k = 1, KA
          if ( ip == 1 ) then
             w(k) = BL * ( zf(k) - z0 )
          else
             w(k) = CQ * ( zf(k) - z0 )**2
          end if
       end do
       vmax = maxval( abs( w(KS:KE-1) ) )
       do im = 1, 2
          mf(:,:,:) = GARB
          val(:,:,:) = GARB
          nd(:,:,:) = GARB
          do j = 1, JA
          do i = 1, IA
             mf (KS:KE-1,i,j) = MS(im)
             val(KS:KE-1,i,j) = w(KS:KE-1)
             nd (KS+1:KE-1,i,j) = 0.0_RP
          end do
          end do
       do n = 1, NSCHEME
          call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
          write(lab,'(a,a,i1,a,i1,a,i1,a,i1)') trim(SCHEMES(n)), " grid ", g, " profile ", ip, " anchor ", it, &
                                              " mflx ", im
          ! the expected fluxes and their scales at the levels checked (k: flux(k-1))
          chk(:) = .false.
          chk(KS) = .true.
          chk(KE) = .true.
          if ( n == 1 ) then
             fb = w(KS)
             ft = w(KE-1)
          else if ( ip == 1 ) then
             fb = BL * ( zc(KS) - z0 )
             ft = BL * ( zc(KE) - z0 )
          else
             ! the remainder of the linear interpolation of a quadratic through two nodes
             fb = CQ * ( zc(KS) - z0 )**2 - CQ * ( zc(KS) - zf(KS) ) * ( zc(KS) - zf(KS+1) )
             ft = CQ * ( zc(KE) - z0 )**2 - CQ * ( zc(KE) - zf(KE-1) ) * ( zc(KE) - zf(KE-2) )
          end if
          fex(KS) = 0.5_RP * MS(im) * fb
          fex(KE) = 0.5_RP * MS(im) * ft
          fsc(KS) = 0.5_RP * abs( MS(im) ) * max( abs( w(KS) ), abs( w(KS+1) ) )
          fsc(KE) = 0.5_RP * abs( MS(im) ) * max( abs( w(KE-1) ), abs( w(KE-2) ) )
          ! the inner levels with the linear profile: on the uniform grid (all the schemes) and with CD2
          ! (the full level is in the middle of the half levels) or UD1 on the stretched grid
          if ( ip == 1 .and. ( g == 1 .or. n <= 2 ) ) then
             do k = KS+1, KE-1
                chk(k) = .true.
                if ( n == 1 ) then
                   fex(k) = MS(im) * merge( w(k-1), w(k), MS(im) > 0.0_RP )
                else
                   fex(k) = MS(im) * BL * ( zc(k) - z0 )
                end if
                fsc(k) = abs( MS(im) ) * vmax
             end do
          end if
          do c = 0, 2 ! the check, and the controls with CDZ at KS and KE (1) and at KS+1 and KE-1 (2) times 1.25
             if ( c > 0 .and. ( n == 1 .or. ip == 2 ) ) cycle
             CDZ_c(:) = CDZ_l(:)
             if ( c == 1 ) then
                CDZ_c(KS) = 1.25_RP * CDZ_l(KS)
                CDZ_c(KE) = 1.25_RP * CDZ_l(KE)
             else if ( c == 2 ) then
                CDZ_c(KS+1) = 1.25_RP * CDZ_l(KS+1)
                CDZ_c(KE-1) = 1.25_RP * CDZ_l(KE-1)
             end if
             flux(:,:,:) = SENTINEL
             call mf_run( 1, flux, mf, val, nd, CDZ_c, IS, IE, JS, JE )
             if ( c == 0 ) then
                do k = KS, KE
                   if ( .not. chk(k) ) cycle
                   tol = 100.0_RP * epsilon(1.0_RP) * fsc(k)
                   err = 0.0_RP
                   do j = JS, JE
                   do i = IS, IE
                      err = max( err, abs( flux(k-1,i,j) - fex(k) ) )
                   end do
                   end do
                   errmax = max( errmax, err / ( epsilon(1.0_RP) * fsc(k) ) )
                   if ( err > tol ) write(*,*) "(T8) ", trim(lab), " k - KS = ", k - KS, ": ", flux(k-1,IS,JS), fex(k)
                   call AssertLessThan('T8 '//trim(lab), tol, err)
                end do
                call AssertEqual('T8 the top '//trim(lab), .true., all( flux(KE,IS:IE,JS:JE) == 0.0_RP ))
             else
                ! the level next to the face where the profile is anchored
                kc = merge( KS, KE, it == 1 )
                tol = 100.0_RP * epsilon(1.0_RP) * fsc(kc)
                err = huge(1.0_RP)
                do j = JS, JE
                do i = IS, IE
                   err = min( err, abs( flux(kc-1,i,j) - fex(kc) ) )
                end do
                end do
                ctlmin = min( ctlmin, err / tol )
                call AssertGreaterThan('T8 control '//trim(lab), 1.0E3_RP * tol, err)
             end if
          end do
       end do
       end do
    end do
    end do
    end do
    write(*,*) "(T8) largest error / eps scale: ", errmax, ", the smallest control / tolerance: ", ctlmin

  end subroutine test_profile

  !-----------------------------------------------------------------------------
  !> T9: the value at the face between the cells kb and kb+1 of the column v, interpolated by the scheme n
  !! with the stencils inside the cells klo to khi (the orders reduced near them, down to CD2; issue #3871),
  !! or with the order of the scheme at every face (full); up: the upwind side is kb (the mass flux >= 0).
  !! ok: the stencil is inside 1:KA; vs: the largest absolute value of the stencil.
  real(RP) function t9_face( n, v, kb, klo, khi, up, full, ok, vs )
    integer,  intent(in)  :: n, kb, klo, khi
    real(RP), intent(in)  :: v(KA)
    logical,  intent(in)  :: up, full
    logical,  intent(out) :: ok
    real(RP), intent(out) :: vs
    integer, parameter :: PMAX(NSCHEME) = [ 1, 2, 3, 3, 4, 5, 6, 7, 8 ]
    real(RP) :: wu(-3:3), vu, vc, vd, r
    integer  :: p, m, lo, hi, o

    t9_face = 0.0_RP
    vs = 0.0_RP
    p = PMAX(n)
    if ( p == 1 ) then
       lo = kb
       hi = kb + 1
    else if ( mod( p, 2 ) == 0 ) then
       if ( .not. full ) then
          do while ( p > 2 .and. ( kb - p/2 + 1 < klo .or. kb + p/2 > khi ) )
             p = p - 2
          end do
       end if
       lo = kb - p/2 + 1
       hi = kb + p/2
    else
       do
          m = ( p - 1 ) / 2
          if ( up ) then
             lo = kb - m
             hi = kb + m
          else
             lo = kb - m + 1
             hi = kb + m + 1
          end if
          if ( full .or. ( lo >= klo .and. hi <= khi ) ) exit
          p = p - 2
          if ( p < 3 ) then
             p = 2
             lo = kb
             hi = kb + 1
             exit
          end if
       end do
    end if
    ok = lo >= 1 .and. hi <= KA
    if ( .not. ok ) return
    vs = maxval( abs( v(lo:hi) ) )

    select case( p )
    case( 1 )
       t9_face = merge( v(kb), v(kb+1), up )
    case( 2 )
       t9_face = 0.5_RP * ( v(kb) + v(kb+1) )
    case( 4 )
       t9_face = ( - v(kb-1) + 7.0_RP * v(kb) + 7.0_RP * v(kb+1) - v(kb+2) ) / 12.0_RP
    case( 6 )
       t9_face = ( v(kb-2) - 8.0_RP * v(kb-1) + 37.0_RP * v(kb) + 37.0_RP * v(kb+1) - 8.0_RP * v(kb+2) &
                 + v(kb+3) ) / 60.0_RP
    case( 8 )
       t9_face = ( - 3.0_RP * v(kb-3) + 29.0_RP * v(kb-2) - 139.0_RP * v(kb-1) + 533.0_RP * v(kb) &
                   + 533.0_RP * v(kb+1) - 139.0_RP * v(kb+2) + 29.0_RP * v(kb+3) - 3.0_RP * v(kb+4) ) / 840.0_RP
    case default ! the upwind schemes of the orders 3, 5 and 7
       if ( n == 4 ) then
          ! Koren (1993): vc + phi(r) (vc - vu) / 2, r = (vd - vc) / (vc - vu), phi(r) = max(0, min(2r, (1+2r)/3, 2))
          if ( up ) then
             vu = v(kb-1)
             vc = v(kb)
             vd = v(kb+1)
          else
             vu = v(kb+2)
             vc = v(kb+1)
             vd = v(kb)
          end if
          if ( vc == vu ) then
             t9_face = vc
          else
             r = ( vd - vc ) / ( vc - vu )
             t9_face = vc + 0.5_RP * ( vc - vu ) * max( 0.0_RP, min( 2.0_RP * r, ( 1.0_RP + 2.0_RP * r ) / 3.0_RP, 2.0_RP ) )
          end if
          return
       end if
       ! the weights of the values at kb+o with the upward mass flux
       wu(:) = 0.0_RP
       select case( p )
       case( 3 )
          wu(-1:1) = [ -1.0_RP, 5.0_RP, 2.0_RP ] / 6.0_RP
       case( 5 )
          wu(-2:2) = [ 2.0_RP, -13.0_RP, 47.0_RP, 27.0_RP, -3.0_RP ] / 60.0_RP
       case( 7 )
          wu(-3:3) = [ -3.0_RP, 25.0_RP, -101.0_RP, 319.0_RP, 214.0_RP, -38.0_RP, 4.0_RP ] / 420.0_RP
       end select
       m = ( p - 1 ) / 2
       do o = -m, m
          if ( up ) then
             t9_face = t9_face + wu(o) * v(kb+o)
          else
             t9_face = t9_face + wu(o) * v(kb+1-o)
          end if
       end do
    end select

  end function t9_face

  !-----------------------------------------------------------------------------
  !> T9: set var outside the levels klo to khi: UNDEF (f = 1) or other values (f = 2)
  subroutine t9_outside( var, klo, khi, f, s )
    real(RP), intent(inout) :: var(KA,IA,JA)
    integer,  intent(in)    :: klo, khi, f, s
    integer :: k, i, j
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( k < klo .or. k > khi ) then
          if ( f == 1 ) then
             var(k,i,j) = UNDEF
          else
             var(k,i,j) = hval( s, k, i, j, 1000.0_RP, 500.0_RP )
          end if
       end if
    end do
    end do
    end do
  end subroutine t9_outside

  !-----------------------------------------------------------------------------
  !> T9: call the routine of the operation op through the pointers (valueW_Z in a kernel in the OpenACC builds,
  !! as the dynamical cores call it)
  subroutine t9_run( op, res, mf, val, nd, gs, CDZ_l )
    integer,  intent(in)    :: op
    real(RP), intent(inout) :: res(KA,IA,JA)
    real(RP), intent(in)    :: mf(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA), gs(KA,IA,JA)
    real(RP), intent(in)    :: CDZ_l(KA)
    integer :: i, j

    select case( op )
    case( 1 )
       !$acc data copyin(mf, val, gs, CDZ_l) copy(res)
       !$acc parallel loop gang collapse(2)
       do j = JS, JE
       do i = IS, IE
          call ATMOS_DYN_FVM_flux_valueW_Z( res(:,i,j), mf(:,i,j), val(:,i,j), gs(:,i,j), CDZ_l )
       end do
       end do
       !$acc end data
    case( 2, 3 )
       !$acc data copyin(mf, val, nd, CDZ_l) copy(res)
       call ATMOS_DYN_FVM_fluxMFZ_XYZ( res, mf, val, nd, CDZ_l, IS, IE, JS, JE, op == 2 )
       !$acc wait
       !$acc end data
    case( 4 )
       call mf_run( 1, res, mf, val, nd, CDZ_l, IS, IE, JS, JE )
    case( 5 )
       call mf_run( 4, res, mf, val, nd, CDZ_l, IS, IE, JS, JE )
    case( 6 )
       call mf_run( 7, res, mf, val, nd, CDZ_l, IS, IE, JS, JE )
    end select

  end subroutine t9_run

  !-----------------------------------------------------------------------------
  !> (T9) the vertical interpolations and fluxes in short columns (issue #3871)
  subroutine test_short_columns
    integer, parameter :: NOP = 6
    character(len=10), parameter :: OPNAME(NOP) = &
         [ character(len=10) :: "valueW_Z", "MFZ_XYZ+nd", "MFZ_XYZ", "MFZ_XYW", "MFZ_UYZ", "MFZ_XVZ" ]
    real(RP), parameter :: TOL = 16.0_RP ! in epsilon times the scale of each value
    real(RP) :: mf(KA,IA,JA,2), val(KA,IA,JA,2), nd(KA,IA,JA,2), gs(KA,IA,JA,2), res(KA,IA,JA,2)
    real(RP) :: CDZ_l(KA)
    real(RP) :: ex, exf, sc, vs, vsf, mm, ndv, fb, ft, wlo, wup, err, errmax, ctl, ctlmin
    integer  :: n, g, op, f, k, i, j, kb, kv, s, nout, nctl
    integer  :: mlo, mhi, vlo, vhi, dlo, dhi
    logical  :: up, ok, okf, nd_on, same
    character(len=64) :: lab

    write(*,*) "(T9) the vertical interpolations and fluxes with KMAX = ", KMAX
    errmax = 0.0_RP
    ctlmin = huge(1.0_RP)
    do g = 1, 2
       call grid_z( g, CDZ_l )
    do op = 1, NOP
       ! the levels of the inputs that may be read: mf (mflx), val, nd (num_diff)
       mlo = KS
       mhi = KE - 1
       vlo = KS
       vhi = KE
       dlo = KS
       dhi = KE - 1
       if ( op == 1 ) then ! no num_diff
          dlo = 1
          dhi = 0
       else if ( op == 3 ) then ! FLAG_NUM_DIFF = .false.: num_diff is not read
          dlo = 1
          dhi = 0
       else if ( op == 4 ) then ! w at KS to KE-1; num_diff at the inner full levels
          vhi = KE - 1
          dlo = KS + 1
       end if
       nd_on = op /= 1 .and. op /= 3
       do f = 1, 2
          s = 900 + 10 * op + g
          call fill_hash( mf(:,:,:,f), s, 0.0_RP, 1.0E6_RP )
          call fill_hash( val(:,:,:,f), s+1, 2.0_RP, 8.0_RP )
          call fill_hash( nd(:,:,:,f), s+2, 0.0_RP, 1.0E5_RP )
          call t9_outside( mf(:,:,:,f), mlo, mhi, f, s+3 )
          call t9_outside( val(:,:,:,f), vlo, vhi, f, s+4 )
          call t9_outside( nd(:,:,:,f), dlo, dhi, f, s+5 )
          call t9_outside( gs(:,:,:,f), 1, 0, f, s+6 ) ! GSQRT is not read
       end do
    do n = 1, NSCHEME
       call ATMOS_DYN_FVM_flux_setup( SCHEMES(n), "UD3" )
       write(lab,'(a,a,a,a,i1)') trim(SCHEMES(n)), " ", trim(OPNAME(op)), " grid ", g
       do f = 1, 2
          res(:,:,:,f) = SENTINEL
          call t9_run( op, res(:,:,:,f), mf(:,:,:,f), val(:,:,:,f), nd(:,:,:,f), gs(:,:,:,f), CDZ_l )
       end do

       ! the values outside the levels that may be read are not used: the two fills give the same results
       same = .true.
       nout = 0
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          if ( i >= IS .and. i <= IE .and. j >= JS .and. j <= JE .and. &
               ( ( op == 1 .and. k >= KS .and. k <= KE-1 ) .or. ( op /= 1 .and. k >= KS-1 .and. k <= KE ) ) ) then
             same = same .and. res(k,i,j,1) == res(k,i,j,2)
          else if ( op /= 1 .and. res(k,i,j,1) /= SENTINEL ) then
             nout = nout + 1
          end if
       end do
       end do
       end do
       call AssertEqual('T9 the values outside the column not used '//trim(lab), .true., same)
       call AssertEqual('T9 the points outside the range written '//trim(lab), 0, nout)

       ! the oracle (fill 1), and the control with the orders of the scheme at every face (fill 2)
       err = 0.0_RP
       ctl = 0.0_RP
       nctl = 0
       do j = JS, JE
       do i = IS, IE
          if ( op /= 1 ) then
             if ( op /= 4 .or. KMAX < 3 ) &
             call AssertEqual('T9 the flux at KS-1 '//trim(lab), .true., res(KS-1,i,j,1) == 0.0_RP)
             call AssertEqual('T9 the flux at KE '//trim(lab), .true., res(KE,i,j,1) == 0.0_RP)
          end if
          if ( op == 4 .and. KMAX < 3 ) then
             call AssertEqual('T9 the fluxes with KMAX < 3 '//trim(lab), .true., all( res(KS-1:KE,i,j,1) == 0.0_RP ))
             cycle
          end if
          if ( op == 4 ) then
             ! the fluxes at KS and KE (flux(KS-1) and flux(KE-1)): the face values extrapolated (UD1: the nearest)
             if ( n == 1 ) then
                fb = val(KS,i,j,1)
                ft = val(KE-1,i,j,1)
             else
                wlo = 0.5_RP * CDZ_l(KS) / CDZ_l(KS+1)
                wup = 0.5_RP * CDZ_l(KE) / CDZ_l(KE-1)
                fb = val(KS,i,j,1) + wlo * ( val(KS,i,j,1) - val(KS+1,i,j,1) )
                ft = val(KE-1,i,j,1) + wup * ( val(KE-1,i,j,1) - val(KE-2,i,j,1) )
             end if
             sc = 0.5_RP * abs( mf(KS,i,j,1) ) * 2.0_RP * maxval( abs( val(KS:KS+1,i,j,1) ) )
             err = max( err, abs( res(KS-1,i,j,1) - 0.5_RP * mf(KS,i,j,1) * fb ) / ( epsilon(1.0_RP) * sc ) )
             sc = 0.5_RP * abs( mf(KE-1,i,j,1) ) * 2.0_RP * maxval( abs( val(KE-2:KE-1,i,j,1) ) )
             err = max( err, abs( res(KE-1,i,j,1) - 0.5_RP * mf(KE-1,i,j,1) * ft ) / ( epsilon(1.0_RP) * sc ) )
          end if
          ! the faces between the cells kb and kb+1 (the half levels of w for fluxMFZ_XYW, the stored flux at kv)
          do kb = KS, merge( KE-2, KE-1, op == 4 )
             if ( op == 4 ) then
                kv = kb ! flux(k-1) for the full level k = kb+1
                mm = 0.5_RP * ( mf(kb,i,j,1) + mf(kb+1,i,j,1) )
                ndv = nd(kb+1,i,j,1)
             else
                kv = kb
                if ( op == 5 .and. .not. twod ) then
                   mm = 0.5_RP * ( mf(kb,i,j,1) + mf(kb,i+1,j,1) )
                else if ( op == 6 ) then
                   mm = 0.5_RP * ( mf(kb,i,j,1) + mf(kb,i,j+1,1) )
                else
                   mm = mf(kb,i,j,1)
                end if
                ndv = nd(kb,i,j,1)
             end if
             if ( n == 1 .or. .not. nd_on ) ndv = 0.0_RP
             up = mm >= 0.0_RP
             ex  = t9_face( n, val(:,i,j,1), kb, KS, merge( KE-1, KE, op == 4 ), up, .false., ok, vs )
             exf = t9_face( n, val(:,i,j,2), kb, KS, merge( KE-1, KE, op == 4 ), up, .true., okf, vsf )
             if ( op == 1 ) then
                sc = 2.0_RP * vs
             else
                sc = abs( mm ) * 2.0_RP * vs + abs( ndv )
                ex  = mm * ex + ndv
                exf = mm * exf + ndv
             end if
             if ( sc == 0.0_RP ) sc = 1.0_RP
             err = max( err, abs( res(kv,i,j,1) - ex ) / ( epsilon(1.0_RP) * sc ) )
             if ( okf ) then
                nctl = nctl + 1
                ctl = max( ctl, abs( res(kv,i,j,2) - exf ) / ( TOL * epsilon(1.0_RP) * sc ) )
             end if
          end do
       end do
       end do
       errmax = max( errmax, err )
       if ( err > TOL ) write(*,*) "(T9) ", trim(lab), ": error / eps scale ", err
       call AssertLessThan('T9 '//trim(lab), TOL, err)
       ! the control: the orders of the scheme at every face (no reduction near KS and KE) differ (all but UD1 and CD2)
       if ( n >= 3 .and. nctl > 0 ) then
          ctlmin = min( ctlmin, ctl )
          call AssertGreaterThan('T9 control the orders not reduced '//trim(lab), 1.0E3_RP, ctl)
       end if
    end do
    end do
    end do
    write(*,*) "(T9) largest error / eps scale: ", errmax, ", the smallest control / tolerance: ", ctlmin

  end subroutine test_short_columns

  !-----------------------------------------------------------------------------
  !> call the routine rt of the scheme n directly
  subroutine mf_direct_run( n, rt, flux, mflx, val, nd, CDZ_l, IIS, IIE, JJS, JJE )
    use scale_atmos_dyn_fvm_flux_ud1
    use scale_atmos_dyn_fvm_flux_ud3
    use scale_atmos_dyn_fvm_flux_ud3Koren1993
    use scale_atmos_dyn_fvm_flux_cd4
    use scale_atmos_dyn_fvm_flux_ud7
    use scale_atmos_dyn_fvm_flux_cd8
    integer,  intent(in)    :: n, rt
    real(RP), intent(inout) :: flux(KA,IA,JA)
    real(RP), intent(in)    :: mflx(KA,IA,JA), val(KA,IA,JA), nd(KA,IA,JA)
    real(RP), intent(in)    :: CDZ_l(KA)
    integer,  intent(in)    :: IIS, IIE, JJS, JJE

    !$acc data copyin(mflx, val, nd, CDZ_l) copy(flux)
    select case( n )
    case( 1 ) ! UD1
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_ud1( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    case( 3 ) ! UD3
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_ud3( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    case( 4 ) ! UD3KOREN1993
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_ud3Koren1993( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    case( 5 ) ! CD4
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_cd4( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    case( 8 ) ! UD7
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_ud7( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    case( 9 ) ! CD8
       select case( rt )
       case( 1 )
          call ATMOS_DYN_FVM_fluxMFZ_XYW_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 2 )
          call ATMOS_DYN_FVM_fluxMFX_XYW_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 3 )
          call ATMOS_DYN_FVM_fluxMFY_XYW_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 4 )
          call ATMOS_DYN_FVM_fluxMFZ_UYZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 5 )
          call ATMOS_DYN_FVM_fluxMFX_UYZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 6 )
          call ATMOS_DYN_FVM_fluxMFY_UYZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 7 )
          call ATMOS_DYN_FVM_fluxMFZ_XVZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 8 )
          call ATMOS_DYN_FVM_fluxMFX_XVZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       case( 9 )
          call ATMOS_DYN_FVM_fluxMFY_XVZ_cd8( flux, mflx, val, nd, CDZ_l, twod, IIS, IIE, JJS, JJE )
       end select
    end select
    !$acc wait
    !$acc end data

  end subroutine mf_direct_run

end program test_atmos_dyn_massflux
