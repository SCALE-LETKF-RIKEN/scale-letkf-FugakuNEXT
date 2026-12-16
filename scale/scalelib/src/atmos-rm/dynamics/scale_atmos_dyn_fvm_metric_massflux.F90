!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics FVM metric coefficients of the mass-flux form
!!
!! @par Description
!!          Time-invariant areas of the faces and volumes of the cells used by
!!          the momentum equations in the mass-flux form (issue #3869)
!!
!!          The volumes VOL_UYZ and VOL_XVZ are those of the cells of MOMX and MOMY
!!          in the present equations of the momenta, GSQRT(I_UYZ) * FDX * CDY * CDZ / ( m1 * m2 )(I_UY)
!!          (and the same for MOMY), not the means of VOL_XYZ of the two cells at XYZ
!!          that they span: they differ where CDX (CDY) is stretched, over terrain, or where the map
!!          factor varies.
!!
!!          With the new variables of the large step (every FVM core, issue #3869 stage 5), the state of the
!!          large step is integrated over the cells and the faces:
!!            D = VOL_XYZ DENS, Theta = VOL_XYZ RHOT [kg, K kg],
!!            X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY, Z = J33G AREAZ_XY MOMZ [kg/s].
!!          This module gives the coefficients of the conversions and the conversions. The forward conversion
!!          is one multiplication by a stored coefficient, the back conversion one division by the same
!!          coefficient (nothing for the compiler to contract). A multiplication by the stored reciprocal would
!!          change each value by the fixed factor c fl(1/c) = 1 + delta on average at every round trip, so that
!!          the total mass and rho*theta would drift with the number of large steps; the division is unbiased.
!!          The model arrays
!!          DENS to RHOT are then views of the new variables, written only on the inner cells and in the halos
!!          toward the neighbour processes (ATMOS_DYN_FVM_massflux_to_views). The halos of the coefficients are
!!          exchanged at the setup, so that a view in the halo equals that of the neighbour process bitwise.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_metric_massflux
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
  public :: ATMOS_DYN_FVM_metric_massflux_setup
  public :: ATMOS_DYN_FVM_metric_massflux_finalize
  public :: ATMOS_DYN_FVM_massflux_to_nv
  public :: ATMOS_DYN_FVM_massflux_to_views
  public :: ATMOS_DYN_FVM_massflux_to_view_dens
  public :: ATMOS_DYN_FVM_massflux_to_views_nodens
  public :: ATMOS_DYN_FVM_massflux_flux_to_kgs
  public :: ATMOS_DYN_FVM_massflux_flux_to_present
  public :: ATMOS_DYN_FVM_massflux_scale_halo
  public :: ATMOS_DYN_FVM_massflux_flux_to_output

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  ! The following arrays are allocated and set in ATMOS_DYN_FVM_metric_massflux_setup and are
  ! present on the device (OpenACC) until ATMOS_DYN_FVM_metric_massflux_finalize.
  ! They are set on all the points of the arrays, including the halos; the entries without a
  ! neighbour to form the cell (i = IA, j = JA or k = KA) are UNDEF.

  ! widths of the cells [m] (copies of the arguments CDX and CDY of the setup)
  real(RP), public, allocatable :: MF_CDX   (:)     ! (IA)
  real(RP), public, allocatable :: MF_CDY   (:)     ! (JA)

  ! areas of the faces [m2]
  real(RP), public, allocatable :: AREAX_UYZ(:,:,:) ! (KA,IA,JA) face at (u,y,z), normal to x: GSQRT(I_UYZ) * CDZ * CDY / m2(I_UY)
  real(RP), public, allocatable :: AREAY_XVZ(:,:,:) ! (KA,IA,JA) face at (x,v,z), normal to y: GSQRT(I_XVZ) * CDZ * CDX / m1(I_XV)
  real(RP), public, allocatable :: AREAZ_XY (:,:)   ! (IA,JA)    face at (x,y,w), normal to z, without J33G: CDX * CDY / ( m1 * m2 )(I_XY)
                                                    !            (the area is J33G * AREAZ_XY; J33G is a scalar)

  ! volumes of the cells [m3]
  real(RP), public, allocatable :: VOL_XYZ  (:,:,:) ! (KA,IA,JA) at (x,y,z): GSQRT(I_XYZ) * CDZ * AREAZ_XY
  real(RP), public, allocatable :: VOL_UYZ  (:,:,:) ! (KA,IA,JA) at (u,y,z): AREAX_UYZ * FDX / m1(I_UY); UNDEF at i = IA
                                                    !            (VOL_XYZ in 2-D, as ATMOS_GRID_CARTESC_REAL_VOLZUY)
  real(RP), public, allocatable :: VOL_XVZ  (:,:,:) ! (KA,IA,JA) at (x,v,z): AREAY_XVZ * FDY / m2(I_XV); UNDEF at j = JA
  real(RP), public, allocatable :: VOL_XYW  (:,:,:) ! (KA,IA,JA) at (x,y,w): GSQRT(I_XYW) * FDZ * AREAZ_XY;  UNDEF at k = KA

  ! reciprocals of the volumes [1/m3] (UNDEF where the volume is UNDEF)
  real(RP), public, allocatable :: RVOL_XYZ (:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable :: RVOL_UYZ (:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable :: RVOL_XVZ (:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable :: RVOL_XYW (:,:,:) ! (KA,IA,JA)

  ! The coefficients of the new variables of the large step, set on all the points of the arrays, including the halos.
  real(RP), public, allocatable :: RAREAX_UYZ(:,:,:) ! (KA,IA,JA) 1 / AREAX_UYZ
  real(RP), public, allocatable :: RAREAY_XVZ(:,:,:) ! (KA,IA,JA) 1 / AREAY_XVZ
  real(RP), public, allocatable :: AREAZJ_XY (:,:)   ! (IA,JA)    J33G * AREAZ_XY, the area of the face normal to z
  real(RP), public, allocatable :: RAREAZ_XY (:,:)   ! (IA,JA)    1 / ( J33G * AREAZ_XY )
  ! the areas of the faces in the coordinates [m2]: a flux in the present form (e.g. mflx of the large
  ! step, rho vel GSQRT / mapf) times these is the flux integrated over the face (e.g. [kg/s])
  real(RP), public, allocatable :: CAREAX_ZY (:,:)   ! (KA,JA) CDZ * CDY, the face normal to x
  real(RP), public, allocatable :: CAREAY_ZX (:,:)   ! (KA,IA) CDZ * CDX, the face normal to y
  real(RP), public, allocatable :: CAREAZ_XY (:,:)   ! (IA,JA) CDX * CDY, the face normal to z
  real(RP), public, allocatable :: RCAREAX_ZY(:,:)   ! (KA,JA) 1 / CAREAX_ZY
  real(RP), public, allocatable :: RCAREAY_ZX(:,:)   ! (KA,IA) 1 / CAREAY_ZX
  real(RP), public, allocatable :: RCAREAZ_XY(:,:)   ! (IA,JA) 1 / CAREAZ_XY
  ! the coefficients of the short step in the new variables (scale_atmos_dyn_tstep_short_fvm_hevi):
  ! the parts of J13G and J23G of the vertical mass flux at (x,y,w) [kg/s] from X and Y, in place of J13G, F2H and
  ! the momenta, each at the point of the momentum (u,y,w) or (x,v,w): CDX CDY / m2(I_XY) times the sum over the
  ! two faces i and i-1 of ( C13A X(k+1) + C13B X(k) ) is the part of J13G (CDX CDY / m1(I_XY) and C23A/C23B for J23G);
  ! 0 at k = KA
  real(RP), public, allocatable :: C13A_UYW  (:,:,:) ! (KA,IA,JA) 0.5 J13G(I_UYW) F2H_UYZ       / AREAX_UYZ(k+1)
  real(RP), public, allocatable :: C13B_UYW  (:,:,:) ! (KA,IA,JA) 0.5 J13G(I_UYW) (1 - F2H_UYZ) / AREAX_UYZ(k)
  real(RP), public, allocatable :: C23A_XVW  (:,:,:) ! (KA,IA,JA) 0.5 J23G(I_XVW) F2H_XVZ       / AREAY_XVZ(k+1)
  real(RP), public, allocatable :: C23B_XVW  (:,:,:) ! (KA,IA,JA) 0.5 J23G(I_XVW) (1 - F2H_XVZ) / AREAY_XVZ(k)
  ! the height of the cell of MOMZ in z: VOL_XYW / ( J33G AREAZ_XY ) [m]; the velocity at (x,y,w) is Z DZW divided
  ! by the mass of the cell of MOMZ; UNDEF at k = KA
  real(RP), public, allocatable :: DZW_XYW   (:,:,:) ! (KA,IA,JA)
  ! the arguments of ATMOS_DYN_fvm_fct for the variables of the new variables (Theta and the momenta of FVM-HEVE, the
  ! tracers): the factor s (a power of two, not smaller than the reciprocal of the smallest CDX CDY CDZ of the global
  ! domain), the factors of the differences of the fluxes (s) and the map factors (1/s, 1). With the volume VOL_XYZ
  ! as GSQRT, the limiter works in the units of the present form (s (1/s) is exact)
  real(RP), public              :: FCT_S = 1.0_RP
  real(RP), public, allocatable :: FCT_RD  (:)       ! (max(KA,IA,JA))
  real(RP), public, allocatable :: FCT_MAPF(:,:,:)   ! (IA,JA,2)
  ! the ratios of the widths of the halo cells to those of the boundary cells at the lateral boundaries of the
  ! domain, CDX(i) / CDX(IS) for i < IS and CDX(i) / CDX(IE) for i > IE (1 on the inner points), the same in y:
  ! the factors of the halos of a flux integrated over the faces filled with the nearest inner value
  ! (ATMOS_DYN_FVM_massflux_scale_halo); exactly 1 where the halo cells have the widths of the boundary cells
  real(RP), public, allocatable :: HALO_FACX (:)     ! (IA)
  real(RP), public, allocatable :: HALO_FACY (:)     ! (JA)

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: exchange_check_3D
  private :: exchange_check_2D
  private :: view_range
  private :: flux_convert

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  ! the halo toward the eastern (northern) neighbour process contains its held face MOMX(IE) (MOMY(JE)) at the
  ! eastern (northern) boundary of the domain, at i = IE + IMAX = IA (j = JE + JMAX = JA; IMAX = IHALO, JMAX = JHALO)
  logical, private :: nbr_held_x = .false.
  logical, private :: nbr_held_y = .false.

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  !! Called again (e.g., in the bulk-job iterations), the arrays of the previous setup are released first.
  !! ATMOS_DYN_FVM_metric_setup must have been called before (F2H). The coefficients of the conversions of the
  !! new variables of the large step are also set, and the halos of VOL_XYZ, RVOL_XYZ, AREAX_UYZ, RAREAX_UYZ, AREAY_XVZ, RAREAY_XVZ,
  !! AREAZ_XY, AREAZJ_XY and RAREAZ_XY are exchanged with the neighbour processes (the halos at the lateral
  !! boundaries of the domain are not changed). An exchanged value that differs from the locally computed one
  !! beyond the rounding (see check_tol) is an error in the DEBUG and QUICKDEBUG builds and a warning otherwise,
  !! except at the faces i = IA of AREAX_UYZ, RAREAX_UYZ and j = JA of AREAY_XVZ, RAREAY_XVZ, which differ over
  !! a surface that is not flat (see below).
  subroutine ATMOS_DYN_FVM_metric_massflux_setup( &
       GSQRT, MAPF,      &
       CDZ, CDX, CDY,    &
       FDZ, FDX, FDY,    &
       TwoD,             &
       J33G, J13G, J23G  )
    use mpi
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_prc, only: &
       PRC_abort, &
       PRC_myrank
    use scale_comm_cartesC, only: &
       COMM_datatype, &
       COMM_world
    use scale_prc_cartesC, only: &
       PRC_2Drank,     &
       PRC_NUM_X,      &
       PRC_NUM_Y,      &
       PRC_HAS_E,      &
       PRC_HAS_N,      &
       PRC_PERIODIC_X, &
       PRC_PERIODIC_Y
    use scale_atmos_dyn_fvm_metric, only: &
       F2H_UYZ, &
       F2H_XVZ
    implicit none

    real(RP), intent(in) :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< transformation metrics from Z to Xi, {G}^1/2
    real(RP), intent(in) :: MAPF (IA,JA,2,I_XY_MAX)   !< map factor
    real(RP), intent(in) :: CDZ  (KA)
    real(RP), intent(in) :: CDX  (IA)
    real(RP), intent(in) :: CDY  (JA)
    real(RP), intent(in) :: FDZ  (KA-1)
    real(RP), intent(in) :: FDX  (IA-1)
    real(RP), intent(in) :: FDY  (JA-1)
    logical,  intent(in) :: TwoD
    real(RP), intent(in) :: J33G                         !< (3,3) element of the Jacobian matrix
    real(RP), intent(in) :: J13G(KA,IA,JA,I_XYZ_MAX)     !< (1,3) element of the Jacobian matrix
    real(RP), intent(in) :: J23G(KA,IA,JA,I_XYZ_MAX)     !< (2,3) element of the Jacobian matrix

    integer  :: ndiff, nface, nround
    real(RP) :: rround, check_tol
    real(RP) :: vmin(1), vmin_g(1)
    integer  :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'Setup'

    if ( .not. allocated(F2H_UYZ) ) then
       LOG_ERROR("ATMOS_DYN_FVM_metric_massflux_setup",*) 'ATMOS_DYN_FVM_metric_setup must be called before (F2H)'
       call PRC_abort
    end if

    if ( allocated(VOL_XYZ) ) call ATMOS_DYN_FVM_metric_massflux_finalize

    allocate( MF_CDX   (IA) )
    allocate( MF_CDY   (JA) )
    allocate( AREAX_UYZ(KA,IA,JA) )
    allocate( AREAY_XVZ(KA,IA,JA) )
    allocate( AREAZ_XY (   IA,JA) )
    allocate( VOL_XYZ  (KA,IA,JA) )
    allocate( VOL_UYZ  (KA,IA,JA) )
    allocate( VOL_XVZ  (KA,IA,JA) )
    allocate( VOL_XYW  (KA,IA,JA) )
    allocate( RVOL_XYZ (KA,IA,JA) )
    allocate( RVOL_UYZ (KA,IA,JA) )
    allocate( RVOL_XVZ (KA,IA,JA) )
    allocate( RVOL_XYW (KA,IA,JA) )

    ! widths of the cells
    MF_CDX(:) = CDX(:)
    MF_CDY(:) = CDY(:)

    ! areas of the faces
    do j = 1, JA
    do i = 1, IA
       AREAZ_XY(i,j) = CDX(i) * CDY(j) / ( MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) )
    enddo
    enddo

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       AREAX_UYZ(k,i,j) = GSQRT(k,i,j,I_UYZ) * CDZ(k) * CDY(j) / MAPF(i,j,2,I_UY)
       AREAY_XVZ(k,i,j) = GSQRT(k,i,j,I_XVZ) * CDZ(k) * CDX(i) / MAPF(i,j,1,I_XV)
    enddo
    enddo
    enddo

    ! volumes of the cells
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       VOL_XYZ(k,i,j) = GSQRT(k,i,j,I_XYZ) * CDZ(k) * AREAZ_XY(i,j)
    enddo
    enddo
    enddo

    if ( TwoD ) then
       ! the cell at (u,y,z) is that at (x,y,z) in 2-D
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          VOL_UYZ(k,i,j) = VOL_XYZ(k,i,j)
       enddo
       enddo
       enddo
    else
       do j = 1, JA
       do i = 1, IA-1
       do k = 1, KA
          VOL_UYZ(k,i,j) = AREAX_UYZ(k,i,j) * ( FDX(i) / MAPF(i,j,1,I_UY) )
       enddo
       enddo
       do k = 1, KA
          VOL_UYZ(k,IA,j) = UNDEF
       enddo
       enddo
    end if

    do j = 1, JA-1
    do i = 1, IA
    do k = 1, KA
       VOL_XVZ(k,i,j) = AREAY_XVZ(k,i,j) * ( FDY(j) / MAPF(i,j,2,I_XV) )
    enddo
    enddo
    enddo
    do i = 1, IA
    do k = 1, KA
       VOL_XVZ(k,i,JA) = UNDEF
    enddo
    enddo

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA-1
       VOL_XYW(k,i,j) = GSQRT(k,i,j,I_XYW) * FDZ(k) * AREAZ_XY(i,j)
    enddo
    enddo
    enddo
    do j = 1, JA
    do i = 1, IA
       VOL_XYW(KA,i,j) = UNDEF
    enddo
    enddo

    ! reciprocals of the volumes
    call calc_rvol( VOL_XYZ, RVOL_XYZ, UNDEF )
    call calc_rvol( VOL_UYZ, RVOL_UYZ, UNDEF )
    call calc_rvol( VOL_XVZ, RVOL_XVZ, UNDEF )
    call calc_rvol( VOL_XYW, RVOL_XYW, UNDEF )

    ! the held faces of the neighbour process in the halo (the views do not write them, see view_range)
    nbr_held_x = ( .not. TwoD ) .and. ( .not. PRC_PERIODIC_X ) .and. PRC_HAS_E &
           .and. PRC_2Drank(PRC_myrank,1) == PRC_NUM_X - 2 .and. IE + IMAX <= IA
    nbr_held_y = ( .not. PRC_PERIODIC_Y ) .and. PRC_HAS_N &
           .and. PRC_2Drank(PRC_myrank,2) == PRC_NUM_Y - 2 .and. JE + JMAX <= JA

    LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the coefficients of the new variables of the large step'

    allocate( RAREAX_UYZ(KA,IA,JA) )
    allocate( RAREAY_XVZ(KA,IA,JA) )
    allocate( AREAZJ_XY (IA,JA) )
    allocate( RAREAZ_XY (IA,JA) )
    allocate( CAREAX_ZY (KA,JA) )
    allocate( CAREAY_ZX (KA,IA) )
    allocate( CAREAZ_XY (IA,JA) )
    allocate( RCAREAX_ZY(KA,JA) )
    allocate( RCAREAY_ZX(KA,IA) )
    allocate( RCAREAZ_XY(IA,JA) )
    allocate( C13A_UYW  (KA,IA,JA) )
    allocate( C13B_UYW  (KA,IA,JA) )
    allocate( C23A_XVW  (KA,IA,JA) )
    allocate( C23B_XVW  (KA,IA,JA) )
    allocate( DZW_XYW   (KA,IA,JA) )
    allocate( FCT_RD    (max(KA,IA,JA)) )
    allocate( FCT_MAPF  (IA,JA,2) )
    allocate( HALO_FACX (IA) )
    allocate( HALO_FACY (JA) )

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       RAREAX_UYZ(k,i,j) = 1.0_RP / AREAX_UYZ(k,i,j)
       RAREAY_XVZ(k,i,j) = 1.0_RP / AREAY_XVZ(k,i,j)
    enddo
    enddo
    enddo

    do j = 1, JA
    do i = 1, IA
       AREAZJ_XY(i,j) = J33G * AREAZ_XY(i,j)
       RAREAZ_XY(i,j) = 1.0_RP / AREAZJ_XY(i,j)
       CAREAZ_XY (i,j) = CDX(i) * CDY(j)
       RCAREAZ_XY(i,j) = 1.0_RP / CAREAZ_XY(i,j)
    enddo
    enddo
    do j = 1, JA
    do k = 1, KA
       CAREAX_ZY (k,j) = CDZ(k) * CDY(j)
       RCAREAX_ZY(k,j) = 1.0_RP / CAREAX_ZY(k,j)
    enddo
    enddo
    do i = 1, IA
    do k = 1, KA
       CAREAY_ZX (k,i) = CDZ(k) * CDX(i)
       RCAREAY_ZX(k,i) = 1.0_RP / CAREAY_ZX(k,i)
    enddo
    enddo

    ! the arguments of the FCT: s is a power of two not smaller than 1 / min( CDX CDY CDZ ) of the global domain
    vmin(1) = minval( CAREAX_ZY(KS:KE,JS:JE) ) * minval( CDX(IS:IE) )
    call MPI_Allreduce( vmin, vmin_g, 1, COMM_datatype, MPI_MIN, COMM_world, ierr )
    FCT_S = scale( 1.0_RP, exponent( 1.0_RP / vmin_g(1) ) )
    LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the factor of the mass flux for the FCT in the new variables: ', FCT_S
    FCT_RD(:) = FCT_S
    FCT_MAPF(:,:,1) = 1.0_RP / FCT_S
    FCT_MAPF(:,:,2) = 1.0_RP

    ! the ratios of the widths of the halo cells to those of the boundary cells
    do i = 1, IA
       if ( i < IS ) then
          HALO_FACX(i) = CDX(i) / CDX(IS)
       else if ( i > IE ) then
          HALO_FACX(i) = CDX(i) / CDX(IE)
       else
          HALO_FACX(i) = 1.0_RP
       end if
    enddo
    do j = 1, JA
       if ( j < JS ) then
          HALO_FACY(j) = CDY(j) / CDY(JS)
       else if ( j > JE ) then
          HALO_FACY(j) = CDY(j) / CDY(JE)
       else
          HALO_FACY(j) = 1.0_RP
       end if
    enddo

    ! the halos toward the neighbour processes: those of the neighbour (on the host, before the copies to
    ! the device). The coefficients from the 1-D widths of the cells (CAREA*) are not exchanged.
    ! The faces at i = IA (u) and j = JA (v) differ from those of the neighbour where the surface is not flat:
    ! the grid gives their heights from the surface of the cell IA (JA) only, without that of the next cell
    ! (scale_atmos_grid_cartesC_real, FZUY and FZXV), so that GSQRT(I_UYZ) and GSQRT(I_XVZ) differ there.
    ! These are counted separately (nface) and replaced by those of the neighbour; the others (ndiff) are not expected,
    ! except the differences of rounding (nround, the largest relative one rround): the widths of the cells are the
    ! differences of the global coordinates (scale_atmos_grid_cartesC), so in a periodic halo, which is a cell at
    ! another coordinate, they differ by the rounding of the coordinate, of relative size up to about epsilon times
    ! the number of the cells (e.g. DX = 333.33.. m). check_tol, the larger of sqrt(epsilon) (1.5E-8 in double and
    ! 3.5E-4 in single precision) and 16 epsilon max(IAG,JAG), is above it and, in double precision, far below the
    ! differences of the geometry (about 1E-5 at the faces above), so that only these are counted in ndiff
    check_tol = max( sqrt( epsilon(1.0_RP) ), 16.0_RP * epsilon(1.0_RP) * max( IAG, JAG ) )
    ndiff  = 0
    nface  = 0
    nround = 0
    rround = 0.0_RP
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, VOL_XYZ,    'VOL_XYZ',    1, 0 )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, RVOL_XYZ,   'RVOL_XYZ',   2, 0 )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, AREAX_UYZ,  'AREAX_UYZ',  3, XDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, RAREAX_UYZ, 'RAREAX_UYZ', 4, XDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, AREAY_XVZ,  'AREAY_XVZ',  5, YDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, RAREAY_XVZ, 'RAREAY_XVZ', 6, YDIR )
    call exchange_check_2D( ndiff, nround, rround, check_tol, AREAZ_XY,   'AREAZ_XY',   1 )
    call exchange_check_2D( ndiff, nround, rround, check_tol, AREAZJ_XY,  'AREAZJ_XY',  2 )
    call exchange_check_2D( ndiff, nround, rround, check_tol, RAREAZ_XY,  'RAREAZ_XY',  3 )

    ! the coefficients of the short step, from those exchanged above; their halos are exchanged as well
    ! (J13G, J23G and F2H in the halos are computed locally)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA-1
       C13A_UYW(k,i,j) = 0.5_RP * J13G(k,i,j,I_UYW) * F2H_UYZ(k,i,j)              * RAREAX_UYZ(k+1,i,j)
       C13B_UYW(k,i,j) = 0.5_RP * J13G(k,i,j,I_UYW) * ( 1.0_RP - F2H_UYZ(k,i,j) ) * RAREAX_UYZ(k  ,i,j)
       C23A_XVW(k,i,j) = 0.5_RP * J23G(k,i,j,I_XVW) * F2H_XVZ(k,i,j)              * RAREAY_XVZ(k+1,i,j)
       C23B_XVW(k,i,j) = 0.5_RP * J23G(k,i,j,I_XVW) * ( 1.0_RP - F2H_XVZ(k,i,j) ) * RAREAY_XVZ(k  ,i,j)
       DZW_XYW (k,i,j) = VOL_XYW(k,i,j) * RAREAZ_XY(i,j)
    enddo
    C13A_UYW(KA,i,j) = 0.0_RP
    C13B_UYW(KA,i,j) = 0.0_RP
    C23A_XVW(KA,i,j) = 0.0_RP
    C23B_XVW(KA,i,j) = 0.0_RP
    DZW_XYW (KA,i,j) = UNDEF
    enddo
    enddo
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, C13A_UYW, 'C13A_UYW', 7,  XDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, C13B_UYW, 'C13B_UYW', 8,  XDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, C23A_XVW, 'C23A_XVW', 9,  YDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, C23B_XVW, 'C23B_XVW', 10, YDIR )
    call exchange_check_3D( ndiff, nface, nround, rround, check_tol, DZW_XYW,  'DZW_XYW',  11, 0 )
    if ( nface > 0 ) then
       LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the areas of the faces at i = IA or j = JA replaced by those of the neighbour processes: ', &
                                                         nface, ' points'
    end if
    if ( nround > 0 ) then
       LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the coefficients in the halos replaced by those of the neighbour processes, which differ by rounding: ', &
                                                         nround, ' points, the largest relative difference: ', rround
    end if
    if ( ndiff > 0 ) then
#ifdef QUICKDEBUG
       LOG_ERROR("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the coefficients in the halos differ from those of the neighbour processes: ', &
                                                          ndiff, ' points'
       call PRC_abort
#else
       LOG_WARN("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the coefficients in the halos differ from those of the neighbour processes: ', &
                                                         ndiff, ' points; those of the neighbours are used'
#endif
    else
       LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) 'the coefficients in the halos are those of the neighbour processes', &
                                                         ' within the rounding: ', check_tol
    end if

    !$acc enter data copyin(RAREAX_UYZ, RAREAY_XVZ, AREAZJ_XY, RAREAZ_XY)
    !$acc enter data copyin(CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, RCAREAX_ZY, RCAREAY_ZX, RCAREAZ_XY)
    !$acc enter data copyin(C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, DZW_XYW)
    !$acc enter data copyin(FCT_RD, FCT_MAPF, HALO_FACX, HALO_FACY)

    !$acc enter data copyin(MF_CDX, MF_CDY)
    !$acc enter data copyin(AREAX_UYZ, AREAY_XVZ, AREAZ_XY)
    !$acc enter data copyin(VOL_XYZ, VOL_UYZ, VOL_XVZ, VOL_XYW)
    !$acc enter data copyin(RVOL_XYZ, RVOL_UYZ, RVOL_XVZ, RVOL_XYW)

    return
  end subroutine ATMOS_DYN_FVM_metric_massflux_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the arrays are not allocated, so it can be called more than once.
  subroutine ATMOS_DYN_FVM_metric_massflux_finalize
    implicit none
    !---------------------------------------------------------------------------

    if ( .not. allocated(VOL_XYZ) ) return

    !$acc exit data delete(MF_CDX, MF_CDY)
    !$acc exit data delete(AREAX_UYZ, AREAY_XVZ, AREAZ_XY)
    !$acc exit data delete(VOL_XYZ, VOL_UYZ, VOL_XVZ, VOL_XYW)
    !$acc exit data delete(RVOL_XYZ, RVOL_UYZ, RVOL_XVZ, RVOL_XYW)
    deallocate( MF_CDX    )
    deallocate( MF_CDY    )
    deallocate( AREAX_UYZ )
    deallocate( AREAY_XVZ )
    deallocate( AREAZ_XY  )
    deallocate( VOL_XYZ   )
    deallocate( VOL_UYZ   )
    deallocate( VOL_XVZ   )
    deallocate( VOL_XYW   )
    deallocate( RVOL_XYZ  )
    deallocate( RVOL_UYZ  )
    deallocate( RVOL_XVZ  )
    deallocate( RVOL_XYW  )

    !$acc exit data delete(RAREAX_UYZ, RAREAY_XVZ, AREAZJ_XY, RAREAZ_XY)
    !$acc exit data delete(CAREAX_ZY, CAREAY_ZX, CAREAZ_XY, RCAREAX_ZY, RCAREAY_ZX, RCAREAZ_XY)
    !$acc exit data delete(C13A_UYW, C13B_UYW, C23A_XVW, C23B_XVW, DZW_XYW)
    !$acc exit data delete(FCT_RD, FCT_MAPF, HALO_FACX, HALO_FACY)
    deallocate( RAREAX_UYZ )
    deallocate( RAREAY_XVZ )
    deallocate( AREAZJ_XY  )
    deallocate( RAREAZ_XY  )
    deallocate( CAREAX_ZY  )
    deallocate( CAREAY_ZX  )
    deallocate( CAREAZ_XY  )
    deallocate( RCAREAX_ZY )
    deallocate( RCAREAY_ZX )
    deallocate( RCAREAZ_XY )
    deallocate( C13A_UYW   )
    deallocate( C13B_UYW   )
    deallocate( C23A_XVW   )
    deallocate( C23B_XVW   )
    deallocate( DZW_XYW    )
    deallocate( FCT_RD     )
    deallocate( FCT_MAPF   )
    deallocate( HALO_FACX  )
    deallocate( HALO_FACY  )

    return
  end subroutine ATMOS_DYN_FVM_metric_massflux_finalize

  !-----------------------------------------------------------------------------
  !> reciprocal of a volume, UNDEF where the volume is UNDEF
  subroutine calc_rvol( &
       VOL,  &
       RVOL, &
       UNDEF )
    implicit none

    real(RP), intent(in)  :: VOL (KA,IA,JA)
    real(RP), intent(out) :: RVOL(KA,IA,JA)
    real(RP), intent(in)  :: UNDEF

    integer :: k, i, j
    !---------------------------------------------------------------------------

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( VOL(k,i,j) == UNDEF ) then
          RVOL(k,i,j) = UNDEF
       else
          RVOL(k,i,j) = 1.0_RP / VOL(k,i,j)
       end if
    enddo
    enddo
    enddo

    return
  end subroutine calc_rvol

  !-----------------------------------------------------------------------------
  !> exchange the halos of a 3-D coefficient toward the neighbour processes and count the values that differ
  !! from the local ones (on the host; vid: an ID of a non-persistent exchange, none is in progress).
  !! face = XDIR (YDIR): the differences at i = IA (j = JA) are counted in nface if it is a halo (not in 2-D),
  !! the others in nround if their relative difference is at most tol (the largest one in rround), in ndiff otherwise
  subroutine exchange_check_3D( &
       ndiff, nface, &
       nround,       &
       rround,       &
       tol,          &
       var,          &
       name,         &
       vid,          &
       face          )
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    implicit none

    integer,          intent(inout) :: ndiff
    integer,          intent(inout) :: nface
    integer,          intent(inout) :: nround
    real(RP),         intent(inout) :: rround
    real(RP),         intent(in)    :: tol
    real(RP),         intent(inout) :: var(KA,IA,JA)
    character(len=*), intent(in)    :: name
    integer,          intent(in)    :: vid
    integer,          intent(in)    :: face

    real(RP), allocatable :: loc(:,:,:)
    real(RP), allocatable :: rel(:,:,:)
    logical,  allocatable :: other(:,:,:)
    real(RP) :: rdiff
    integer  :: n, nf, nr
    !---------------------------------------------------------------------------

    allocate( loc  (KA,IA,JA) )
    allocate( rel  (KA,IA,JA) )
    allocate( other(KA,IA,JA) )
    loc(:,:,:) = var(:,:,:)

    call COMM_vars8( var(:,:,:), vid )
    call COMM_wait ( var(:,:,:), vid, .false. )

    rel(:,:,:) = abs( var(:,:,:) - loc(:,:,:) ) / max( abs( loc(:,:,:) ), abs( var(:,:,:) ), tiny(1.0_RP) )
    other(:,:,:) = var(:,:,:) /= loc(:,:,:)
    n = count( other(:,:,:) )
    nf = 0
    select case( face )
    case( XDIR )
       if ( IA > IE ) then
          nf = count( other(:,IA,:) )
          other(:,IA,:) = .false.
       end if
    case( YDIR )
       if ( JA > JE ) then
          nf = count( other(:,:,JA) )
          other(:,:,JA) = .false.
       end if
    end select
    nr = count( other(:,:,:) .and. rel(:,:,:) <= tol )
    if ( n > 0 ) then
       rdiff = maxval( rel(:,:,:), mask = var(:,:,:) /= loc(:,:,:) )
       LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) trim(name), ': ', n, &
                ' values in the halos differ from those of the neighbour processes (', nf, &
                ' at the last face, ', nr, ' by rounding), the largest relative difference: ', rdiff
    end if
    if ( nr > 0 ) rround = max( rround, maxval( rel(:,:,:), mask = other(:,:,:) .and. rel(:,:,:) <= tol ) )
    ndiff  = ndiff  + ( n - nf - nr )
    nface  = nface  + nf
    nround = nround + nr

    deallocate( loc   )
    deallocate( rel   )
    deallocate( other )

    return
  end subroutine exchange_check_3D

  !-----------------------------------------------------------------------------
  !> exchange_check_3D for a 2-D coefficient (IA,JA)
  subroutine exchange_check_2D( &
       ndiff,  &
       nround, &
       rround, &
       tol,    &
       var,    &
       name,   &
       vid     )
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    implicit none

    integer,          intent(inout) :: ndiff
    integer,          intent(inout) :: nround
    real(RP),         intent(inout) :: rround
    real(RP),         intent(in)    :: tol
    real(RP),         intent(inout) :: var(IA,JA)
    character(len=*), intent(in)    :: name
    integer,          intent(in)    :: vid

    real(RP), allocatable :: loc(:,:)
    real(RP), allocatable :: rel(:,:)
    real(RP) :: rdiff
    integer  :: n, nr
    !---------------------------------------------------------------------------

    allocate( loc(IA,JA) )
    allocate( rel(IA,JA) )
    loc(:,:) = var(:,:)

    call COMM_vars8( var(:,:), vid )
    call COMM_wait ( var(:,:), vid, .false. )

    rel(:,:) = abs( var(:,:) - loc(:,:) ) / max( abs( loc(:,:) ), abs( var(:,:) ), tiny(1.0_RP) )
    n  = count( var(:,:) /= loc(:,:) )
    nr = count( var(:,:) /= loc(:,:) .and. rel(:,:) <= tol )
    if ( n > 0 ) then
       rdiff = maxval( rel(:,:), mask = var(:,:) /= loc(:,:) )
       LOG_INFO("ATMOS_DYN_FVM_metric_massflux_setup",*) trim(name), ': ', n, &
                ' values in the halos differ from those of the neighbour processes (', nr, &
                ' by rounding), the largest relative difference: ', rdiff
    end if
    if ( nr > 0 ) rround = max( rround, maxval( rel(:,:), mask = var(:,:) /= loc(:,:) .and. rel(:,:) <= tol ) )
    ndiff  = ndiff  + ( n - nr )
    nround = nround + nr

    deallocate( loc )
    deallocate( rel )

    return
  end subroutine exchange_check_2D

  !-----------------------------------------------------------------------------
  !> the ranges of the views in x and y (ATMOS_DYN_FVM_massflux_to_views): the inner cells and the halos toward
  !! the neighbour processes; i = IS in 2-D. iex (jey) is the end for MOMX (MOMY), without the held face IE
  !! (JE) at the eastern (northern) boundary of the domain, and without that of the neighbour process in the
  !! halo toward it (IMAX = IHALO, JMAX = JHALO), which the exchange of the model arrays gave before
  subroutine view_range( &
       iis, iie, iex, jjs, jje, jey,     &
       BND_W, BND_E, BND_S, BND_N, TwoD  )
    implicit none

    integer, intent(out) :: iis, iie, iex
    integer, intent(out) :: jjs, jje, jey
    logical, intent(in)  :: BND_W, BND_E, BND_S, BND_N, TwoD
    !---------------------------------------------------------------------------

    if ( TwoD ) then
       iis = IS
       iie = IE
       iex = IE
    else
       iis = merge( IS, 1,  BND_W )
       iie = merge( IE, IA, BND_E )
       iex = merge( IE-1, IA, BND_E )
       if ( nbr_held_x ) iex = IE + IMAX - 1
    end if
    jjs = merge( JS, 1,  BND_S )
    jje = merge( JE, JA, BND_N )
    jey = merge( JE-1, JA, BND_N )
    if ( nbr_held_y ) jey = JE + JMAX - 1

    return
  end subroutine view_range

  !-----------------------------------------------------------------------------
  !> Forward conversion of the state to the new variables of the large step, on all the points of the arrays
  !! (all the levels, all the halos): D = VOL_XYZ DENS, Z = J33G AREAZ_XY MOMZ, X = AREAX_UYZ MOMX,
  !! Y = AREAY_XVZ MOMY, Theta = VOL_XYZ RHOT
  subroutine ATMOS_DYN_FVM_massflux_to_nv( &
       NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT     )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(out) :: NV_DENS(KA,IA,JA)
    real(RP), intent(out) :: NV_MOMZ(KA,IA,JA)
    real(RP), intent(out) :: NV_MOMX(KA,IA,JA)
    real(RP), intent(out) :: NV_MOMY(KA,IA,JA)
    real(RP), intent(out) :: NV_RHOT(KA,IA,JA)
    real(RP), intent(in)  :: DENS   (KA,IA,JA)
    real(RP), intent(in)  :: MOMZ   (KA,IA,JA)
    real(RP), intent(in)  :: MOMX   (KA,IA,JA)
    real(RP), intent(in)  :: MOMY   (KA,IA,JA)
    real(RP), intent(in)  :: RHOT   (KA,IA,JA)

    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    ! in the model the arrays are on the device; otherwise (e.g., in the unit tests) the kernel must end
    ! before the copies on the device are released at the end of the data region
    on_dev = acc_is_present(NV_DENS)
#endif
    !$acc data copy(NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT) copyin(DENS, MOMZ, MOMX, MOMY, RHOT)
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(KA,IA,JA,NV_DENS,NV_MOMZ,NV_MOMX,NV_MOMY,NV_RHOT,DENS,MOMZ,MOMX,MOMY,RHOT) &
    !$omp shared(VOL_XYZ,AREAZJ_XY,AREAX_UYZ,AREAY_XVZ)
    !$acc kernels async
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       NV_DENS(k,i,j) = VOL_XYZ  (k,i,j) * DENS(k,i,j)
       NV_MOMZ(k,i,j) = AREAZJ_XY(  i,j) * MOMZ(k,i,j)
       NV_MOMX(k,i,j) = AREAX_UYZ(k,i,j) * MOMX(k,i,j)
       NV_MOMY(k,i,j) = AREAY_XVZ(k,i,j) * MOMY(k,i,j)
       NV_RHOT(k,i,j) = VOL_XYZ  (k,i,j) * RHOT(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_to_nv

  !-----------------------------------------------------------------------------
  !> Back-conversion of the new variables to the model arrays (the views): DENS = D / VOL_XYZ,
  !! MOMZ = Z / AREAZJ_XY, MOMX = X / AREAX_UYZ, MOMY = Y / AREAY_XVZ, RHOT = Theta / VOL_XYZ (a division by the
  !! coefficient of the forward conversion, not a multiplication by its reciprocal: see the module header).
  !! Only on the inner cells and in the halos toward the neighbour processes (view_range): k = KS to KE (MOMZ:
  !! KS to KE-1); i from IS at the western boundary of the domain (from 1 otherwise) to IE at the eastern one
  !! (to IA otherwise), MOMX to IE-1 there; j likewise, MOMY to JE-1 at the northern boundary; i = IS in 2-D.
  !! The other points (the halos at the lateral boundaries of the domain, the held faces MOMX(IE) and MOMY(JE)
  !! there, also in the halo of the neighbour process when IMAX = IHALO (JMAX = JHALO), the levels outside) are
  !! not written: they keep their values
  subroutine ATMOS_DYN_FVM_massflux_to_views( &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    &
       NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, &
       BND_W, BND_E, BND_S, BND_N, TwoD             )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: DENS   (KA,IA,JA)
    real(RP), intent(inout) :: MOMZ   (KA,IA,JA)
    real(RP), intent(inout) :: MOMX   (KA,IA,JA)
    real(RP), intent(inout) :: MOMY   (KA,IA,JA)
    real(RP), intent(inout) :: RHOT   (KA,IA,JA)
    real(RP), intent(in)    :: NV_DENS(KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMX(KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMY(KA,IA,JA)
    real(RP), intent(in)    :: NV_RHOT(KA,IA,JA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: iis, iie, iex, jjs, jje, jey
    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

    call view_range( iis, iie, iex, jjs, jje, jey, & ! [OUT]
                     BND_W, BND_E, BND_S, BND_N, TwoD ) ! [IN]

#ifdef _OPENACC
    on_dev = acc_is_present(DENS)
#endif
    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT) copyin(NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT)
    ! the divisions must stay divisions (a multiplication by a reciprocal biases every round trip): Fujitsu -Keval
    ! (in -Kfast) replaces repeated or loop-invariant divisors by reciprocals
!OCL NOEVAL
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(KS,KE,iis,iie,iex,jjs,jje,jey,DENS,MOMZ,MOMX,MOMY,RHOT,NV_DENS,NV_MOMZ,NV_MOMX,NV_MOMY,NV_RHOT) &
    !$omp shared(VOL_XYZ,AREAZJ_XY,AREAX_UYZ,AREAY_XVZ)
    !$acc kernels async
    do j = jjs, jje
    do i = iis, iie
    do k = KS, KE
       DENS(k,i,j) = NV_DENS(k,i,j) / VOL_XYZ(k,i,j)
       RHOT(k,i,j) = NV_RHOT(k,i,j) / VOL_XYZ(k,i,j)
       if ( k <= KE-1 ) MOMZ(k,i,j) = NV_MOMZ(k,i,j) / AREAZJ_XY(  i,j)
       if ( i <= iex  ) MOMX(k,i,j) = NV_MOMX(k,i,j) / AREAX_UYZ(k,i,j)
       if ( j <= jey  ) MOMY(k,i,j) = NV_MOMY(k,i,j) / AREAY_XVZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_to_views

  !-----------------------------------------------------------------------------
  !> The view of DENS only (DENS = D / VOL_XYZ), on the ranges of ATMOS_DYN_FVM_massflux_to_views: the large
  !! step refreshes it at each short step; the other views are written once at its end
  !! (ATMOS_DYN_FVM_massflux_to_views_nodens). The two give the values of ATMOS_DYN_FVM_massflux_to_views bitwise
  subroutine ATMOS_DYN_FVM_massflux_to_view_dens( &
       DENS, NV_DENS,                    &
       BND_W, BND_E, BND_S, BND_N, TwoD  )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: DENS   (KA,IA,JA)
    real(RP), intent(in)    :: NV_DENS(KA,IA,JA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: iis, iie, iex, jjs, jje, jey
    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

    call view_range( iis, iie, iex, jjs, jje, jey, & ! [OUT]
                     BND_W, BND_E, BND_S, BND_N, TwoD ) ! [IN]

#ifdef _OPENACC
    on_dev = acc_is_present(DENS)
#endif
    !$acc data copy(DENS) copyin(NV_DENS)
    ! the divisions must stay divisions (a multiplication by a reciprocal biases every round trip): Fujitsu -Keval
    ! (in -Kfast) replaces repeated or loop-invariant divisors by reciprocals
!OCL NOEVAL
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(KS,KE,iis,iie,jjs,jje,DENS,NV_DENS,VOL_XYZ)
    !$acc kernels async
    do j = jjs, jje
    do i = iis, iie
    do k = KS, KE
       DENS(k,i,j) = NV_DENS(k,i,j) / VOL_XYZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_to_view_dens

  !-----------------------------------------------------------------------------
  !> The views of MOMZ, MOMX, MOMY and RHOT, on the ranges of ATMOS_DYN_FVM_massflux_to_views
  !! (see ATMOS_DYN_FVM_massflux_to_view_dens)
  subroutine ATMOS_DYN_FVM_massflux_to_views_nodens( &
       MOMZ,    MOMX,    MOMY,    RHOT,    &
       NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, &
       BND_W, BND_E, BND_S, BND_N, TwoD    )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: MOMZ   (KA,IA,JA)
    real(RP), intent(inout) :: MOMX   (KA,IA,JA)
    real(RP), intent(inout) :: MOMY   (KA,IA,JA)
    real(RP), intent(inout) :: RHOT   (KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMZ(KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMX(KA,IA,JA)
    real(RP), intent(in)    :: NV_MOMY(KA,IA,JA)
    real(RP), intent(in)    :: NV_RHOT(KA,IA,JA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: iis, iie, iex, jjs, jje, jey
    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

    call view_range( iis, iie, iex, jjs, jje, jey, & ! [OUT]
                     BND_W, BND_E, BND_S, BND_N, TwoD ) ! [IN]

#ifdef _OPENACC
    on_dev = acc_is_present(MOMZ)
#endif
    !$acc data copy(MOMZ, MOMX, MOMY, RHOT) copyin(NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT)
    ! the divisions must stay divisions (a multiplication by a reciprocal biases every round trip): Fujitsu -Keval
    ! (in -Kfast) replaces repeated or loop-invariant divisors by reciprocals
!OCL NOEVAL
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(KS,KE,iis,iie,iex,jjs,jje,jey,MOMZ,MOMX,MOMY,RHOT,NV_MOMZ,NV_MOMX,NV_MOMY,NV_RHOT) &
    !$omp shared(VOL_XYZ,AREAZJ_XY,AREAX_UYZ,AREAY_XVZ)
    !$acc kernels async
    do j = jjs, jje
    do i = iis, iie
    do k = KS, KE
       RHOT(k,i,j) = NV_RHOT(k,i,j) / VOL_XYZ(k,i,j)
       if ( k <= KE-1 ) MOMZ(k,i,j) = NV_MOMZ(k,i,j) / AREAZJ_XY(  i,j)
       if ( i <= iex  ) MOMX(k,i,j) = NV_MOMX(k,i,j) / AREAX_UYZ(k,i,j)
       if ( j <= jey  ) MOMY(k,i,j) = NV_MOMY(k,i,j) / AREAY_XVZ(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_to_views_nodens

  !-----------------------------------------------------------------------------
  !> Conversion of a flux in the present form (e.g. the mass flux mflx of the large step, rho vel GSQRT / mapf
  !! [kg/m2/s]) of the direction dir (ZDIR, XDIR or YDIR) to the flux integrated over the face (e.g. [kg/s]), in
  !! place, on k = kks to kke, i = iis to iie, j = jjs to jje: one multiplication by CAREAZ_XY, CAREAX_ZY or
  !! CAREAY_ZX
  subroutine ATMOS_DYN_FVM_massflux_flux_to_kgs( &
       flx, dir,                     &
       kks, kke, iis, iie, jjs, jje  )
    implicit none

    real(RP), intent(inout) :: flx(KA,IA,JA)
    integer,  intent(in)    :: dir
    integer,  intent(in)    :: kks, kke, iis, iie, jjs, jje
    !---------------------------------------------------------------------------

    call flux_convert( flx, dir, kks, kke, iis, iie, jjs, jje, .true. )

    return
  end subroutine ATMOS_DYN_FVM_massflux_flux_to_kgs

  !-----------------------------------------------------------------------------
  !> The inverse of ATMOS_DYN_FVM_massflux_flux_to_kgs: one multiplication by RCAREAZ_XY, RCAREAX_ZY or RCAREAY_ZX
  subroutine ATMOS_DYN_FVM_massflux_flux_to_present( &
       flx, dir,                     &
       kks, kke, iis, iie, jjs, jje  )
    implicit none

    real(RP), intent(inout) :: flx(KA,IA,JA)
    integer,  intent(in)    :: dir
    integer,  intent(in)    :: kks, kke, iis, iie, jjs, jje
    !---------------------------------------------------------------------------

    call flux_convert( flx, dir, kks, kke, iis, iie, jjs, jje, .false. )

    return
  end subroutine ATMOS_DYN_FVM_massflux_flux_to_present

  !-----------------------------------------------------------------------------
  !> The halos of a mass flux integrated over the faces [kg/s] (mflx of the large step) at the lateral boundaries of
  !! the domain, after ATMOS_DYN_fill_mass_flux_halo and the exchange of the vertical flux with FILL_BND: these copy
  !! the nearest inner value, which is right for the present form (per unit area of the face in the coordinates) but
  !! not for the flux integrated over the face, whose area in the coordinates is that of the halo cell. The copies in
  !! the tangential directions are scaled by the ratios of the widths (HALO_FACX, HALO_FACY): the flux in x at
  !! j < JS and j > JE (BND_S, BND_N; not in 2-D), the flux in y at i < IS and i > IE (BND_W, BND_E), and the vertical
  !! flux at both (the corners get both factors), on k = KS to KE. The copies along the normal of a face (x at
  !! i < IS-1, i > IE; y at j < JS-1, j > JE) keep their area. BND_W and BND_E are false in 2-D.
  !! The identity where the halo cells have the widths of the boundary cells.
  subroutine ATMOS_DYN_FVM_massflux_scale_halo( &
       mflx,                             &
       BND_W, BND_E, BND_S, BND_N, TwoD  )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: mflx(KA,IA,JA,3)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    on_dev = acc_is_present(mflx)
#endif
    !$acc data copy(mflx)

    !--- the flux in x: the copies in y
    if ( .not. TwoD ) then
       if ( BND_S ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(JS,IA,KS,KE,mflx,HALO_FACY)
          !$acc kernels async
          do j = 1, JS-1
          do i = 1, IA
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,i,j,XDIR) * HALO_FACY(j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       if ( BND_N ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(JE,JA,IA,KS,KE,mflx,HALO_FACY)
          !$acc kernels async
          do j = JE+1, JA
          do i = 1, IA
          do k = KS, KE
             mflx(k,i,j,XDIR) = mflx(k,i,j,XDIR) * HALO_FACY(j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    end if

    !--- the flux in y and the vertical flux: the copies in x
    if ( BND_W ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IS,KS,KE,mflx,HALO_FACX)
       !$acc kernels async
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          mflx(k,i,j,YDIR) = mflx(k,i,j,YDIR) * HALO_FACX(i)
          mflx(k,i,j,ZDIR) = mflx(k,i,j,ZDIR) * HALO_FACX(i)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_E ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IE,IA,KS,KE,mflx,HALO_FACX)
       !$acc kernels async
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          mflx(k,i,j,YDIR) = mflx(k,i,j,YDIR) * HALO_FACX(i)
          mflx(k,i,j,ZDIR) = mflx(k,i,j,ZDIR) * HALO_FACX(i)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !--- the vertical flux: the copies in y (the corners after the copies in x, in the same queue)
    if ( BND_S ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JS,IA,KS,KE,mflx,HALO_FACY)
       !$acc kernels async
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          mflx(k,i,j,ZDIR) = mflx(k,i,j,ZDIR) * HALO_FACY(j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JE,JA,IA,KS,KE,mflx,HALO_FACY)
       !$acc kernels async
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          mflx(k,i,j,ZDIR) = mflx(k,i,j,ZDIR) * HALO_FACY(j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_scale_halo

  !-----------------------------------------------------------------------------
  !> Conversion of a flux integrated over the face (e.g. the mass flux mflx of the large step [kg/s]) of the
  !! direction dir (ZDIR, XDIR or YDIR) to the form of the history and the monitor, the flux per unit physical
  !! area of the face [kg/m2/s] (rho w, rho u, rho v: the values the history had before, the present-form flux
  !! times m1 m2 at the z-faces and times m2 / GSQRT, m1 / GSQRT at the x- and y-faces), in place, on k = kks to
  !! kke, i = iis to iie, j = jjs to jje: one division by AREAZ_XY (without J33G), AREAX_UYZ or AREAY_XVZ
  subroutine ATMOS_DYN_FVM_massflux_flux_to_output( &
       flx, dir,                     &
       kks, kke, iis, iie, jjs, jje  )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: flx(KA,IA,JA)
    integer,  intent(in)    :: dir
    integer,  intent(in)    :: kks, kke, iis, iie, jjs, jje

    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    on_dev = acc_is_present(flx)
#endif
    !$acc data copy(flx)
    select case( dir )
    case( ZDIR )
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(kks,kke,iis,iie,jjs,jje,flx,AREAZ_XY)
       !$acc kernels async
       do j = jjs, jje
       do i = iis, iie
       do k = kks, kke
          flx(k,i,j) = flx(k,i,j) / AREAZ_XY(i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    case( XDIR )
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(kks,kke,iis,iie,jjs,jje,flx,AREAX_UYZ)
       !$acc kernels async
       do j = jjs, jje
       do i = iis, iie
       do k = kks, kke
          flx(k,i,j) = flx(k,i,j) / AREAX_UYZ(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    case( YDIR )
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(kks,kke,iis,iie,jjs,jje,flx,AREAY_XVZ)
       !$acc kernels async
       do j = jjs, jje
       do i = iis, iie
       do k = kks, kke
          flx(k,i,j) = flx(k,i,j) / AREAY_XVZ(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    end select
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_massflux_flux_to_output

  !-----------------------------------------------------------------------------
  subroutine flux_convert( &
       flx, dir,                     &
       kks, kke, iis, iie, jjs, jje, &
       to_kgs                        )
#ifdef _OPENACC
    use openacc, only: &
       acc_is_present
#endif
    implicit none

    real(RP), intent(inout) :: flx(KA,IA,JA)
    integer,  intent(in)    :: dir
    integer,  intent(in)    :: kks, kke, iis, iie, jjs, jje
    logical,  intent(in)    :: to_kgs

    integer :: k, i, j
#ifdef _OPENACC
    logical :: on_dev
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    on_dev = acc_is_present(flx)
#endif
    !$acc data copy(flx)
    select case( dir )
    case( ZDIR )
       if ( to_kgs ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,CAREAZ_XY)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * CAREAZ_XY(i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,RCAREAZ_XY)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * RCAREAZ_XY(i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    case( XDIR )
       if ( to_kgs ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,CAREAX_ZY)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * CAREAX_ZY(k,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,RCAREAX_ZY)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * RCAREAX_ZY(k,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    case( YDIR )
       if ( to_kgs ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,CAREAY_ZX)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * CAREAY_ZX(k,i)
          enddo
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(kks,kke,iis,iie,jjs,jje,flx,RCAREAY_ZX)
          !$acc kernels async
          do j = jjs, jje
          do i = iis, iie
          do k = kks, kke
             flx(k,i,j) = flx(k,i,j) * RCAREAY_ZX(k,i)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    end select
#ifdef _OPENACC
    if ( .not. on_dev ) then
       !$acc wait
    end if
#endif
    !$acc end data

    return
  end subroutine flux_convert

end module scale_atmos_dyn_fvm_metric_massflux
