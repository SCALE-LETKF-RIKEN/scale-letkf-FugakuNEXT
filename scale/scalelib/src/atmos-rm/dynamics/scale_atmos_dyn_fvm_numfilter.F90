!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics common
!!
!! @par Description
!!          numerical filter with FVM for Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_numfilter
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
     RMAPF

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
  public :: ATMOS_DYN_fvm_numfilter_set_vid
  public :: ATMOS_DYN_fvm_numfilter_setup
  public :: ATMOS_DYN_fvm_numfilter_finalize
  public :: ATMOS_DYN_fvm_numfilter_flux
  public :: ATMOS_DYN_fvm_numfilter_flux_q
  public :: ATMOS_DYN_fvm_apply_numfilter
  public :: ATMOS_DYN_fvm_numfilter_eigmax_z
  public :: ATMOS_DYN_fvm_numfilter_stab_ratio

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !

  private :: calc_diff1
  private :: calc_diff3
  private :: calc_diff4
  private :: calc_numdiff
  private :: numfilter_flux_main
  private :: numfilter_setup_coef
  private :: numfilter_eig_op_c
  private :: numfilter_eig_op_w

  private :: fvm_FluxDiv_xyz_flux
  private :: fvm_FluxDiv_xyz_div
  private :: fvm_FluxDiv_xyz_bnd
  private :: fvm_FluxDiv_xyz_pott
  private :: fvm_add_FluxDiv_xyw
  private :: fvm_add_FluxDiv_uyz
  private :: fvm_add_FluxDiv_xvz

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  !-----------------------------------------------------------------------------
  real(RP), allocatable :: CNZ1(:,:)
  real(RP), allocatable :: CNX1(:,:)
  real(RP), allocatable :: CNY1(:,:)
  real(RP), allocatable :: CNZ3(:,:,:)
  real(RP), allocatable :: CNX3(:,:,:)
  real(RP), allocatable :: CNY3(:,:,:)
  real(RP), allocatable :: CNZ4(:,:,:)
  real(RP), allocatable :: CNX4(:,:,:)
  real(RP), allocatable :: CNY4(:,:,:)

  ! The reference lengths of the directions z, x, y: powers of two between the smallest and the largest spacing
  ! of the direction in the whole domain (1 for x in 2-D). The coefficients CN* are built from the spacings
  ! divided by them and the coefficients of the fluxes (nd_coef_*) are multiplied back, so that the powers of the
  ! spacings (Delta x^(2 ND_LAPLACIAN_NUM)) and the work arrays of calc_numdiff (the derivatives of order
  ! 2 ND_LAPLACIAN_NUM - 1) stay within the range of real(RP) for any spacing (single precision: they overflowed
  ! or underflowed with large spacings and high orders). The scaling by powers of two does not change the result
  real(RP) :: d0z = 1.0_RP
  real(RP) :: d0x = 1.0_RP
  real(RP) :: d0y = 1.0_RP

  integer :: I_COMM_DENS_Z
  integer :: I_COMM_DENS_X
  integer :: I_COMM_DENS_Y
  integer :: I_COMM_MOMZ_Z
  integer :: I_COMM_MOMZ_X
  integer :: I_COMM_MOMZ_Y
  integer :: I_COMM_MOMX_Z
  integer :: I_COMM_MOMX_X
  integer :: I_COMM_MOMX_Y
  integer :: I_COMM_MOMY_Z
  integer :: I_COMM_MOMY_X
  integer :: I_COMM_MOMY_Y
  integer :: I_COMM_RHOT_Z
  integer :: I_COMM_RHOT_X
  integer :: I_COMM_RHOT_Y
  integer :: I_COMM_QTRC_Z
  integer :: I_COMM_QTRC_X
  integer :: I_COMM_QTRC_Y

  ! IDs of the exchanges, derived from the first IDs vid and vid_q set by the caller with
  ! ATMOS_DYN_fvm_numfilter_set_vid before ATMOS_DYN_fvm_numfilter_setup (which registers the
  ! persistent exchanges). The caller must choose them so that no other exchange with these IDs is
  ! in progress at the calls:
  ! - ATMOS_DYN_fvm_numfilter_flux: vid to vid+17; dens_diff and pott_diff vid and vid+1, then
  !   num_diff (persistent, I_COMM_DENS_Z to I_COMM_RHOT_Y) vid to vid+14, which are in progress
  !   while calc_numdiff uses vid+15 to vid+17
  ! - ATMOS_DYN_fvm_apply_numfilter: vid to vid+2; dens_diff and pott_diff vid and vid+1, then
  !   calc_numdiff vid to vid+2, while the fluxes of a local array are in progress with the
  !   unbound IDs of the group DYN_numfilter_apply (I_COMM_APPLY, declared in the setup if the
  !   argument apply of ATMOS_DYN_fvm_numfilter_set_vid is true). Exchanged alone, the members
  !   take the packing buffers from COMM_vsize_max down (two-sided: the first ones not in use;
  !   one-sided: COMM_vsize_max - slot + 1). calc_numdiff of a variable is waited before the
  !   fluxes of that variable are posted, so at most 12 members (8 in 2-D) are in progress with
  !   it: COMM_vsize_max >= vid + 14 suffices, which the check of the persistent IDs at the
  !   setup (vid + 14 <= COMM_vsize_max) already requires
  ! - ATMOS_DYN_fvm_numfilter_flux_q: vid_q to vid_q+2 (NVID_Q); qv_diff vid_q, calc_numdiff, then
  !   num_diff_q (persistent, I_COMM_QTRC_Z to I_COMM_QTRC_Y)
  ! The IDs are checked to be in range (1 to COMM_vsize_max) where they are used: those of the
  ! persistent exchanges at the setup, and those of calc_numdiff (used only with a high-order filter,
  ! ND_LAPLACIAN_NUM >= 3) when it exchanges.
  integer, parameter :: NVID_P = 15 !< persistent num_diff, from vid
  integer, parameter :: NVID_Q =  3 !< from vid_q
  logical :: vid_set = .false. !< the IDs are set (ATMOS_DYN_fvm_numfilter_set_vid)
  logical :: apply_set = .false. !< ATMOS_DYN_fvm_apply_numfilter is used (argument apply of ATMOS_DYN_fvm_numfilter_set_vid)
  logical :: apply_ready = .false. !< the group of the exchanges of ATMOS_DYN_fvm_apply_numfilter is declared (setup)
  integer :: I_COMM_APPLY(3,5) = 0 !< unbound IDs of the exchanges of the fluxes in ATMOS_DYN_fvm_apply_numfilter (direction, variable); 0 for x in 2-D
  integer :: I_COMM_DENS_DIFF  !< dens_diff
  integer :: I_COMM_POTT_DIFF  !< pott_diff
  integer :: I_COMM_NUMDIFF    !< the first ID of calc_numdiff in ATMOS_DYN_fvm_numfilter_flux
  integer :: I_COMM_QV_DIFF    !< qv_diff
  integer :: I_COMM_NUMDIFF_Q  !< the first ID of calc_numdiff in ATMOS_DYN_fvm_numfilter_flux_q

contains
  !-----------------------------------------------------------------------------
  !> Set the first IDs of the exchanges (before ATMOS_DYN_fvm_numfilter_setup; see the module variables)
  !! apply: ATMOS_DYN_fvm_apply_numfilter is used; the setup declares the group of its exchanges
  subroutine ATMOS_DYN_fvm_numfilter_set_vid( vid, vid_q, apply )
    implicit none
    integer, intent(in) :: vid
    integer, intent(in) :: vid_q
    logical, intent(in), optional :: apply
    !---------------------------------------------------------------------------


    I_COMM_DENS_DIFF = vid
    I_COMM_POTT_DIFF = vid + 1
    I_COMM_DENS_Z    = vid + 0
    I_COMM_DENS_X    = vid + 1
    I_COMM_DENS_Y    = vid + 2
    I_COMM_MOMZ_Z    = vid + 3
    I_COMM_MOMZ_X    = vid + 4
    I_COMM_MOMZ_Y    = vid + 5
    I_COMM_MOMX_Z    = vid + 6
    I_COMM_MOMX_X    = vid + 7
    I_COMM_MOMX_Y    = vid + 8
    I_COMM_MOMY_Z    = vid + 9
    I_COMM_MOMY_X    = vid + 10
    I_COMM_MOMY_Y    = vid + 11
    I_COMM_RHOT_Z    = vid + 12
    I_COMM_RHOT_X    = vid + 13
    I_COMM_RHOT_Y    = vid + 14
    I_COMM_NUMDIFF   = vid + 15

    I_COMM_QV_DIFF   = vid_q
    I_COMM_NUMDIFF_Q = vid_q
    I_COMM_QTRC_Z    = vid_q
    I_COMM_QTRC_X    = vid_q + 1
    I_COMM_QTRC_Y    = vid_q + 2

    apply_set = .false.
    if ( present(apply) ) apply_set = apply

    vid_set = .true.

    return
  end subroutine ATMOS_DYN_fvm_numfilter_set_vid

  !-----------------------------------------------------------------------------
  !> Setup
  !! The grid given here must be the grid given to ATMOS_DYN_fvm_numfilter_flux, ATMOS_DYN_fvm_numfilter_flux_q and
  !! ATMOS_DYN_fvm_apply_numfilter (the coefficients of the fluxes are scaled with the reference lengths of this grid).
  !! Collective over COMM_world (the reference lengths are those of the whole domain).
  !! CZ and FZ: the positions of the centres and the faces in z, for the spacings across the levels about which the
  !! vertical filter mirrors its data (issue #4049)
  subroutine ATMOS_DYN_fvm_numfilter_setup( &
       num_diff, num_diff_q,        &
       CDZ, CDX, CDY, FDZ, FDX, FDY, &
       CZ, FZ                       )
    use mpi
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8_init, &
       COMM_vars_group_init, &
       COMM_vars8_unbound_init, &
       COMM_datatype, &
       COMM_world
    implicit none
    real(RP), intent(inout) :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(inout) :: num_diff_q(KA,IA,JA,3)
    real(RP), intent(in)    :: CDZ(KA)
    real(RP), intent(in)    :: CDX(IA)
    real(RP), intent(in)    :: CDY(JA)
    real(RP), intent(in)    :: FDZ(KA-1)
    real(RP), intent(in)    :: FDX(IA-1)
    real(RP), intent(in)    :: FDY(JA-1)
    real(RP), intent(in)    :: CZ(KA)
    real(RP), intent(in)    :: FZ(0:KA)

    integer :: vids(15)
    integer :: iv, m
    real(RP) :: cdz_s(KA), cdx_s(IA), cdy_s(JA)       ! the spacings divided by the reference lengths
    real(RP) :: cb, ct, fb, ft                         ! the spacings across the mirror levels (numfilter_mirror_dz)
    real(RP) :: fdz_s(KA-1), fdx_s(IA-1), fdy_s(JA-1)
    real(RP) :: dmm(4), dmm_g(4)                       ! the smallest and the largest spacings in x and y (the latter negated)
    integer  :: ierr
    !---------------------------------------------------------------------------

    call check_vid_set( "ATMOS_DYN_fvm_numfilter_setup" )
    call check_vid( "ATMOS_DYN_fvm_numfilter_setup", I_COMM_DENS_Z, NVID_P )
    call check_vid( "ATMOS_DYN_fvm_numfilter_setup", I_COMM_QTRC_Z, NVID_Q )

    if ( ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) .or. JHALO < 2 .or. KHALO < 2 ) then
       LOG_ERROR("ATMOS_DYN_filter_setup",*) 'number of HALO must be at least 2 for numrical filter'
       call PRC_abort
    end if

    ! allocation
    allocate( CNZ1(KA,2) )
    allocate( CNX1(IA,2) )
    allocate( CNY1(JA,2) )    
    allocate( CNZ3(3,KA,2) )
    allocate( CNX3(3,IA,2) )
    allocate( CNY3(3,JA,2) )
    allocate( CNZ4(5,KA,2) )
    allocate( CNX4(5,IA,2) )
    allocate( CNY4(5,JA,2) )


    ! the IDs (I_COMM_*) are set by ATMOS_DYN_fvm_numfilter_set_vid; they become the persistent IDs here
    call COMM_vars8_init( 'num_diff_DENS_Z', num_diff(:,:,:,I_DENS,ZDIR), I_COMM_DENS_Z )
    call COMM_vars8_init( 'num_diff_DENS_X', num_diff(:,:,:,I_DENS,XDIR), I_COMM_DENS_X )
    call COMM_vars8_init( 'num_diff_DENS_Y', num_diff(:,:,:,I_DENS,YDIR), I_COMM_DENS_Y )
    call COMM_vars8_init( 'num_diff_MOMZ_Z', num_diff(:,:,:,I_MOMZ,ZDIR), I_COMM_MOMZ_Z )
    call COMM_vars8_init( 'num_diff_MOMZ_X', num_diff(:,:,:,I_MOMZ,XDIR), I_COMM_MOMZ_X )
    call COMM_vars8_init( 'num_diff_MOMZ_Y', num_diff(:,:,:,I_MOMZ,YDIR), I_COMM_MOMZ_Y )
    call COMM_vars8_init( 'num_diff_MOMX_Z', num_diff(:,:,:,I_MOMX,ZDIR), I_COMM_MOMX_Z )
    call COMM_vars8_init( 'num_diff_MOMX_X', num_diff(:,:,:,I_MOMX,XDIR), I_COMM_MOMX_X )
    call COMM_vars8_init( 'num_diff_MOMX_Y', num_diff(:,:,:,I_MOMX,YDIR), I_COMM_MOMX_Y )
    call COMM_vars8_init( 'num_diff_MOMY_Z', num_diff(:,:,:,I_MOMY,ZDIR), I_COMM_MOMY_Z )
    call COMM_vars8_init( 'num_diff_MOMY_X', num_diff(:,:,:,I_MOMY,XDIR), I_COMM_MOMY_X )
    call COMM_vars8_init( 'num_diff_MOMY_Y', num_diff(:,:,:,I_MOMY,YDIR), I_COMM_MOMY_Y )
    call COMM_vars8_init( 'num_diff_RHOT_Z', num_diff(:,:,:,I_RHOT,ZDIR), I_COMM_RHOT_Z )
    call COMM_vars8_init( 'num_diff_RHOT_X', num_diff(:,:,:,I_RHOT,XDIR), I_COMM_RHOT_X )
    call COMM_vars8_init( 'num_diff_RHOT_Y', num_diff(:,:,:,I_RHOT,YDIR), I_COMM_RHOT_Y )

    call COMM_vars8_init( 'num_diff_QTRC_Z', num_diff_q(:,:,:,ZDIR), I_COMM_QTRC_Z )
    call COMM_vars8_init( 'num_diff_QTRC_X', num_diff_q(:,:,:,XDIR), I_COMM_QTRC_X )
    call COMM_vars8_init( 'num_diff_QTRC_Y', num_diff_q(:,:,:,YDIR), I_COMM_QTRC_Y )

    ! the fluxes of the five variables are posted before any of them is waited
    ! (ATMOS_DYN_fvm_numfilter_flux): a group (COMM_vars_group_init). calc_numdiff waits for its own
    ! exchanges between the variables, at the same place in all the processes. The three fluxes of
    ! a tracer are another group (ATMOS_DYN_fvm_numfilter_flux_q). The flux in x is not exchanged in 2-D
    if ( PRC_TwoD ) then
       call COMM_vars_group_init( 'DYN_numfilter', &
            [ I_COMM_DENS_Z, I_COMM_DENS_Y, I_COMM_MOMZ_Z, I_COMM_MOMZ_Y, I_COMM_MOMX_Z, I_COMM_MOMX_Y, &
              I_COMM_MOMY_Z, I_COMM_MOMY_Y, I_COMM_RHOT_Z, I_COMM_RHOT_Y ] )
       call COMM_vars_group_init( 'DYN_numfilter_QTRC', [ I_COMM_QTRC_Z, I_COMM_QTRC_Y ] )
    else
       call COMM_vars_group_init( 'DYN_numfilter', &
            [ I_COMM_DENS_Z, I_COMM_DENS_X, I_COMM_DENS_Y, I_COMM_MOMZ_Z, I_COMM_MOMZ_X, I_COMM_MOMZ_Y, &
              I_COMM_MOMX_Z, I_COMM_MOMX_X, I_COMM_MOMX_Y, I_COMM_MOMY_Z, I_COMM_MOMY_X, I_COMM_MOMY_Y, &
              I_COMM_RHOT_Z, I_COMM_RHOT_X, I_COMM_RHOT_Y ] )
       call COMM_vars_group_init( 'DYN_numfilter_QTRC', [ I_COMM_QTRC_Z, I_COMM_QTRC_X, I_COMM_QTRC_Y ] )
    end if

    ! ATMOS_DYN_fvm_apply_numfilter exchanges the fluxes of a local array, which cannot be bound to
    ! persistent requests: a group of unbound IDs (COMM_vars8_unbound_init). The slots must be in
    ! the order of the posts in numfilter_flux_main (DENS, MOMZ, MOMX, MOMY, RHOT, each in z, x, y;
    ! not x in 2-D), on which the packing buffers of the members exchanged alone depend (see the
    ! module variables). The ID in x is 0 (not used) in 2-D
    I_COMM_APPLY(:,:) = 0
    apply_ready = .false.
    if ( apply_set ) then
       if ( PRC_TwoD ) then
          call COMM_vars8_unbound_init( 'DYN_numfilter_apply', 10, vids(1:10) )
          m = 0
          do iv = I_DENS, I_RHOT
             I_COMM_APPLY(ZDIR,iv) = vids(m+1)
             I_COMM_APPLY(YDIR,iv) = vids(m+2)
             m = m + 2
          end do
       else
          call COMM_vars8_unbound_init( 'DYN_numfilter_apply', 15, vids(1:15) )
          m = 0
          do iv = I_DENS, I_RHOT
             I_COMM_APPLY(ZDIR,iv) = vids(m+1)
             I_COMM_APPLY(XDIR,iv) = vids(m+2)
             I_COMM_APPLY(YDIR,iv) = vids(m+3)
             m = m + 3
          end do
       end if
       apply_ready = .true.
    end if

#ifdef DEBUG
    CNX1(:,:)   = UNDEF
    CNY1(:,:)   = UNDEF
    CNZ1(:,:)   = UNDEF
    CNZ3(:,:,:) = UNDEF
    CNX3(:,:,:) = UNDEF
    CNY3(:,:,:) = UNDEF
    CNZ4(:,:,:) = UNDEF
    CNX4(:,:,:) = UNDEF
    CNY4(:,:,:) = UNDEF
#endif

    ! the reference lengths (see the module variables), from all the spacings given (including the halos, which the
    ! coefficients read); x and y over the whole domain, as the work arrays of calc_numdiff are exchanged
    d0z = scale( 1.0_RP, ( exponent( min( minval(CDZ), minval(FDZ) ) ) + exponent( max( maxval(CDZ), maxval(FDZ) ) ) ) / 2 )
    dmm(1) =   min( minval(CDX), minval(FDX) )
    dmm(2) = - max( maxval(CDX), maxval(FDX) )
    dmm(3) =   min( minval(CDY), minval(FDY) )
    dmm(4) = - max( maxval(CDY), maxval(FDY) )
    call MPI_Allreduce( dmm, dmm_g, 4, COMM_datatype, MPI_MIN, COMM_world, ierr )
    if ( PRC_TwoD ) then
       d0x = 1.0_RP
    else
       d0x = scale( 1.0_RP, ( exponent( dmm_g(1) ) + exponent( - dmm_g(2) ) ) / 2 )
    end if
    d0y = scale( 1.0_RP, ( exponent( dmm_g(3) ) + exponent( - dmm_g(4) ) ) / 2 )
    LOG_INFO("ATMOS_DYN_fvm_numfilter_setup",*) 'the reference lengths of the numerical filter (z, x, y) [m]: ', &
                                                d0z, d0x, d0y

    cdz_s(:) = CDZ(:) / d0z
    fdz_s(:) = FDZ(:) / d0z
    cdx_s(:) = CDX(:) / d0x
    fdx_s(:) = FDX(:) / d0x
    cdy_s(:) = CDY(:) / d0y
    fdy_s(:) = FDY(:) / d0y
    ! the spacings across the mirror levels in z (issue #4049), divided exactly by the power of two d0z: on grids whose
    ! centres are the midpoints of their layers, those of cdz_s
    call numfilter_mirror_dz( KA, KS, KE, CDZ, CZ, FZ, cb, ct, fb, ft )

    call numfilter_setup_coef( cdz_s, cdx_s, cdy_s, fdz_s, fdx_s, fdy_s, &
                               cb / d0z, ct / d0z, fb / d0z, ft / d0z )

    !$acc enter data copyin(CNZ1, CNX1, CNY1, CNZ3, CNX3, CNY3, CNZ4, CNX4, CNY4)

    return
  end subroutine ATMOS_DYN_fvm_numfilter_setup

  !-----------------------------------------------------------------------------
  !> The coefficients of the differences (CN*), from the spacings divided by the reference lengths, and the spacings
  !! across the mirror levels in z (numfilter_mirror_dz) divided by the same
  subroutine numfilter_setup_coef( &
       CDZ, CDX, CDY, FDZ, FDX, FDY, &
       cdz_b, cdz_t, fdz_b, fdz_t    )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(in) :: CDZ(KA)
    real(RP), intent(in) :: CDX(IA)
    real(RP), intent(in) :: CDY(JA)
    real(RP), intent(in) :: FDZ(KA-1)
    real(RP), intent(in) :: FDX(IA-1)
    real(RP), intent(in) :: FDY(JA-1)
    real(RP), intent(in) :: cdz_b, cdz_t ! the cells KS and KE of the grid mirrored about the full levels KS and KE
    real(RP), intent(in) :: fdz_b, fdz_t ! the distances across the levels of w KS and KE-1 (MOMZ)

    integer :: k, i, j
    real(RP) :: cdzm(KA), fdzm(KA), c3m(3,KA) ! the spacings of the mirrored grids (CNZ4, CNZ3(:,:,2)) and the third
                                              ! derivatives for CNZ4
    real(RP) :: cdz0(KA)                      ! CDZ with the cells KS and KE of the grid mirrored about the full levels
    !---------------------------------------------------------------------------

    !* z direction **********************************************

    do k = KS-1, KE
      CNZ1(k,1) = 1.0_RP / FDZ(k)
    end do

    ! the operators of the variables at the full levels (KO = 0) are those of the grid mirrored about the full levels
    ! KS and KE (the data at the faces odd about them): its cell KS lies between the face FZ(KS) and its image,
    ! 2 (FZ(KS) - CZ(KS)) thick, and its cell KE between FZ(KE-1) and its image, 2 (CZ(KE) - FZ(KE-1)) thick, from the
    ! positions CZ and FZ (cdz_b, cdz_t; issue #4049: before, CDZ(KS) and CDZ(KE), equal only with the centres at the
    ! midpoints of their layers)
    cdz0(:)  = CDZ(:)
    cdz0(KS) = cdz_b
    cdz0(KE) = cdz_t
    do k = KS+1, KE-1
       CNZ3(1,k,1) = 1.0_RP / ( FDZ(k  ) * cdz0(k  ) * FDZ(k-1) )
       CNZ3(2,k,1) = 1.0_RP / ( FDZ(k  ) * cdz0(k  ) * FDZ(k-1) ) &
                   + 1.0_RP / ( FDZ(k-1) * cdz0(k  ) * FDZ(k-1) ) &
                   + 1.0_RP / ( FDZ(k-1) * cdz0(k-1) * FDZ(k-1) )
    enddo
    do k = KS+2, KE
       CNZ3(3,k,1) = 1.0_RP / ( FDZ(k-1) * cdz0(k  ) * FDZ(k-1) ) &
                   + 1.0_RP / ( FDZ(k-1) * cdz0(k-1) * FDZ(k-1) ) &
                   + 1.0_RP / ( FDZ(k-1) * cdz0(k-1) * FDZ(k-2) )
    enddo
    CNZ3(1,KS  ,1) = 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) )
    CNZ3(2,KS  ,1) = 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS+1) * FDZ(KS  ) )
    CNZ3(3,KS  ,1) = 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS+1) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS+1) * FDZ(KS+1) )
    CNZ3(3,KS+1,1) = 1.0_RP / ( FDZ(KS  ) * cdz0(KS+1) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) ) &
                   + 1.0_RP / ( FDZ(KS  ) * cdz0(KS  ) * FDZ(KS  ) )
    CNZ3(1,KE  ,1) = 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) )
    CNZ3(2,KE  ,1) = 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE-1) * FDZ(KE-1) )
    CNZ3(1,KE+1,1) = 1.0_RP / ( FDZ(KE-2) * cdz0(KE-1) * FDZ(KE-1) )
    CNZ3(2,KE+1,1) = 1.0_RP / ( FDZ(KE-2) * cdz0(KE-1) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE-1) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) )
    CNZ3(3,KE+1,1) = 1.0_RP / ( FDZ(KE-1) * cdz0(KE+1) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) ) &
                   + 1.0_RP / ( FDZ(KE-1) * cdz0(KE  ) * FDZ(KE-1) )

    ! calc_diff4 for the variables at the full levels (KO = 0) applies CNZ4(:,:,1) to the output of calc_diff1 or
    ! calc_diff3, which is at the faces k+1/2 and odd about the full levels KS and KE: the fourth derivative at the
    ! faces of data at the faces, with the spacings of the grid mirrored about these levels (issue #4019; before,
    ! CNZ4(:,:,1) was the fourth derivative at the full levels of data at the full levels, the operator of the wrong
    ! grid). c3m is the third derivative at the full level k of data at the faces
    ! (cdz0: the cells KS and KE of the mirrored grid, as in CNZ3(:,:,1) above)
    do k = KS, KE
       cdzm(k) = cdz0(k)
    end do
    do k = KS, KE-1
       fdzm(k) = FDZ(k)
    end do
    cdzm(KS-1) = cdz0(KS+1)
    cdzm(KE+1) = cdz0(KE-1)
    fdzm(KS-1) = FDZ(KS)
    fdzm(KE  ) = FDZ(KE-1)
    c3m(1,KS-1) = 1.0_RP / ( cdzm(KS) * fdzm(KS-1) * cdzm(KS-1) )
    do k = KS, KE
       c3m(1,k) = 1.0_RP / ( cdzm(k+1) * fdzm(k  ) * cdzm(k  ) )
       c3m(2,k) = 1.0_RP / ( cdzm(k+1) * fdzm(k  ) * cdzm(k  ) ) &
                + 1.0_RP / ( cdzm(k  ) * fdzm(k  ) * cdzm(k  ) ) &
                + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k  ) )
       c3m(3,k) = 1.0_RP / ( cdzm(k  ) * fdzm(k  ) * cdzm(k  ) ) &
                + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k  ) ) &
                + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k-1) )
    end do
    do k = KS, KE-1
       CNZ4(1,k,1) = ( c3m(1,k+1)              ) / fdzm(k)
       CNZ4(2,k,1) = ( c3m(2,k+1) + c3m(1,k  ) ) / fdzm(k)
       CNZ4(3,k,1) = ( c3m(3,k+1) + c3m(2,k  ) ) / fdzm(k)
       CNZ4(4,k,1) = ( c3m(1,k  ) + c3m(3,k  ) ) / fdzm(k)
       CNZ4(5,k,1) = ( c3m(1,k-1)              ) / fdzm(k)
    end do

    !-

    do k = KS, KE
      CNZ1(k,2) = 1.0_RP / CDZ(k)
    end do

    ! calc_diff4 for MOMZ (KO = 1) applies CNZ4(:,:,2) to the output of calc_diff1 or calc_diff3, which is
    ! at the full levels and odd about the levels of w KS and KE-1: the fourth derivative at the full levels,
    ! with the spacings of the grid mirrored about these levels (issue #3971; before, CNZ4(:,:,2) was that of
    ! data at the levels of w, with which the orders 3, 4 and 6 of the filter grew on stretched grids). The
    ! distances across the levels of w KS and KE-1 are twice those of the full levels KS+1 and KE-1 from them, from
    ! the positions CZ and FZ (fdz_b, fdz_t; issue #4049: before, CDZ(KS+1) and CDZ(KE-1), equal only with the
    ! centres at the midpoints of their layers). CNZ3(:,:,2) uses the same mirrored grid (issue #4056)
    if ( KE - KS >= 2 ) then
       do k = KS+1, KE-1
          cdzm(k) = CDZ(k)
       end do
       do k = KS+1, KE-2
          fdzm(k) = FDZ(k)
       end do
       fdzm(KS  ) = fdz_b
       fdzm(KE-1) = fdz_t
       ! in this order, so that the mirror copies values already set (KMAX = 3)
       cdzm(KS  ) = cdzm(KS+1)
       cdzm(KE  ) = cdzm(KE-1)
       cdzm(KS-1) = cdzm(KS+2)
       fdzm(KS-1) = fdzm(KS+1)
       fdzm(KE  ) = fdzm(KE-2)
       fdzm(KS-2) = fdzm(KS+2)
       ! CNZ3(:,:,2) (calc_diff3 for MOMZ, KO = 1): the third derivative at the full levels KS+1 to KE-1 of w
       ! mirrored about the levels of w KS and KE-1, on the grid mirrored about them, as CNZ4(:,:,2) (issue #4056;
       ! before, the spacings of the real grid CDZ(KS), FDZ(KS), CDZ(KE), FDZ(KE-1) in the rows KS+1 and KE-1).
       ! Only CNZ3(1,KS:KE-1,2) and CNZ3(2:3,KS+1:KE-1,2) are read
       do k = KS, KE-1
          CNZ3(1,k,2) = 1.0_RP / ( cdzm(k+1) * fdzm(k  ) * cdzm(k  ) )
       end do
       do k = KS+1, KE-1
          CNZ3(2,k,2) = 1.0_RP / ( cdzm(k+1) * fdzm(k  ) * cdzm(k  ) ) &
                      + 1.0_RP / ( cdzm(k  ) * fdzm(k  ) * cdzm(k  ) ) &
                      + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k  ) )
          CNZ3(3,k,2) = 1.0_RP / ( cdzm(k  ) * fdzm(k  ) * cdzm(k  ) ) &
                      + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k  ) ) &
                      + 1.0_RP / ( cdzm(k  ) * fdzm(k-1) * cdzm(k-1) )
       end do
       c3m(1,KS-1) = 1.0_RP / ( fdzm(KS-1) * cdzm(KS-1) * fdzm(KS-2) )
       do k = KS, KE
          c3m(1,k) = 1.0_RP / ( fdzm(k  ) * cdzm(k  ) * fdzm(k-1) )
          c3m(2,k) = 1.0_RP / ( fdzm(k  ) * cdzm(k  ) * fdzm(k-1) ) &
                   + 1.0_RP / ( fdzm(k-1) * cdzm(k  ) * fdzm(k-1) ) &
                   + 1.0_RP / ( fdzm(k-1) * cdzm(k-1) * fdzm(k-1) )
          c3m(3,k) = 1.0_RP / ( fdzm(k-1) * cdzm(k  ) * fdzm(k-1) ) &
                   + 1.0_RP / ( fdzm(k-1) * cdzm(k-1) * fdzm(k-1) ) &
                   + 1.0_RP / ( fdzm(k-1) * cdzm(k-1) * fdzm(k-2) )
       end do
       do k = KS, KE-1
          CNZ4(1,k,2) = ( c3m(1,k+1)              ) / cdzm(k)
          CNZ4(2,k,2) = ( c3m(2,k+1) + c3m(1,k  ) ) / cdzm(k)
          CNZ4(3,k,2) = ( c3m(3,k+1) + c3m(2,k  ) ) / cdzm(k)
          CNZ4(4,k,2) = ( c3m(1,k  ) + c3m(3,k  ) ) / cdzm(k)
          CNZ4(5,k,2) = ( c3m(1,k-1)              ) / cdzm(k)
       end do
    else
       ! KMAX = 2: no inner level of MOMZ (calc_diff3 and calc_diff4 set zero; CNZ3(:,:,2) is not read)
       CNZ4(:,KS,2) = 0.0_RP
    end if

    !* x direction *************************************************
    if ( .not. PRC_TwoD ) then

       do i = IS-1, IE
          CNX1(i,1) = 1.0_RP / FDX(i)
       end do

       CNX3(1,IS-1,1) = 1.0_RP / ( FDX(IS-1) * CDX(IS-1) * FDX(IS-2) )
       do i = IS, IE+1
          CNX3(1,i,1) = 1.0_RP / ( FDX(i  ) * CDX(i  ) * FDX(i-1) )
          CNX3(2,i,1) = 1.0_RP / ( FDX(i  ) * CDX(i  ) * FDX(i-1) ) &
                      + 1.0_RP / ( FDX(i-1) * CDX(i  ) * FDX(i-1) ) &
                      + 1.0_RP / ( FDX(i-1) * CDX(i-1) * FDX(i-1) )
          CNX3(3,i,1) = 1.0_RP / ( FDX(i-1) * CDX(i  ) * FDX(i-1) ) &
                      + 1.0_RP / ( FDX(i-1) * CDX(i-1) * FDX(i-1) ) &
                      + 1.0_RP / ( FDX(i-1) * CDX(i-1) * FDX(i-2) )
       enddo

       ! CNX4(:,:,1+IO) is the operator for the variables with the offset IO, as CNX1 and CNX3; calc_diff4 applies
       ! it to the output of calc_diff1 or calc_diff3, which has the other offset: CNX4(:,:,2) (MOMX, IO = 1) is the
       ! fourth derivative at the centres of data at the centres (issue #4019; before, CNX4(:,:,1) and CNX4(:,:,2)
       ! were swapped, the operators of the wrong grid)
       do i = IS, IE
          CNX4(1,i,2) = ( CNX3(1,i+1,1)               ) / CDX(i)
          CNX4(2,i,2) = ( CNX3(2,i+1,1) + CNX3(1,i,1) ) / CDX(i)
          CNX4(3,i,2) = ( CNX3(3,i+1,1) + CNX3(2,i,1) ) / CDX(i)
          CNX4(4,i,2) = ( CNX3(1,i  ,1) + CNX3(3,i,1) ) / CDX(i)
          CNX4(5,i,2) = ( CNX3(1,i-1,1)               ) / CDX(i)
       enddo

       !-

       do i = IS, IE
          CNX1(i,2) = 1.0_RP / CDX(i)
       end do

       do i = IS-1, IE+1
          CNX3(1,i,2) = 1.0_RP / ( CDX(i+1) * FDX(i  ) * CDX(i  ) )
          CNX3(2,i,2) = 1.0_RP / ( CDX(i+1) * FDX(i  ) * CDX(i  ) ) &
                      + 1.0_RP / ( CDX(i  ) * FDX(i  ) * CDX(i  ) ) &
                      + 1.0_RP / ( CDX(i  ) * FDX(i-1) * CDX(i  ) )
          CNX3(3,i,2) = 1.0_RP / ( CDX(i  ) * FDX(i  ) * CDX(i  ) ) &
                      + 1.0_RP / ( CDX(i  ) * FDX(i-1) * CDX(i  ) ) &
                      + 1.0_RP / ( CDX(i  ) * FDX(i-1) * CDX(i-1) )
       enddo

       ! CNX4(:,:,1) (the variables at the centres, IO = 0): the fourth derivative at the faces of data at the faces
       do i = IS, IE
          CNX4(1,i,1) = ( CNX3(1,i+1,2)               ) / FDX(i)
          CNX4(2,i,1) = ( CNX3(2,i+1,2) + CNX3(1,i,2) ) / FDX(i)
          CNX4(3,i,1) = ( CNX3(3,i+1,2) + CNX3(2,i,2) ) / FDX(i)
          CNX4(4,i,1) = ( CNX3(1,i  ,2) + CNX3(3,i,2) ) / FDX(i)
          CNX4(5,i,1) = ( CNX3(1,i-1,2)               ) / FDX(i)
       enddo
    end if

    !* y direction ************************************************    

    do j = JS-1, JE
      CNY1(j,1) = 1.0_RP / FDY(j)
    end do

    CNY3(1,JS-1,1) = 1.0_RP / ( FDY(JS-1) * CDY(JS-1) * FDY(JS-2) )
    do j = JS, JE+1
       CNY3(1,j,1) = 1.0_RP / ( FDY(j  ) * CDY(j  ) * FDY(j-1) )
       CNY3(2,j,1) = 1.0_RP / ( FDY(j  ) * CDY(j  ) * FDY(j-1) ) &
                   + 1.0_RP / ( FDY(j-1) * CDY(j  ) * FDY(j-1) ) &
                   + 1.0_RP / ( FDY(j-1) * CDY(j-1) * FDY(j-1) )
       CNY3(3,j,1) = 1.0_RP / ( FDY(j-1) * CDY(j  ) * FDY(j-1) ) &
                   + 1.0_RP / ( FDY(j-1) * CDY(j-1) * FDY(j-1) ) &
                   + 1.0_RP / ( FDY(j-1) * CDY(j-1) * FDY(j-2) )
    enddo

    ! CNY4(:,:,2) (MOMY, JO = 1): the fourth derivative at the centres of data at the centres (see CNX4)
    do j = JS, JE
       CNY4(1,j,2) = ( CNY3(1,j+1,1)               ) / CDY(j)
       CNY4(2,j,2) = ( CNY3(2,j+1,1) + CNY3(1,j,1) ) / CDY(j)
       CNY4(3,j,2) = ( CNY3(3,j+1,1) + CNY3(2,j,1) ) / CDY(j)
       CNY4(4,j,2) = ( CNY3(1,j  ,1) + CNY3(3,j,1) ) / CDY(j)
       CNY4(5,j,2) = ( CNY3(1,j-1,1)               ) / CDY(j)
    enddo

    !-

    do j = JS, JE
      CNY1(j,2) = 1.0_RP / CDY(j)
    end do

    do j = JS-1, JE+1
       CNY3(1,j,2) = 1.0_RP / ( CDY(j+1) * FDY(j  ) * CDY(j  ) )
       CNY3(2,j,2) = 1.0_RP / ( CDY(j+1) * FDY(j  ) * CDY(j  ) ) &
                   + 1.0_RP / ( CDY(j  ) * FDY(j  ) * CDY(j  ) ) &
                   + 1.0_RP / ( CDY(j  ) * FDY(j-1) * CDY(j  ) )
       CNY3(3,j,2) = 1.0_RP / ( CDY(j  ) * FDY(j  ) * CDY(j  ) ) &
                   + 1.0_RP / ( CDY(j  ) * FDY(j-1) * CDY(j  ) ) &
                   + 1.0_RP / ( CDY(j  ) * FDY(j-1) * CDY(j-1) )
    enddo

    ! CNY4(:,:,1) (the variables at the centres, JO = 0): the fourth derivative at the faces of data at the faces
    do j = JS, JE
       CNY4(1,j,1) = ( CNY3(1,j+1,2)               ) / FDY(j)
       CNY4(2,j,1) = ( CNY3(2,j+1,2) + CNY3(1,j,2) ) / FDY(j)
       CNY4(3,j,1) = ( CNY3(3,j+1,2) + CNY3(2,j,2) ) / FDY(j)
       CNY4(4,j,1) = ( CNY3(1,j  ,2) + CNY3(3,j,2) ) / FDY(j)
       CNY4(5,j,1) = ( CNY3(1,j-1,2)               ) / FDY(j)
    enddo

    return
  end subroutine numfilter_setup_coef

  !-----------------------------------------------------------------------------
  !> The spacings across the levels about which the vertical filter mirrors its data (issue #4049): twice the distance
  !! of the nearest datum from the mirror level, from the positions CZ and FZ, written as CDZ plus twice the offset of
  !! the centre from the midpoint of its layer, so that they are exactly CDZ on grids whose centres are the midpoints
  !! (ATMOS_GRID_CARTESC_generate)
  subroutine numfilter_mirror_dz( &
       KA, KS, KE,   &
       CDZ, CZ, FZ,  &
       cdz_b, cdz_t, &
       fdz_b, fdz_t  )
    implicit none
    integer,  intent(in)  :: KA, KS, KE
    real(RP), intent(in)  :: CDZ(KA)
    real(RP), intent(in)  :: CZ(KA)
    real(RP), intent(in)  :: FZ(0:KA)
    real(RP), intent(out) :: cdz_b, cdz_t ! the cells KS and KE of the grid mirrored about the full levels KS and KE
    real(RP), intent(out) :: fdz_b, fdz_t ! the distances across the levels of w KS and KE-1 (MOMZ; KMAX >= 3, else 0)
    !---------------------------------------------------------------------------

    cdz_b = CDZ(KS) - 2.0_RP * ( CZ(KS) - 0.5_RP * ( FZ(KS) + FZ(KS-1) ) ) ! 2 (FZ(KS) - CZ(KS))
    cdz_t = CDZ(KE) + 2.0_RP * ( CZ(KE) - 0.5_RP * ( FZ(KE) + FZ(KE-1) ) ) ! 2 (CZ(KE) - FZ(KE-1))
    if ( KE - KS >= 2 ) then
       fdz_b = CDZ(KS+1) + 2.0_RP * ( CZ(KS+1) - 0.5_RP * ( FZ(KS+1) + FZ(KS  ) ) ) ! 2 (CZ(KS+1) - FZ(KS))
       fdz_t = CDZ(KE-1) - 2.0_RP * ( CZ(KE-1) - 0.5_RP * ( FZ(KE-1) + FZ(KE-2) ) ) ! 2 (FZ(KE-1) - CZ(KE-1))
    else
       fdz_b = 0.0_RP
       fdz_t = 0.0_RP
    end if

    return
  end subroutine numfilter_mirror_dz

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_fvm_numfilter_finalize

    !$acc exit data delete(CNZ1, CNX1, CNY1, CNZ3, CNX3, CNY3, CNZ4, CNX4, CNY4)
    deallocate( CNZ1 )
    deallocate( CNX1 )
    deallocate( CNY1 )
    deallocate( CNZ3 )
    deallocate( CNX3 )
    deallocate( CNY3 )
    deallocate( CNZ4 )
    deallocate( CNX4 )
    deallocate( CNY4 )

    vid_set = .false. ! ATMOS_DYN_fvm_numfilter_set_vid again before a new setup (bulk jobs)
    apply_set = .false.
    apply_ready = .false.

    return
  end subroutine ATMOS_DYN_fvm_numfilter_finalize
  !-----------------------------------------------------------------------------
  !> Calculate fluxes with numerical filter for prognostic variables of dynamical core
  !
  ! The num_diff (for example, in the x direction and for the variable, RHOT) 
  ! is calculated in the following manner: 
  !   num_diff = - (-1)^(n+1) * (ND_COEF * (Delta x)^2n / (2^2n Delta t))
  !              * DENS * (d^2n-1 THETA / dx^2n-1)
  ! where n is ND_LAPLACIAN_NUM and Delta x is the spacing at the position of the flux: FDX, the distance of the
  ! centres, at the faces (the fluxes of DENS, RHOT, the tracers, and the momenta across their direction), CDX, the
  ! width of the cell, at the centres (the momenta in their own direction: MOMX in x, MOMY in y, MOMZ in z; issues
  ! #3971 and #4019). The derivative is the nested differences on the grid of the data (in z mirrored about the first
  ! and last levels of the variable).
  ! Note that we mulitply a minus sign in the above expression since num_diff fluxes calculated here are 
  ! directly added to advective fluxes.
  !
  ! Stability (issue #4018): on uniform grids the step of the filter is damping for ND_COEF < 1 in 1-D and 1/3 in
  ! 3-D. Where the spacing changes within the stencil, the largest eigenvalue of the step per unit ND_COEF is larger
  ! than 1, increasingly with the order (about ((1 + r) / 2)^(2n - 1) at a jump of the spacing by the ratio r), and
  ! the limit of ND_COEF lower: ATMOS_DYN_fvm_numfilter_eigmax_z gives the eigenvalue of the vertical filter, and
  ! ATMOS_DYN_fvm_numfilter_stab_ratio the measure of the stability (damping below 1).
  ! Without the reference state (ND_USE_RS = .false.), the filter of DENS, POTT and QV acts on the deviation from the
  ! smoothed field, X - S(X), and its eigenvalues are those of the filter times those of 1 - S: the limits include
  ! the factor 24/19 (16/13 in 2-D) for these variables, the response of 1 - S to the two-grid mode, where the
  ! product is largest (1 - S alone reaches 26/19, 17/13 in 2-D, at a three-grid horizontal wave; issue #4048).
  !
  ! The fluxes are exchanged with the persistent requests of num_diff (registered in
  ! ATMOS_DYN_fvm_numfilter_setup), so num_diff must be the array given to the setup.
  !
  ! With NV_DENS (the new variables of the large step, issue #3869 stage 5), DENS is the view of D (NV_DENS) and
  ! MOMZ, MOMX, MOMY, RHOT are the new variables Z, X, Y, Theta: the potential temperature is Theta / D, the vertical
  ! velocity the view of Z divided by the mean of DENS
  ! (as without NV_DENS), and the horizontal velocities are those of the short step of FVM-HEVI,
  ! the mass-weighted X FDX / m1(I_UY) and Y FDY / m2(I_XV) divided by the mean of the two D, which
  ! differ from MOMX and MOMY divided by the mean of DENS where the grid is stretched (x: X / ( D * RVOL ) in 2-D)
  !
  ! With GSQRT (the new variables of the large step), num_diff is written integrated over the faces, as the short
  ! step of FVM-HEVI reads it:
  ! the flux of the present form times DENS: AREAZ_XY GSQRT(I_XYW) (z), AREAX_UYZ (x), AREAY_XVZ (y) [kg/s];
  ! MOMZ: GSQRT(I_XYZ) CDX CDY / m1 m2(I_XY), GSQRT(I_UYW) FDZ CDY, GSQRT(I_XVW) FDZ CDX; MOMX: GSQRT(I_UYW) FDX CDY
  ! / m1 m2(I_UY), GSQRT(I_XYZ) CDZ CDY, GSQRT(I_UVZ) CDZ FDX; MOMY: GSQRT(I_XVW) CDX FDY / m1 m2(I_XV), GSQRT(I_UVZ)
  ! CDZ FDY, GSQRT(I_XYZ) CDZ CDX [kg m/s2] (FDX is CDX in 2-D); RHOT: GSQRT(I_XYW) CAREAZ_XY, GSQRT(I_UYZ) CAREAX_ZY,
  ! GSQRT(I_XVZ) CAREAY_ZX [K kg/s] (the numerical diffusion of RHOT is not divided by the map factors in the present
  ! form), each the product of the flux and the coefficient in this order (as the values of the present form times
  ! the coefficients), and 0 at the levels where the flux is not computed (z: other than KS to KE-1, KS+1 to KE-1
  ! for MOMZ; x, y: other than KS to KE). The halos toward the neighbour processes are exchanged. The halos at the
  ! lateral boundaries of the domain are not filled with the inner values (FILL_BND = .false.): they are written
  ! with the flux of the present form at the nearest inner point times the coefficient of the point, as the
  ! present form filled and multiplied there (0 at i = IA for MOMX in z and y in 3-D and at j = JA for MOMY in z and
  ! x, without FDX and FDY there); the corners of the halo between a lateral boundary and a neighbour process
  ! are not written here: they keep the values of the neighbour received by the exchange (in this form), which
  ! the short step reads (e.g. the mass fluxes at i = IE+1, j = JS-1).
  subroutine ATMOS_DYN_fvm_numfilter_flux( &
       num_diff,                                         &
       DENS, MOMZ, MOMX, MOMY, RHOT,                     &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                     &
       TwoD, DT,                                         &
       REF_dens, REF_pott,                               &
       ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, &
       NV_DENS, GSQRT                                    )
    implicit none

    real(RP), intent(inout) :: num_diff(KA,IA,JA,5,3) ! the x fluxes are left unchanged in 2-D

    real(RP), intent(in)  :: DENS(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA)
    real(RP), intent(in)  :: MOMX(KA,IA,JA)
    real(RP), intent(in)  :: MOMY(KA,IA,JA)
    real(RP), intent(in)  :: RHOT(KA,IA,JA)

    real(RP), intent(in)  :: CDZ(KA)
    real(RP), intent(in)  :: CDX(IA)
    real(RP), intent(in)  :: CDY(JA)
    real(RP), intent(in)  :: FDZ(KA-1)
    real(RP), intent(in)  :: FDX(IA-1)
    real(RP), intent(in)  :: FDY(JA-1)

    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: DT

    real(RP), intent(in)  :: REF_dens(KA,IA,JA)
    real(RP), intent(in)  :: REF_pott(KA,IA,JA)

    real(RP), intent(in)  :: ND_COEF
    integer,  intent(in)  :: ND_LAPLACIAN_NUM
    real(RP), intent(in)  :: ND_SFC_FACT
    logical,  intent(in)  :: ND_USE_RS

    real(RP), intent(in), optional :: NV_DENS(KA,IA,JA) !< D, with the new variables
    real(RP), intent(in), optional :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< num_diff is integrated over the faces with this

    integer :: vid_flux(3,5)
    !---------------------------------------------------------------------------

    vid_flux(ZDIR,I_DENS) = I_COMM_DENS_Z
    vid_flux(XDIR,I_DENS) = I_COMM_DENS_X
    vid_flux(YDIR,I_DENS) = I_COMM_DENS_Y
    vid_flux(ZDIR,I_MOMZ) = I_COMM_MOMZ_Z
    vid_flux(XDIR,I_MOMZ) = I_COMM_MOMZ_X
    vid_flux(YDIR,I_MOMZ) = I_COMM_MOMZ_Y
    vid_flux(ZDIR,I_MOMX) = I_COMM_MOMX_Z
    vid_flux(XDIR,I_MOMX) = I_COMM_MOMX_X
    vid_flux(YDIR,I_MOMX) = I_COMM_MOMX_Y
    vid_flux(ZDIR,I_MOMY) = I_COMM_MOMY_Z
    vid_flux(XDIR,I_MOMY) = I_COMM_MOMY_X
    vid_flux(YDIR,I_MOMY) = I_COMM_MOMY_Y
    vid_flux(ZDIR,I_RHOT) = I_COMM_RHOT_Z
    vid_flux(XDIR,I_RHOT) = I_COMM_RHOT_X
    vid_flux(YDIR,I_RHOT) = I_COMM_RHOT_Y

    if ( present(NV_DENS) ) then
       call numfilter_flux_main( &
            num_diff,                                         &
            DENS, MOMZ, MOMX, MOMY, RHOT,                     &
            CDZ, CDX, CDY, FDZ, FDX, FDY,                     &
            TwoD, DT,                                         &
            REF_dens, REF_pott,                               &
            ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, &
            vid_flux, I_COMM_NUMDIFF,                         &
            NV_DENS, .true.,                                  &
            GSQRT                                             )
    else
       call numfilter_flux_main( &
            num_diff,                                         &
            DENS, MOMZ, MOMX, MOMY, RHOT,                     &
            CDZ, CDX, CDY, FDZ, FDX, FDY,                     &
            TwoD, DT,                                         &
            REF_dens, REF_pott,                               &
            ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, &
            vid_flux, I_COMM_NUMDIFF,                         &
            DENS, .false.,                                    &
            GSQRT                                             )
    end if

    return
  end subroutine ATMOS_DYN_fvm_numfilter_flux

  !-----------------------------------------------------------------------------
  !> The body of ATMOS_DYN_fvm_numfilter_flux, with the IDs of the exchanges of the fluxes given
  !! (vid_flux; the 15 fluxes are posted in the order DENS, MOMZ, MOMX, MOMY, RHOT, each in
  !! z, x, y (not x in 2-D), and waited after all the posts) and the first of the three IDs of
  !! calc_numdiff (vid_numdiff), which exchanges between the posts of the fluxes of two variables
  !! only with a high-order filter (ND_LAPLACIAN_NUM >= 3).
  !! nv: MOMZ, MOMX, MOMY and RHOT are the new variables of the large step and NV_DENS is D (see
  !! ATMOS_DYN_fvm_numfilter_flux); otherwise NV_DENS is not used (DENS may be given).
  !! With GSQRT, num_diff is integrated over the faces (see ATMOS_DYN_fvm_numfilter_flux)
  subroutine numfilter_flux_main( &
       num_diff,                                         &
       DENS, MOMZ, MOMX, MOMY, RHOT,                     &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                     &
       TwoD, DT,                                         &
       REF_dens, REF_pott,                               &
       ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, &
       vid_flux, vid_numdiff,                            &
       NV_DENS, nv,                                      &
       GSQRT                                             )
    use scale_prc_cartesC, only: &
       PRC_HAS_W, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_N
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_metric, only: &
       MAPF_R12
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RAREAX_UYZ, &
       RAREAZ_XY,  &
       AREAX_UYZ,  &
       AREAY_XVZ,  &
       AREAZ_XY,   &
       CAREAX_ZY,  &
       CAREAY_ZX,  &
       CAREAZ_XY
    implicit none

    real(RP), intent(inout) :: num_diff(KA,IA,JA,5,3)

    real(RP), intent(in)  :: DENS(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA)
    real(RP), intent(in)  :: MOMX(KA,IA,JA)
    real(RP), intent(in)  :: MOMY(KA,IA,JA)
    real(RP), intent(in)  :: RHOT(KA,IA,JA)

    real(RP), intent(in)  :: CDZ(KA)
    real(RP), intent(in)  :: CDX(IA)
    real(RP), intent(in)  :: CDY(JA)
    real(RP), intent(in)  :: FDZ(KA-1)
    real(RP), intent(in)  :: FDX(IA-1)
    real(RP), intent(in)  :: FDY(JA-1)

    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: DT

    real(RP), intent(in)  :: REF_dens(KA,IA,JA)
    real(RP), intent(in)  :: REF_pott(KA,IA,JA)

    real(RP), intent(in)  :: ND_COEF
    integer,  intent(in)  :: ND_LAPLACIAN_NUM
    real(RP), intent(in)  :: ND_SFC_FACT
    logical,  intent(in)  :: ND_USE_RS

    integer,  intent(in)  :: vid_flux(3,5) !< IDs of the exchanges of the fluxes (direction, variable)
    integer,  intent(in)  :: vid_numdiff   !< the first of the three IDs of calc_numdiff

    real(RP), intent(in)  :: NV_DENS(KA,IA,JA)
    logical,  intent(in)  :: nv

    real(RP), intent(in), optional :: GSQRT(KA,IA,JA,I_XYZ_MAX)

    ! diagnostic variables
    real(RP) :: VELZ (KA,IA,JA) ! velocity w [m/s]
    real(RP) :: VELX (KA,IA,JA) ! velocity u [m/s]
    real(RP) :: VELY (KA,IA,JA) ! velocity v [m/s]
    real(RP) :: POTT (KA,IA,JA) ! potential temperature [K]

    real(RP) :: dens_diff(KA,IA,JA)     ! deviation of density from the reference state (without it, from the smoothed field)
    real(RP) :: pott_diff(KA,IA,JA)     ! deviation of pott from the reference state (without it, from the smoothed field)

    real(RP) :: work(KA,IA,JA,3,2)
    integer  :: iwork

    real(RP) :: diff_coef_tmp
    integer  :: nd_order
    real(RP) :: nd_coef_cdz(KA)
    real(RP) :: nd_coef_cdx(IA)
    real(RP) :: nd_coef_cdy(JA)
    real(RP) :: nd_coef_fdz(KA-1)
    real(RP) :: nd_coef_fdx(IA-1)
    real(RP) :: nd_coef_fdy(JA-1)
    real(RP) :: dz0, dx0, dy0 ! the reference lengths (d0z, d0x, d0y)

    logical  :: area         ! num_diff is integrated over the faces (GSQRT is given)
    integer  :: ib0, ib1     ! the range of i of num_diff written with area
    integer  :: jb0, jb1     ! the range of j of num_diff written with area
    integer  :: ii, jj       ! the nearest inner point
    real(RP) :: v, dx

    integer :: k, i, j
    !---------------------------------------------------------------------------

    area = present(GSQRT)
    ! with area, the halos at the lateral boundaries of the domain are written, not filled by COMM_wait
    ib0 = IS
    ib1 = IE
    jb0 = JS
    jb1 = JE
    if ( area ) then
       if ( .not. TwoD ) then
          if ( .not. PRC_HAS_W ) ib0 = 1
          if ( .not. PRC_HAS_E ) ib1 = IA
       end if
       if ( .not. PRC_HAS_S ) jb0 = 1
       if ( .not. PRC_HAS_N ) jb1 = JA
    end if

    !$acc data copy(num_diff) &
    !$acc      copyin(DENS, MOMZ, MOMX, MOMY, RHOT, NV_DENS, &
    !$acc             CDZ, CDX, CDY, FDZ, FDX, FDY, &
    !$acc             REF_dens, REF_pott) &
    !$acc      create(VELZ, VELX, VELY, POTT, &
    !$acc             dens_diff, pott_diff, work, &
    !$acc             nd_coef_cdz, nd_coef_cdx, nd_coef_cdy, nd_coef_fdz, nd_coef_fdx, nd_coef_fdy)
    !$acc data copyin(GSQRT) if(area)

    ! calculate the coefficient numerical diffusion

    nd_order = ND_LAPLACIAN_NUM * 2
    diff_coef_tmp = - (-1)**(mod(ND_LAPLACIAN_NUM+1,2)) &
                    * ND_COEF / ( 2**(nd_order) * DT )
    ! the flux of each variable is scaled with the spacing at its position (issue #4019): nd_coef_fd* for the
    ! fluxes at the faces (DENS, RHOT, and the momenta across their direction), nd_coef_cd* for those at the
    ! centres (the momenta in their own direction: MOMZ in z (issue #3971), MOMX in x, MOMY in y)
    ! the spacings divided by the reference lengths, as in the coefficients of the differences (CN*), and the
    ! reference lengths multiplied back (see the module variables)
    dz0 = d0z
    dx0 = d0x
    dy0 = d0y
    !$acc kernels async
    do k = KS-1, KE
       nd_coef_cdz(k) = diff_coef_tmp * ( CDZ(k) / dz0 )**nd_order * dz0
       nd_coef_fdz(k) = diff_coef_tmp * ( FDZ(k) / dz0 )**nd_order * dz0
    end do
    !$acc end kernels
    if ( .not. TwoD ) then
       !$acc kernels async
       do i = IS, IE
          nd_coef_cdx(i) = diff_coef_tmp * ( CDX(i) / dx0 )**nd_order * dx0
          nd_coef_fdx(i) = diff_coef_tmp * ( FDX(i) / dx0 )**nd_order * dx0
       end do
       !$acc end kernels
    end if
    !$acc kernels async
    do j = JS, JE
       nd_coef_cdy(j) = diff_coef_tmp * ( CDY(j) / dy0 )**nd_order * dy0
       nd_coef_fdy(j) = diff_coef_tmp * ( FDY(j) / dy0 )**nd_order * dy0
    end do
    !$acc end kernels

    if ( .NOT. ND_USE_RS ) then

       ! Without the reference state, the filter acts on the deviation from the smoothed field, X - S(X), where S is
       ! the 19-point smoothing (13 points in 2-D) and, at KS and KE, the values at KS-1 and KE+1 are extrapolated
       ! linearly. The response of 1 - S is non-negative (at most 26/19, 17/13 in 2-D), so that every mode is damped;
       ! the filter of the smoothed field itself, used until issue #4048, amplified the two-grid noise.

       call PROF_rapstart("NumFilter_Main", 3)

       if ( nv ) then
          !$acc kernels async
          do j = JS-2, JE+2
          do i = max(IS-2,1), min(IE+2,IA)
          do k = KS, KE
             POTT(k,i,j) = RHOT(k,i,j) / NV_DENS(k,i,j)
          end do
          end do
          end do
          !$acc end kernels
       else
          !$acc kernels async
          do j = JS-2, JE+2
          do i = max(IS-2,1), min(IE+2,IA)
          do k = KS, KE
             POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
          end do
          end do
          end do
          !$acc end kernels
       end if

       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = JS, JE
          do k = KS+1, KE-1
             dens_diff(k,IS,j) = DENS(k,IS,j) - ( ( DENS(k,IS,j)                  ) * 3.0_RP &
                                                + ( DENS(k,IS,j+1)+DENS(k,IS,j-1) ) * 2.0_RP &
                                                + ( DENS(k,IS,j+2)+DENS(k,IS,j-2) ) &
                                                + ( DENS(k+1,IS,j)+DENS(k-1,IS,j) ) * 2.0_RP &
                                                ) * (1.0_RP / 13.0_RP)

             pott_diff(k,IS,j) = POTT(k,IS,j) - ( ( POTT(k,IS,j)                  ) * 3.0_RP &
                                                + ( POTT(k,IS,j+1)+POTT(k,IS,j-1) ) * 2.0_RP &
                                                + ( POTT(k,IS,j+2)+POTT(k,IS,j-2) ) &
                                                + ( POTT(k+1,IS,j)+POTT(k-1,IS,j) ) * 2.0_RP &
                                                ) * (1.0_RP / 13.0_RP)
          enddo
          enddo
          !$acc end kernels

          !$omp parallel do
          !$acc kernels async
          do j  = JS, JE
             dens_diff(KS,IS,j) = DENS(KS,IS,j) - ( ( DENS(KS,IS,j)                   ) * 7.0_RP &
                                                  + ( DENS(KS,IS,j+1)+DENS(KS,IS,j-1) ) * 2.0_RP &
                                                  + ( DENS(KS,IS,j+2)+DENS(KS,IS,j-2) ) &
                                                  ) * (1.0_RP / 13.0_RP)
             dens_diff(KE,IS,j) = DENS(KE,IS,j) - ( ( DENS(KE,IS,j)                   ) * 7.0_RP &
                                                  + ( DENS(KE,IS,j+1)+DENS(KE,IS,j-1) ) * 2.0_RP &
                                                  + ( DENS(KE,IS,j+2)+DENS(KE,IS,j-2) ) &
                                                  ) * (1.0_RP / 13.0_RP)

             pott_diff(KS,IS,j) = POTT(KS,IS,j) - ( ( POTT(KS,IS,j)                   ) * 7.0_RP &
                                                  + ( POTT(KS,IS,j+1)+POTT(KS,IS,j-1) ) * 2.0_RP &
                                                  + ( POTT(KS,IS,j+2)+POTT(KS,IS,j-2) ) &
                                                  ) * (1.0_RP / 13.0_RP)
             pott_diff(KE,IS,j) = POTT(KE,IS,j) - ( ( POTT(KE,IS,j)                   ) * 7.0_RP &
                                                  + ( POTT(KE,IS,j+1)+POTT(KE,IS,j-1) ) * 2.0_RP &
                                                  + ( POTT(KE,IS,j+2)+POTT(KE,IS,j-2) ) &
                                                  ) * (1.0_RP / 13.0_RP)
          end do
          !$acc end kernels
       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS+1, KE-1
             dens_diff(k,i,j) = DENS(k,i,j) - ( ( DENS(k,i,j)                                             ) * 3.0_RP &
                                              + ( DENS(k,i+1,j)+DENS(k,i-1,j)+DENS(k,i,j+1)+DENS(k,i,j-1) ) * 2.0_RP &
                                              + ( DENS(k,i+2,j)+DENS(k,i-2,j)+DENS(k,i,j+2)+DENS(k,i,j-2) ) &
                                              + ( DENS(k+1,i,j)+DENS(k-1,i,j)                             ) * 2.0_RP &
                                              ) * (1.0_RP / 19.0_RP)

             pott_diff(k,i,j) = POTT(k,i,j) - ( ( POTT(k,i,j)                                             ) * 3.0_RP &
                                              + ( POTT(k,i+1,j)+POTT(k,i-1,j)+POTT(k,i,j+1)+POTT(k,i,j-1) ) * 2.0_RP &
                                              + ( POTT(k,i+2,j)+POTT(k,i-2,j)+POTT(k,i,j+2)+POTT(k,i,j-2) ) &
                                              + ( POTT(k+1,i,j)+POTT(k-1,i,j)                             ) * 2.0_RP &
                                              ) * (1.0_RP / 19.0_RP)
          enddo
          enddo
          enddo
          !$acc end kernels

          !$omp parallel do
          !$acc kernels async
          do j  = JS, JE
          do i  = IS, IE
             dens_diff(KS,i,j) = DENS(KS,i,j) - ( ( DENS(KS,i,j)                                                ) * 7.0_RP &
                                                + ( DENS(KS,i+1,j)+DENS(KS,i-1,j)+DENS(KS,i,j+1)+DENS(KS,i,j-1) ) * 2.0_RP &
                                                + ( DENS(KS,i+2,j)+DENS(KS,i-2,j)+DENS(KS,i,j+2)+DENS(KS,i,j-2) ) &
                                                ) * (1.0_RP / 19.0_RP)
             dens_diff(KE,i,j) = DENS(KE,i,j) - ( ( DENS(KE,i,j)                                                ) * 7.0_RP &
                                                + ( DENS(KE,i+1,j)+DENS(KE,i-1,j)+DENS(KE,i,j+1)+DENS(KE,i,j-1) ) * 2.0_RP &
                                                + ( DENS(KE,i+2,j)+DENS(KE,i-2,j)+DENS(KE,i,j+2)+DENS(KE,i,j-2) ) &
                                                ) * (1.0_RP / 19.0_RP)

             pott_diff(KS,i,j) = POTT(KS,i,j) - ( ( POTT(KS,i,j)                                                ) * 7.0_RP &
                                                + ( POTT(KS,i+1,j)+POTT(KS,i-1,j)+POTT(KS,i,j+1)+POTT(KS,i,j-1) ) * 2.0_RP &
                                                + ( POTT(KS,i+2,j)+POTT(KS,i-2,j)+POTT(KS,i,j+2)+POTT(KS,i,j-2) ) &
                                                ) * (1.0_RP / 19.0_RP)
             pott_diff(KE,i,j) = POTT(KE,i,j) - ( ( POTT(KE,i,j)                                                ) * 7.0_RP &
                                                + ( POTT(KE,i+1,j)+POTT(KE,i-1,j)+POTT(KE,i,j+1)+POTT(KE,i,j-1) ) * 2.0_RP &
                                                + ( POTT(KE,i+2,j)+POTT(KE,i-2,j)+POTT(KE,i,j+2)+POTT(KE,i,j-2) ) &
                                                ) * (1.0_RP / 19.0_RP)
          end do
          end do
          !$acc end kernels
       end if

       call PROF_rapend  ("NumFilter_Main", 3)

       call PROF_rapstart("NumFilter_Comm", 3)

       call COMM_vars8( dens_diff,  I_COMM_DENS_DIFF )
       call COMM_vars8( pott_diff,  I_COMM_POTT_DIFF )

       call COMM_wait ( dens_diff,  I_COMM_DENS_DIFF )
       call COMM_wait ( pott_diff,  I_COMM_POTT_DIFF )

       call PROF_rapend  ("NumFilter_Comm", 3)

    end if


    !-----< density >-----

    if ( ND_USE_RS ) then

       call PROF_rapstart("NumFilter_Main", 3)

       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-1, JE+2
       do i = max(IS-1,1), min(IE+2,IA)
       do k = KS, KE
          dens_diff(k,i,j) = DENS(k,i,j) - REF_dens(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels

       call PROF_rapend("NumFilter_Main", 3)

    endif

    call calc_numdiff( work, iwork,      & ! (out)
                       dens_diff,        & ! (in)
                       TwoD,             & ! (in)
                       ND_LAPLACIAN_NUM, & ! (in)
                       0, 0, 0, KE,      & ! (in)
                       vid_numdiff )

    call PROF_rapstart("NumFilter_Main", 3)

    !-----< density >-----

    if ( area ) then
       ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the
       ! domain (the values of the nearest inner point times the coefficient of the point)
       !$omp parallel do private(i,j,k,ii,jj,v) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(3) private(ii,jj,v)
       do j = jb0, jb1
       do i = ib0, ib1
       do k = 1, KA
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          if ( KS <= k .and. k <= KE-1 ) then
             num_diff(k,i,j,I_DENS,ZDIR) = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
                                         * GSQRT(k,i,j,I_XYW) * AREAZ_XY(i,j)
          else
             num_diff(k,i,j,I_DENS,ZDIR) = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE ) then
             if ( .not. TwoD ) then
                v = work(k,ii,jj,XDIR,iwork) * nd_coef_fdx(ii)
                if ( k == KS ) v = v * ND_SFC_FACT
                if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
                num_diff(k,i,j,I_DENS,XDIR) = v * AREAX_UYZ(k,i,j)
             end if
             v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj)
             if ( k == KS ) v = v * ND_SFC_FACT
             if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(k,i,j,I_DENS,YDIR) = v * AREAY_XVZ(k,i,j)
          else
             if ( .not. TwoD ) num_diff(k,i,j,I_DENS,XDIR) = 0.0_RP
             num_diff(k,i,j,I_DENS,YDIR) = 0.0_RP
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel private(i,j,k)
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS-1, KE
          num_diff(k,i,j,I_DENS,ZDIR) = work(k,i,j,ZDIR,iwork) * nd_coef_fdz(k)
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-2,i,j,I_DENS,ZDIR) = 0.0_RP
          num_diff(KE+1:KA  ,i,j,I_DENS,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             num_diff(k,i,j,I_DENS,XDIR) = work(k,i,j,XDIR,iwork) * nd_coef_fdx(i)
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
             num_diff(   1:KS-1,i,j,I_DENS,XDIR) = 0.0_RP
             num_diff(KS  ,i,j,I_DENS,XDIR) = num_diff(KS  ,i,j,I_DENS,XDIR) * ND_SFC_FACT
             num_diff(KS+1,i,j,I_DENS,XDIR) = num_diff(KS+1,i,j,I_DENS,XDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(KE+1:KA  ,i,j,I_DENS,XDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          num_diff(k,i,j,I_DENS,YDIR) = work(k,i,j,YDIR,iwork) * nd_coef_fdy(j)
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-1,i,j,I_DENS,YDIR) = 0.0_RP
          num_diff(KS  ,i,j,I_DENS,YDIR) = num_diff(KS  ,i,j,I_DENS,YDIR) * ND_SFC_FACT
          num_diff(KS+1,i,j,I_DENS,YDIR) = num_diff(KS+1,i,j,I_DENS,YDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
          num_diff(KE+1:KA  ,i,j,I_DENS,YDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do
       !$omp end parallel
    end if
    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff(:,:,:,I_DENS,ZDIR),  vid_flux(ZDIR,I_DENS) )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff(:,:,:,I_DENS,XDIR),  vid_flux(XDIR,I_DENS) )
    call COMM_vars8( num_diff(:,:,:,I_DENS,YDIR),  vid_flux(YDIR,I_DENS) )

    call PROF_rapend  ("NumFilter_Comm", 3)


    !-----< z-momentum >-----

    call PROF_rapstart("NumFilter_Main", 3)

    if ( nv ) then
       ! the view of Z within rounding (Z RAREAZ_XY; the view is Z / AREAZJ_XY)
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+2
       do i = max(IS-2,1), min(IE+2,IA)
       do k = KS, KE-1
          VELZ(k,i,j) = 2.0_RP * MOMZ(k,i,j) * RAREAZ_XY(i,j) / ( DENS(k+1,i,j)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+2
       do i = max(IS-2,1), min(IE+2,IA)
       do k = KS, KE-1
          VELZ(k,i,j) = 2.0_RP * MOMZ(k,i,j) / ( DENS(k+1,i,j)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    call PROF_rapend  ("NumFilter_Main", 3)

    call calc_numdiff( work, iwork,      & ! (out)
                       VELZ,             & ! (in)
                       TwoD,             & ! (in)
                       ND_LAPLACIAN_NUM, & ! (in)
                       1, 0, 0, KE-1,    & ! (in)
                       vid_numdiff )

    call PROF_rapstart("NumFilter_Main", 3)

    if ( area ) then
       ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the
       ! domain (the values of the nearest inner point times the coefficient of the point)
       !$omp parallel do private(i,j,k,ii,jj,v) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(3) private(ii,jj,v)
       do j = jb0, jb1
       do i = ib0, ib1
       do k = 1, KA
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          if ( KS+1 <= k .and. k <= KE-1 ) then
             num_diff(k,i,j,I_MOMZ,ZDIR) = work(k,ii,jj,ZDIR,iwork) * nd_coef_cdz(k) &
                                         * DENS(k,ii,jj) &
                                         * GSQRT(k,i,j,I_XYZ) * CDX(i) * CDY(j) * MAPF_R12(i,j,I_XY)
          else
             num_diff(k,i,j,I_MOMZ,ZDIR) = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE-1 ) then
             if ( .not. TwoD ) then
                v = work(k,ii,jj,XDIR,iwork) * nd_coef_fdx(ii) &
                  * 0.25_RP * ( DENS(k+1,ii+1,jj)+DENS(k+1,ii,jj)+DENS(k,ii+1,jj)+DENS(k,ii,jj) )
                if ( k == KS ) v = v * ND_SFC_FACT
                if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
                num_diff(k,i,j,I_MOMZ,XDIR) = v * GSQRT(k,i,j,I_UYW) * FDZ(k) * CDY(j)
             end if
             v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj) &
               * 0.25_RP * ( DENS(k+1,ii,jj+1)+DENS(k+1,ii,jj)+DENS(k,ii,jj+1)+DENS(k,ii,jj) )
             if ( k == KS ) v = v * ND_SFC_FACT
             if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(k,i,j,I_MOMZ,YDIR) = v * GSQRT(k,i,j,I_XVW) * FDZ(k) * CDX(i)
          else
             if ( .not. TwoD ) num_diff(k,i,j,I_MOMZ,XDIR) = 0.0_RP
             num_diff(k,i,j,I_MOMZ,YDIR) = 0.0_RP
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel private(i,j,k)

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS+1, KE-1
          num_diff(k,i,j,I_MOMZ,ZDIR) = work(k,i,j,ZDIR,iwork) * nd_coef_cdz(k) &
                                      * DENS(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff( 1:KS,i,j,I_MOMZ,ZDIR) = 0.0_RP
          num_diff(KE:KA,i,j,I_MOMZ,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE-1
             num_diff(k,i,j,I_MOMZ,XDIR) = work(k,i,j,XDIR,iwork) * nd_coef_fdx(i) &
                                         * 0.25_RP * ( DENS(k+1,i+1,j)+DENS(k+1,i,j)+DENS(k,i+1,j)+DENS(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels copy(num_diff) async
          do j = JS, JE
          do i = IS, IE
             num_diff( 1:KS-1,i,j,I_MOMZ,XDIR) = 0.0_RP
             num_diff(KS  ,i,j,I_MOMZ,XDIR) = num_diff(KS  ,i,j,I_MOMZ,XDIR) * ND_SFC_FACT
             num_diff(KS+1,i,j,I_MOMZ,XDIR) = num_diff(KS+1,i,j,I_MOMZ,XDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(KE:KA  ,i,j,I_MOMZ,XDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
          num_diff(k,i,j,I_MOMZ,YDIR) = work(k,i,j,YDIR,iwork) * nd_coef_fdy(j) &
                                      * 0.25_RP * ( DENS(k+1,i,j+1)+DENS(k+1,i,j)+DENS(k,i,j+1)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff( 1:KS-1,i,j,I_MOMZ,YDIR) = 0.0_RP
          num_diff(KS  ,i,j,I_MOMZ,YDIR) = num_diff(KS  ,i,j,I_MOMZ,YDIR) * ND_SFC_FACT
          num_diff(KS+1,i,j,I_MOMZ,YDIR) = num_diff(KS+1,i,j,I_MOMZ,YDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP

          num_diff(KE:KA  ,i,j,I_MOMZ,YDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do

       !$omp end parallel
    end if
    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff(:,:,:,I_MOMZ,ZDIR), vid_flux(ZDIR,I_MOMZ) )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff(:,:,:,I_MOMZ,XDIR), vid_flux(XDIR,I_MOMZ) )
    call COMM_vars8( num_diff(:,:,:,I_MOMZ,YDIR), vid_flux(YDIR,I_MOMZ) )

    call PROF_rapend  ("NumFilter_Comm", 3)


    !-----< x-momentum >-----

    call PROF_rapstart("NumFilter_Main", 3)

    if ( nv .and. TwoD ) then
       ! the views of X and of D (as the short step in 2-D)
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS-2, JE+2
       do k = KS, KE
          VELX(k,IS,j) = ( MOMX(k,IS,j) * RAREAX_UYZ(k,IS,j) ) / DENS(k,IS,j)
       enddo
       enddo
       !$acc end kernels
    else if ( nv ) then
       ! mass-weighted, as the short step
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+2
       do i = IS-2, IE+1
       do k = KS, KE
          VELX(k,i,j) = MOMX(k,i,j) * ( FDX(i) * RMAPF(i,j,1,I_UY) ) &
                      / ( 0.5_RP * ( NV_DENS(k,i,j) + NV_DENS(k,i+1,j) ) )
       enddo
       enddo
       enddo
       !$acc end kernels
    else if ( TwoD ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS-2, JE+2
       do k = KS, KE
          VELX(k,IS,j) = MOMX(k,IS,j) / DENS(k,IS,j)
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+2
       do i = IS-2, IE+1
       do k = KS, KE
          VELX(k,i,j) = 2.0_RP * MOMX(k,i,j) / ( DENS(k,i+1,j)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    call PROF_rapend  ("NumFilter_Main", 3)

    call calc_numdiff( work, iwork,      & ! (out)
                       VELX,             & ! (in)
                       TwoD,             & ! (in)
                       ND_LAPLACIAN_NUM, & ! (in)
                       0, 1, 0, KE,      & ! (in)
                       vid_numdiff )


    call PROF_rapstart("NumFilter_Main", 3)

    if ( area ) then
       ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the
       ! domain (the values of the nearest inner point times the coefficient of the point)
       !$omp parallel do private(i,j,k,ii,jj,v,dx) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(3) private(ii,jj,v,dx)
       do j = jb0, jb1
       do i = ib0, ib1
       do k = 1, KA
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          ! FDX is CDX in 2-D
          if ( TwoD ) then
             dx = CDX(i)
          else if ( i < IA ) then
             dx = FDX(i)
          else
             dx = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE-1 ) then
             if ( TwoD ) then
                v = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
                  * 0.5_RP * ( DENS(k+1,ii,jj)+DENS(k,ii,jj) )
             else
                v = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
                  * 0.25_RP * ( DENS(k+1,ii+1,jj)+DENS(k+1,ii,jj)+DENS(k,ii+1,jj)+DENS(k,ii,jj) )
             end if
             num_diff(k,i,j,I_MOMX,ZDIR) = v * GSQRT(k,i,j,I_UYW) * dx * CDY(j) * MAPF_R12(i,j,I_UY)
          else
             num_diff(k,i,j,I_MOMX,ZDIR) = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE ) then
             if ( .not. TwoD ) then
                v = work(k,ii,jj,XDIR,iwork) * nd_coef_cdx(ii) &
                  * DENS(k,ii,jj)
                if ( k == KS ) v = v * ND_SFC_FACT
                if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
                num_diff(k,i,j,I_MOMX,XDIR) = v * GSQRT(k,i,j,I_XYZ) * CDZ(k) * CDY(j)
                v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj) &
                  * 0.25_RP * ( DENS(k,ii+1,jj+1)+DENS(k,ii+1,jj)+DENS(k,ii,jj+1)+DENS(k,ii,jj) )
             else
                v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj) &
                  * 0.5_RP * ( DENS(k,ii,jj+1)+DENS(k,ii,jj) )
             end if
                if ( k == KS ) v = v * ND_SFC_FACT
                if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(k,i,j,I_MOMX,YDIR) = v * GSQRT(k,i,j,I_UVZ) * CDZ(k) * dx
          else
             if ( .not. TwoD ) num_diff(k,i,j,I_MOMX,XDIR) = 0.0_RP
             num_diff(k,i,j,I_MOMX,YDIR) = 0.0_RP
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel private(i,j,k)

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_
          !$acc kernels async
          do j = JS, JE
          do k = KS, KE-1
             num_diff(k,IS,j,I_MOMX,ZDIR) = work(k,IS,j,ZDIR,iwork) * nd_coef_fdz(k) &
                                          * 0.5_RP * ( DENS(k+1,IS,j)+DENS(k,IS,j) )
          enddo
          enddo
          !$acc end  kernels
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE-1
             num_diff(k,i,j,I_MOMX,ZDIR) = work(k,i,j,ZDIR,iwork) * nd_coef_fdz(k) &
                                         * 0.25_RP * ( DENS(k+1,i+1,j)+DENS(k+1,i,j)+DENS(k,i+1,j)+DENS(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff( 1:KS-1,i,j,I_MOMX,ZDIR) = 0.0_RP
          num_diff(KE:KA  ,i,j,I_MOMX,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             num_diff(k,i,j,I_MOMX,XDIR) = work(k,i,j,XDIR,iwork) * nd_coef_cdx(i) &
                                         * DENS(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels copy(num_diff) async
          do j = JS, JE
          do i = IS, IE
             num_diff(   1:KS-1,i,j,I_MOMX,XDIR) = 0.0_RP
             num_diff(KS  ,i,j,I_MOMX,XDIR) = num_diff(KS  ,i,j,I_MOMX,XDIR) * ND_SFC_FACT
             num_diff(KS+1,i,j,I_MOMX,XDIR) = num_diff(KS+1,i,j,I_MOMX,XDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(KE+1:KA  ,i,j,I_MOMX,XDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_
          !$acc kernels async
          do j = JS, JE
          do k = KS, KE
             num_diff(k,IS,j,I_MOMX,YDIR) = work(k,IS,j,YDIR,iwork) * nd_coef_fdy(j) &
                                          * 0.5_RP * ( DENS(k,IS,j+1)+DENS(k,IS,j) )
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             num_diff(k,i,j,I_MOMX,YDIR) = work(k,i,j,YDIR,iwork) * nd_coef_fdy(j) &
                                         * 0.25_RP * ( DENS(k,i+1,j+1)+DENS(k,i+1,j)+DENS(k,i,j+1)+DENS(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-1,i,j,I_MOMX,YDIR) = 0.0_RP
          num_diff(KS  ,i,j,I_MOMX,YDIR) = num_diff(KS  ,i,j,I_MOMX,YDIR) * ND_SFC_FACT
          num_diff(KS+1,i,j,I_MOMX,YDIR) = num_diff(KS+1,i,j,I_MOMX,YDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
          num_diff(KE+1:KA  ,i,j,I_MOMX,YDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait

       !$omp end parallel
    end if
    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff(:,:,:,I_MOMX,ZDIR), vid_flux(ZDIR,I_MOMX) )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff(:,:,:,I_MOMX,XDIR), vid_flux(XDIR,I_MOMX) )
    call COMM_vars8( num_diff(:,:,:,I_MOMX,YDIR), vid_flux(YDIR,I_MOMX) )

    call PROF_rapend  ("NumFilter_Comm", 3)


    !-----< y-momentum >-----

    call PROF_rapstart("NumFilter_Main", 3)

    if ( nv ) then
       ! mass-weighted, as the short step
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+1
       do i = max(IS-2,1), min(IE+2,IA)
       do k = KS, KE
          VELY(k,i,j) = MOMY(k,i,j) * ( FDY(j) * RMAPF(i,j,2,I_XV) ) &
                      / ( 0.5_RP * ( NV_DENS(k,i,j) + NV_DENS(k,i,j+1) ) )
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-2, JE+1
       do i = max(IS-2,1), min(IE+2,IA)
       do k = KS, KE
          VELY(k,i,j) = 2.0_RP * MOMY(k,i,j) / ( DENS(k,i,j+1)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    call PROF_rapend  ("NumFilter_Main", 3)

    call calc_numdiff( work, iwork,      & ! (out)
                       VELY,             & ! (in)
                       TwoD,             & ! (in)
                       ND_LAPLACIAN_NUM, & ! (in)
                       0, 0, 1, KE,      & ! (in)
                       vid_numdiff )

    call PROF_rapstart("NumFilter_Main", 3)

    if ( area ) then
       ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the
       ! domain (the values of the nearest inner point times the coefficient of the point)
       !$omp parallel do private(i,j,k,ii,jj,v) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(3) private(ii,jj,v)
       do j = jb0, jb1
       do i = ib0, ib1
       do k = 1, KA
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          if ( KS <= k .and. k <= KE-1 .and. j < JA ) then
             num_diff(k,i,j,I_MOMY,ZDIR) = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
                                         * 0.25_RP * ( DENS(k+1,ii,jj+1)+DENS(k+1,ii,jj)+DENS(k,ii,jj+1)+DENS(k,ii,jj) ) &
                                         * GSQRT(k,i,j,I_XVW) * CDX(i) * FDY(j) * MAPF_R12(i,j,I_XV)
          else
             num_diff(k,i,j,I_MOMY,ZDIR) = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE ) then
             if ( .not. TwoD ) then
                if ( j < JA ) then
                   v = work(k,ii,jj,XDIR,iwork) * nd_coef_fdx(ii) &
                     * 0.25_RP * ( DENS(k,ii+1,jj+1)+DENS(k,ii,jj+1)+DENS(k,ii+1,jj)+DENS(k,ii,jj) )
                   if ( k == KS ) v = v * ND_SFC_FACT
                   if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
                   num_diff(k,i,j,I_MOMY,XDIR) = v * GSQRT(k,i,j,I_UVZ) * CDZ(k) * FDY(j)
                else
                   num_diff(k,i,j,I_MOMY,XDIR) = 0.0_RP
                end if
             end if
             v = work(k,ii,jj,YDIR,iwork) * nd_coef_cdy(jj) &
               * DENS(k,ii,jj)
             if ( k == KS ) v = v * ND_SFC_FACT
             if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(k,i,j,I_MOMY,YDIR) = v * GSQRT(k,i,j,I_XYZ) * CDZ(k) * CDX(i)
          else
             if ( .not. TwoD ) num_diff(k,i,j,I_MOMY,XDIR) = 0.0_RP
             num_diff(k,i,j,I_MOMY,YDIR) = 0.0_RP
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel private(i,j,k)

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
          num_diff(k,i,j,I_MOMY,ZDIR) = work(k,i,j,ZDIR,iwork) * nd_coef_fdz(k) &
                                      * 0.25_RP * ( DENS(k+1,i,j+1)+DENS(k+1,i,j)+DENS(k,i,j+1)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff( 1:KS-1,i,j,I_MOMY,ZDIR) = 0.0_RP
          num_diff(KE:KA  ,i,j,I_MOMY,ZDIR) = 0.0_RP
       end do
       end do
       !$acc end kernels
       !$omp end do nowait

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             num_diff(k,i,j,I_MOMY,XDIR) = work(k,i,j,XDIR,iwork) * nd_coef_fdx(i) &
                                         * 0.25_RP * ( DENS(k,i+1,j+1)+DENS(k,i,j+1)+DENS(k,i+1,j)+DENS(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels copy(num_diff) async
          do j = JS, JE
          do i = IS, IE
             num_diff(   1:KS-1,i,j,I_MOMY,XDIR) = 0.0_RP
             num_diff(KS  ,i,j,I_MOMY,XDIR) = num_diff(KS  ,i,j,I_MOMY,XDIR) * ND_SFC_FACT
             num_diff(KS+1,i,j,I_MOMY,XDIR) = num_diff(KS+1,i,j,I_MOMY,XDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(KE+1:KA  ,i,j,I_MOMY,XDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          num_diff(k,i,j,I_MOMY,YDIR) = work(k,i,j,YDIR,iwork) * nd_coef_cdy(j) &
                                      * DENS(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-1,i,j,I_MOMY,YDIR) = 0.0_RP
          num_diff(KS  ,i,j,I_MOMY,YDIR) = num_diff(KS  ,i,j,I_MOMY,YDIR) * ND_SFC_FACT
          num_diff(KS+1,i,j,I_MOMY,YDIR) = num_diff(KS+1,i,j,I_MOMY,YDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
          num_diff(KE+1:KA  ,i,j,I_MOMY,YDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait

       !$omp end parallel
    end if
    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff(:,:,:,I_MOMY,ZDIR), vid_flux(ZDIR,I_MOMY) )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff(:,:,:,I_MOMY,XDIR), vid_flux(XDIR,I_MOMY) )
    call COMM_vars8( num_diff(:,:,:,I_MOMY,YDIR), vid_flux(YDIR,I_MOMY) )

    call PROF_rapend  ("NumFilter_Comm", 3)

    !-----< rho * theta >-----

    call PROF_rapstart("NumFilter_Main", 3)

    if ( ND_USE_RS .and. nv ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-1, JE+2
       do i = max(IS-1,1), min(IE+2,IA)
       do k = KS, KE
          pott_diff(k,i,j) = RHOT(k,i,j) / NV_DENS(k,i,j) - REF_pott(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    else if ( ND_USE_RS ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS-1, JE+2
       do i = max(IS-1,1), min(IE+2,IA)
       do k = KS, KE
          pott_diff(k,i,j) = RHOT(k,i,j) / DENS(k,i,j) - REF_pott(k,i,j)
       enddo
       enddo
       enddo
       !$acc end kernels
    endif

    call PROF_rapend  ("NumFilter_Main", 3)

    call calc_numdiff( work, iwork,      & ! (out)
                       pott_diff,        & ! (in)
                       TwoD,             & ! (in)
                       ND_LAPLACIAN_NUM, & ! (in)
                       0, 0, 0, KE,      & ! (in)
                       vid_numdiff )

    call PROF_rapstart("NumFilter_Main", 3)

    if ( area ) then
       ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the
       ! domain (the values of the nearest inner point times the coefficient of the point)
       !$omp parallel do private(i,j,k,ii,jj,v) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       !$acc loop independent collapse(3) private(ii,jj,v)
       do j = jb0, jb1
       do i = ib0, ib1
       do k = 1, KA
          ii = min( max( i, IS ), IE )
          jj = min( max( j, JS ), JE )
          if ( KS <= k .and. k <= KE-1 ) then
             num_diff(k,i,j,I_RHOT,ZDIR) = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
                                         * 0.5_RP * ( DENS(k+1,ii,jj)+DENS(k,ii,jj) ) &
                                         * GSQRT(k,i,j,I_XYW) * CAREAZ_XY(i,j)
          else
             num_diff(k,i,j,I_RHOT,ZDIR) = 0.0_RP
          end if
          if ( KS <= k .and. k <= KE ) then
             if ( .not. TwoD ) then
                v = work(k,ii,jj,XDIR,iwork) * nd_coef_fdx(ii) &
                  * 0.5_RP * ( DENS(k,ii+1,jj)+DENS(k,ii,jj) )
                if ( k == KS ) v = v * ND_SFC_FACT
                if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
                num_diff(k,i,j,I_RHOT,XDIR) = v * GSQRT(k,i,j,I_UYZ) * CAREAX_ZY(k,j)
             end if
             v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj) &
               * 0.5_RP * ( DENS(k,ii,jj+1)+DENS(k,ii,jj) )
             if ( k == KS ) v = v * ND_SFC_FACT
             if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(k,i,j,I_RHOT,YDIR) = v * GSQRT(k,i,j,I_XVZ) * CAREAY_ZX(k,i)
          else
             if ( .not. TwoD ) num_diff(k,i,j,I_RHOT,XDIR) = 0.0_RP
             num_diff(k,i,j,I_RHOT,YDIR) = 0.0_RP
          end if
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel private(i,j,k)

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE-1
          num_diff(k,i,j,I_RHOT,ZDIR) = work(k,i,j,ZDIR,iwork) * nd_coef_fdz(k) &
                                      * 0.5_RP * ( DENS(k+1,i,j)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-2,i,j,I_RHOT,ZDIR) = 0.0_RP
          num_diff(KS-1,i,j,I_RHOT,ZDIR) = work(KS-1,i,j,ZDIR,iwork) * nd_coef_fdz(KS-1) &
                                         * DENS(KS,i,j)
          num_diff(KE  ,i,j,I_RHOT,ZDIR) = work(KE  ,i,j,ZDIR,iwork) * nd_coef_fdz(KE  ) &
                                         * DENS(KE,i,j)
          num_diff(KE+1:KA  ,i,j,I_RHOT,ZDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             num_diff(k,i,j,I_RHOT,XDIR) = work(k,i,j,XDIR,iwork) * nd_coef_fdx(i) &
                                         * 0.5_RP * ( DENS(k,i+1,j)+DENS(k,i,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels copy(num_diff) async
          do j = JS, JE
          do i = IS, IE
             num_diff(   1:KS-1,i,j,I_RHOT,XDIR) = 0.0_RP
             num_diff(KS  ,i,j,I_RHOT,XDIR) = num_diff(KS  ,i,j,I_RHOT,XDIR) * ND_SFC_FACT
             num_diff(KS+1,i,j,I_RHOT,XDIR) = num_diff(KS+1,i,j,I_RHOT,XDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff(KE+1:KA  ,i,j,I_RHOT,XDIR) = 0.0_RP
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       end if

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          num_diff(k,i,j,I_RHOT,YDIR) = work(k,i,j,YDIR,iwork) * nd_coef_fdy(j) &
                                      * 0.5_RP * ( DENS(k,i,j+1)+DENS(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels copy(num_diff) async
       do j = JS, JE
       do i = IS, IE
          num_diff(   1:KS-1,i,j,I_RHOT,YDIR) = 0.0_RP
          num_diff(KS  ,i,j,I_RHOT,YDIR) = num_diff(KS  ,i,j,I_RHOT,YDIR) * ND_SFC_FACT
          num_diff(KS+1,i,j,I_RHOT,YDIR) = num_diff(KS+1,i,j,I_RHOT,YDIR) * (1.0_RP + ND_SFC_FACT) * 0.5_RP
          num_diff(KE+1:KA  ,i,j,I_RHOT,YDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp end parallel
    end if
    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff(:,:,:,I_RHOT,ZDIR), vid_flux(ZDIR,I_RHOT) )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff(:,:,:,I_RHOT,XDIR), vid_flux(XDIR,I_RHOT) )
    call COMM_vars8( num_diff(:,:,:,I_RHOT,YDIR), vid_flux(YDIR,I_RHOT) )

    call COMM_wait ( num_diff(:,:,:,I_DENS,ZDIR), vid_flux(ZDIR,I_DENS), .not. area )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff(:,:,:,I_DENS,XDIR), vid_flux(XDIR,I_DENS), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_DENS,YDIR), vid_flux(YDIR,I_DENS), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMZ,ZDIR), vid_flux(ZDIR,I_MOMZ), .not. area )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff(:,:,:,I_MOMZ,XDIR), vid_flux(XDIR,I_MOMZ), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMZ,YDIR), vid_flux(YDIR,I_MOMZ), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMX,ZDIR), vid_flux(ZDIR,I_MOMX), .not. area )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff(:,:,:,I_MOMX,XDIR), vid_flux(XDIR,I_MOMX), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMX,YDIR), vid_flux(YDIR,I_MOMX), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMY,ZDIR), vid_flux(ZDIR,I_MOMY), .not. area )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff(:,:,:,I_MOMY,XDIR), vid_flux(XDIR,I_MOMY), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_MOMY,YDIR), vid_flux(YDIR,I_MOMY), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_RHOT,ZDIR), vid_flux(ZDIR,I_RHOT), .not. area )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff(:,:,:,I_RHOT,XDIR), vid_flux(XDIR,I_RHOT), .not. area )
    call COMM_wait ( num_diff(:,:,:,I_RHOT,YDIR), vid_flux(YDIR,I_RHOT), .not. area )

    call PROF_rapend  ("NumFilter_Comm", 3)

    !$acc wait
    !$acc end data
    !$acc end data

    return
  end subroutine numfilter_flux_main

  !-----------------------------------------------------------------------------
  !> Calculate fluxes with numerical filter for tracer variables
  !!
  !! num_diff_q is integrated over the faces [kg/s] (the new variables of the large step, issue #3869), as the mass
  !! fluxes of the tracer advection and as
  !! the numerical diffusion of DENS (ATMOS_DYN_fvm_numfilter_flux with GSQRT): the flux of the present form (times
  !! DENS) times GSQRT(I_XYW) AREAZ_XY (z), AREAX_UYZ (x) and AREAY_XVZ (y), in this order, so that it is divided by
  !! the map factors as the mass flux (before issue #3869, it was not: the tracers then had GSQRT CAREA, without
  !! the map factors), and 0 at the levels where the flux is not computed (z: other than
  !! KS-1 to KE; x, y: other than KS to KE). The halos toward the neighbour processes are exchanged; those at the
  !! lateral boundaries of the domain are written (the values of the nearest inner point times the coefficient of
  !! the point), not filled with the inner values. In 2-D the x fluxes are left unchanged.
  !! The fluxes are scaled with the spacings at the faces, FDZ, FDX and FDY (issue #4019; before it, the routine
  !! took CDZ, CDX and CDY). The grid must be that given to ATMOS_DYN_fvm_numfilter_setup
  subroutine ATMOS_DYN_fvm_numfilter_flux_q( &
       num_diff_q,                                       &
       DENS, QTRC, is_qv, GSQRT,                         &
       FDZ, FDX, FDY, TwoD, dt,                          &
       REF_qv, iq,                                       &
       ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS )
    use scale_prc_cartesC, only: &
       PRC_HAS_W, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_N
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAX_UYZ, &
       AREAY_XVZ, &
       AREAZ_XY
    implicit none

    real(RP), intent(inout) :: num_diff_q(KA,IA,JA,3)

    real(RP), intent(in)  :: DENS(KA,IA,JA)
    real(RP), intent(in)  :: QTRC(KA,IA,JA)
    logical,  intent(in)  :: is_qv
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX)

    real(RP), intent(in)  :: FDZ(KA-1)
    real(RP), intent(in)  :: FDX(IA-1)
    real(RP), intent(in)  :: FDY(JA-1)

    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: dt

    real(RP), intent(in)  :: REF_qv(KA,IA,JA)
    integer,  intent(in)  :: iq

    real(RP), intent(in)  :: ND_COEF
    integer,  intent(in)  :: ND_LAPLACIAN_NUM
    real(RP), intent(in)  :: ND_SFC_FACT
    logical,  intent(in)  :: ND_USE_RS

    real(RP) :: qv_diff(KA,IA,JA) ! deviation of water vapor from the reference state (without it, from the smoothed field)

    real(RP) :: work(KA,IA,JA,3,2)
    integer  :: iwork

    real(RP) :: diff_coef_tmp
    integer  :: nd_order
    real(RP) :: nd_coef_fdz(KA-1)
    real(RP) :: nd_coef_fdx(IA-1)
    real(RP) :: nd_coef_fdy(JA-1)
    real(RP) :: dz0, dx0, dy0 ! the reference lengths (d0z, d0x, d0y)

    integer  :: ib0, ib1     ! the range of i of num_diff_q written
    integer  :: jb0, jb1     ! the range of j of num_diff_q written
    integer  :: ii, jj       ! the nearest inner point
    real(RP) :: v

    integer :: k, i, j
    !---------------------------------------------------------------------------

    ! the halos at the lateral boundaries of the domain are written, not filled by COMM_wait
    ib0 = IS
    ib1 = IE
    jb0 = JS
    jb1 = JE
    if ( .not. TwoD ) then
       if ( .not. PRC_HAS_W ) ib0 = 1
       if ( .not. PRC_HAS_E ) ib1 = IA
    end if
    if ( .not. PRC_HAS_S ) jb0 = 1
    if ( .not. PRC_HAS_N ) jb1 = JA

    !$acc data copy(num_diff_q) &
    !$acc      copyin(DENS, QTRC, GSQRT, FDZ, FDX, FDY, REF_qv) &
    !$acc      create(qv_diff, work, nd_coef_fdz, nd_coef_fdx, nd_coef_fdy)

    !###########################################################################
    ! 1st order coefficients
    !###########################################################################

    nd_order = ND_LAPLACIAN_NUM * 2
    diff_coef_tmp = - (-1)**(mod(ND_LAPLACIAN_NUM+1,2)) &
                    * ND_COEF / ( 2**(nd_order) * DT )

    ! the fluxes of the tracers are at the faces: scaled with the spacing there (issue #4019; CD* before), the
    ! spacings divided by the reference lengths, and the reference lengths multiplied back (see the module variables)
    dz0 = d0z
    dx0 = d0x
    dy0 = d0y
    !$acc kernels async
    do k = KS-1, KE
       nd_coef_fdz(k) = diff_coef_tmp * ( FDZ(k) / dz0 )**nd_order * dz0
    end do
    !$acc end kernels
    if ( .not. TwoD ) then
    !$acc kernels async
    do i = IS, IE
       nd_coef_fdx(i) = diff_coef_tmp * ( FDX(i) / dx0 )**nd_order * dx0
    end do
    !$acc end kernels
    end if
    !$acc kernels async
    do j = JS, JE
       nd_coef_fdy(j) = diff_coef_tmp * ( FDY(j) / dy0 )**nd_order * dy0
    end do
    !$acc end kernels

    if ( is_qv .AND. (.NOT. ND_USE_RS) ) then

       ! inner points only: the halos are filled by the exchange below (COMM_wait fills also the lateral boundaries)
       call PROF_rapstart("NumFilter_Main", 3)

       if ( TwoD ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j = JS, JE
          do k = KS+1, KE-1
             qv_diff(k,IS,j) = QTRC(k,IS,j) - ( ( QTRC(k,IS,j)                  ) * 3.0_RP &
                                              + ( QTRC(k,IS,j+1)+QTRC(k,IS,j-1) ) * 2.0_RP &
                                              + ( QTRC(k,IS,j+2)+QTRC(k,IS,j-2) ) &
                                              + ( QTRC(k+1,IS,j)+QTRC(k-1,IS,j) ) * 2.0_RP &
                                              ) * (1.0_RP / 13.0_RP)
          enddo
          enddo
          !$acc end kernels

          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels async
          do j  = JS, JE
             qv_diff(KS,IS,j) = QTRC(KS,IS,j) - ( ( QTRC(KS,IS,j)                   ) * 7.0_RP &
                                                + ( QTRC(KS,IS,j+1)+QTRC(KS,IS,j-1) ) * 2.0_RP &
                                                + ( QTRC(KS,IS,j+2)+QTRC(KS,IS,j-2) ) &
                                                ) * (1.0_RP / 13.0_RP)
             qv_diff(KE,IS,j) = QTRC(KE,IS,j) - ( ( QTRC(KE,IS,j)                   ) * 7.0_RP &
                                                + ( QTRC(KE,IS,j+1)+QTRC(KE,IS,j-1) ) * 2.0_RP &
                                                + ( QTRC(KE,IS,j+2)+QTRC(KE,IS,j-2) ) &
                                                ) * (1.0_RP / 13.0_RP)
          end do
          !$acc end kernels

       else
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS+1, KE-1
             qv_diff(k,i,j) = QTRC(k,i,j) - ( ( QTRC(k,i,j)                                             ) * 3.0_RP &
                                            + ( QTRC(k,i+1,j)+QTRC(k,i-1,j)+QTRC(k,i,j+1)+QTRC(k,i,j-1) ) * 2.0_RP &
                                            + ( QTRC(k,i+2,j)+QTRC(k,i-2,j)+QTRC(k,i,j+2)+QTRC(k,i,j-2) ) &
                                            + ( QTRC(k+1,i,j)+QTRC(k-1,i,j)                             ) * 2.0_RP &
                                            ) * (1.0_RP / 19.0_RP)
          enddo
          enddo
          enddo
          !$acc end kernels

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j  = JS, JE
          do i  = IS, IE
             qv_diff(KS,i,j) = QTRC(KS,i,j) - ( ( QTRC(KS,i,j)                                                ) * 7.0_RP &
                                              + ( QTRC(KS,i+1,j)+QTRC(KS,i-1,j)+QTRC(KS,i,j+1)+QTRC(KS,i,j-1) ) * 2.0_RP &
                                              + ( QTRC(KS,i+2,j)+QTRC(KS,i-2,j)+QTRC(KS,i,j+2)+QTRC(KS,i,j-2) ) &
                                              ) * (1.0_RP / 19.0_RP)
             qv_diff(KE,i,j) = QTRC(KE,i,j) - ( ( QTRC(KE,i,j)                                                ) * 7.0_RP &
                                              + ( QTRC(KE,i+1,j)+QTRC(KE,i-1,j)+QTRC(KE,i,j+1)+QTRC(KE,i,j-1) ) * 2.0_RP &
                                              + ( QTRC(KE,i+2,j)+QTRC(KE,i-2,j)+QTRC(KE,i,j+2)+QTRC(KE,i,j-2) ) &
                                              ) * (1.0_RP / 19.0_RP)
          end do
          end do
          !$acc end kernels

       end if

       call PROF_rapend  ("NumFilter_Main", 3)

       call PROF_rapstart("NumFilter_Comm", 3)

       call COMM_vars8(qv_diff, I_COMM_QV_DIFF)
       call COMM_wait (qv_diff, I_COMM_QV_DIFF)

       call PROF_rapend  ("NumFilter_Comm", 3)

    end if

    if ( is_qv ) then

       if ( ND_USE_RS ) then

          call PROF_rapstart("NumFilter_Main", 3)

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS-1, JE+2
          do i = max(IS-1,1), min(IE+2,IA)
          do k = KS, KE
             qv_diff(k,i,j) = QTRC(k,i,j) - REF_qv(k,i,j)
          enddo
          enddo
          enddo
          !$acc end kernels

          call PROF_rapend  ("NumFilter_Main", 3)

       endif

       call calc_numdiff( work, iwork,      & ! (out)
                          qv_diff,          & ! (in)
                          TwoD,             & ! (in)
                          ND_LAPLACIAN_NUM, & ! (in)
                          0, 0, 0, KE,      & ! (in)
                          I_COMM_NUMDIFF_Q )

    else ! not qv

       call calc_numdiff( work, iwork,      & ! (out)
                          QTRC,             & ! (in)
                          TwoD,             & ! (in)
                          ND_LAPLACIAN_NUM, & ! (in)
                          0, 0, 0, KE,      & ! (in)
                          I_COMM_NUMDIFF_Q )

    endif ! QV or not?


    call PROF_rapstart("NumFilter_Main", 3)

    ! integrated over the faces, on the inner points and the halos at the lateral boundaries of the domain
    !$omp parallel do private(i,j,k,ii,jj,v) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    !$acc loop independent collapse(3) private(ii,jj,v)
    do j = jb0, jb1
    do i = ib0, ib1
    do k = 1, KA
       ii = min( max( i, IS ), IE )
       jj = min( max( j, JS ), JE )
       if ( KS <= k .and. k <= KE-1 ) then
          v = work(k,ii,jj,ZDIR,iwork) * nd_coef_fdz(k) &
            * 0.5_RP * ( DENS(k+1,ii,jj)+DENS(k,ii,jj) )
          num_diff_q(k,i,j,ZDIR) = v * GSQRT(k,i,j,I_XYW) * AREAZ_XY(i,j)
       else if ( k == KS-1 ) then
          v = work(KS-1,ii,jj,ZDIR,iwork) * nd_coef_fdz(KS-1) &
            * DENS(KS,ii,jj)
          num_diff_q(k,i,j,ZDIR) = v * GSQRT(k,i,j,I_XYW) * AREAZ_XY(i,j)
       else if ( k == KE ) then
          v = work(KE  ,ii,jj,ZDIR,iwork) * nd_coef_fdz(KE  ) &
            * DENS(KE,ii,jj)
          num_diff_q(k,i,j,ZDIR) = v * GSQRT(k,i,j,I_XYW) * AREAZ_XY(i,j)
       else
          num_diff_q(k,i,j,ZDIR) = 0.0_RP
       end if
       if ( KS <= k .and. k <= KE ) then
          if ( .not. TwoD ) then
             v = work(k,ii,jj,XDIR,iwork) * nd_coef_fdx(ii) &
               * 0.5_RP * ( DENS(k,ii+1,jj)+DENS(k,ii,jj) )
             if ( k == KS ) v = v * ND_SFC_FACT
             if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
             num_diff_q(k,i,j,XDIR) = v * AREAX_UYZ(k,i,j)
          end if
          v = work(k,ii,jj,YDIR,iwork) * nd_coef_fdy(jj) &
            * 0.5_RP * ( DENS(k,ii,jj+1)+DENS(k,ii,jj) )
          if ( k == KS ) v = v * ND_SFC_FACT
          if ( k == KS+1 ) v = v * (1.0_RP + ND_SFC_FACT) * 0.5_RP
          num_diff_q(k,i,j,YDIR) = v * AREAY_XVZ(k,i,j)
       else
          if ( .not. TwoD ) num_diff_q(k,i,j,XDIR) = 0.0_RP
          num_diff_q(k,i,j,YDIR) = 0.0_RP
       end if
    enddo
    enddo
    enddo
    !$acc end kernels

    call PROF_rapend  ("NumFilter_Main", 3)

    call PROF_rapstart("NumFilter_Comm", 3)

    call COMM_vars8( num_diff_q(:,:,:,ZDIR), I_COMM_QTRC_Z )
    if ( .not. TwoD ) &
    call COMM_vars8( num_diff_q(:,:,:,XDIR), I_COMM_QTRC_X )
    call COMM_vars8( num_diff_q(:,:,:,YDIR), I_COMM_QTRC_Y )

    call COMM_wait ( num_diff_q(:,:,:,ZDIR), I_COMM_QTRC_Z, .false. )
    if ( .not. TwoD ) &
    call COMM_wait ( num_diff_q(:,:,:,XDIR), I_COMM_QTRC_X, .false. )
    call COMM_wait ( num_diff_q(:,:,:,YDIR), I_COMM_QTRC_Y, .false. )

    call PROF_rapend  ("NumFilter_Comm", 3)

    !$acc wait
    !$acc end data

    return
  end subroutine ATMOS_DYN_fvm_numfilter_flux_q

  !-----------------------------------------------------------------------------
  !> Apply the numerical filter to the prognostic variables (EVAL_TYPE_NUMFILTER = 'FILTER')
  !!
  !! The fluxes of the filter are calculated from the state given (as ATMOS_DYN_fvm_numfilter_flux)
  !! in a local array, and each variable is updated with the divergence of its flux times dt.
  !! The fluxes are returned with the metric factors, in the form of the mass flux of the large step:
  !! mflx_nf (DENS) and tflx_nf (RHOT) at the faces of the divergence, ZDIR: (KS-1:KE,IS:IE,JS:JE),
  !! XDIR: (KS:KE,IS-1:IE,JS:JE) and not in 2-D, YDIR: (KS:KE,IS:IE,JS-1:JE); momflx_nf
  !! (direction, MOMZ/MOMX/MOMY) only if hist_momflx, in the form of the momentum flux of the short
  !! step (the flux in the direction of the momentum is stored with the index shifted by -1),
  !! and zero where it is not calculated.
  !! The mass flux is zero at the lateral boundary faces of a non-periodic domain (BND_W, BND_E,
  !! BND_S, BND_N), where the mass flux prescribed by the large step is kept, as with 'TENDENCY'.
  !! The flux of rho*theta is the diffusive flux of the potential temperature plus the mass flux times
  !! the potential temperature at the face (the arithmetic mean of the two cells, before the filter),
  !! as the advective flux of rho*theta with 'TENDENCY' includes the mass flux of the filter: a
  !! uniform potential temperature stays uniform.
  !! The group of the exchanges (DYN_numfilter_apply) must be declared in the setup: the argument
  !! apply of ATMOS_DYN_fvm_numfilter_set_vid.
  subroutine ATMOS_DYN_fvm_apply_numfilter( &
      DENS, MOMZ, MOMX, MOMY, RHOT,                      & ! (inout)
      mflx_nf, tflx_nf, momflx_nf,                       & ! (out)
      CDZ, CDX, CDY, FDZ, FDX, FDY,                      & ! (in)
      RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
      TwoD, BND_W, BND_E, BND_S, BND_N, DT,              & ! (in)
      GSQRT, MAPF, REF_dens, REF_pott,                   & ! (in)
      ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, & ! (in)
      hist_momflx                                        ) ! (in)
      use scale_prc, only: &
         PRC_abort
      implicit none

      real(RP), intent(inout)  :: DENS(KA,IA,JA)
      real(RP), intent(inout)  :: MOMZ(KA,IA,JA)
      real(RP), intent(inout)  :: MOMX(KA,IA,JA)
      real(RP), intent(inout)  :: MOMY(KA,IA,JA)
      real(RP), intent(inout)  :: RHOT(KA,IA,JA)
      real(RP), intent(out) :: mflx_nf  (KA,IA,JA,3)   !< mass flux of the filter (as mflx of the large step)
      real(RP), intent(out) :: tflx_nf  (KA,IA,JA,3)   !< flux of rho*theta of the filter (as tflx of the large step)
      real(RP), intent(out) :: momflx_nf(KA,IA,JA,3,3) !< momentum flux of the filter (direction, MOMZ/MOMX/MOMY); set only if hist_momflx
      real(RP), intent(in)  :: CDZ(KA)
      real(RP), intent(in)  :: CDX(IA)
      real(RP), intent(in)  :: CDY(JA)
      real(RP), intent(in)  :: FDZ(KA-1)
      real(RP), intent(in)  :: FDX(IA-1)
      real(RP), intent(in)  :: FDY(JA-1)
      real(RP), intent(in)  :: RCDZ(KA)
      real(RP), intent(in)  :: RCDX(IA)
      real(RP), intent(in)  :: RCDY(JA)
      real(RP), intent(in)  :: RFDZ(KA-1)
      real(RP), intent(in)  :: RFDX(IA-1)
      real(RP), intent(in)  :: RFDY(JA-1)

      logical,  intent(in)  :: TwoD
      logical,  intent(in)  :: BND_W !< the western boundary of a non-periodic domain
      logical,  intent(in)  :: BND_E !< the eastern boundary of a non-periodic domain
      logical,  intent(in)  :: BND_S !< the southern boundary of a non-periodic domain
      logical,  intent(in)  :: BND_N !< the northern boundary of a non-periodic domain
      real(RP), intent(in)  :: dt

      real(RP), intent(in)  :: GSQRT   (KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
      real(RP), intent(in)  :: MAPF    (IA,JA,2,I_XY_MAX)   !< map factor

      real(RP), intent(in)  :: REF_dens(KA,IA,JA)
      real(RP), intent(in)  :: REF_pott(KA,IA,JA)

      real(RP), intent(in)  :: ND_COEF
      integer,  intent(in)  :: ND_LAPLACIAN_NUM
      real(RP), intent(in)  :: ND_SFC_FACT
      logical,  intent(in)  :: ND_USE_RS
      logical,  intent(in)  :: hist_momflx !< return the momentum flux (momflx_nf)

      real(RP) :: flux_nf(KA,IA,JA,5,3) ! fluxes of the filter (as num_diff)
      real(RP) :: flux_wk(KA,IA,JA,3)   ! momentum flux, not returned
      real(RP) :: POTT(KA,IA,JA)        ! potential temperature before the filter

      integer :: k, i, j
      !-----------------------------------------------------------

      if ( .not. apply_ready ) then
         LOG_ERROR("ATMOS_DYN_fvm_apply_numfilter",*) 'the exchanges of the filter are not declared: ', &
                                                      'call ATMOS_DYN_fvm_numfilter_set_vid with apply = .true. before the setup'
         call PRC_abort
      end if

      !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT) &
      !$acc      copyout(mflx_nf, tflx_nf) &
      !$acc      copyin(CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
      !$acc             GSQRT, MAPF, REF_dens, REF_pott, RMAPF) &
      !$acc      create(flux_nf, flux_wk, POTT)
      ! momflx_nf is on the device of the caller only if it is used
      !$acc data copyout(momflx_nf) if(hist_momflx)

#ifdef DEBUG
      !$omp parallel workshare
      !$acc kernels async
      flux_nf(:,:,:,:,:) = UNDEF
      !$acc end kernels
      !$omp end parallel workshare
#endif

      ! all the fluxes are calculated from the state before the filter
      call numfilter_flux_main( &
         flux_nf,                                          &
         DENS, MOMZ, MOMX, MOMY, RHOT,                     &
         CDZ, CDX, CDY, FDZ, FDX, FDY,                     &
         TwoD, dt,                                         &
         REF_dens, REF_pott,                               &
         ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, &
         I_COMM_APPLY, I_COMM_DENS_DIFF,                   &
         DENS, .false.                                     )

      ! the potential temperature at the cells next to the faces of the divergence, before any update
      ! (the halos of DENS and RHOT are valid)
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = JS-1, JE+1
      do i = max(IS-1,1), min(IE+1,IA)
      do k = KS, KE
         POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
      end do
      end do
      end do
      !$acc end kernels

      ! Each update uses only the fluxes of its own variable (and POTT for RHOT), so the order does not matter.
      call fvm_FluxDiv_xyz_flux( mflx_nf, flux_nf, I_DENS, GSQRT, TwoD )
      call fvm_FluxDiv_xyz_bnd ( mflx_nf, BND_W, BND_E, BND_S, BND_N, TwoD )
      call fvm_FluxDiv_xyz_div ( DENS, mflx_nf, RCDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt )

      call fvm_FluxDiv_xyz_flux( tflx_nf, flux_nf, I_RHOT, GSQRT, TwoD )
      call fvm_FluxDiv_xyz_pott( tflx_nf, mflx_nf, POTT, TwoD )
      call fvm_FluxDiv_xyz_div ( RHOT, tflx_nf, RCDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt )

      if ( hist_momflx ) then
         ! the momentum flux is zero where it is not calculated (it is accumulated over the whole array)
         !$omp parallel workshare
         !$acc kernels async
         momflx_nf(:,:,:,:,:) = 0.0_RP
         !$acc end kernels
         !$omp end parallel workshare
         call fvm_add_FluxDiv_xyw( MOMZ, flux_nf, I_MOMZ, RFDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt, momflx_nf(:,:,:,:,ZDIR) )
         call fvm_add_FluxDiv_uyz( MOMX, flux_nf, I_MOMX, RCDZ, RFDX, RCDY, GSQRT, MAPF, TwoD, dt, momflx_nf(:,:,:,:,XDIR) )
         call fvm_add_FluxDiv_xvz( MOMY, flux_nf, I_MOMY, RCDZ, RCDX, RFDY, GSQRT, MAPF, TwoD, dt, momflx_nf(:,:,:,:,YDIR) )
      else
         call fvm_add_FluxDiv_xyw( MOMZ, flux_nf, I_MOMZ, RFDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt, flux_wk )
         call fvm_add_FluxDiv_uyz( MOMX, flux_nf, I_MOMX, RCDZ, RFDX, RCDY, GSQRT, MAPF, TwoD, dt, flux_wk )
         call fvm_add_FluxDiv_xvz( MOMY, flux_nf, I_MOMY, RCDZ, RCDX, RFDY, GSQRT, MAPF, TwoD, dt, flux_wk )
      end if

      !$acc wait
      !$acc end data
      !$acc end data

      return
   end subroutine ATMOS_DYN_fvm_apply_numfilter

  !-----------------------------------------------------------------------------
  !> The largest modulus of the eigenvalues of one explicit step of the vertical numerical filter, per unit
  !! coefficient (ND_COEF = 1), on the vertical grid (issue #4018)
  !!
  !! The step of the filter of the order ND_LAPLACIAN_NUM (see ATMOS_DYN_fvm_numfilter_flux) in a flat column of
  !! uniform density, from its definition: the derivative of order 2 ND_LAPLACIAN_NUM - 1 by nested differences on the
  !! grid of the variable, mirrored about its first and last levels, the flux scaled with the spacing at its position
  !! to the power 2 ND_LAPLACIAN_NUM, and its divergence over the cell of the variable. It does not use the
  !! coefficients of this module (it may be called before ATMOS_DYN_fvm_numfilter_setup). eig_c: the variables at the
  !! full levels (DENS, RHOT, MOMX, MOMY and the tracers; the fluxes at the faces KS to KE-1, scaled with FDZ),
  !! eig_w: MOMZ (at the faces KS to KE-1; the fluxes at the levels KS+1 to KE-1, scaled with CDZ; 0 for KMAX = 2).
  !! CZ and FZ: the positions of the centres and the faces, for the spacings across the mirror levels (issue #4049).
  !! Both are about 1 on a uniform grid of many layers (smaller in short columns, e.g. 0.5 and 0 for KMAX = 2); where the spacing changes within the stencil they grow, asymptotically as
  !! ((1 + r) / 2)^(2 ND_LAPLACIAN_NUM - 1) at a jump of the thickness by the ratio r (issue #4018).
  !! See ATMOS_DYN_fvm_numfilter_stab_ratio for the stability condition.
  !! For the orders that the filter does not support (odd orders of 5 and more) both are -1.
  !! By the power iteration in double precision (host only), for KMAX = KE - KS + 1 >= 2.
  subroutine ATMOS_DYN_fvm_numfilter_eigmax_z( &
       KA, KS, KE,           &
       CDZ, FDZ,             &
       CZ, FZ,               &
       ND_LAPLACIAN_NUM,     &
       eig_c, eig_w          )
    implicit none
    integer,  intent(in)  :: KA, KS, KE
    real(RP), intent(in)  :: CDZ(KA)
    real(RP), intent(in)  :: FDZ(KA-1)
    real(RP), intent(in)  :: CZ(KA)
    real(RP), intent(in)  :: FZ(0:KA)
    integer,  intent(in)  :: ND_LAPLACIAN_NUM
    real(RP), intent(out) :: eig_c
    real(RP), intent(out) :: eig_w

    integer, parameter :: NITER = 300 ! the iterations of the power iteration

    real(DP) :: c(KE-KS+1) ! the thicknesses of the levels KS to KE, divided by the largest
    real(DP) :: f(KE-KS)   ! the distances of the levels (the faces KS to KE-1), divided by the same
    real(DP) :: x(KE-KS+1), y(KE-KS+1)
    real(DP) :: cb, ct     ! the cells KS and KE of the grid mirrored about them (numfilter_mirror_dz), divided by the same
    real(DP) :: fb, ft     ! the distances across the faces KS and KE-1 (MOMZ; numfilter_mirror_dz), divided by the same
    real(RP) :: cb_r, ct_r, fb_r, ft_r
    real(DP) :: dmax, nrm, eig
    integer  :: n, nv, ko, k, it
    !---------------------------------------------------------------------------

    eig_c = -1.0_RP
    eig_w = -1.0_RP
    if ( ND_LAPLACIAN_NUM < 1 .or. ( mod(ND_LAPLACIAN_NUM,2) == 1 .and. ND_LAPLACIAN_NUM > 3 ) ) return

    n = KE - KS + 1
    dmax = real( maxval( CDZ(KS:KE) ), DP )
    do k = 1, n
       c(k) = real( CDZ(KS+k-1), DP ) / dmax
    end do
    do k = 1, n-1
       f(k) = real( FDZ(KS+k-1), DP ) / dmax
    end do
    call numfilter_mirror_dz( KA, KS, KE, CDZ, CZ, FZ, cb_r, ct_r, fb_r, ft_r )
    cb = real( cb_r, DP ) / dmax
    ct = real( ct_r, DP ) / dmax
    fb = real( fb_r, DP ) / dmax
    ft = real( ft_r, DP ) / dmax

    do ko = 0, 1
       nv = n - ko ! the number of the points of the variable
       eig = 0.0_DP
       if ( nv >= 2 ) then
          ! a start vector close to the mode of two grids, with a small perturbation
          do k = 1, nv
             x(k) = real( (-1)**k, DP ) * ( 1.0_DP + 0.01_DP * real( mod(7*k,5), DP ) )
          end do
          nrm = sqrt( sum( x(1:nv)**2 ) )
          x(1:nv) = x(1:nv) / nrm
          do it = 1, NITER
             if ( ko == 0 ) then
                call numfilter_eig_op_c( n, c, f, cb, ct, ND_LAPLACIAN_NUM, x, y )
             else
                call numfilter_eig_op_w( n, c, f, fb, ft, ND_LAPLACIAN_NUM, x(1:nv), y(1:nv) )
             end if
             nrm = sqrt( sum( y(1:nv)**2 ) )
             eig = nrm ! x is normalized
             if ( .not. ( nrm > 0.0_DP ) ) exit
             x(1:nv) = y(1:nv) / nrm
          end do
       end if
       if ( ko == 0 ) then
          eig_c = real( eig, RP )
       else
          eig_w = real( eig, RP )
       end if
    end do

    return
  end subroutine ATMOS_DYN_fvm_numfilter_eigmax_z

  !-----------------------------------------------------------------------------
  !> The measure of the stability of the explicit step of the numerical filter (issue #4018):
  !! ND_COEF ( eig + nh max(1, ND_SFC_FACT) )
  !!
  !! eig is the largest modulus of the eigenvalues of the vertical filter per unit coefficient
  !! (ATMOS_DYN_fvm_numfilter_eigmax_z: max(eig_c, eig_w) for the dynamical variables, eig_c for the tracers), nh the
  !! number of the horizontal directions (1 in 2-D, TwoD; 2 otherwise), each with the largest modulus 1 of a uniform
  !! grid, increased by ND_SFC_FACT > 1 (the factor of the horizontal fluxes at the lowest level).
  !! The step of the filter is damping (the condition of the description of the dynamics, ND_COEF < 1 in 1-D and
  !! 1/3 in 3-D on uniform grids) if the result is smaller than 1; the forward step of the filter alone is unstable
  !! above 2 (lower in combination with the Runge-Kutta steps at large acoustic Courant numbers). An estimate: a flat
  !! column of uniform density, with uniform horizontal grids; for the orders 4 and more (ND_LAPLACIAN_NUM >= 4, n >= 8 in the description) on stretched grids leave a
  !! margin (the transient growth of the non-normal step)
  pure function ATMOS_DYN_fvm_numfilter_stab_ratio( &
       ND_COEF, eig, TwoD, ND_SFC_FACT ) result(ratio)
    implicit none
    real(RP), intent(in) :: ND_COEF
    real(RP), intent(in) :: eig
    logical,  intent(in) :: TwoD
    real(RP), intent(in) :: ND_SFC_FACT
    real(RP) :: ratio

    real(RP) :: nh
    !---------------------------------------------------------------------------

    if ( TwoD ) then
       nh = 1.0_RP
    else
       nh = 2.0_RP
    end if
    ratio = ND_COEF * ( eig + nh * max( 1.0_RP, ND_SFC_FACT ) )

    return
  end function ATMOS_DYN_fvm_numfilter_stab_ratio

  !-- private subroutines ---------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !> ATMOS_DYN_fvm_numfilter_eigmax_z: the change by one step (per unit coefficient and time step) of a variable at
  !! the full levels 1 to n (x), from the definition of the filter: the derivative of order 2 lap - 1 at the faces
  !! 1 to n-1 (the face k between the levels k and k+1) of x mirrored about its first and last levels on the grid
  !! mirrored about them (the data of the fourth derivatives at the faces odd about these levels; the cells 1 and n of
  !! that grid cb and ct, as in numfilter_setup_coef), the flux scaled with f^(2 lap), zero at the boundaries, and its
  !! divergence over c
  subroutine numfilter_eig_op_c( n, c, f, cb, ct, lap, x, y )
    implicit none
    integer,  intent(in)  :: n
    real(DP), intent(in)  :: c(n), f(n-1)
    real(DP), intent(in)  :: cb, ct ! the cells 1 and n of the mirrored grid (numfilter_mirror_dz)
    integer,  intent(in)  :: lap
    real(DP), intent(in)  :: x(n)
    real(DP), intent(out) :: y(n)

    integer, parameter :: NH = 3 ! the width of the mirrored halo

    real(DP) :: p(1-NH:n+NH), ce(1-NH:n+NH), fe(1-NH:n-1+NH)
    real(DP) :: a(1-NH:n-1+NH), b(n-1), fl(0:n)
    real(DP) :: g(3), l(2), h1(4), h2(3), h3(2)
    real(DP) :: sg
    integer  :: nf, k, m, r, it, niter
    !---------------------------------------------------------------------------

    nf = n - 1
    do k = 1-NH, n+NH
       ! the levels: even about the levels 1 and n (the cells 1 and n of the mirrored grid: cb, ct; issue #4049)
       r = modulo( k-1, 2*nf )
       if ( r > nf ) r = 2*nf - r
       p(k)  = x(1+r)
       if ( r == 0 ) then
          ce(k) = cb
       else if ( r == nf ) then
          ce(k) = ct
       else
          ce(k) = c(1+r)
       end if
    end do
    do k = 1-NH, nf+NH
       ! the faces
       r = modulo( k-1, 2*nf )
       if ( r >= nf ) r = 2*nf - 1 - r
       fe(k) = f(1+r)
    end do

    ! the first (odd lap) or the third derivative (even lap) at the faces
    do k = 1, nf
       if ( mod(lap,2) == 1 ) then
          b(k) = ( p(k+1) - p(k) ) / fe(k)
       else
          do m = 1, 3 ! the faces k-1, k, k+1
             g(m) = ( p(k+m-1) - p(k+m-2) ) / fe(k+m-2)
          end do
          do m = 1, 2 ! the levels k, k+1
             l(m) = ( g(m+1) - g(m) ) / ce(k+m-1)
          end do
          b(k) = ( l(2) - l(1) ) / fe(k)
       end if
    end do
    if ( mod(lap,2) == 1 ) then
       niter = ( lap - 1 ) / 2
    else
       niter = lap / 2 - 1
    end if

    ! the fourth derivatives of the data at the faces, odd about the levels 1 and n
    do it = 1, niter
       do k = 1-NH, nf+NH
          r = modulo( k-1, 2*nf )
          if ( r < nf ) then
             a(k) = b(1+r)
          else
             a(k) = - b(2*nf-r)
          end if
       end do
       do k = 1, nf
          do m = 1, 4 ! the levels k-1 to k+2
             h1(m) = ( a(k+m-2) - a(k+m-3) ) / ce(k+m-2)
          end do
          do m = 1, 3 ! the faces k-1 to k+1
             h2(m) = ( h1(m+1) - h1(m) ) / fe(k+m-2)
          end do
          do m = 1, 2 ! the levels k, k+1
             h3(m) = ( h2(m+1) - h2(m) ) / ce(k+m-1)
          end do
          b(k) = ( h3(2) - h3(1) ) / fe(k)
       end do
    end do

    ! the fluxes and their divergence
    sg = - real( (-1)**mod(lap+1,2), DP ) / 4.0_DP**lap
    fl(0) = 0.0_DP
    fl(n) = 0.0_DP
    do k = 1, nf
       fl(k) = sg * f(k)**(2*lap) * b(k)
    end do
    do k = 1, n
       y(k) = - ( fl(k) - fl(k-1) ) / c(k)
    end do

    return
  end subroutine numfilter_eig_op_c

  !-----------------------------------------------------------------------------
  !> ATMOS_DYN_fvm_numfilter_eigmax_z: the change by one step (per unit coefficient and time step) of MOMZ at the
  !! faces 1 to n-1 (x; n >= 3), from the definition of the filter: the derivative of order 2 lap - 1 at the levels 2
  !! to n-1, the first (odd lap) or the third derivative (even lap) of x mirrored about its first and last faces,
  !! then the fourth derivatives of these data odd about the faces 1 and n-1, all on the grid mirrored about them (the
  !! thicknesses c(2) to c(n-1) of the levels between the faces reflected about them, the distances of the levels
  !! f(2) to f(n-2) inside and fb, ft across the faces 1 and n-1, as in numfilter_setup_coef; issue #4056: before,
  !! the third derivative used c(1), c(n), f(1), f(n-1)), the flux scaled with c^(2 lap), zero at the levels 1 and n,
  !! and its divergence over f
  subroutine numfilter_eig_op_w( n, c, f, fb, ft, lap, x, y )
    implicit none
    integer,  intent(in)  :: n
    real(DP), intent(in)  :: c(n), f(n-1)
    real(DP), intent(in)  :: fb, ft ! the distances across the faces 1 and n-1 (numfilter_mirror_dz)
    integer,  intent(in)  :: lap
    real(DP), intent(in)  :: x(n-1)
    real(DP), intent(out) :: y(n-1)

    real(DP) :: we(0:n), g1(n), g2(n-1), dd(2:n-1)
    real(DP) :: e(-1:n+1), h1(0:n), h2(n), h3(n-1)
    real(DP) :: cm(0:n+1), fm(0:n), fl(n)
    real(DP) :: sg
    integer  :: np, k, r, it, niter
    !---------------------------------------------------------------------------

    np = n - 2 ! the inner levels 2 to n-1
    ! x mirrored about its first and last faces
    do k = 0, n
       r = modulo( k-1, 2*np )
       if ( r > np ) r = 2*np - r
       we(k) = x(1+r)
    end do

    ! the spacings of the mirrored grid: cm(k) between the faces k-1 and k, fm(k) between the levels k and k+1
    do k = 0, n+1
       r = modulo( k-2, 2*np )
       if ( r >= np ) r = 2*np - 1 - r
       cm(k) = c(2+r)
    end do
    ! as numfilter_setup_coef: the distances f of the levels inside, twice the distances of the levels 2 and n-1
    ! from the faces 1 and n-1 across these faces (issue #4049), then mirrored (fm(0) after fm(2): n = 3)
    do k = 2, n-2
       fm(k) = f(k)
    end do
    fm(1)   = fb
    fm(n-1) = ft
    fm(0)   = fm(2)
    fm(n)   = fm(n-2)

    if ( mod(lap,2) == 1 ) then
       do k = 2, n-1
          dd(k) = ( we(k) - we(k-1) ) / c(k)
       end do
       niter = lap / 2
    else
       ! the third derivative on the mirrored grid (cm(1) = c(2), cm(n) = c(n-1), fm(1) = fb, fm(n-1) = ft;
       ! issue #4056: before, c(1), c(n), f(1), f(n-1) of the real grid)
       do k = 1, n
          g1(k) = ( we(k) - we(k-1) ) / cm(k)
       end do
       do k = 1, n-1
          g2(k) = ( g1(k+1) - g1(k) ) / fm(k)
       end do
       do k = 2, n-1
          dd(k) = ( g2(k) - g2(k-1) ) / c(k)
       end do
       niter = lap / 2 - 1
    end if

    do it = 1, niter
       ! the data odd about the faces 1 and n-1
       do k = -1, n+1
          r = modulo( k-2, 2*np )
          if ( r < np ) then
             e(k) = dd(2+r)
          else
             e(k) = - dd(1+2*np-r)
          end if
       end do
       do k = 0, n
          h1(k) = ( e(k+1) - e(k) ) / fm(k)
       end do
       do k = 1, n
          h2(k) = ( h1(k) - h1(k-1) ) / cm(k)
       end do
       do k = 1, n-1
          h3(k) = ( h2(k+1) - h2(k) ) / fm(k)
       end do
       do k = 2, n-1
          dd(k) = ( h3(k) - h3(k-1) ) / cm(k)
       end do
    end do

    ! the fluxes at the levels and their divergence
    sg = - real( (-1)**mod(lap+1,2), DP ) / 4.0_DP**lap
    fl(1) = 0.0_DP
    fl(n) = 0.0_DP
    do k = 2, n-1
       fl(k) = sg * c(k)**(2*lap) * dd(k)
    end do
    do k = 1, n-1
       y(k) = - ( fl(k+1) - fl(k) ) / f(k)
    end do

    return
  end subroutine numfilter_eig_op_w

  !-----------------------------------------------------------------------------
  !> Stop if the IDs vid to vid+n-1 of the exchanges of a routine are out of range
  subroutine check_vid( routine_name, vid, n )
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_get_vsize_max
    implicit none
    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: vid
    integer,          intent(in) :: n
    !---------------------------------------------------------------------------

    if ( vid < 1 .or. vid + n - 1 > COMM_get_vsize_max() ) then
       LOG_ERROR(routine_name,*) 'the IDs of the exchanges of the numerical filter (argument vid to vid+N-1) are out of range'
       LOG_ERROR_CONT(*) 'vid, N, COMM_vsize_max: ', vid, n, COMM_get_vsize_max()
       call PRC_abort
    end if

    return
  end subroutine check_vid

  !-----------------------------------------------------------------------------
  !> Stop if the IDs of the exchanges are not set
  subroutine check_vid_set( routine_name )
    use scale_prc, only: &
       PRC_abort
    implicit none
    character(len=*), intent(in) :: routine_name
    !---------------------------------------------------------------------------

    if ( .not. vid_set ) then
       LOG_ERROR(routine_name,*) 'the IDs of the exchanges are not set: call ATMOS_DYN_fvm_numfilter_set_vid first'
       call PRC_abort
    end if

    return
  end subroutine check_vid_set

  !-----------------------------------------------------------------------------
  subroutine calc_numdiff(&
       work, iwork,       &
       data,              &
       TwoD,              &
       nd_laplacian_num,  &
       KO, IO, JO, KEE,   &
       vid                )
    use scale_prc, only: PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    implicit none
    
    real(RP), intent(out) :: work(KA,IA,JA,3,2)
    integer,  intent(out) :: iwork
    real(RP), intent(in)  :: data(KA,IA,JA)
    logical,  intent(in)  :: TwoD
    integer,  intent(in)  :: nd_laplacian_num
    integer,  intent(in)  :: KO
    integer,  intent(in)  :: IO
    integer,  intent(in)  :: JO
    integer,  intent(in)  :: KEE
    integer,  intent(in)  :: vid !< the first of the three IDs of the halo exchanges (vid to vid+2)

    integer :: i_in, i_out, i_tmp
    integer :: no
    integer :: ho4_itr_num
    !-----------------------------------------------------------------------------

    call PROF_rapstart("NumFilter_Main", 3)

    !$acc data copyout(work) copyin(data)

    if (mod(nd_laplacian_num,2)==0) then
      call calc_diff3( work(:,:,:,:,1), & ! (out)
                       data,           & ! (in)
                       TwoD,           & ! (in)
                       KO, IO, JO )      ! (in)
      ho4_itr_num = nd_laplacian_num / 2
    else if (mod(nd_laplacian_num,2)==1 .and. nd_laplacian_num <= 3) then
      call calc_diff1( work(:,:,:,:,1), & ! (out)
                       data,           & ! (in)
                       TwoD,           & ! (in)
                       KO, IO, JO )      ! (in)      
      ho4_itr_num = nd_laplacian_num / 2 + 1
    else
      LOG_ERROR('calc_numdiff',*) 'Numerical filter with nd_laplacian_num=', nd_laplacian_num
      LOG_ERROR_CONT(*) 'is not supported. Check!'
      call PRC_abort    
    end if

    call PROF_rapend  ("NumFilter_Main", 3)

    !###########################################################################
    ! High order coefficients
    !###########################################################################

    i_in  = 1
    i_out = 2

    if ( ho4_itr_num >= 2 ) call check_vid( "calc_numdiff", vid, 3 )

    do no = 2, ho4_itr_num

       call PROF_rapstart("NumFilter_Comm", 3)

       call COMM_vars8( work(:,:,:,ZDIR,i_in),  vid   )
       if ( .not. TwoD ) &
       call COMM_vars8( work(:,:,:,XDIR,i_in),  vid+1 )
       call COMM_vars8( work(:,:,:,YDIR,i_in),  vid+2 )

       call COMM_wait ( work(:,:,:,ZDIR,i_in),  vid   )
       if ( .not. TwoD ) &
       call COMM_wait ( work(:,:,:,XDIR,i_in),  vid+1 )
       call COMM_wait ( work(:,:,:,YDIR,i_in),  vid+2 )

       call PROF_rapend  ("NumFilter_Comm", 3)

       call PROF_rapstart("NumFilter_Main", 3)

       call calc_diff4( work(:,:,:,:,i_out), & ! (out)
                        work(:,:,:,:,i_in),  & ! (in)
                        CNZ4(:,:,1+KO),      & ! (in)
                        CNX4(:,:,1+IO),      & ! (in)
                        CNY4(:,:,1+JO),      & ! (in)
                        TwoD,                & ! (in)
                        KO,                  & ! (in)
                        KEE                  ) ! (in)

       call PROF_rapend  ("NumFilter_Main", 3)

       ! swap pointer target
       i_tmp = i_in
       i_in  = i_out
       i_out = i_tmp
    enddo

    iwork = i_in

    !$acc end data

    return
  end subroutine calc_numdiff

  !-----------------------------------------------------------------------------
  subroutine calc_diff1( &
    diff,                &
    phi,                 &
    TwoD,                &
    KO, IO, JO           )

    implicit none
   
    real(RP), intent(out) :: diff(KA,IA,JA,3)
    real(RP), intent(in ) :: phi(KA,IA,JA)
    logical,  intent(in ) :: TwoD
    integer , intent(in ) :: KO
    integer , intent(in ) :: IO
    integer , intent(in ) :: JO

    integer :: kee
    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copyout(diff) copyin(phi)

    KEE = KE-KO

    if ( KO == 0 ) then

      !$omp parallel default(none) private(i,j,k)  &
      !$omp shared(JS,JE,IS,IE,KS,KE,phi,diff,CNZ1)

      !$omp do OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE-1
#ifdef DEBUG
         call CHECK( __LINE__, phi(k+1,i,j) )
         call CHECK( __LINE__, phi(k  ,i,j) )
#endif
         diff(k,i,j,ZDIR) = CNZ1(k,1) * ( phi(k+1,i,j) - phi(k,i,j) )
      enddo
      enddo
      enddo
      !$acc end kernels
      !$omp end do nowait
      !$omp do OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
         ! in this order, so that the halos copy rows already set (KMAX = 2; issue #3871)
         diff(KS-1,i,j,ZDIR) = - diff(KS  ,i,j,ZDIR)
         diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
         diff(KS-2,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
         diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
         diff(KE+2,i,j,ZDIR) = 0.0_RP
      end do
      end do
      !$acc end kernels
      !$omp end do nowait
      !$omp end parallel 
    else ! K0=1

      !$omp parallel default(none) private(i,j,k) &
      !$omp shared(JS,JE,IS,IE,KS,KE,phi,diff,CNZ1)

      !$omp do OMP_SCHEDULE_ collapse(2) 
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = KS+1, KE-1
#ifdef DEBUG
         call CHECK( __LINE__, phi(k  ,i,j) )
         call CHECK( __LINE__, phi(k-1,i,j) )
#endif
         diff(k,i,j,ZDIR) = CNZ1(k,2) * ( phi(k,i,j) - phi(k-1,i,j) )
      enddo
      enddo
      enddo
      !$acc end kernels
      !$omp end do nowait
      if ( KE - KS >= 2 ) then
         ! w (phi) is mirrored about its first and last levels, KS and KE-1: phi(KS-1) = phi(KS+1) and
         ! phi(KE) = phi(KE-2) (issue #3971), so that diff is odd about the faces KS+1/2 and KE-1/2.
         ! The rows KS and KE and the halos are filled by the negation of the mirrored rows, as in calc_diff3 and
         ! calc_diff4, whose coefficients CNZ4(:,:,2) assume this oddness.
         !$omp do OMP_SCHEDULE_ collapse(2)
         !$acc kernels async
         do j = JS, JE
         do i = IS, IE
            ! the rows before the halos, which copy them, in this order (KMAX = 3; issue #3871)
            diff(KS  ,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
            diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
            diff(KS-1,i,j,ZDIR) = - diff(KS+2,i,j,ZDIR)
            diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
            diff(KS-2,i,j,ZDIR) = - diff(KS+3,i,j,ZDIR)
            diff(KE+2,i,j,ZDIR) = - diff(KE-3,i,j,ZDIR)
         end do
         end do
         !$acc end kernels
         !$omp end do nowait
      else
         ! KMAX = 2: no inner level of MOMZ
         !$omp do OMP_SCHEDULE_ collapse(2)
         !$acc kernels async
         do j = JS, JE
         do i = IS, IE
         do k = KS-2, KE+2
            diff(k,i,j,ZDIR) = 0.0_RP
         end do
         end do
         end do
         !$acc end kernels
         !$omp end do nowait
      end if
      !$omp end parallel 
    end if


    !$omp parallel default(none) private(i,j,k)                   &
    !$omp shared(IO,IS,IE,JO,JS,JE,KS,KE,KA,KEE,phi,diff,CNX1,CNY1,TwoD)

    if ( .not. TwoD ) then

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KEE
#ifdef DEBUG
          call CHECK( __LINE__, phi(k,i+1-IO,j) )
          call CHECK( __LINE__, phi(k,i  -IO,j) )
#endif
          diff(k,i,j,XDIR) = CNX1(i,1+IO) * ( phi(k,i+1-IO,j) - phi(k,i-IO,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
          diff(   1:KS-1,i,j,XDIR) = 0.0_RP
          diff(KE+1:KA  ,i,j,XDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
       !$omp end do

    end if

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KEE
#ifdef DEBUG
      call CHECK( __LINE__, phi(k,i,j+1-JO) )
      call CHECK( __LINE__, phi(k,i,j  -JO) )
#endif
      diff(k,i,j,YDIR) = CNY1(j,1+JO) * ( phi(k,i,j+1-JO) - phi(k,i,j-JO) )
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp end do nowait
    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
      diff(   1:KS-1,i,j,YDIR) = 0.0_RP
      diff(KE+1:KA  ,i,j,YDIR) = 0.0_RP
    enddo
    enddo
    !$acc end kernels
    !$omp end do nowait

    !$omp end parallel

    !$acc end data

    return
  end subroutine calc_diff1

  !-----------------------------------------------------------------------------
  subroutine calc_diff3( &
       diff,             &
       phi,              &
       TwoD,             &
       KO, IO, JO        )
    implicit none
    
    real(RP), intent(out) :: diff(KA,IA,JA,3)
    real(RP), intent(in ) :: phi(KA,IA,JA)
    logical,  intent(in ) :: TwoD
    integer , intent(in ) :: KO
    integer , intent(in ) :: IO
    integer , intent(in ) :: JO

    integer :: kee
    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copyout(diff) copyin(phi)

    KEE = KE-KO

    if ( KO == 0 ) then

       !$omp parallel default(none) private(i,j,k)  &
       !$omp shared(JS,JE,IS,IE,KS,KE,phi,diff,CNZ3)

       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS+1, KE-2
#ifdef DEBUG
          call CHECK( __LINE__, phi(k+2,i,j) )
          call CHECK( __LINE__, phi(k+1,i,j) )
          call CHECK( __LINE__, phi(k  ,i,j) )
          call CHECK( __LINE__, phi(k-1,i,j) )
#endif
          diff(k,i,j,ZDIR) = ( + CNZ3(1,k+1,1) * phi(k+2,i,j) &
                               - CNZ3(2,k+1,1) * phi(k+1,i,j) &
                               + CNZ3(3,k+1,1) * phi(k  ,i,j) &
                               - CNZ3(1,k  ,1) * phi(k-1,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       ! The rows at the boundaries are computed before the halos, which copy the rows
       ! (KMAX = 2 and 3: the halos copy the rows at KE-1 and KE-2; issue #3871).
       if ( KE - KS >= 2 ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
#ifdef DEBUG
             call CHECK( __LINE__, phi(KS+2,i,j) )
             call CHECK( __LINE__, phi(KS+1,i,j) )
             call CHECK( __LINE__, phi(KS,i,j) )
             call CHECK( __LINE__, phi(KE,i,j) )
             call CHECK( __LINE__, phi(KE-1,i,j) )
             call CHECK( __LINE__, phi(KE-2,i,j) )
#endif
             diff(KS,i,j,ZDIR) = ( + CNZ3(1,KS+1,1) * phi(KS+2,i,j) &
                                   - CNZ3(2,KS+1,1) * phi(KS+1,i,j) &
                                   + CNZ3(3,KS+1,1) * phi(KS  ,i,j) &
                                   - CNZ3(1,KS  ,1) * phi(KS+1,i,j) )
             diff(KE-1,i,j,ZDIR) = ( + CNZ3(1,KE  ,1) * phi(KE-1,i,j) &
                                     - CNZ3(2,KE  ,1) * phi(KE  ,i,j) &
                                     + CNZ3(3,KE  ,1) * phi(KE-1,i,j) &
                                     - CNZ3(1,KE-1,1) * phi(KE-2,i,j) )
             diff(KS-1,i,j,ZDIR) = - diff(KS  ,i,j,ZDIR)
             diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
             diff(KS-2,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
             diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
             diff(KE+2,i,j,ZDIR) = 0.0_RP
          end do
          end do
          !$acc end kernels
          !$omp end do nowait
       else
          ! KMAX = 2: the single face KS+1/2, with the mirror values phi(KS-1) = phi(KS+1) and
          ! phi(KE+1) = phi(KE-1) on both sides (the row at KE-1 with phi(KE-2) = phi(KS-1) replaced).
          ! CNZ3(3,KS+1,1) is the bottom mirror value set in the setup; the loop for the inner levels is empty.
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
#ifdef DEBUG
             call CHECK( __LINE__, phi(KE,i,j) )
             call CHECK( __LINE__, phi(KE-1,i,j) )
#endif
             diff(KS,i,j,ZDIR) = ( + CNZ3(1,KE  ,1) * phi(KE-1,i,j) &
                                   - CNZ3(2,KE  ,1) * phi(KE  ,i,j) &
                                   + CNZ3(3,KS+1,1) * phi(KE-1,i,j) &
                                   - CNZ3(1,KS  ,1) * phi(KE  ,i,j) )
             diff(KS-1,i,j,ZDIR) = - diff(KS  ,i,j,ZDIR)
             diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
             diff(KS-2,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
             diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
             diff(KE+2,i,j,ZDIR) = 0.0_RP
          end do
          end do
          !$acc end kernels
          !$omp end do nowait
       end if
       !$omp end parallel 
    else ! K0=1

       !$omp parallel default(none) private(i,j,k) &
       !$omp shared(JS,JE,IS,IE,KS,KE,phi,diff,CNZ3)

       !$omp do OMP_SCHEDULE_ collapse(2) 
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS+2, KE-2
#ifdef DEBUG
          call CHECK( __LINE__, phi(k+1,i,j) )
          call CHECK( __LINE__, phi(k  ,i,j) )
          call CHECK( __LINE__, phi(k-1,i,j) )
          call CHECK( __LINE__, phi(k-2,i,j) )
#endif
          diff(k,i,j,ZDIR) = ( + CNZ3(1,k  ,2) * phi(k+1,i,j) &
                               - CNZ3(2,k  ,2) * phi(k  ,i,j) &
                               + CNZ3(3,k  ,2) * phi(k-1,i,j) &
                               - CNZ3(1,k-1,2) * phi(k-2,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
       ! w (phi) is mirrored about its first and last levels, KS and KE-1: phi(KS-1) = phi(KS+1) and
       ! phi(KE) = phi(KE-2) (issue #3971), with the spacings of the grid mirrored about them in CNZ3(:,:,2)
       ! (issue #4056), and diff is odd about the faces KS+1/2 and KE-1/2 (see calc_diff1).
       ! The rows at the boundaries are computed before the halos, which copy the rows in this order
       ! (KMAX <= 5: the halos copy the rows at KS+1 to KE-1 and other halos; issue #3871).
       if ( KE - KS >= 3 ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
#ifdef DEBUG
             call CHECK( __LINE__, phi(KS+2,i,j) )
             call CHECK( __LINE__, phi(KS+1,i,j) )
             call CHECK( __LINE__, phi(KS  ,i,j) )
             call CHECK( __LINE__, phi(KE-1,i,j) )
             call CHECK( __LINE__, phi(KE-2,i,j) )
             call CHECK( __LINE__, phi(KE-3,i,j) )
#endif
             diff(KS+1,i,j,ZDIR) = ( + CNZ3(1,KS+1,2) * phi(KS+2,i,j) &
                                     - CNZ3(2,KS+1,2) * phi(KS+1,i,j) &
                                     + CNZ3(3,KS+1,2) * phi(KS  ,i,j) &
                                     - CNZ3(1,KS  ,2) * phi(KS+1,i,j) )
             diff(KE-1,i,j,ZDIR) = ( + CNZ3(1,KE-1,2) * phi(KE-2,i,j) &
                                     - CNZ3(2,KE-1,2) * phi(KE-1,i,j) &
                                     + CNZ3(3,KE-1,2) * phi(KE-2,i,j) &
                                     - CNZ3(1,KE-2,2) * phi(KE-3,i,j) )
             diff(KS  ,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
             diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
             diff(KS-1,i,j,ZDIR) = - diff(KS+2,i,j,ZDIR)
             diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
             diff(KS-2,i,j,ZDIR) = - diff(KS+3,i,j,ZDIR)
             diff(KE+2,i,j,ZDIR) = - diff(KE-3,i,j,ZDIR)
          end do
          end do
          !$acc end kernels
          !$omp end do nowait
       else if ( KE - KS == 2 ) then
          ! KMAX = 3: the single inner row KS+1 = KE-1, with the mirror values phi(KS-1) = phi(KS+1)
          ! and phi(KE) = phi(KE-2) = phi(KS) (as in the rows at KS+1 and KE-1 for a larger KMAX)
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
#ifdef DEBUG
             call CHECK( __LINE__, phi(KS+1,i,j) )
             call CHECK( __LINE__, phi(KS  ,i,j) )
#endif
             diff(KS+1,i,j,ZDIR) = ( + CNZ3(1,KS+1,2) * phi(KS  ,i,j) &
                                     - CNZ3(2,KS+1,2) * phi(KS+1,i,j) &
                                     + CNZ3(3,KS+1,2) * phi(KS  ,i,j) &
                                     - CNZ3(1,KS  ,2) * phi(KS+1,i,j) )
             diff(KS  ,i,j,ZDIR) = - diff(KS+1,i,j,ZDIR)
             diff(KE  ,i,j,ZDIR) = - diff(KE-1,i,j,ZDIR)
             diff(KS-1,i,j,ZDIR) = - diff(KS+2,i,j,ZDIR)
             diff(KE+1,i,j,ZDIR) = - diff(KE-2,i,j,ZDIR)
             diff(KS-2,i,j,ZDIR) = - diff(KS+3,i,j,ZDIR)
             diff(KE+2,i,j,ZDIR) = - diff(KE-3,i,j,ZDIR)
          end do
          end do
          !$acc end kernels
          !$omp end do nowait
       else
          ! KMAX = 2: no inner level of MOMZ
          !$omp do OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS-2, KE+2
             diff(k,i,j,ZDIR) = 0.0_RP
          end do
          end do
          end do
          !$acc end kernels
          !$omp end do nowait
       end if
       !$omp end parallel 
    end if

    if ( .not. TwoD ) then
       if ( IO == 0 ) then
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(JS,JE,IS,IE,KS,KEE,phi,diff,CNX3)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KEE
#ifdef DEBUG
             call CHECK( __LINE__, phi(k,i+2,j) )
             call CHECK( __LINE__, phi(k,i+1,j) )
             call CHECK( __LINE__, phi(k,i  ,j) )
             call CHECK( __LINE__, phi(k,i-1,j) )
#endif
             diff(k,i,j,XDIR) = ( + CNX3(1,i+1,1) * phi(k,i+2,j) &
                                  - CNX3(2,i+1,1) * phi(k,i+1,j) &
                                  + CNX3(3,i+1,1) * phi(k,i  ,j) &
                                  - CNX3(1,i  ,1) * phi(k,i-1,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
       else
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(JS,JE,IS,IE,KS,KEE,phi,diff,CNX3)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KEE
#ifdef DEBUG
             call CHECK( __LINE__, phi(k,i+1,j) )
             call CHECK( __LINE__, phi(k,i  ,j) )
             call CHECK( __LINE__, phi(k,i-1,j) )
             call CHECK( __LINE__, phi(k,i-2,j) )
#endif
             diff(k,i,j,XDIR) = ( + CNX3(1,i  ,2) * phi(k,i+1,j) &
                                  - CNX3(2,i  ,2) * phi(k,i  ,j) &
                                  + CNX3(3,i  ,2) * phi(k,i-1,j) &
                                  - CNX3(1,i-1,2) * phi(k,i-2,j) )
          enddo
          enddo
          enddo
          !$acc end kernels
       end if

       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
          diff(   1:KS-1,i,j,XDIR) = 0.0_RP
          diff(KE+1:KA  ,i,j,XDIR) = 0.0_RP
       enddo
       enddo
       !$acc end kernels
    end if

    if ( JO == 0 ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ &
       !$omp shared(JS,JE,IS,IE,KS,KEE,phi,diff,CNY3)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KEE
#ifdef DEBUG
          call CHECK( __LINE__, phi(k,i,j+2) )
          call CHECK( __LINE__, phi(k,i,j+1) )
          call CHECK( __LINE__, phi(k,i,j  ) )
          call CHECK( __LINE__, phi(k,i,j-1) )
#endif
          diff(k,i,j,YDIR) = ( + CNY3(1,j+1,1) * phi(k,i,j+2) &
                               - CNY3(2,j+1,1) * phi(k,i,j+1) &
                               + CNY3(3,j+1,1) * phi(k,i,j  ) &
                               - CNY3(1,j  ,1) * phi(k,i,j-1) )
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ &
       !$omp shared(JS,JE,IS,IE,KS,KEE,phi,diff,CNY3)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KEE
#ifdef DEBUG
          call CHECK( __LINE__, phi(k,i,j+1) )
          call CHECK( __LINE__, phi(k,i,j  ) )
          call CHECK( __LINE__, phi(k,i,j-1) )
          call CHECK( __LINE__, phi(k,i,j-2) )
#endif
          diff(k,i,j,YDIR) = ( + CNY3(1,j  ,2) * phi(k,i,j+1) &
                               - CNY3(2,j  ,2) * phi(k,i,j  ) &
                               + CNY3(3,j  ,2) * phi(k,i,j-1) &
                               - CNY3(1,j-1,2) * phi(k,i,j-2) )
       enddo
       enddo
       enddo
       !$acc end kernels
    end if

    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
       diff(   1:KS-1,i,j,YDIR) = 0.0_RP
       diff(KE+1:KA  ,i,j,YDIR) = 0.0_RP
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    return
  end subroutine calc_diff3

  !-----------------------------------------------------------------------------
  subroutine calc_diff4( &
       num_diff_pt1, &
       num_diff_pt0, &
       CNZ4,         &
       CNX4,         &
       CNY4,         &
       TwoD,         &
       KO,           &
       k1            )
    implicit none

    real(RP), intent(out) :: num_diff_pt1(KA,IA,JA,3)
    real(RP), intent(in)  :: num_diff_pt0(KA,IA,JA,3)
    real(RP), intent(in)  :: CNZ4(5,KA)
    real(RP), intent(in)  :: CNX4(5,IA)
    real(RP), intent(in)  :: CNY4(5,JA)
    logical,  intent(in)  :: TwoD
    integer,  intent(in)  :: KO !< 0: at the full levels; 1: at the half levels (MOMZ)
    integer,  intent(in)  :: k1

    integer :: i, j, k
    !---------------------------------------------------------------------------

    !$acc data copyout(num_diff_pt1) copyin(num_diff_pt0, CNZ4, CNX4, CNY4)

    !$omp parallel private(i,j,k) 

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
       call CHECK( __LINE__, CNZ4(1,k) )
       call CHECK( __LINE__, CNZ4(2,k) )
       call CHECK( __LINE__, CNZ4(3,k) )
       call CHECK( __LINE__, CNZ4(4,k) )
       call CHECK( __LINE__, CNZ4(5,k) )
       call CHECK( __LINE__, num_diff_pt0(k+2,i,j,ZDIR) )
       call CHECK( __LINE__, num_diff_pt0(k+1,i,j,ZDIR) )
       call CHECK( __LINE__, num_diff_pt0(k  ,i,j,ZDIR) )
       call CHECK( __LINE__, num_diff_pt0(k-1,i,j,ZDIR) )
       call CHECK( __LINE__, num_diff_pt0(k-2,i,j,ZDIR) )
#endif
       num_diff_pt1(k,i,j,ZDIR) = &
                     ( CNZ4(1,k) * num_diff_pt0(k+2,i,j,ZDIR) &
                     - CNZ4(2,k) * num_diff_pt0(k+1,i,j,ZDIR) &
                     + CNZ4(3,k) * num_diff_pt0(k  ,i,j,ZDIR) &
                     - CNZ4(4,k) * num_diff_pt0(k-1,i,j,ZDIR) &
                     + CNZ4(5,k) * num_diff_pt0(k-2,i,j,ZDIR) )
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp end do nowait
    if ( KO == 0 ) then
       ! odd about the levels KS and KE (the mirror of the variable about its first and last levels)
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
          ! in this order, so that the halos copy rows already set (KMAX = 2; issue #3871)
          num_diff_pt1(KS-1,i,j,ZDIR) = - num_diff_pt1(KS  ,i,j,ZDIR)
          num_diff_pt1(KE  ,i,j,ZDIR) = - num_diff_pt1(KE-1,i,j,ZDIR)
          num_diff_pt1(KS-2,i,j,ZDIR) = - num_diff_pt1(KS+1,i,j,ZDIR)
          num_diff_pt1(KE+1,i,j,ZDIR) = - num_diff_pt1(KE-2,i,j,ZDIR)
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
    else if ( KE - KS >= 2 ) then
       ! KO = 1: odd about the faces KS+1/2 and KE-1/2, as in calc_diff1 and calc_diff3 (w mirrored about its
       ! first and last levels, KS and KE-1; issue #3971); the row KS computed above is replaced.
       ! In this order, so that the halos copy rows already set (KMAX = 3)
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
          num_diff_pt1(KS  ,i,j,ZDIR) = - num_diff_pt1(KS+1,i,j,ZDIR)
          num_diff_pt1(KE  ,i,j,ZDIR) = - num_diff_pt1(KE-1,i,j,ZDIR)
          num_diff_pt1(KS-1,i,j,ZDIR) = - num_diff_pt1(KS+2,i,j,ZDIR)
          num_diff_pt1(KE+1,i,j,ZDIR) = - num_diff_pt1(KE-2,i,j,ZDIR)
          num_diff_pt1(KS-2,i,j,ZDIR) = - num_diff_pt1(KS+3,i,j,ZDIR)
          num_diff_pt1(KE+2,i,j,ZDIR) = - num_diff_pt1(KE-3,i,j,ZDIR)
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
    else
       ! KO = 1, KMAX = 2: no inner level of MOMZ
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS-2, KE+2
          num_diff_pt1(k,i,j,ZDIR) = 0.0_RP
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
    end if

    if ( .not. TwoD ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, K1
#ifdef DEBUG
          call CHECK( __LINE__, CNX4(1,i) )
          call CHECK( __LINE__, CNX4(2,i) )
          call CHECK( __LINE__, CNX4(3,i) )
          call CHECK( __LINE__, CNX4(4,i) )
          call CHECK( __LINE__, CNX4(5,i) )
          call CHECK( __LINE__, num_diff_pt0(k,i-2,j,XDIR) )
          call CHECK( __LINE__, num_diff_pt0(k,i+1,j,XDIR) )
          call CHECK( __LINE__, num_diff_pt0(k,i  ,j,XDIR) )
          call CHECK( __LINE__, num_diff_pt0(k,i-1,j,XDIR) )
          call CHECK( __LINE__, num_diff_pt0(k,i-2,j,XDIR) )
#endif
          num_diff_pt1(k,i,j,XDIR) = &
                    ( CNX4(1,i) * num_diff_pt0(k,i+2,j,XDIR) &
                    - CNX4(2,i) * num_diff_pt0(k,i+1,j,XDIR) &
                    + CNX4(3,i) * num_diff_pt0(k,i  ,j,XDIR) &
                    - CNX4(4,i) * num_diff_pt0(k,i-1,j,XDIR) &
                    + CNX4(5,i) * num_diff_pt0(k,i-2,j,XDIR) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
    end if

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, K1
#ifdef DEBUG
       call CHECK( __LINE__, CNY4(1,j) )
       call CHECK( __LINE__, CNY4(2,j) )
       call CHECK( __LINE__, CNY4(3,j) )
       call CHECK( __LINE__, CNY4(4,j) )
       call CHECK( __LINE__, CNY4(5,j) )
       call CHECK( __LINE__, num_diff_pt0(k,i,j-2,YDIR) )
       call CHECK( __LINE__, num_diff_pt0(k,i,j+1,YDIR) )
       call CHECK( __LINE__, num_diff_pt0(k,i,j  ,YDIR) )
       call CHECK( __LINE__, num_diff_pt0(k,i,j-1,YDIR) )
       call CHECK( __LINE__, num_diff_pt0(k,i,j-2,YDIR) )
#endif
       num_diff_pt1(k,i,j,YDIR) = &
                    ( CNY4(1,j) * num_diff_pt0(k,i,j+2,YDIR) &
                    - CNY4(2,j) * num_diff_pt0(k,i,j+1,YDIR) &
                    + CNY4(3,j) * num_diff_pt0(k,i,j  ,YDIR) &
                    - CNY4(4,j) * num_diff_pt0(k,i,j-1,YDIR) &
                    + CNY4(5,j) * num_diff_pt0(k,i,j-2,YDIR) )
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp end do nowait

    !$omp end parallel

    !$acc end data

    return
  end subroutine calc_diff4

  !-----------------------------------------------------------------------------
  ! fvm_FluxDiv_xyz_* and fvm_add_FluxDiv_*: MAPF is used at the cell of var, and 1/MAPF at the faces is RMAPF of
  ! scale_atmos_dyn_fvm_metric, which must have been set up with the same MAPF.

  !-----------------------------------------------------------------------------
  !> The flux of a variable at the cell center (DENS, RHOT) with the metric factors (rho*vel*GSQRT/mapf for DENS),
  !! defined only at the faces of the divergence: ZDIR (KS-1:KE,IS:IE,JS:JE; zero at KS-1 and KE),
  !! XDIR (KS:KE,IS-1:IE,JS:JE; not in 2-D), YDIR (KS:KE,IS:IE,JS-1:JE)
  subroutine fvm_FluxDiv_xyz_flux( &
    flux_tmp, flux, i_var, GSQRT, TwoD )
    implicit none
    real(RP), intent(out) :: flux_tmp(KA,IA,JA,3)
    real(RP), intent(in)  :: flux(KA,IA,JA,5,3)
    integer,  intent(in)  :: i_var
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    logical,  intent(in)  :: TwoD

    integer :: i, j, k
    !---------------------------------------------

    !$acc data copyin(flux, GSQRT, RMAPF) copyout(flux_tmp)

    !$omp parallel private(i,j,k)

    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,ZDIR) )
#endif
      flux_tmp(k,i,j,ZDIR) = GSQRT(k,i,j,I_XYW) * flux(k,i,j,i_var,ZDIR) * RMAPF(i,j,1,I_XY) * RMAPF(i,j,2,I_XY)
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp workshare
    !$acc kernels async
    flux_tmp(KS-1,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$acc kernels async
    flux_tmp(KE  ,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$omp end workshare

    if ( .not. TwoD ) then
       !$omp do collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS-1, IE
       do k = KS, KE
#ifdef DEBUG
         call CHECK( __LINE__, flux(k,i,j,i_var,XDIR) )
#endif
         flux_tmp(k,i,j,XDIR) = GSQRT(k,i,j,I_UYZ) * RMAPF(i,j,2,I_UY) * flux(k,i,j,i_var,XDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    !$omp do collapse(2)
    !$acc kernels async
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,YDIR) )
#endif
      flux_tmp(k,i,j,YDIR) = GSQRT(k,i,j,I_XVZ) * RMAPF(i,j,1,I_XV) * flux(k,i,j,i_var,YDIR)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp end parallel

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_FluxDiv_xyz_flux

  !-----------------------------------------------------------------------------
  !> Update a variable at the cell center with the divergence of its flux (with the metric factors;
  !! fvm_FluxDiv_xyz_flux) times dt
  subroutine fvm_FluxDiv_xyz_div( &
    var, flux_tmp, RCDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt )
    implicit none
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in)    :: flux_tmp(KA,IA,JA,3)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RCDX(IA)
    real(RP), intent(in)    :: RCDY(JA)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)    :: MAPF(IA,JA,2,I_XY_MAX)    !< map factor
    logical,  intent(in)    :: TwoD
    real(RP), intent(in)    :: dt

    integer :: i, j, k
    real(RP) :: tend_h, tend_v
    !---------------------------------------------

    !$acc data copy(var) copyin(flux_tmp, RCDZ, RCDX, RCDY, GSQRT, MAPF)

    !$omp parallel do private(i,j,k,tend_h,tend_v) collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      tend_v =  - (flux_tmp(k,i,j,ZDIR) - flux_tmp(k-1,i,j,ZDIR)) * RCDZ(k)
      tend_h =  - (flux_tmp(k,i,j,YDIR) - flux_tmp(k,i,j-1,YDIR)) * RCDY(j)
      if (.not. TwoD) tend_h =  tend_h - (flux_tmp(k,i,j,XDIR) - flux_tmp(k,i-1,j,XDIR)) * RCDX(i)
      var(k,i,j) = var(k,i,j) + dt  * ( tend_v + tend_h ) * MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) / GSQRT(k,i,j,I_XYZ)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_FluxDiv_xyz_div

  !-----------------------------------------------------------------------------
  !> Set the flux (fvm_FluxDiv_xyz_flux) to zero at the lateral boundary faces of a non-periodic domain
  !! (used for the mass flux: the flux prescribed at these faces is kept)
  subroutine fvm_FluxDiv_xyz_bnd( &
    flux_tmp, BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: flux_tmp(KA,IA,JA,3)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: i, j, k
    !---------------------------------------------

    !$acc data copy(flux_tmp)

    if ( .not. TwoD ) then
       if ( BND_W ) then
          !$omp parallel do private(j,k)
          !$acc kernels async
          do j = JS, JE
          do k = KS, KE
             flux_tmp(k,IS-1,j,XDIR) = 0.0_RP
          end do
          end do
          !$acc end kernels
       end if
       if ( BND_E ) then
          !$omp parallel do private(j,k)
          !$acc kernels async
          do j = JS, JE
          do k = KS, KE
             flux_tmp(k,IE,j,XDIR) = 0.0_RP
          end do
          end do
          !$acc end kernels
       end if
    end if
    if ( BND_S ) then
       !$omp parallel do private(i,k)
       !$acc kernels async
       do i = IS, IE
       do k = KS, KE
          flux_tmp(k,i,JS-1,YDIR) = 0.0_RP
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do private(i,k)
       !$acc kernels async
       do i = IS, IE
       do k = KS, KE
          flux_tmp(k,i,JE,YDIR) = 0.0_RP
       end do
       end do
       !$acc end kernels
    end if

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_FluxDiv_xyz_bnd

  !-----------------------------------------------------------------------------
  !> Add the mass flux times the potential temperature at the face (the arithmetic mean of the two cells)
  !! to the flux of rho*theta (fvm_FluxDiv_xyz_flux), at the faces where the mass flux is not zero:
  !! ZDIR (KS:KE-1,IS:IE,JS:JE), XDIR (KS:KE,IS-1:IE,JS:JE; not in 2-D), YDIR (KS:KE,IS:IE,JS-1:JE)
  subroutine fvm_FluxDiv_xyz_pott( &
    flux_tmp, mflx, POTT, TwoD )
    implicit none
    real(RP), intent(inout) :: flux_tmp(KA,IA,JA,3)
    real(RP), intent(in)    :: mflx(KA,IA,JA,3)
    real(RP), intent(in)    :: POTT(KA,IA,JA)
    logical,  intent(in)    :: TwoD

    integer :: i, j, k
    !---------------------------------------------

    !$acc data copy(flux_tmp) copyin(mflx, POTT)

    !$omp parallel private(i,j,k)

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
      flux_tmp(k,i,j,ZDIR) = flux_tmp(k,i,j,ZDIR) + mflx(k,i,j,ZDIR) * 0.5_RP * ( POTT(k+1,i,j) + POTT(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp end do nowait

    if ( .not. TwoD ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS-1, IE
       do k = KS, KE
         flux_tmp(k,i,j,XDIR) = flux_tmp(k,i,j,XDIR) + mflx(k,i,j,XDIR) * 0.5_RP * ( POTT(k,i+1,j) + POTT(k,i,j) )
       enddo
       enddo
       enddo
       !$acc end kernels
       !$omp end do nowait
    end if

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
      flux_tmp(k,i,j,YDIR) = flux_tmp(k,i,j,YDIR) + mflx(k,i,j,YDIR) * 0.5_RP * ( POTT(k,i,j+1) + POTT(k,i,j) )
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp end do

    !$omp end parallel

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_FluxDiv_xyz_pott

  !-----------------------------------------------------------------------------
  !> Update a momentum with the divergence of its flux times dt, and return the flux with the metric factors
  !! (flux_tmp; the flux in the direction of the momentum is stored with the index shifted by -1); only
  !! the elements of flux_tmp at the faces of the divergence are set, and the others are kept
  subroutine fvm_add_FluxDiv_xyw( var, flux, i_var, RFDZ, RCDX, RCDY, GSQRT, MAPF, TwoD, dt, flux_tmp )
    implicit none
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in) :: flux(KA,IA,JA,5,3)
    integer,  intent(in) :: i_var
    real(RP), intent(in) :: RFDZ(KA-1)
    real(RP), intent(in) :: RCDX(IA)
    real(RP), intent(in) :: RCDY(JA)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)  :: MAPF(IA,JA,2,I_XY_MAX)    !< map factor
    logical, intent(in) :: TwoD
    real(RP), intent(in) :: dt
    real(RP), intent(inout) :: flux_tmp(KA,IA,JA,3) !< momentum flux with the metric factors (direction)

    integer :: i, j, k
    real(RP) :: tend_h, tend_v
    !---------------------------------------------

    !$acc data copy(var, flux_tmp) copyin(flux, RFDZ, RCDX, RCDY, GSQRT, MAPF, RMAPF)

    !$omp parallel private(i,j,k,tend_h,tend_v)

    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS+1, KE-1
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,ZDIR) )
#endif
      flux_tmp(k-1,i,j,ZDIR) = GSQRT(k,i,j,I_XYZ) * flux(k,i,j,i_var,ZDIR) * RMAPF(i,j,1,I_XY) * RMAPF(i,j,2,I_XY)
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp workshare
    !$acc kernels async
    flux_tmp(KS-1,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$acc kernels async
    flux_tmp(KE-1,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$omp end workshare

    if ( .not. TwoD ) then
       !$omp do collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS-1, IE
       do k = KS, KE-1
#ifdef DEBUG
         call CHECK( __LINE__, flux(k,i,j,i_var,XDIR) )
#endif
         flux_tmp(k,i,j,XDIR) = GSQRT(k,i,j,I_UYW) * RMAPF(i,j,2,I_UY) * flux(k,i,j,i_var,XDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    !$omp do collapse(2)
    !$acc kernels async
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,YDIR) )
#endif
      flux_tmp(k,i,j,YDIR) = GSQRT(k,i,j,I_XVW) * RMAPF(i,j,1,I_XV) * flux(k,i,j,i_var,YDIR)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
      tend_v =  - (flux_tmp(k,i,j,ZDIR) - flux_tmp(k-1,i,j,ZDIR)) * RFDZ(k)
      tend_h =  - (flux_tmp(k,i,j,YDIR) - flux_tmp(k,i,j-1,YDIR)) * RCDY(j)
      if (.not. TwoD) tend_h =  tend_h - (flux_tmp(k,i,j,XDIR) - flux_tmp(k,i-1,j,XDIR)) * RCDX(i)
      var(k,i,j) = var(k,i,j) + dt  * ( tend_v + tend_h ) * MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) / GSQRT(k,i,j,I_XYW)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp end parallel

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_add_FluxDiv_xyw


  !-----------------------------------------------------------------------------
  !> Update a momentum with the divergence of its flux times dt, and return the flux with the metric factors
  !! (flux_tmp; the flux in the direction of the momentum is stored with the index shifted by -1); only
  !! the elements of flux_tmp at the faces of the divergence are set, and the others are kept
  subroutine fvm_add_FluxDiv_uyz( var, flux, i_var, RCDZ, RFDX, RCDY, GSQRT, MAPF, TwoD, dt, flux_tmp )
    implicit none
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in) :: flux(KA,IA,JA,5,3)
    integer,  intent(in) :: i_var
    real(RP), intent(in) :: RCDZ(KA)
    real(RP), intent(in) :: RFDX(IA-1)
    real(RP), intent(in) :: RCDY(JA)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)  :: MAPF(IA,JA,2,I_XY_MAX)    !< map factor
    logical, intent(in) :: TwoD
    real(RP), intent(in) :: dt
    real(RP), intent(inout) :: flux_tmp(KA,IA,JA,3) !< momentum flux with the metric factors (direction)

    integer :: i, j, k
    integer :: iee
    real(RP) :: tend_h, tend_v
    !---------------------------------------------

    ! MOMX is not updated at the eastern boundary of a non-periodic domain (IEH = IE - 1), except in 2-D,
    ! where it is updated at IS as in the short step (IEH = IE - 1 = 0 if PRC_PERIODIC_X = .false.)
    iee = min(IE,IEH)
    if ( TwoD ) iee = IE

    !$acc data copy(var, flux_tmp) copyin(flux, RCDZ, RFDX, RCDY, GSQRT, MAPF, RMAPF)

    !$omp parallel private(i,j,k,tend_h,tend_v)

    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,ZDIR) )
#endif
      flux_tmp(k,i,j,ZDIR) = GSQRT(k,i,j,I_UYW) * flux(k,i,j,i_var,ZDIR) * RMAPF(i,j,1,I_UY) * RMAPF(i,j,2,I_UY)
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp workshare
    !$acc kernels async
    flux_tmp(KS-1,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$acc kernels async
    flux_tmp(KE  ,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$omp end workshare

    if ( .not. TwoD ) then
       !$omp do collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE+1
       do k = KS, KE
#ifdef DEBUG
         call CHECK( __LINE__, flux(k,i,j,i_var,XDIR) )
#endif
         flux_tmp(k,i-1,j,XDIR) = GSQRT(k,i,j,I_XYZ) * RMAPF(i,j,2,I_XY) * flux(k,i,j,i_var,XDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    !$omp do collapse(2)
    !$acc kernels async
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,YDIR) )
#endif
      flux_tmp(k,i,j,YDIR) = GSQRT(k,i,j,I_UVZ) * RMAPF(i,j,1,I_UV) * flux(k,i,j,i_var,YDIR)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp do collapse(2)
    !$acc kernels async
    do j= JS, JE
    do i= IS, iee
    do k= KS, KE
      tend_v =  - (flux_tmp(k,i,j,ZDIR) - flux_tmp(k-1,i,j,ZDIR)) * RCDZ(k)
      tend_h =  - (flux_tmp(k,i,j,YDIR) - flux_tmp(k,i,j-1,YDIR)) * RCDY(j)
      if (.not. TwoD) tend_h =  tend_h - (flux_tmp(k,i,j,XDIR) - flux_tmp(k,i-1,j,XDIR)) * RFDX(i)
      var(k,i,j) = var(k,i,j) + dt  * ( tend_v + tend_h ) * MAPF(i,j,1,I_UY) * MAPF(i,j,2,I_UY) / GSQRT(k,i,j,I_UYZ)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp end parallel

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_add_FluxDiv_uyz

  !-----------------------------------------------------------------------------
  !> Update a momentum with the divergence of its flux times dt, and return the flux with the metric factors
  !! (flux_tmp; the flux in the direction of the momentum is stored with the index shifted by -1); only
  !! the elements of flux_tmp at the faces of the divergence are set, and the others are kept
  subroutine fvm_add_FluxDiv_xvz( var, flux, i_var, RCDZ, RCDX, RFDY, GSQRT, MAPF, TwoD, dt, flux_tmp )
    implicit none
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in) :: flux(KA,IA,JA,5,3)
    integer,  intent(in) :: i_var
    real(RP), intent(in) :: RCDZ(KA)
    real(RP), intent(in) :: RCDX(IA)
    real(RP), intent(in) :: RFDY(JA-1)
    real(RP), intent(in) :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in) :: MAPF(IA,JA,2,I_XY_MAX)    !< map factor
    logical,  intent(in) :: TwoD
    real(RP), intent(in) :: dt
    real(RP), intent(inout) :: flux_tmp(KA,IA,JA,3) !< momentum flux with the metric factors (direction)

    integer :: i, j, k
    real(RP) :: tend_h, tend_v
    !---------------------------------------------
 
    !$acc data copy(var, flux_tmp) copyin(flux, RCDZ, RCDX, RFDY, GSQRT, MAPF, RMAPF)

    !$omp parallel private(i,j,k,tend_h,tend_v)

    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE-1
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,ZDIR) )
#endif
      flux_tmp(k,i,j,ZDIR) = GSQRT(k,i,j,I_XVW) * flux(k,i,j,i_var,ZDIR) * RMAPF(i,j,1,I_XV) * RMAPF(i,j,2,I_XV)
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp workshare
    !$acc kernels async
    flux_tmp(KS-1,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$acc kernels async
    flux_tmp(KE  ,:,:,ZDIR) = 0.0_RP
    !$acc end kernels
    !$omp end workshare

    if ( .not. TwoD ) then
       !$omp do collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = IS-1, IE
       do k = KS, KE
#ifdef DEBUG
         call CHECK( __LINE__, flux(k,i,j,i_var,XDIR) )
#endif
         flux_tmp(k,i,j,XDIR) = GSQRT(k,i,j,I_UVZ) * RMAPF(i,j,2,I_UV) * flux(k,i,j,i_var,XDIR)
       enddo
       enddo
       enddo
       !$acc end kernels
    end if
    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, JE+1
    do i = IS, IE
    do k = KS, KE
#ifdef DEBUG
      call CHECK( __LINE__, flux(k,i,j,i_var,YDIR) )
#endif
      flux_tmp(k,i,j-1,YDIR) = GSQRT(k,i,j,I_XYZ) * RMAPF(i,j,1,I_XY) * flux(k,i,j,i_var,YDIR)
    enddo
    enddo
    enddo
    !$acc end kernels
    !$omp do collapse(2)
    !$acc kernels async
    do j = JS, min(JE,JEH)
    do i = IS, IE
    do k = KS, KE
      tend_v =  - (flux_tmp(k,i,j,ZDIR) - flux_tmp(k-1,i,j,ZDIR)) * RCDZ(k)
      tend_h =  - (flux_tmp(k,i,j,YDIR) - flux_tmp(k,i,j-1,YDIR)) * RFDY(j)
      if (.not. TwoD) &
         tend_h =  tend_h - (flux_tmp(k,i,j,XDIR) - flux_tmp(k,i-1,j,XDIR)) * RCDX(i)
      var(k,i,j) = var(k,i,j) + dt  * ( tend_v + tend_h ) * MAPF(i,j,1,I_XV) * MAPF(i,j,2,I_XV) / GSQRT(k,i,j,I_XVZ)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp end parallel

    !$acc wait
    !$acc end data

    return
  end subroutine fvm_add_FluxDiv_xvz

end module scale_atmos_dyn_fvm_numfilter
