!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics FVM velocities at the points of the momenta
!!
!! @par Description
!!          The velocities at the points of the momenta and the mass fluxes advecting the momenta,
!!          shared by the short steps that integrate the new variables of the large step
!!          (issue #3869; D = VOL_XYZ DENS, X = AREAX_UYZ MOMX,
!!          Y = AREAY_XVZ MOMY, Z = J33G AREAZ_XY MOMZ)
!!
!!          - The velocities VELX, VELY and VELZ at the points of the momenta are the momenta times
!!            the volumes of their cells divided by the masses of the cells (the means of the masses of
!!            the two cells at XYZ that a cell of a momentum spans; VELX = MOMX / DENS in 2-D), computed
!!            by ATMOS_DYN_FVM_velocity_calc once per call of the short step.
!!          - VELX at i = IA and VELY at j = JA, which are not computed locally, are exchanged with the
!!            neighbour processes (persistent exchanges of the group 'DYN_vel'; VELY only in 2-D),
!!            posted by ATMOS_DYN_FVM_velocity_post and waited for by ATMOS_DYN_FVM_velocity_wait, which
!!            gives them at the lateral boundaries of the domain from the momentum and the density there.
!!          - The time integrators with stages (RK3 and RK4) exchange them together with the state of a stage for the
!!            next stage (ATMOS_DYN_FVM_velocity_stage_init, _stage_post and _stage_wait; issue #3901): the
!!            velocities sent are computed from the inner cells before the exchange, and the next
!!            ATMOS_DYN_FVM_velocity_post and _wait exchange nothing. Not in 2-D, nor where the inner cells are not
!!            more than the halos (the cell of the velocity sent would include a halo).
!!          - mfX, mfY, mfZ are work arrays of the short step: the mass fluxes through the faces of the cells
!!            at XYZ [kg/s] that advect the momenta (X at UYZ, Y at XVZ, Z at XYW).
!!          - The FCT of the momenta of FVM-HEVE computes the velocities again from the state at the beginning of the
!!            step: after a short step with FLAG_FCT_MOMENTUM, VELX, VELY and VELZ hold those velocities.
!!
!!          The setup must be reached only through ATMOS_DYN_setup after ATMOS_DYN_finalize.
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_velocity
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
#if defined DEBUG || defined QUICKDEBUG
  use scale_const, only: &
     UNDEF  => CONST_UNDEF
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DYN_FVM_velocity_setup
  public :: ATMOS_DYN_FVM_velocity_finalize
  public :: ATMOS_DYN_FVM_velocity_calc
  public :: ATMOS_DYN_FVM_velocity_post
  public :: ATMOS_DYN_FVM_velocity_wait
  public :: ATMOS_DYN_FVM_velocity_stage_init
  public :: ATMOS_DYN_FVM_velocity_stage_post
  public :: ATMOS_DYN_FVM_velocity_stage_wait

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  ! velocities at the points of the momenta [m/s] (allocated in the setup):
  ! VELX at (u,y,z) for k = KS to KE, VELY at (x,v,z) for k = KS to KE, VELZ at (x,y,w) for k = KS to KE-1;
  ! 0 at the other levels
  real(RP), public, allocatable, target :: VELX(:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable, target :: VELY(:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable, target :: VELZ(:,:,:) ! (KA,IA,JA)

  ! work arrays of the short step (allocated in the setup), set for each block:
  ! the mass fluxes through the faces of the cells at XYZ [kg/s] (X at UYZ, Y at XVZ, Z at XYW)
  real(RP), public, allocatable :: mfX(:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable :: mfY(:,:,:) ! (KA,IA,JA)
  real(RP), public, allocatable :: mfZ(:,:,:) ! (KA,IA,JA)

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: calc_velocity_3d

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  ! the exchanges of the velocities (set in the setup), posted in the short step before the blocks and
  ! waited for before the momentum equation (x) of the first block; none is in progress between the calls
  integer,  private :: I_COMM_VELX = 1
  integer,  private :: I_COMM_VELY = 2

  ! VELX at i = IA and VELY at j = JA of the next short step have been exchanged with the state of the stage
  logical,  private :: vel_exchanged = .false.

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup: the arrays and the persistent exchanges of the velocities
  !! (the arrays of a previous setup, e.g., in the bulk jobs, are released first)
  subroutine ATMOS_DYN_FVM_velocity_setup
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8_init, &
       COMM_vars_group_init
    implicit none
    !---------------------------------------------------------------------------

    ! the arrays of a previous setup (e.g., in the bulk jobs)
    call ATMOS_DYN_FVM_velocity_finalize
    vel_exchanged = .false.

    allocate( VELX(KA,IA,JA), VELY(KA,IA,JA), VELZ(KA,IA,JA) )
    allocate( mfX(KA,IA,JA), mfY(KA,IA,JA), mfZ(KA,IA,JA) )
    ! the points that are not computed stay zero
    VELX(:,:,:) = 0.0_RP
    VELY(:,:,:) = 0.0_RP
    VELZ(:,:,:) = 0.0_RP
    mfX(:,:,:) = 0.0_RP
    mfY(:,:,:) = 0.0_RP
    mfZ(:,:,:) = 0.0_RP
    !$acc enter data copyin(VELX, VELY, VELZ, mfX, mfY, mfZ)

    ! the exchanges of VELX (3-D only) and VELY in the short step, posted together (a group).
    ! COMM_vars8_init overwrites the IDs, so set them again at each setup (e.g., in the bulk jobs)
    I_COMM_VELX = 1
    I_COMM_VELY = 2
    if ( PRC_TwoD ) then
       call COMM_vars8_init( 'VELY', VELY, I_COMM_VELY )
       call COMM_vars_group_init( 'DYN_vel', [ I_COMM_VELY ] )
    else
       call COMM_vars8_init( 'VELX', VELX, I_COMM_VELX )
       call COMM_vars8_init( 'VELY', VELY, I_COMM_VELY )
       call COMM_vars_group_init( 'DYN_vel', [ I_COMM_VELX, I_COMM_VELY ] )
    end if

    return
  end subroutine ATMOS_DYN_FVM_velocity_setup

  !-----------------------------------------------------------------------------
  !> Finalize
  !! Nothing is done if the arrays are not allocated, so it can be called more than once.
  subroutine ATMOS_DYN_FVM_velocity_finalize
    implicit none
    !---------------------------------------------------------------------------

    if ( allocated(VELX) ) then
       !$acc exit data delete(VELX, VELY, VELZ, mfX, mfY, mfZ)
       deallocate( VELX, VELY, VELZ )
       deallocate( mfX, mfY, mfZ )
    end if

    return
  end subroutine ATMOS_DYN_FVM_velocity_finalize

  !-----------------------------------------------------------------------------
  !> The velocities at the points of the momenta, from the new variables of the stage:
  !! the momentum times the volume of its cell divided by the mass of the cell, the mean of the masses
  !! of the two cells at XYZ that it spans: in the new variables, X FDX / m1(I_UY), Y FDY / m2(I_XV) and Z DZW_XYW
  !! divided by the mean of the two D.
  !! VELX at i = IA (3-D) and VELY at j = JA are not computed (ATMOS_DYN_FVM_velocity_post and _wait).
  !! The kernels are asynchronous when the input arrays are already on the device.
  subroutine ATMOS_DYN_FVM_velocity_calc( &
       MOMZ, MOMX, MOMY, DENS, &
       FDX, FDY,               &
       TwoD                    )
    use scale_atmos_dyn_fvm_metric, only: &
       RMAPF
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XYZ,   &
       RAREAX_UYZ, &
       DZW_XYW
#ifdef _OPENACC
    use openacc, only: acc_is_present
#endif
    implicit none
    real(RP), intent(in) :: MOMZ(KA,IA,JA) ! Z [kg/s]
    real(RP), intent(in) :: MOMX(KA,IA,JA) ! X [kg/s]
    real(RP), intent(in) :: MOMY(KA,IA,JA) ! Y [kg/s]
    real(RP), intent(in) :: DENS(KA,IA,JA) ! D [kg]
    real(RP), intent(in) :: FDX(IA-1)
    real(RP), intent(in) :: FDY(JA-1)
    logical,  intent(in) :: TwoD

    integer :: k, i, j
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    wait_for_host = .not. ( acc_is_present(MOMZ) .and. acc_is_present(MOMX) .and. acc_is_present(MOMY) .and. &
                            acc_is_present(DENS) .and. acc_is_present(FDY) )
    if ( .not. TwoD ) wait_for_host = wait_for_host .or. .not. acc_is_present(FDX)
#endif

    !$acc data copyin(MOMZ,MOMX,MOMY,DENS,FDY)
    !$acc data copyin(FDX) if(.not. TwoD)

    if ( TwoD ) then
       ! the cell of MOMX is that of DENS in 2-D: the views MOMX / DENS
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ &
       !$omp shared(JA,IS,KS,KE,VELX,MOMX,DENS,RAREAX_UYZ,RVOL_XYZ)
       !$acc kernels async
       do j = 1, JA
       do k = KS, KE
          VELX(k,IS,j) = ( MOMX(k,IS,j) * RAREAX_UYZ(k,IS,j) ) / ( DENS(k,IS,j) * RVOL_XYZ(k,IS,j) )
       enddo
       enddo
       !$acc end kernels

       ! not at j = JA
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IA,KS,KE,VELY,MOMY,DENS,FDY,RMAPF)
       !$acc kernels async
       do j = 1, JA-1
       do i = 1, IA
       do k = KS, KE
          VELY(k,i,j) = MOMY(k,i,j) * ( FDY(j) * RMAPF(i,j,2,I_XV) ) &
                      / ( 0.5_RP * ( DENS(k,i,j) + DENS(k,i,j+1) ) )
       enddo
       enddo
       enddo
       !$acc end kernels

       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IA,KS,KE,VELZ,MOMZ,DENS,DZW_XYW)
       !$acc kernels async
       do j = 1, JA
       do i = 1, IA
       do k = KS, KE-1
          VELZ(k,i,j) = MOMZ(k,i,j) * DZW_XYW(k,i,j) &
                      / ( 0.5_RP * ( DENS(k,i,j) + DENS(k+1,i,j) ) )
       enddo
       enddo
       enddo
       !$acc end kernels
    else
       ! the three velocities in one kernel, which reads D once;
       ! VELX not at i = IA and VELY not at j = JA, where the cell is not complete, and VELZ not at k = KE.
       ! In a routine with explicit-shape arguments: the module arrays (VELX, VELY, VELZ, RMAPF, DZW_XYW)
       ! are then addressed without their descriptors, which saves integer instructions and registers
       call calc_velocity_3d( KA, KS, KE, IA, JA,          & ! (in)
                              VELX, VELY, VELZ,            & ! (inout)
                              MOMX, MOMY, MOMZ, DENS,      & ! (in)
                              FDX, FDY, RMAPF, DZW_XYW     ) ! (in)
    end if

#if defined DEBUG || defined QUICKDEBUG
    ! VELX at i = IA and VELY at j = JA are not computed above
    if ( .not. vel_exchanged ) then
    if ( .not. TwoD ) then
       !$acc kernels async
       VELX(KS:KE,IA,:) = UNDEF
       !$acc end kernels
    end if
    !$acc kernels async
    VELY(KS:KE,:,JA) = UNDEF
    !$acc end kernels
    end if
#endif

    !$acc wait if(wait_for_host)
    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN_FVM_velocity_calc

  !-----------------------------------------------------------------------------
  !> Post the exchange of VELX at i = IA (3-D) and VELY at j = JA with the neighbour processes (also through the
  !! periodic boundaries); it is waited for by ATMOS_DYN_FVM_velocity_wait
  subroutine ATMOS_DYN_FVM_velocity_post( &
       TwoD )
    use scale_comm_cartesC, only: &
       COMM_vars8
    implicit none
    logical, intent(in) :: TwoD
    !---------------------------------------------------------------------------

    if ( vel_exchanged ) return

    call PROF_rapstart("DYN_vel_comm", 3)
    if ( .not. TwoD ) call COMM_vars8( VELX(:,:,:), I_COMM_VELX )
    call COMM_vars8( VELY(:,:,:), I_COMM_VELY )
    call PROF_rapend  ("DYN_vel_comm", 3)

    return
  end subroutine ATMOS_DYN_FVM_velocity_post

  !-----------------------------------------------------------------------------
  !> Wait for the exchange of the velocities posted by ATMOS_DYN_FVM_velocity_post.
  !! The halos at the lateral boundaries of the domain are not filled (FILL_BND = .false.): there the
  !! velocities computed from the momenta and the densities in the halos are kept, and those at
  !! i = IA and j = JA are given below. The corners at the lateral boundaries that no process sends
  !! (VELX at i = IA, VELY at j = JA) are not read.
  !! The kernels are asynchronous when their input arrays are already on the device.
  subroutine ATMOS_DYN_FVM_velocity_wait( &
       MOMX, MOMY, DENS, &
       BND_E, BND_N,     &
       TwoD              )
    use scale_comm_cartesC, only: &
       COMM_wait
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       RVOL_XYZ,   &
       RAREAX_UYZ, &
       RAREAY_XVZ
#ifdef _OPENACC
    use openacc, only: acc_is_present
#endif
    implicit none
    real(RP), intent(in) :: MOMX(KA,IA,JA) ! X [kg/s]
    real(RP), intent(in) :: MOMY(KA,IA,JA) ! Y [kg/s]
    real(RP), intent(in) :: DENS(KA,IA,JA) ! D [kg]
    logical,  intent(in) :: BND_E
    logical,  intent(in) :: BND_N
    logical,  intent(in) :: TwoD

    integer :: k, i, j
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

    if ( vel_exchanged ) then
       vel_exchanged = .false. ! for this short step only
    else
       call PROF_rapstart("DYN_vel_comm", 3)
       if ( .not. TwoD ) call COMM_wait ( VELX(:,:,:), I_COMM_VELX, .false., async=.true. )
       call COMM_wait ( VELY(:,:,:), I_COMM_VELY, .false. )
       call PROF_rapend  ("DYN_vel_comm", 3)
    end if

    ! At the lateral boundaries, VELX at i = IA and VELY at j = JA are given by the momentum and the density
    ! there (MOMX / DENS from the new variables). They are read only by the fluxes through the faces of the
    ! cells of MOMX (MOMY) at i = IE (j = JE), which are not updated (IEH, JEH).
    if ( BND_E ) then
#ifdef _OPENACC
       wait_for_host = .not. ( acc_is_present(MOMX) .and. acc_is_present(DENS) )
#endif
       !$acc data copyin(MOMX,DENS)
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ &
       !$omp shared(JA,IA,KS,KE,VELX,MOMX,DENS,RAREAX_UYZ,RVOL_XYZ)
       !$acc kernels async
       do j = 1, JA
       do k = KS, KE
          VELX(k,IA,j) = ( MOMX(k,IA,j) * RAREAX_UYZ(k,IA,j) ) / ( DENS(k,IA,j) * RVOL_XYZ(k,IA,j) )
       enddo
       enddo
       !$acc end kernels
       !$acc wait if(wait_for_host)
       !$acc end data
    end if
    if ( BND_N ) then
#ifdef _OPENACC
       wait_for_host = .not. ( acc_is_present(MOMY) .and. acc_is_present(DENS) )
#endif
       !$acc data copyin(MOMY,DENS)
       !$omp parallel do default(none) private(i,k) OMP_SCHEDULE_ &
       !$omp shared(JA,IA,KS,KE,VELY,MOMY,DENS,RAREAY_XVZ,RVOL_XYZ)
       !$acc kernels async
       do i = 1, IA
       do k = KS, KE
          VELY(k,i,JA) = ( MOMY(k,i,JA) * RAREAY_XVZ(k,i,JA) ) / ( DENS(k,i,JA) * RVOL_XYZ(k,i,JA) )
       enddo
       enddo
       !$acc end kernels
       !$acc wait if(wait_for_host)
       !$acc end data
    end if

    return
  end subroutine ATMOS_DYN_FVM_velocity_wait

  !-----------------------------------------------------------------------------
  !> Register the velocities for the exchange with the state of a stage of the time integration (issue #3901), after
  !! ATMOS_DYN_FVM_velocity_setup. nvel IDs (2, or 0 if they are not exchanged with the state) are given in vids, which
  !! must be added to the group of the state (COMM_vars_group_init).
  subroutine ATMOS_DYN_FVM_velocity_stage_init( &
       vid0,      &
       vids, nvel )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8_init
    implicit none
    integer, intent(in)  :: vid0    !< the largest vid used in the exchange of the state
    integer, intent(out) :: vids(2) !< IDs of VELX and VELY
    integer, intent(out) :: nvel    !< number of the IDs
    !---------------------------------------------------------------------------

    vids(1) = vid0 + 1
    vids(2) = vid0 + 2
    nvel = 0
    if ( ( .not. allocated(VELX) ) .or. PRC_TwoD ) return
    ! the velocity sent at i = IS+IHALO-1 (j = JS+JHALO-1) reads the mass at the next cell, which must be an inner one
    if ( IE-IS+1 <= IHALO .or. JE-JS+1 <= JHALO ) return

    call COMM_vars8_init( 'VELX', VELX, vids(1) )
    call COMM_vars8_init( 'VELY', VELY, vids(2) )
    nvel = 2

    return
  end subroutine ATMOS_DYN_FVM_velocity_stage_init

  !-----------------------------------------------------------------------------
  !> Compute the velocities to be sent from the state of a stage (its inner cells and its halos at the lateral
  !! boundaries of the domain), and post their exchange, after the state (the other members of the group) is posted
  subroutine ATMOS_DYN_FVM_velocity_stage_post( &
       MOMX, MOMY, DENS,           &
       FDX, FDY,                   &
       BND_W, BND_E, BND_S, BND_N, &
       vids                        )
    use scale_comm_cartesC, only: &
       COMM_vars8
    use scale_atmos_dyn_fvm_metric, only: &
       RMAPF
#ifdef _OPENACC
    use openacc, only: acc_is_present
#endif
    implicit none
    real(RP), intent(in) :: MOMX(KA,IA,JA) ! X [kg/s]
    real(RP), intent(in) :: MOMY(KA,IA,JA) ! Y [kg/s]
    real(RP), intent(in) :: DENS(KA,IA,JA) ! D [kg]
    real(RP), intent(in) :: FDX(IA-1)
    real(RP), intent(in) :: FDY(JA-1)
    logical,  intent(in) :: BND_W, BND_E, BND_S, BND_N
    integer,  intent(in) :: vids(2)

    integer :: i0, i1, j0, j1
    integer :: k, i, j
#ifdef _OPENACC
    logical :: wait_for_host
#endif
    !---------------------------------------------------------------------------

    ! the halos toward the neighbour processes are not exchanged yet, and their velocities are not sent
    i0 = IS
    i1 = IE
    j0 = JS
    j1 = JE
    if ( BND_W ) i0 = 1
    if ( BND_E ) i1 = IA
    if ( BND_S ) j0 = 1
    if ( BND_N ) j1 = JA

#ifdef _OPENACC
    wait_for_host = .not. ( acc_is_present(MOMX) .and. acc_is_present(MOMY) .and. acc_is_present(DENS) .and. &
                            acc_is_present(FDX) .and. acc_is_present(FDY) )
#endif
    !$acc data copyin(MOMX,MOMY,DENS,FDX,FDY)

    ! the same expressions as calc_velocity_3d
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(j0,j1,IS,IHALO,KS,KE,I_UY,VELX,MOMX,DENS,FDX,RMAPF)
    !$acc kernels async
    !$acc loop independent collapse(3)
    do j = j0, j1
    do i = IS, IS+IHALO-1
    do k = KS, KE
       VELX(k,i,j) = MOMX(k,i,j) * ( FDX(i) * RMAPF(i,j,1,I_UY) ) &
                   / ( 0.5_RP * ( DENS(k,i,j) + DENS(k,i+1,j) ) )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JS,JHALO,i0,i1,KS,KE,VELY,MOMY,DENS,FDY,RMAPF)
    !$acc kernels async
    !$acc loop independent collapse(3)
    do j = JS, JS+JHALO-1
    do i = i0, i1
    do k = KS, KE
       VELY(k,i,j) = MOMY(k,i,j) * ( FDY(j) * RMAPF(i,j,2,I_XV) ) &
                   / ( 0.5_RP * ( DENS(k,i,j) + DENS(k,i,j+1) ) )
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait if(wait_for_host)
    !$acc end data

    call COMM_vars8( VELX(:,:,:), vids(1) )
    call COMM_vars8( VELY(:,:,:), vids(2) )

    return
  end subroutine ATMOS_DYN_FVM_velocity_stage_post

  !-----------------------------------------------------------------------------
  !> Wait for the exchange posted by ATMOS_DYN_FVM_velocity_stage_post: the next short step does not exchange the velocities
  subroutine ATMOS_DYN_FVM_velocity_stage_wait( &
       vids )
    use scale_comm_cartesC, only: &
       COMM_wait
    implicit none
    integer, intent(in) :: vids(2)
    !---------------------------------------------------------------------------

    call COMM_wait ( VELX(:,:,:), vids(1), .false., async=.true. )
    call COMM_wait ( VELY(:,:,:), vids(2), .false. )
    vel_exchanged = .true.

    return
  end subroutine ATMOS_DYN_FVM_velocity_stage_wait

  !-----------------------------------------------------------------------------
  !> The three velocities at the points of the momenta in 3-D (in the new variables):
  !! the mass flux times the length of the cell divided by the mean of the masses of the two cells
  subroutine calc_velocity_3d( &
       KA, KS, KE, IA, JA,      &
       VELX, VELY, VELZ,        &
       MOMX, MOMY, MOMZ, DENS,  &
       FDX, FDY, RMAPF, DZW     )
    use scale_atmos_grid_cartesC_index, only: &
       I_UY, I_XV, I_XY_MAX
    implicit none
    integer,  intent(in)    :: KA, KS, KE, IA, JA
    real(RP), intent(inout) :: VELX(KA,IA,JA) ! not at i = IA
    real(RP), intent(inout) :: VELY(KA,IA,JA) ! not at j = JA
    real(RP), intent(inout) :: VELZ(KA,IA,JA) ! not at k = KE
    real(RP), intent(in)    :: MOMX(KA,IA,JA) ! X [kg/s]
    real(RP), intent(in)    :: MOMY(KA,IA,JA) ! Y [kg/s]
    real(RP), intent(in)    :: MOMZ(KA,IA,JA) ! Z [kg/s]
    real(RP), intent(in)    :: DENS(KA,IA,JA) ! D [kg]
    real(RP), intent(in)    :: FDX(IA-1)
    real(RP), intent(in)    :: FDY(JA-1)
    real(RP), intent(in)    :: RMAPF(IA,JA,2,I_XY_MAX)
    real(RP), intent(in)    :: DZW(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JA,IA,KS,KE,I_UY,VELX,VELY,VELZ,MOMX,MOMY,MOMZ,DENS,FDX,FDY,RMAPF,DZW)
    !$acc kernels async
    !$acc loop independent collapse(3)
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       if ( i < IA ) &
          VELX(k,i,j) = MOMX(k,i,j) * ( FDX(i) * RMAPF(i,j,1,I_UY) ) &
                      / ( 0.5_RP * ( DENS(k,i,j) + DENS(k,i+1,j) ) )
       if ( j < JA ) &
          VELY(k,i,j) = MOMY(k,i,j) * ( FDY(j) * RMAPF(i,j,2,I_XV) ) &
                      / ( 0.5_RP * ( DENS(k,i,j) + DENS(k,i,j+1) ) )
       if ( k < KE ) &
          VELZ(k,i,j) = MOMZ(k,i,j) * DZW(k,i,j) &
                      / ( 0.5_RP * ( DENS(k,i,j) + DENS(k+1,i,j) ) )
    enddo
    enddo
    enddo
    !$acc end kernels

    return
  end subroutine calc_velocity_3d

end module scale_atmos_dyn_fvm_velocity
