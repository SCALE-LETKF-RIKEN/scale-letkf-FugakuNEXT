!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics
!!
!! @par Description
!!          HEVE FVM scheme for large time step in Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_large_fvm_heve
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
  use scale_atmos_dyn_denscol, only: &
     ATMOS_DYN_denscol_enabled, &
     ATMOS_DYN_denscol_weight,  &
     ATMOS_DYN_denscol_tend,    &
     ATMOS_DYN_denscol_alpha_level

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
  public :: ATMOS_DYN_Tstep_large_fvm_heve_setup
  public :: ATMOS_DYN_Tstep_large_fvm_heve_finalize
  public :: ATMOS_DYN_Tstep_large_fvm_heve

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: DYN_Large_Tendency_qtrc

  private :: calc_spnudge_momx
  private :: calc_spnudge_momy
  private :: calc_spnudge_rhot
  private :: calc_spnudge_qv

  private :: set_lateral_mass_flux

  private :: MONITOR_put_lateral_flux
  private :: flux_to_output
  private :: accumulate_tflx
  private :: put_momflx
  private :: momflx_times_area

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  ! tendency
  real(RP), private, allocatable :: DENS_t(:,:,:)
  real(RP), private, allocatable :: MOMZ_t(:,:,:)
  real(RP), private, allocatable :: MOMX_t(:,:,:)
  real(RP), private, allocatable :: MOMY_t(:,:,:)
  real(RP), private, allocatable :: RHOT_t(:,:,:)
  real(RP), private, allocatable, target :: RHOQ_t(:,:,:,:)
  ! the tendency of rho*theta equivalent to the change of the pressure by the tendencies of the tracers
  ! (ATMOS_DYN_prep_pres_composition): added to that of RHOT in the stages and removed at the end of the large step,
  ! so that the dynamics sees the pressure of the composition that the tracer step gives (issue #4111) [K kg/m3/s]
  real(RP), private, allocatable :: RHOT_tc(:,:,:)
  real(RP), private, allocatable, target :: ZERO(:,:,:)
  real(RP), private, pointer     :: RHOQ_tn(:,:,:)

  ! Source-updated bases for split tracer transport (separate from its output).
  real(RP), private, allocatable :: QTRC_split(:,:,:)
  real(RP), private, allocatable :: QTRC_ref_split(:,:,:)

  real(RP), private, allocatable :: DENS_damp(:,:,:)

  ! the mass of the mass tracers added by their nudging to the density, DENS_tqd (see DYN_Large_Tendency_qtrc),
  ! is zero in all the inner cells of this process when no nudged mass tracer has a non-zero weight there
  ! (e.g. the coefficients of the density and the tracers are the same); it is then neither filled nor
  ! accumulated, and ZERO is given to DYN_Large_Tendency_nv instead (issue #3727). Determined at the first call
  logical, private :: tqd_checked = .false. !< tqd_active has been determined
  logical, private :: tqd_active  = .true.  !< DENS_tqd may be non-zero in this process

  ! Deviation of prognostic variables from time level t for split-explicit scheme
  real(RP), allocatable :: DDENS(:,:,:)
  real(RP), allocatable :: DMOMZ(:,:,:)
  real(RP), allocatable :: DMOMX(:,:,:)
  real(RP), allocatable :: DMOMY(:,:,:)
  real(RP), allocatable :: DRHOT(:,:,:)

  ! tendency for split-explicit scheme
  real(RP), allocatable :: DENS_t_se(:,:,:)
  real(RP), allocatable :: MOMZ_t_se(:,:,:)
  real(RP), allocatable :: MOMX_t_se(:,:,:)
  real(RP), allocatable :: MOMY_t_se(:,:,:)
  real(RP), allocatable :: RHOT_t_se(:,:,:)

  ! flux
  real(RP), private, allocatable, target :: mflx(:,:,:,:) ! mass flux integrated over the face [kg/s]
  real(RP), private, allocatable, target :: mflx_se(:,:,:,:) ! mass flux integrated over the face [kg/s]
  ! slow part of the mass flux in HEVI-SplitExplicit, which is calculated only at the first stage of the large time
  ! step and given back to the later stages
  real(RP), private, allocatable :: mflx_sl(:,:,:,:) ! mass flux integrated over the face [kg/s]
  ! mass flux of the numerical filter (only with EVAL_TYPE_NUMFILTER = 'FILTER')
  real(RP), private, allocatable :: mflx_nf(:,:,:,:)
  ! the held mass fluxes at the lateral boundaries of the domain, exchanged with the neighbour process
  ! (3-D, a direction that is not periodic; see set_lateral_mass_flux). Two slots, because IS = IE
  ! or JS = JE is possible: bndX(:,IS,:,1) west, bndX(:,IE,:,2) east, bndY(:,:,JS,1) south, bndY(:,:,JE,2) north
  real(RP), private, allocatable, target :: bndX(:,:,:,:)
  real(RP), private, allocatable, target :: bndY(:,:,:,:)
  logical,  private :: bnd_halo_x = .false. !< bndX is registered and exchanged (x is not periodic)
  logical,  private :: bnd_halo_y = .false. !< bndY is registered and exchanged (y is not periodic)

  ! the new variables of the large step (scale_atmos_dyn_fvm_metric_massflux):
  ! the state integrated over the cells and the faces, D = VOL_XYZ DENS, Z = J33G AREAZ_XY MOMZ,
  ! X = AREAX_UYZ MOMX, Y = AREAY_XVZ MOMY, Theta = VOL_XYZ RHOT, integrated by the short steps. The model arrays
  ! DENS to RHOT are then their views (ATMOS_DYN_FVM_massflux_to_views; a division by the coefficient, so that the
  ! round trip of each large step does not drift the mass and Theta): the view of DENS is refreshed at each
  ! short step, those of MOMZ to RHOT after the short steps; in between, the pieces of the large step (the
  ! divergence, the tendencies, the numerical filter, the averages) read the view of DENS and NV_MOMZ to NV_RHOT
  ! (with EVAL_TYPE_NUMFILTER = 'FILTER', the filter refreshes all the views before it is applied). The
  ! mass flux of the short steps (mflx) is in [kg/s]; so is its mean over the short steps, which advects the tracers
  ! (with the masses of the cells NV_DENS0 and NV_DENS); it is converted to the output form only for the history
  ! and the monitor. Allocated at the setup
  real(RP), private, allocatable, target :: NV_DENS(:,:,:)
  real(RP), private, allocatable :: NV_DENS0(:,:,:) ! VOL_XYZ DENS0, the mass of the cells at the beginning of the large step
  real(RP), private, allocatable, target :: NV_MOMZ(:,:,:)
  real(RP), private, allocatable, target :: NV_MOMX(:,:,:)
  real(RP), private, allocatable, target :: NV_MOMY(:,:,:)
  real(RP), private, allocatable, target :: NV_RHOT(:,:,:)
  real(RP), private, allocatable :: NV_REF_dens(:,:,:) ! VOL_XYZ REF_dens
  real(RP), private, allocatable :: NV_REF_rhot(:,:,:) ! VOL_XYZ REF_rhot
  real(RP), private, allocatable :: NV_RT2P    (:,:,:) ! RT2P RVOL_XYZ, the factor of Theta to the pressure

  ! reference
  real(RP), private, allocatable :: qflx_ref(:,:,:,:)
  logical,  private, allocatable :: ref_save(:)
  integer,  private              :: ref_id

  ! for communication
  integer :: I_COMM_DENS
  integer :: I_COMM_MOMZ
  integer :: I_COMM_MOMX
  integer :: I_COMM_MOMY
  integer :: I_COMM_RHOT
  integer, allocatable :: I_COMM_PROG(:)

  integer :: I_COMM_DDENS
  integer :: I_COMM_DMOMX
  integer :: I_COMM_DMOMY
  integer :: I_COMM_DRHOT

  integer :: I_COMM_DENS_t
  integer :: I_COMM_MOMZ_t
  integer :: I_COMM_MOMX_t
  integer :: I_COMM_MOMY_t
  integer :: I_COMM_RHOT_t

  integer :: I_COMM_DENS_damp

  ! the first of the IDs of the exchanges of the numerical filter (scale_atmos_dyn_fvm_numfilter,
  ! given at the setup); they must differ from the IDs of the exchanges in progress at the calls
  integer, parameter :: I_COMM_NUMFILTER   = 1 !< 1 to 18 (ATMOS_DYN_fvm_numfilter_flux) and 1 to 3 (ATMOS_DYN_fvm_apply_numfilter):
                                               !< no exchange of this module is in progress at the calls
  integer, parameter :: I_COMM_NUMFILTER_Q = 1 !< 1 to 3: called in the tracer loop, where the exchanges of the tracers
                                               !< already updated (I_COMM_QTRC, 6+VA to 5+VA+QA) are in progress

  integer, allocatable :: I_COMM_RHOQ_t(:)
  integer, allocatable :: I_COMM_QTRC(:)

  integer :: I_COMM_mflx_z
  integer :: I_COMM_mflx_x
  integer :: I_COMM_mflx_y

  ! 1 to 4: no exchange is in progress at set_lateral_mass_flux
  integer :: I_COMM_bndX(2)
  integer :: I_COMM_bndY(2)

  ! for history
  integer :: HIST_mflx(3)
  integer :: HIST_mflx_old(3) ! [ZXY]FLX_MOM: old names of [ZXY]FLX_DENS (for backward compatibility)
  integer :: HIST_tflx(3)
  logical :: HIST_tflx_flag
  integer :: HIST_momflx(3,3) ! (direction, MOMZ/MOMX/MOMY)
  logical :: HIST_momflx_flag
  integer :: HIST_phys(5)
  integer :: HIST_damp(5)
  integer :: HIST_comp ! RHOT_t_comp
  integer, allocatable :: HIST_qflx(:,:)
  integer, allocatable :: HIST_phys_QTRC(:)
  integer, allocatable :: HIST_damp_QTRC(:)

  ! for monitor
  real(RP), allocatable, target :: zero_x(:,:)
  real(RP), allocatable, target :: zero_y(:,:)
  integer :: MONIT_damp_mass
  integer :: MONIT_damp_qtot
  integer :: MONIT_mflx_west
  integer :: MONIT_mflx_east
  integer :: MONIT_mflx_south
  integer :: MONIT_mflx_north
  integer :: MONIT_qflx_west
  integer :: MONIT_qflx_east
  integer :: MONIT_qflx_south
  integer :: MONIT_qflx_north

  character(len=H_SHORT) :: EVAL_TYPE_NUMFILTER = 'TENDENCY'

  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_large_fvm_heve_setup( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD,  &
       PRC_HAS_E, &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_S, &
       PRC_PERIODIC_X, &
       PRC_PERIODIC_Y
    use scale_const, only: &
       OHM => CONST_OHM, &
       UNDEF => CONST_UNDEF
    use scale_comm_cartesC, only: &
       COMM_vars8_init, &
       COMM_vars_group_init
    use scale_file_history, only: &
       FILE_HISTORY_reg, &
       FILE_HISTORY_put
    use scale_monitor, only: &
       MONITOR_reg, &
       MONITOR_put
    use scale_atmos_dyn_tstep_short, only: &
       SplitExplicit_flag, &
       ATMOS_DYN_Tstep_short_split_explicit_set_vid
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_fvm_numfilter_set_vid

    implicit none

    ! MPI_RECV_INIT requires intent(inout)
    real(RP),               intent(inout) :: DENS(KA,IA,JA)
    real(RP),               intent(inout) :: MOMZ(KA,IA,JA)
    real(RP),               intent(inout) :: MOMX(KA,IA,JA)
    real(RP),               intent(inout) :: MOMY(KA,IA,JA)
    real(RP),               intent(inout) :: RHOT(KA,IA,JA)
    real(RP),               intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP),               intent(inout) :: PROG(KA,IA,JA,VA)

    integer :: iv, iq, n

    namelist /ATMOS_DYN_TSTEP_LARGE_FVM_HEVE/ &
      EVAL_TYPE_NUMFILTER

    integer :: ierr
    !---------------------------------------------------------------------------

    ! reset the namelist items to the default values (given in the declaration, which implies SAVE),
    ! because this routine is called repeatedly in the bulk-job iterations
    EVAL_TYPE_NUMFILTER = 'TENDENCY'

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=ATMOS_DYN_TSTEP_LARGE_FVM_HEVE,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'Not appropriate names in namelist ATMOS_DYN_TSTEP_LARGE_FVM_HEVE. Check!'
       call PRC_abort
    endif
    LOG_NML(ATMOS_DYN_TSTEP_LARGE_FVM_HEVE)

    select case( EVAL_TYPE_NUMFILTER )
    case( 'TENDENCY', 'FILTER' )
    case default
      LOG_ERROR("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'The specfied value of EVAL_TYPE_NUMFILTER is not appropriate. Check!'
      call PRC_abort
    end select
    !--

    LOG_INFO("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'The large step integrates the new variables (integrated over the cells and the faces)'
    allocate( NV_DENS(KA,IA,JA) )
    allocate( NV_MOMZ(KA,IA,JA) )
    allocate( NV_MOMX(KA,IA,JA) )
    allocate( NV_MOMY(KA,IA,JA) )
    allocate( NV_RHOT(KA,IA,JA) )
    allocate( NV_REF_dens(KA,IA,JA) )
    allocate( NV_REF_rhot(KA,IA,JA) )
    allocate( NV_RT2P    (KA,IA,JA) )
    allocate( NV_DENS0   (KA,IA,JA) )
#ifdef DEBUG
    NV_DENS0(:,:,:) = UNDEF ! set on the inner cells at each large step
#endif
    !$acc enter data create(NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, NV_REF_dens, NV_REF_rhot, NV_RT2P) &
    !$acc            copyin(NV_DENS0)

    allocate( DENS_t(KA,IA,JA) )
    allocate( MOMZ_t(KA,IA,JA) )
    allocate( MOMX_t(KA,IA,JA) )
    allocate( MOMY_t(KA,IA,JA) )
    allocate( RHOT_t(KA,IA,JA) )
    allocate( RHOQ_t(KA,IA,JA,QA) )
    !$acc enter data create(DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t)

    allocate( RHOT_tc(KA,IA,JA) )
    RHOT_tc(:,:,:) = 0.0_RP
    !$acc enter data copyin(RHOT_tc)

    if ( SplitExplicit_flag ) then
      allocate( DDENS(KA,IA,JA) )
      allocate( DMOMZ(KA,IA,JA) )
      allocate( DMOMX(KA,IA,JA) )
      allocate( DMOMY(KA,IA,JA) )
      allocate( DRHOT(KA,IA,JA) )
      !$acc enter data create(DDENS, DMOMZ, DMOMX, DMOMY, DRHOT)

      allocate( DENS_t_se(KA,IA,JA) )
      allocate( MOMZ_t_se(KA,IA,JA) )
      allocate( MOMX_t_se(KA,IA,JA) )
      allocate( MOMY_t_se(KA,IA,JA) )
      allocate( RHOT_t_se(KA,IA,JA) )
      !$acc enter data create(DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se)
    end if

    allocate( DENS_damp(KA,IA,JA) )

    allocate( mflx(KA,IA,JA,3) )
    !$acc enter data create(DENS_damp, mflx)
    if ( SplitExplicit_flag ) then
       allocate( mflx_se(KA,IA,JA,3) )
       allocate( mflx_sl(KA,IA,JA,3) )
       !$acc enter data create(mflx_se,mflx_sl)
    end if
    if ( EVAL_TYPE_NUMFILTER == 'FILTER' ) then
       allocate( mflx_nf(KA,IA,JA,3) )
       !$acc enter data create(mflx_nf)
    end if

    allocate( I_COMM_PROG    (max(VA,1)) )
    allocate( I_COMM_QTRC(QA) )
    allocate( I_COMM_RHOQ_t(QA) )

    I_COMM_DENS = 1
    I_COMM_MOMZ = 2
    I_COMM_MOMX = 3
    I_COMM_MOMY = 4
    I_COMM_RHOT = 5
    ! the state of the large step is the new variables: they are exchanged in place of the model arrays
    call COMM_vars8_init( 'DENS', NV_DENS, I_COMM_DENS )
    call COMM_vars8_init( 'MOMZ', NV_MOMZ, I_COMM_MOMZ )
    call COMM_vars8_init( 'MOMX', NV_MOMX, I_COMM_MOMX )
    call COMM_vars8_init( 'MOMY', NV_MOMY, I_COMM_MOMY )
    call COMM_vars8_init( 'RHOT', NV_RHOT, I_COMM_RHOT )
    do iv = 1, VA
       I_COMM_PROG(iv) = 5 + iv
       call COMM_vars8_init( 'PROG', PROG(:,:,:,iv), I_COMM_PROG(iv) )
    end do

    if ( SplitExplicit_flag ) then
      I_COMM_DDENS = 1
      I_COMM_DMOMX = 3
      I_COMM_DMOMY = 4
      I_COMM_DRHOT = 5
      call COMM_vars8_init( 'DDENS', DDENS, I_COMM_DDENS )
      call COMM_vars8_init( 'DMOMX', DMOMX, I_COMM_DMOMX )
      call COMM_vars8_init( 'DMOMY', DMOMY, I_COMM_DMOMY )
      call COMM_vars8_init( 'DRHOT', DRHOT, I_COMM_DRHOT )
      ! DMOMX, DMOMY, DDENS and DRHOT are exchanged in the short step with these IDs (the setter of the selected
      ! scheme); dZ is not exchanged, as the short steps read it only in the columns of the inner cells
      call ATMOS_DYN_Tstep_short_split_explicit_set_vid( I_COMM_DMOMX, I_COMM_DMOMY, I_COMM_DDENS, I_COMM_DRHOT )
    endif

    ! the groups of the persistent exchanges posted consecutively (COMM_vars_group_init): the prognostic
    ! variables, and PROG after them, in ATMOS_DYN_Tstep_large_fvm_heve; DDENS and DRHOT, in the short step of
    ! the split-explicit scheme (DMOMX and DMOMY are exchanged there one by one, and DMOMZ is not exchanged)
    call COMM_vars_group_init( 'DYN_large_heve_state', [ I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT ] )
    call COMM_vars_group_init( 'DYN_large_heve_PROG', I_COMM_PROG(1:VA) )
    if ( SplitExplicit_flag ) then
      call COMM_vars_group_init( 'DYN_large_heve_Dstate', [ I_COMM_DDENS, I_COMM_DRHOT ] )
    endif

    ! the IDs of the exchanges of the numerical filter, which registers its persistent exchanges in its
    ! setup (ATMOS_DYN_fvm_numfilter_setup), called after this routine; it declares there also the
    ! group of the exchanges of ATMOS_DYN_fvm_apply_numfilter, used with EVAL_TYPE_NUMFILTER = 'FILTER'
    call ATMOS_DYN_fvm_numfilter_set_vid( I_COMM_NUMFILTER, I_COMM_NUMFILTER_Q, &
                                          apply = EVAL_TYPE_NUMFILTER == 'FILTER' )

    I_COMM_DENS_t = 1
    I_COMM_MOMZ_t = 2
    I_COMM_MOMX_t = 3
    I_COMM_MOMY_t = 4
    I_COMM_RHOT_t = 5
    I_COMM_DENS_damp = 6
    call COMM_vars8_init( 'DENS_t', DENS_t, I_COMM_DENS_t )
    call COMM_vars8_init( 'MOMZ_t', MOMZ_t, I_COMM_MOMZ_t )
    call COMM_vars8_init( 'MOMX_t', MOMX_t, I_COMM_MOMX_t )
    call COMM_vars8_init( 'MOMY_t', MOMY_t, I_COMM_MOMY_t )
    call COMM_vars8_init( 'RHOT_t', RHOT_t, I_COMM_RHOT_t )
    call COMM_vars8_init( 'DENS_damp', DENS_damp, I_COMM_DENS_damp )
    ! the tendencies are posted in two runs with the wait of DENS_damp between them: two groups
    call COMM_vars_group_init( 'DYN_large_heve_tend1', [ I_COMM_DENS_damp, I_COMM_DENS_t, I_COMM_MOMZ_t ] )
    call COMM_vars_group_init( 'DYN_large_heve_tend2', [ I_COMM_MOMX_t, I_COMM_MOMY_t, I_COMM_RHOT_t ] )

    do iq = 1, QA
       I_COMM_RHOQ_t(iq) = 5 + VA + iq
       I_COMM_QTRC(iq) = 5 + VA + iq

       call COMM_vars8_init( 'RHOQ_t', RHOQ_t(:,:,:,iq), I_COMM_RHOQ_t(iq) )
       call COMM_vars8_init( 'QTRC',   QTRC  (:,:,:,iq), I_COMM_QTRC(iq) )
    end do
    ! the tracers are posted in the loop of the tracers and waited after it (the time integration of
    ! a tracer waits for its own exchanges in between, at the same place in all the processes)
    call COMM_vars_group_init( 'DYN_large_heve_QTRC', I_COMM_QTRC(1:QA) )

    I_COMM_mflx_z = 1
    I_COMM_mflx_x = 2
    I_COMM_mflx_y = 3
    call COMM_vars8_init( 'mflx_Z', mflx(:,:,:,ZDIR), I_COMM_mflx_z )
    call COMM_vars8_init( 'mflx_X', mflx(:,:,:,XDIR), I_COMM_mflx_x )
    call COMM_vars8_init( 'mflx_Y', mflx(:,:,:,YDIR), I_COMM_mflx_y )
    ! the mass flux in x is not exchanged in 2-D
    if ( PRC_TwoD ) then
       call COMM_vars_group_init( 'DYN_large_heve_mflx', [ I_COMM_mflx_z, I_COMM_mflx_y ] )
    else
       call COMM_vars_group_init( 'DYN_large_heve_mflx', [ I_COMM_mflx_z, I_COMM_mflx_x, I_COMM_mflx_y ] )
    end if

    ! the held mass fluxes at the lateral boundaries, for the neighbour process (set_lateral_mass_flux);
    ! registered in all the processes for the directions that are not periodic (the same in all the processes)
    bnd_halo_x = ( .not. PRC_TwoD ) .and. ( .not. PRC_PERIODIC_X )
    bnd_halo_y = ( .not. PRC_TwoD ) .and. ( .not. PRC_PERIODIC_Y )
    ! COMM_vars8_init overwrites the IDs, so set them again for the next bulk-job iteration
    I_COMM_bndX(1) = 1
    I_COMM_bndX(2) = 2
    I_COMM_bndY(1) = 3
    I_COMM_bndY(2) = 4
    if ( bnd_halo_x ) then
       allocate( bndX(KA,IA,JA,2) )
       bndX(:,:,:,:) = 0.0_RP
       !$acc enter data copyin(bndX)
       call COMM_vars8_init( 'bndmflx_W', bndX(:,:,:,1), I_COMM_bndX(1) )
       call COMM_vars8_init( 'bndmflx_E', bndX(:,:,:,2), I_COMM_bndX(2) )
    end if
    if ( bnd_halo_y ) then
       allocate( bndY(KA,IA,JA,2) )
       bndY(:,:,:,:) = 0.0_RP
       !$acc enter data copyin(bndY)
       call COMM_vars8_init( 'bndmflx_S', bndY(:,:,:,1), I_COMM_bndY(1) )
       call COMM_vars8_init( 'bndmflx_N', bndY(:,:,:,2), I_COMM_bndY(2) )
    end if
    if ( bnd_halo_x .and. bnd_halo_y ) then
       call COMM_vars_group_init( 'DYN_large_heve_bndmflx', [ I_COMM_bndX(:), I_COMM_bndY(:) ] )
    else if ( bnd_halo_x ) then
       call COMM_vars_group_init( 'DYN_large_heve_bndmflx', I_COMM_bndX(:) )
    else if ( bnd_halo_y ) then
       call COMM_vars_group_init( 'DYN_large_heve_bndmflx', I_COMM_bndY(:) )
    end if

    allocate( ZERO(KA,IA,JA) )
    ZERO(:,:,:) = 0.0_RP
    !$acc enter data copyin(ZERO)

    ! DENS_tqd is checked at the first call of DYN_Large_Tendency_qtrc
    tqd_checked = .false.
    tqd_active  = .true.

    allocate( QTRC_split(KA,IA,JA), QTRC_ref_split(KA,IA,JA) )
    !$acc enter data create(QTRC_split, QTRC_ref_split)

    mflx(:,:,:,:) = UNDEF
    if ( SplitExplicit_flag ) then
       ! the fast step does not calculate mflx_se in the halo, which is accumulated to mflx_av
       mflx_se(:,:,:,:) = 0.0_RP
       !$acc update device(mflx_se)
    end if
    if ( PRC_TwoD ) then
       mflx(:,:,:,XDIR) = 0.0_RP
       !$acc update device(mflx(:,:,:,XDIR))
    end if


    ! reference
    allocate( ref_save(QA) )
    ref_save(:) = .false.
    do iq = 1, QA
       if ( TRACER_REF(iq) > 0 ) then
          ref_save(TRACER_REF(iq)) = .true.
       end if
    end do
    do iq = 1, QA
       if ( ref_save(iq) ) then
          allocate( qflx_ref(KA,IA,JA,3) )
          !$acc enter data create(qflx_ref)
          exit
       end if
    end do
    ref_id = -1


    ! history
    call FILE_HISTORY_reg( 'ZFLX_DENS', 'mass flux of z-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(1),                                      & ! [OUT]
                           dim_type='ZHXY'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_DENS', 'mass flux of x-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(2),                                      & ! [OUT]
                           dim_type='ZXHY'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_DENS', 'mass flux of y-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(3),                                      & ! [OUT]
                           dim_type='ZXYH'                                    ) ! [IN]

    ! old names of the mass flux (for backward compatibility)
    call FILE_HISTORY_reg( 'ZFLX_MOM', 'mass flux of z-direction (same as ZFLX_DENS)', 'kg/m2/s', & ! [IN]
                           HIST_mflx_old(1),                                                    & ! [OUT]
                           dim_type='ZHXY'                                                      ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_MOM', 'mass flux of x-direction (same as XFLX_DENS)', 'kg/m2/s', & ! [IN]
                           HIST_mflx_old(2),                                                    & ! [OUT]
                           dim_type='ZXHY'                                                      ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_MOM', 'mass flux of y-direction (same as YFLX_DENS)', 'kg/m2/s', & ! [IN]
                           HIST_mflx_old(3),                                                    & ! [OUT]
                           dim_type='ZXYH'                                                      ) ! [IN]

    call FILE_HISTORY_reg( 'ZFLX_RHOT', 'potential temperature flux of z-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(1),                                                          & ! [OUT]
                           dim_type='ZHXY'                                                        ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_RHOT', 'potential temperature flux of x-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(2),                                                          & ! [OUT]
                           dim_type='ZXHY'                                                        ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_RHOT', 'potential temperature flux of y-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(3),                                                          & ! [OUT]
                           dim_type='ZXYH'                                                        ) ! [IN]
    HIST_tflx_flag = any( HIST_tflx(:) > 0 )

    call FILE_HISTORY_reg( 'ZFLX_MOMZ', 'MOMZ flux of z-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(ZDIR,ZDIR),                             & ! [OUT]
                           dim_type='ZXY'                                      ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_MOMZ', 'MOMZ flux of x-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(XDIR,ZDIR),                             & ! [OUT]
                           dim_type='ZHXHY'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_MOMZ', 'MOMZ flux of y-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(YDIR,ZDIR),                             & ! [OUT]
                           dim_type='ZHXYH'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'ZFLX_MOMX', 'MOMX flux of z-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(ZDIR,XDIR),                             & ! [OUT]
                           dim_type='ZHXHY'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_MOMX', 'MOMX flux of x-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(XDIR,XDIR),                             & ! [OUT]
                           dim_type='ZXY'                                      ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_MOMX', 'MOMX flux of y-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(YDIR,XDIR),                             & ! [OUT]
                           dim_type='ZXHYH'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'ZFLX_MOMY', 'MOMY flux of z-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(ZDIR,YDIR),                             & ! [OUT]
                           dim_type='ZHXYH'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_MOMY', 'MOMY flux of x-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(XDIR,YDIR),                             & ! [OUT]
                           dim_type='ZXHYH'                                    ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_MOMY', 'MOMY flux of y-direction', 'kg/m/s2', & ! [IN]
                           HIST_momflx(YDIR,YDIR),                             & ! [OUT]
                           dim_type='ZXY'                                      ) ! [IN]
    HIST_momflx_flag = any( HIST_momflx(:,:) > 0 )

    call FILE_HISTORY_reg( 'DENS_t_phys', 'tendency of dencity due to physics', 'kg/m3/s', & ! [IN]
                           HIST_phys(1)                                                    ) ! [OUT]
    call FILE_HISTORY_reg( 'MOMZ_t_phys', 'tendency of momentum z due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(2),                                                       & ! [OUT]
                           dim_type='ZHXY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMX_t_phys', 'tendency of momentum x due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(3),                                                       & ! [OUT]
                           dim_type='ZXHY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMY_t_phys', 'tendency of momentum y due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(4),                                                       & ! [OUT]
                           dim_type='ZXYH'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'RHOT_t_phys', 'tendency of rho*theta temperature due to physics', 'K*kg/m3/s', & ! [IN]
                           HIST_phys(5)                                                                    ) ! [OUT]
    ! not a part of the budget of RHOT: added in the large step and removed after it (issue #4111)
    call FILE_HISTORY_reg( 'RHOT_t_comp', &
                           'rho*theta tendency equivalent to the pressure change by the tracer tendencies (added in the step, removed after it)', & ! [IN]
                           'K*kg/m3/s', HIST_comp ) ! [IN], [OUT]

    call FILE_HISTORY_reg( 'DENS_t_damp', 'tendency of dencity due to damping', 'kg/m3/s', & ! [IN]
                           HIST_damp(1)                                                    ) ! [OUT]
    call FILE_HISTORY_reg( 'MOMZ_t_damp', 'tendency of momentum z due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(2),                                                       & ! [OUT]
                           dim_type='ZHXY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMX_t_damp', 'tendency of momentum x due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(3),                                                       & ! [OUT]
                           dim_type='ZXHY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMY_t_damp', 'tendency of momentum y due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(4),                                                       & ! [OUT]
                           dim_type='ZXYH'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'RHOT_t_damp', 'tendency of rho*theta temperature due to damping', 'K kg/m3/s', & ! [IN]
                           HIST_damp(5)                                                                    ) ! [OUT]

    allocate( HIST_qflx(3,QA) )
    allocate( HIST_phys_QTRC(QA) )
    allocate( HIST_damp_QTRC(QA) )
    do iq = 1, QA
       call FILE_HISTORY_reg( 'ZFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of z-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(1,iq),                                                                          & ! [OUT]
                              dim_type='ZHXY'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( 'XFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of x-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(2,iq),                                                                          & ! [OUT]
                              dim_type='ZXHY'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( 'YFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of y-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(3,iq),                                                                          & ! [OUT]
                              dim_type='ZXYH'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( trim(TRACER_NAME(iq))//'_t_phys', 'tendency of '//trim(TRACER_NAME(iq))//' due to physics', 'kg/m3/s', &
                              HIST_phys_QTRC(iq) )
       call FILE_HISTORY_reg( trim(TRACER_NAME(iq))//'_t_damp', 'tendency of '//trim(TRACER_NAME(iq))//' due to damping', 'kg/m3/s', &
                              HIST_damp_QTRC(iq) )
    end do

    ! for history at t=0
    do iv = 1, 3
       call FILE_HISTORY_put( HIST_mflx(iv), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_mflx_old(iv), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_tflx(iv), ZERO(:,:,:) )
       do n = 1, 3
          call FILE_HISTORY_put( HIST_momflx(iv,n), ZERO(:,:,:) )
       end do
    end do
    do iv = 1, 5
       call FILE_HISTORY_put( HIST_phys(iv), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_damp(iv), ZERO(:,:,:) )
    end do
    call FILE_HISTORY_put( HIST_comp, ZERO(:,:,:) )
    do iq = 1, QA
       do iv = 1, 3
          call FILE_HISTORY_put( HIST_qflx(iv,iq), ZERO(:,:,:) )
       end do
       call FILE_HISTORY_put( HIST_phys_QTRC(iq), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_damp_QTRC(iq), ZERO(:,:,:) )
    end do


    ! for monitor
    allocate( zero_x(KA,JA) )
    allocate( zero_y(KA,IA) )
    zero_x(:,:) = 0.0_RP
    zero_y(:,:) = 0.0_RP
    !$acc enter data copyin(zero_x, zero_y)

    call MONITOR_reg( "MASSTND_DAMP", "mass tendency by the damping", "kg", & ! [IN]
                      MONIT_damp_mass,                                      & ! [OUT]
                      is_tendency=.true.                                    ) ! [IN]

    call MONITOR_reg( "MASSFLX_WEST",  "mass flux at the western boundary",  "kg", & ! [IN]
                      MONIT_mflx_west,                                             & ! [OUT]
                      dim_type="ZY-W", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_EAST",  "mass flux at the eastern boundary",  "kg", & ! [IN]
                      MONIT_mflx_east,                                             & ! [OUT]
                      dim_type="ZY-E", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_SOUTH", "mass flux at the southern boundary", "kg", & ! [IN]
                      MONIT_mflx_south,                                            & ! [OUT]
                      dim_type="ZX-S", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_NORTH", "mass flux at the northern boundary", "kg", & ! [IN]
                      MONIT_mflx_north,                                            & ! [OUT]
                      dim_type="ZX-N", is_tendency=.true.                          ) ! [IN]

    call MONITOR_reg( "QTOTTND_DAMP", "water mass tendency by the damping", "kg", & ! [IN]
                      MONIT_damp_qtot,                                            & ! [OUT]
                      is_tendency=.true.                                          ) ! [IN]

    call MONITOR_reg( "QTOTFLX_WEST",  "water mass flux at the western boundary",  "kg", & ! [IN]
                      MONIT_qflx_west,                                                   & ! [OUT]
                      dim_type="ZY-W", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_EAST",  "water mass flux at the eastern boundary",  "kg", & ! [IN]
                      MONIT_qflx_east,                                                   & ! [OUT]
                      dim_type="ZY-E", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_SOUTH", "water mass flux at the southern boundary", "kg", & ! [IN]
                      MONIT_qflx_south,                                                  & ! [OUT]
                      dim_type="ZX-S", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_NORTH", "water mass flux at the northern boundary", "kg", & ! [IN]
                      MONIT_qflx_north,                                                  & ! [OUT]
                      dim_type="ZX-N", is_tendency=.true.                                ) ! [IN]

    ! at t=0
    call MONITOR_put( MONIT_damp_mass,  ZERO(:,:,:) )
    call MONITOR_put( MONIT_mflx_west,  zero_x(:,:) )
    call MONITOR_put( MONIT_mflx_east,  zero_x(:,:) )
    call MONITOR_put( MONIT_mflx_south, zero_y(:,:) )
    call MONITOR_put( MONIT_mflx_north, zero_y(:,:) )

    call MONITOR_put( MONIT_damp_qtot,  ZERO(:,:,:) )
    call MONITOR_put( MONIT_qflx_west,  zero_x(:,:) )
    call MONITOR_put( MONIT_qflx_east,  zero_x(:,:) )
    call MONITOR_put( MONIT_qflx_south, zero_y(:,:) )
    call MONITOR_put( MONIT_qflx_north, zero_y(:,:) )

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_Tstep_large_fvm_heve_finalize
    use scale_atmos_dyn_tstep_short, only: &
     SplitExplicit_flag
    implicit none

    !$acc exit data delete(DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t)
    deallocate( DENS_t )
    deallocate( MOMZ_t )
    deallocate( MOMX_t )
    deallocate( MOMY_t )
    deallocate( RHOT_t )
    deallocate( RHOQ_t )
    !$acc exit data delete(RHOT_tc)
    deallocate( RHOT_tc )
    if ( SplitExplicit_flag ) then
      !$acc exit data delete(DDENS, DMOMZ, DMOMX, DMOMY, DRHOT)
      deallocate( DDENS )
      deallocate( DMOMZ )
      deallocate( DMOMX )
      deallocate( DMOMY )
      deallocate( DRHOT )
      !$acc exit data delete(DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se, mflx_se, mflx_sl)
      deallocate( DENS_t_se )
      deallocate( MOMZ_t_se )
      deallocate( MOMX_t_se )
      deallocate( MOMY_t_se )
      deallocate( RHOT_t_se )
      deallocate( mflx_se )
      deallocate( mflx_sl )
    end if

    !$acc exit data delete(DENS_damp, mflx)
    deallocate( DENS_damp )

    deallocate( mflx )
    if ( allocated(mflx_nf) ) then
       !$acc exit data delete(mflx_nf)
       deallocate( mflx_nf )
    end if
    if ( allocated(bndX) ) then
       !$acc exit data delete(bndX)
       deallocate( bndX )
    end if
    if ( allocated(bndY) ) then
       !$acc exit data delete(bndY)
       deallocate( bndY )
    end if
    bnd_halo_x = .false.
    bnd_halo_y = .false.

    deallocate( I_COMM_PROG )
    deallocate( I_COMM_QTRC )
    deallocate( I_COMM_RHOQ_t )

    !$acc exit data delete(ZERO)
    deallocate( ZERO )

    !$acc exit data delete(QTRC_split, QTRC_ref_split)
    deallocate( QTRC_split, QTRC_ref_split )

    deallocate( HIST_qflx )
    deallocate( HIST_phys_QTRC )
    deallocate( HIST_damp_QTRC )

    !$acc exit data delete(zero_x, zero_y)
    deallocate( zero_x )
    deallocate( zero_y )

    deallocate( ref_save )
    if ( allocated(qflx_ref) ) then
       !$acc exit data delete(qflx_ref)
       deallocate( qflx_ref )
    end if

    if ( allocated(NV_DENS) ) then
       !$acc exit data delete(NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, NV_REF_dens, NV_REF_rhot, NV_RT2P, NV_DENS0)
       deallocate( NV_DENS0 )
       deallocate( NV_DENS )
       deallocate( NV_MOMZ )
       deallocate( NV_MOMX )
       deallocate( NV_MOMY )
       deallocate( NV_RHOT )
       deallocate( NV_REF_dens )
       deallocate( NV_REF_rhot )
       deallocate( NV_RT2P )
    end if

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve_finalize

  !-----------------------------------------------------------------------------
  !> Dynamical Process
  subroutine ATMOS_DYN_Tstep_large_fvm_heve( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG,             &
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
       num_diff, num_diff_q,                                 &
       DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, QTRC0,             &
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
       CORIOLI,                                              &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                         &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   &
       PHI, GSQRT,                                           &
       J13G, J23G, J33G, MAPF,                               &
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          &
       REF_dens, REF_pott, REF_qv, REF_pres,                 &
       BND_W, BND_E, BND_S, BND_N, TwoD,                     &
       ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 &
       ND_SFC_FACT, ND_USE_RS,                               &
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    &
       DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          &
       DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          &
       DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    &
       DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    &
       MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       &
       wdamp_coef, divdmp_coef,                              &
       FLAG_TRACER_SPLIT_TEND,                               &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       &
       FLAG_FCT_ALONG_STREAM,                                &
       USE_AVERAGE,                                          &
       I_QV,                                                 &
       DTLS, DTSS, DTL_FULL, Lfirst, Llast                   )
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_fill_mass_flux_halo, &
       ATMOS_DYN_fill_halo,               &
       ATMOS_DYN_prep_pres_linearization, &
       ATMOS_DYN_prep_pres_composition,   &
       ATMOS_DYN_divergence_nv,           &
       ATMOS_DYN_accumulate_momflx,       &
       ATMOS_DYN_nstep
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_flux,   &
       ATMOS_DYN_FVM_numfilter_flux_q, &
       ATMOS_DYN_fvm_apply_numfilter
    use scale_file_history, only: &
       FILE_HISTORY_query, &
       FILE_HISTORY_put,   &
       FILE_HISTORY_set_disable
    use scale_monitor, only: &
       MONITOR_put
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_tinteg_short, &
       ATMOS_DYN_tinteg_short_split_explicit
    use scale_atmos_dyn_tstep_short, only: &
       SplitExplicit_flag,                                  &
       ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_tinteg_tracer
    use scale_atmos_dyn_tstep_tracer_fvm_heve_ref, only: &
       ATMOS_DYN_tstep_tracer_fvm_heve_ref
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       VOL_XYZ,  &
       RVOL_XYZ, &
       AREAX_UYZ, &
       AREAY_XVZ, &
       AREAZJ_XY, &
       ATMOS_DYN_FVM_massflux_to_nv,      &
       ATMOS_DYN_FVM_massflux_to_views,   &
       ATMOS_DYN_FVM_massflux_to_view_dens,    &
       ATMOS_DYN_FVM_massflux_to_views_nodens, &
       ATMOS_DYN_FVM_massflux_flux_to_kgs, &
       ATMOS_DYN_FVM_massflux_scale_halo
    implicit none

    real(RP), intent(inout) :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ(KA,IA,JA)
    real(RP), intent(inout) :: MOMX(KA,IA,JA)
    real(RP), intent(inout) :: MOMY(KA,IA,JA)
    real(RP), intent(inout) :: RHOT(KA,IA,JA)
    real(RP), intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP), intent(inout) :: PROG(KA,IA,JA,VA)

    real(RP), intent(inout) :: DENS_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMX_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMY_av(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_av(KA,IA,JA)
    real(RP), intent(inout) :: QTRC_av(KA,IA,JA,QA)

    real(RP), intent(inout) :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(inout) :: num_diff_q(KA,IA,JA,3)

    real(RP), intent(in) :: DENS0(KA,IA,JA) ! saved variables before small step loop (time level n)
    real(RP), intent(in) :: MOMZ0(KA,IA,JA)
    real(RP), intent(in) :: MOMX0(KA,IA,JA)
    real(RP), intent(in) :: MOMY0(KA,IA,JA)
    real(RP), intent(in) :: RHOT0(KA,IA,JA)
    real(RP), intent(in) :: QTRC0(KA,IA,JA,QA)

    real(RP), intent(in)    :: DENS_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOQ_tp(KA,IA,JA,QA)

    real(RP), intent(in)    :: CORIOLI(IA,JA)

    real(RP), intent(in)    :: CDZ (KA)
    real(RP), intent(in)    :: CDX (IA)
    real(RP), intent(in)    :: CDY (JA)
    real(RP), intent(in)    :: FDZ (KA-1)
    real(RP), intent(in)    :: FDX (IA-1)
    real(RP), intent(in)    :: FDY (JA-1)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RCDX(IA)
    real(RP), intent(in)    :: RCDY(JA)
    real(RP), intent(in)    :: RFDZ(KA-1)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)

    real(RP), intent(in)    :: PHI  (KA,IA,JA)           !< geopotential
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,I_XYZ_MAX) !< vertical metrics {G}^1/2
    real(RP), intent(in)    :: J13G (KA,IA,JA,I_XYZ_MAX) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)    :: J23G (KA,IA,JA,I_XYZ_MAX) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)    :: J33G                      !< (3,3) element of Jacobian matrix
    real(RP), intent(in)    :: MAPF (IA,JA,2,I_XY_MAX)   !< map factor

    real(RP), intent(in)    :: AQ_R   (QA)
    real(RP), intent(in)    :: AQ_CV  (QA)
    real(RP), intent(in)    :: AQ_CP  (QA)
    real(RP), intent(in)    :: AQ_MASS(QA)

    real(RP), intent(in)    :: REF_dens(KA,IA,JA)
    real(RP), intent(in)    :: REF_pott(KA,IA,JA)
    real(RP), intent(in)    :: REF_qv  (KA,IA,JA)
    real(RP), intent(in)    :: REF_pres(KA,IA,JA)   !< reference pressure

    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    real(RP), intent(in)    :: ND_COEF
    real(RP), intent(in)    :: ND_COEF_Q
    integer,  intent(in)    :: ND_LAPLACIAN_NUM
    real(RP), intent(in)    :: ND_SFC_FACT
    logical,  intent(in)    :: ND_USE_RS

    integer,  intent(in)    :: BND_QA
    integer,  intent(in)    :: BND_IQ(QA)
    real(RP), intent(in)    :: BND_SMOOTHER_FACT

    real(RP), intent(in)    :: DAMP_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_QTRC(KA,IA,JA,BND_QA)

    real(RP), intent(in)    :: DAMP_alpha_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_QTRC(KA,IA,JA,BND_QA)
    real(RP), intent(in)    :: MFLUX_OFFSET_X(KA,JA,2)
    real(RP), intent(in)    :: MFLUX_OFFSET_Y(KA,IA,2)

    real(RP), intent(in)    :: wdamp_coef(KA)
    real(RP), intent(in)    :: divdmp_coef

    logical,  intent(in)    :: FLAG_TRACER_SPLIT_TEND
    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_TRACER
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM

    logical,  intent(in)    :: USE_AVERAGE

    integer,  intent(in)    :: I_QV

    real(DP), intent(in)    :: DTLS     ! time increment of the stage of the large integrator
    real(DP), intent(in)    :: DTSS
    real(DP), intent(in)    :: DTL_FULL ! large time step (the whole step of the large integrator)
    logical , intent(in)    :: Lfirst
    logical , intent(in)    :: Llast

    ! for time integartion
    real(RP) :: qflx    (KA,IA,JA,3)

    ! diagnostic variables
    real(RP) :: DDIV    (KA,IA,JA) ! 3 dimensional divergence
    real(RP) :: DPRES0  (KA,IA,JA) ! pressure deviation

    real(RP) :: DENS_tq (KA,IA,JA) ! density tendency by the nudging of the mass tracers
    real(RP), target :: DENS_tqd(KA,IA,JA) ! the part of DENS_tq added to the density tendency
    real(RP), pointer :: DENS_tqd_p(:,:,:) ! DENS_tqd, or ZERO when it is zero (tqd_active)
    real(RP) :: diff(KA,IA,JA), diff2(KA,IA,JA), diff3(KA,IA,JA)
    real(RP) :: spnudge_tend(KA,IA,JA)
    real(RP) :: damp_t_DENS(KA,IA,JA)
    real(RP) :: damp_t_MOMZ(KA,IA,JA)
    real(RP) :: damp_t_MOMX(KA,IA,JA)
    real(RP) :: damp_t_MOMY(KA,IA,JA)
    real(RP) :: damp_t_RHOT(KA,IA,JA)
    real(RP) :: damp_t_QTRC(KA,IA,JA)

    real(RP) :: tflx(KA,IA,JA,3)
    real(RP) :: tflx_se(KA,IA,JA,3)
    real(RP) :: tflx_av(KA,IA,JA,3) ! the flux of rho*theta integrated over the faces [K kg/s] averaged over the short time steps (for history)
    real(RP) :: momflx   (KA,IA,JA,3,3) ! momentum flux integrated over the faces [N] (direction, MOMZ/MOMX/MOMY)
    real(RP) :: momflx_av(KA,IA,JA,3,3) ! momentum flux [N] averaged over the short time steps

    ! For tracer advection
    real(RP) :: mflx_av(KA,IA,JA,3)  ! sum over the short steps of the mass fluxes integrated over the (w,u,v)-faces [kg/s]

    real(RP) :: dtl
    real(RP) :: dtl_whole
    real(RP) :: dts
    integer  :: nstep
    real(RP) :: rnstep ! 1 / nstep

    ! for history
    logical :: do_put
    logical :: do_put_old
    logical :: do_momflx
    logical :: do_tflx

    ! for monitor
    real(RP), target  :: qflx_west (KA,JA)
    real(RP), target  :: qflx_east (KA,JA)
    real(RP), target  :: qflx_south(KA,IA)
    real(RP), target  :: qflx_north(KA,IA)
    logical :: MONIT_lateral_flag(3)
    logical :: MONIT_lateral_flag_q(3)

    integer  :: i, j, k, iq, step
    integer  :: iv, m
    integer  :: n
    !---------------------------------------------------------------------------

    call PROF_rapstart("DYN_Large_Preparation", 2)

    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG, num_diff, num_diff_q) &
    !$acc      copyin(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, QTRC0, &
    !$acc             DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
    !$acc             CORIOLI, &
    !$acc             CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
    !$acc             PHI, GSQRT, J13G, J23G, MAPF, &
    !$acc             AQ_R, AQ_CV, AQ_CP, AQ_MASS, &
    !$acc             REF_dens, REF_pott, REF_qv, REF_pres, &
    !$acc             DAMP_DENS, DAMP_VELZ, DAMP_VELX, DAMP_VELY, DAMP_POTT, DAMP_QTRC, &
    !$acc             DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX, DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC, &
    !$acc             MFLUX_OFFSET_X, MFLUX_OFFSET_Y) &
    !$acc      create(qflx, DDIV, DPRES0, &
    !$acc             DENS_tq, DENS_tqd, diff, diff2, diff3, damp_t_DENS, damp_t_MOMZ, damp_t_MOMX, damp_t_MOMY, damp_t_RHOT, damp_t_QTRC, spnudge_tend, &
    !$acc             tflx, tflx_se, mflx_av, &
    !$acc             qflx_west, qflx_east, qflx_south, qflx_north)

    !$acc data copy(DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av) if(USE_AVERAGE)


    dts   = real(DTSS, kind=RP)            ! short time step
    dtl   = real(DTLS, kind=RP)            ! large time step (increment of the stage)
    dtl_whole = real(DTL_FULL, kind=RP)    ! whole large time step
    nstep = ATMOS_DYN_nstep( dtl, dts )
    dts   = dtl / nstep                    ! dts is divisor of dtl and not longer than dtss (within the tolerance)
    rnstep = 1.0_RP / nstep

    MONIT_lateral_flag(ZDIR) = .false.
    MONIT_lateral_flag(XDIR) = MONIT_mflx_west > 0 .or. MONIT_mflx_east > 0
    MONIT_lateral_flag(YDIR) = MONIT_mflx_south > 0 .or. MONIT_mflx_north > 0

    MONIT_lateral_flag_q(ZDIR) = .false.
    MONIT_lateral_flag_q(XDIR) = MONIT_qflx_west  > 0 .or. MONIT_qflx_east  > 0
    MONIT_lateral_flag_q(YDIR) = MONIT_qflx_south > 0 .or. MONIT_qflx_north > 0

#ifdef DEBUG
    LOG_INFO("ATMOS_DYN_Tstep_large_fvm_heve",*)                         'Dynamics large time step'
    LOG_INFO_CONT('(1x,A,F0.2,A,F0.2,A,I0)') &
    '-> DT_large, DT_small, DT_large/DT_small : ', dtl, ', ', dts, ', ', nstep
#endif


    if ( USE_AVERAGE ) then
       !$omp parallel do
       !$acc kernels async
!OCL XFILL
       do j = JSB, JEB
       do i = ISB, IEB
       do k = KS, KE
          DENS_av(k,i,j) = 0.0_RP
          MOMZ_av(k,i,j) = 0.0_RP
          MOMX_av(k,i,j) = 0.0_RP
          MOMY_av(k,i,j) = 0.0_RP
          RHOT_av(k,i,j) = 0.0_RP
       end do
       end do
       end do
       !$acc end kernels
    endif

    !$omp parallel workshare
    !$acc kernels async
!OCL XFILL
    mflx_av(:,:,:,:) = 0.0_RP
    !$acc end kernels
    !$omp end parallel workshare


    !$omp parallel do
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do k = KS, KE
       qflx_west(k,j) = 0.0_RP
       qflx_east(k,j) = 0.0_RP
    end do
    end do
    !$acc end kernels
    !$omp parallel do
    !$acc kernels async
!OCL XFILL
    do i = IS, IE
    do k = KS, KE
       qflx_south(k,i) = 0.0_RP
       qflx_north(k,i) = 0.0_RP
    end do
    end do
    !$acc end kernels

    !- Set zero tendencies with nudging of DENS, MOMZ, MOMX, MOMY, and RHOT
!OCL XFILL
    !$omp parallel do collapse(2)
    !$acc kernels async
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
      damp_t_DENS(k,i,j) = 0.0_RP
      damp_t_MOMZ(k,i,j) = 0.0_RP
      damp_t_MOMX(k,i,j) = 0.0_RP
      damp_t_MOMY(k,i,j) = 0.0_RP
      damp_t_RHOT(k,i,j) = 0.0_RP
    end do
    end do
    end do
    !$acc end kernels

    call ATMOS_DYN_fill_halo( DENS_damp, 0.0_RP, .true., .true. )
    call ATMOS_DYN_fill_halo( DENS_t, 0.0_RP, .false., .true. )

    !-
    !$omp parallel
    if ( divdmp_coef <= 0.0_RP ) then
      !$omp workshare
      !$acc kernels async
!XFILL
      DDIV(:,:,:) = 0.0_RP
      !$acc end kernels
      !$omp end workshare
    end if

    !- num_diff and num_diff_q are zeroed in ATMOS_DYN_setup and when diffusion
    !- is disabled in ATMOS_DYN; with positive coefficients they are updated below,
    !- except num_diff with EVAL_TYPE_NUMFILTER = 'FILTER', where it is never written
    !- (ATMOS_DYN_fvm_apply_numfilter has its own work array) and stays zero
    !$omp end parallel

    !- Prepare some variables with pressure linearization
    ! at the time level n in all the large integrators: the split-explicit stages integrate the deviations from it,
    ! and the other stages are reset to RHOT0, while QTRC is not reset and holds the tracers of the previous stage
    ! (issue #4111)
    call ATMOS_DYN_prep_pres_linearization( &
         DPRES0, NV_RT2P, NV_REF_rhot,                        & ! (out)
         RHOT0, QTRC0, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS, & ! (in)
         VOL_XYZ, RVOL_XYZ                                    ) ! (in)

    ! the state in the new variables (all the points), and the reference density in their form (DPRES0 is
    ! not changed); the model arrays are the views of the state from here
    call ATMOS_DYN_FVM_massflux_to_nv( NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, & ! (out)
                                       DENS,    MOMZ,    MOMX,    MOMY,    RHOT     ) ! (in)
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JA,IA,KS,KE,NV_REF_dens,VOL_XYZ,REF_dens)
    !$acc kernels async
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       NV_REF_dens(k,i,j) = VOL_XYZ(k,i,j) * REF_dens(k,i,j)
    end do
    end do
    end do
    !$acc end kernels

    if (SplitExplicit_flag) then
!OCL XFILL
      !$omp parallel do collapse(2) private(i,j,k)
      !$acc kernels async
      do j = 1, JA
      do i = 1, IA
      do k = 1, KA
         DDENS(k,i,j) = 0.0_RP
         DMOMZ(k,i,j) = 0.0_RP
         DMOMX(k,i,j) = 0.0_RP
         DMOMY(k,i,j) = 0.0_RP
         DRHOT(k,i,j) = 0.0_RP
      end do
      end do
      end do
      !$acc end kernels
    end if
    ! the momentum flux is stored only when it is output
    do_momflx = .false.
    if ( Llast .and. HIST_momflx_flag ) then
       do m = 1, 3
       do iv = 1, 3
          call FILE_HISTORY_query( HIST_momflx(iv,m), do_put )
          do_momflx = do_momflx .or. do_put
       end do
       end do
    end if
    ! the flux of rho*theta is averaged over the short time steps only when it is output
    do_tflx = .false.
    if ( Llast .and. HIST_tflx_flag ) then
       do iv = 1, 3
          call FILE_HISTORY_query( HIST_tflx(iv), do_put )
          do_tflx = do_tflx .or. do_put
       end do
    end if
    ! the weights of the density nudging of the column-mass anomaly follow the current reference state
    if ( ATMOS_DYN_denscol_enabled ) then
       call ATMOS_DYN_denscol_weight( REF_dens, BND_SMOOTHER_FACT, TwoD )
    end if
    call PROF_rapend  ("DYN_Large_Preparation", 2)

    !$acc data create(momflx, momflx_av) if(do_momflx)
    !$acc data create(tflx_av) if(do_tflx)

    !###########################################################################
    ! Update DENS,MONZ,MOMX,MOMY,MOMZ,RHOT
    !###########################################################################

    call PROF_rapstart("DYN_Large_Tendency", 2)
    ! Calculate RHOQ_t
    call DYN_Large_Tendency_qtrc( DENS_tq, DENS_tqd, & ! (out)
      RHOQ_tp, QTRC, DENS0,                    & ! (in)
      BND_QA, BND_IQ, BND_SMOOTHER_FACT,       & ! (in)
      DAMP_QTRC, DAMP_alpha_QTRC,              & ! (in)
      DAMP_alpha_DENS,                         & ! (in)
      damp_t_QTRC, spnudge_tend, diff, diff2,  & ! (out, work)
      I_QV, TwoD, Llast )                        ! (in)
    if ( tqd_active ) then
       DENS_tqd_p => DENS_tqd
    else
       DENS_tqd_p => ZERO
    end if

    ! the tendency of rho*theta equivalent to the change of the pressure by the tendencies of the tracers applied in
    ! the tracer step (RHOQ_t, with the density tendency DENS_tp + DENS_tqd), at the time level n of the linearization
    ! of the pressure; the pure nudging of the density (dilution) is not included. Recomputed at every stage, as RHOQ_t
    ! may change with the nudging of the tracers of the stage; that of the last stage is removed at its end (issue #4111)
    call ATMOS_DYN_prep_pres_composition( RHOT_tc,                             & ! (out)
                                          RHOT0, QTRC0, DENS0,                 & ! (in)
                                          DENS_tp, DENS_tqd_p, RHOQ_t,         & ! (in)
                                          AQ_R, AQ_CV, AQ_CP, AQ_MASS          ) ! (in)

    do iq=1, QA
       if ( Llast ) then
          !$acc wait
          call FILE_HISTORY_put( HIST_phys_QTRC(iq), RHOQ_tp(:,:,:,iq) )
       end if
    end do
    call PROF_rapend  ("DYN_Large_Tendency", 2)

    call PROF_rapstart("DYN_Large_Boundary", 2)
    !------ < set mass flux at lateral boundaries of computational domain >---------
    call set_lateral_mass_flux( &
      MOMX, MOMY, MFLUX_OFFSET_X, MFLUX_OFFSET_Y, &
      BND_W, BND_E, BND_S, BND_N, TwoD            )
    call PROF_rapend  ("DYN_Large_Boundary", 2)

    if ( SplitExplicit_flag ) then

      !-----< calculate tendencies with numerical filter >-------------------------
      if ( Lfirst .and. ND_COEF > 0.0_RP .and. EVAL_TYPE_NUMFILTER /= 'FILTER' ) then
         call PROF_rapstart("DYN_Large_Numfilter", 2)
         ! in the form of the new variables (as FVM-HEVI) from the state of the first stage, the time n (the view
         ! of DENS and NV_MOMZ to NV_RHOT), integrated over the faces; with dtl_whole, the whole large time step,
         ! as the time increment of the coefficient, so that the strength per large step does not depend on the
         ! large integrator: the flux is fixed in all the stages (issue #3986)
         call ATMOS_DYN_FVM_numfilter_flux( num_diff(:,:,:,:,:),                          & ! (inout)
                                       DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT,          & ! (in)
                                       CDZ, CDX, CDY, FDZ, FDX, FDY, TwoD, dtl_whole,     & ! (in)
                                       REF_dens, REF_pott,                                & ! (in)
                                       ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, & ! (in)
                                       NV_DENS, GSQRT                                     ) ! (in)
         call PROF_rapend("DYN_Large_Numfilter", 2)
      end if

      !-----< calculate slow terms >----------------------------------------------------

      if ( .not. Lfirst ) then
         ! the slow part of the mass flux is calculated only at the first stage, and it is
         ! consistent with DENS_t_se; mflx has been overwritten by the mean flux of the previous stage.
         ! The slow flux of Theta of the later stages is this mass flux (on all the faces) times the potential
         ! temperature of the stage (issue #3894), so that it stays the mass flux of the continuity equation
         !$omp parallel workshare
         !$acc kernels async
         mflx(:,:,:,:) = mflx_sl(:,:,:,:)
         !$acc end kernels
         !$omp end parallel workshare
      end if

      call PROF_rapstart("DYN_Large_se_slow", 2)
      ! the stage in the new variables (D, Z, X, Y, Theta); the pressure, the density, MOMZ and RHOT of the time n in
      ! the present form
      call ATMOS_DYN_Tstep_short_split_explicit_calc_slow_terms( &
         DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se,              & ! (inout,out,out,out,inout)
         mflx, tflx, momflx,                                                 & ! (inout,out,out)
         NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT,                        & ! (in)
         DENS0, MOMZ0, RHOT0,                                                & ! (in)
         DPRES0, CORIOLI, num_diff, wdamp_coef,                              & ! (in)
         CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             & ! (in)
         PHI, GSQRT, J13G, J23G, J33G, MAPF,                                 & ! (in)
         REF_dens, BND_W, BND_E, BND_S, BND_N, TwoD,                         & ! (in)
         Lfirst, Llast, do_momflx                                            ) ! (in)
      call PROF_rapend("DYN_Large_se_slow", 2)

      if ( Lfirst ) then
         ! save the slow part of the mass flux for the following stages
         !$omp parallel workshare
         !$acc kernels async
         mflx_sl(:,:,:,:) = mflx(:,:,:,:)
         !$acc end kernels
         !$omp end parallel workshare
      end if

      ! the momentum flux of the slow terms is constant during the short time steps
      if ( do_momflx ) call ATMOS_DYN_accumulate_momflx( momflx_av, momflx, 1.0_RP, .true. )

      !-----< prepare tendency (DENS_t, MOMZ_t, MOMX_t, MOMY_t, and RHOT_t) >-----------
      call PROF_rapstart("DYN_Large_Tendency", 2)
      ! in the new variables, from the stage (the view of DENS and NV_MOMZ to NV_RHOT)
      call DYN_Large_Tendency_nv( &
        damp_t_DENS, damp_t_MOMZ, damp_t_MOMX, damp_t_MOMY, damp_t_RHOT, & ! (inout)
        DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT,                        & ! (in)
        DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOT_tc,            & ! (in)
        DENS_tqd_p, BND_QA, BND_IQ, BND_SMOOTHER_FACT,                   & ! (in)
        DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,                     & ! (in)
        DAMP_VELY,       DAMP_POTT,                                      & ! (in)
        DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,               & ! (in)
        DAMP_alpha_VELY, DAMP_alpha_POTT,                                & ! (in)
        spnudge_tend, diff, diff2, diff3,                                & ! (out, work)
        TwoD, 1.0_RP )                                                     ! (in)

      call PROF_rapend("DYN_Large_Tendency", 2)
    end if ! end if for SplitExplicit_flag


    if ( do_tflx ) then
       !$omp parallel workshare
       !$acc kernels async
       tflx_av(:,:,:,:) = 0.0_RP
       !$acc end kernels
       !$omp end parallel workshare
       ! the slow part of the split-explicit scheme: that of this stage (the last), still in tflx
       if ( SplitExplicit_flag ) call accumulate_tflx( tflx_av, tflx, 1.0_RP, BND_W, BND_S, TwoD )
    end if

    !* Start loop of short time step ---------------------------------------------------

    do step = 1, nstep

       if ( SplitExplicit_flag ) then
         ! nothing to prepare: the kernels of the fast step are on the same asynchronous queue as those of the
         ! previous substep (the averages, mflx_av), which read the deviations and mflx_se
       else
         ! With the new variables, the pieces of the large step read the view of DENS (refreshed at each short
         ! step) and the new variables NV_MOMZ to NV_RHOT, not the views of MOMZ to RHOT (written at the end)

         !-----< Calculate the divegence term >-----------------------------
         if ( divdmp_coef > 0.0_RP ) then
           call ATMOS_DYN_divergence_nv( DDIV,                      & ! (out)
                                         NV_MOMZ, NV_MOMX, NV_MOMY, & ! (in)
                                         TwoD                       ) ! (in)
         end if

         !-----< prepare tendency (DENS_t, MOMZ_t, MOMX_t, MOMY_t, and RHOT_t) >----------------------------------------
         ! in the new variables
         call PROF_rapstart("DYN_Large_Tendency", 2)
         call DYN_Large_Tendency_nv( &
           damp_t_DENS, damp_t_MOMZ, damp_t_MOMX, damp_t_MOMY, damp_t_RHOT, & ! (inout)
           DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT,                        & ! (in)
           DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOT_tc,            & ! (in)
           DENS_tqd_p, BND_QA, BND_IQ, BND_SMOOTHER_FACT,                   & ! (in)
           DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,                     & ! (in)
           DAMP_VELY,       DAMP_POTT,                                      & ! (in)
           DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,               & ! (in)
           DAMP_alpha_VELY, DAMP_alpha_POTT,                                & ! (in)
           spnudge_tend, diff, diff2, diff3,                                & ! (out, work)
           TwoD, 1.0_RP / nstep )                                             ! (in)
         call PROF_rapend  ("DYN_Large_Tendency", 2)

         !-----< prepare the fluxes of explicit numerical diffusion >-----
         if ( ND_COEF > 0.0_RP .and. EVAL_TYPE_NUMFILTER /= 'FILTER' ) then
           call PROF_rapstart("DYN_Large_Numfilter", 2)
           call ATMOS_DYN_FVM_numfilter_flux( num_diff(:,:,:,:,:),                         & ! (inout)
                                         DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT,         & ! (in)
                                         CDZ, CDX, CDY, FDZ, FDX, FDY, TwoD, dts,          & ! (in)
                                         REF_dens, REF_pott,                               & ! (in)
                                         ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, & ! (in)
                                         NV_DENS, GSQRT                                    ) ! (in)
           ! num_diff is integrated over the faces, as the short step in the new variables reads it
           call PROF_rapend  ("DYN_Large_Numfilter", 2)
         endif

       end if ! end if for SplitExplicit_flag


       !------------------------------------------------------------------------
       ! Start short time integration
       !------------------------------------------------------------------------

       call FILE_HISTORY_set_disable( .not. ( Llast .and. ( step==nstep ) ) )

       call PROF_rapstart("DYN_Short_Tinteg", 2)
       if ( SplitExplicit_flag ) then
         ! the deviations in the new variables, the factor of Theta to the pressure in their form
         call ATMOS_DYN_Tinteg_short_split_explicit( &
                                       DDENS, DMOMZ, DMOMX, DMOMY, DRHOT,                     & ! (inout)
                                       mflx_se, tflx_se,                                      & ! (inout, out)
                                       DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,                & ! (in)
                                       DENS_t_se, MOMZ_t_se, MOMX_t_se, MOMY_t_se, RHOT_t_se, & ! (in)
                                       NV_RT2P, wdamp_coef, divdmp_coef,                      & ! (in)
                                       CDZ, FDZ, FDX, FDY,                                    & ! (in)
                                       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                    & ! (in)
                                       PHI, GSQRT, J13G, J23G, J33G, MAPF,                    & ! (in)
                                       BND_W, BND_E, BND_S, BND_N, TwoD,                      & ! (in)
                                       dts, Llast .and. ( step==nstep ), step==nstep          ) ! (in)

         ! average the fast part over the short time steps
         if ( do_tflx ) call accumulate_tflx( tflx_av, tflx_se, rnstep, BND_W, BND_S, TwoD )

         if ( step == nstep ) then
            ! the state of the end of the stage: the time n plus the deviations, on the inner cells (the halos toward
            ! the neighbour processes are exchanged below); the halos at the lateral boundaries of the domain and the
            ! held faces keep the forward conversion of the entry
            !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
            !$omp shared(JS,JE,IS,IE,KS,KE,NV_DENS,NV_MOMZ,NV_MOMX,NV_MOMY,NV_RHOT,DENS0,MOMZ0,MOMX0,MOMY0,RHOT0) &
            !$omp shared(DDENS,DMOMZ,DMOMX,DMOMY,DRHOT,VOL_XYZ,AREAZJ_XY,AREAX_UYZ,AREAY_XVZ)
            !$acc kernels async
            !$acc loop independent collapse(3)
            do j = JS, JE
            do i = IS, IE
            do k = KS, KE
               NV_DENS(k,i,j) = VOL_XYZ  (k,i,j) * DENS0(k,i,j) + DDENS(k,i,j)
               NV_MOMZ(k,i,j) = AREAZJ_XY(  i,j) * MOMZ0(k,i,j) + DMOMZ(k,i,j)
               NV_MOMX(k,i,j) = AREAX_UYZ(k,i,j) * MOMX0(k,i,j) + DMOMX(k,i,j)
               NV_MOMY(k,i,j) = AREAY_XVZ(k,i,j) * MOMY0(k,i,j) + DMOMY(k,i,j)
               NV_RHOT(k,i,j) = VOL_XYZ  (k,i,j) * RHOT0(k,i,j) + DRHOT(k,i,j)
            end do
            end do
            end do
            !$acc end kernels
         end if
       else
         ! the new variables with their tendencies, the mass flux in [kg/s], and the references and the
         ! factor of the pressure in their form
         call ATMOS_DYN_tinteg_short( NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, PROG, & ! (inout)
                                       mflx, tflx, momflx,                      & ! (inout, out, out)
                                       DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,  & ! (in)
                                       DPRES0, NV_RT2P, CORIOLI,                & ! (in)
                                       num_diff, wdamp_coef, divdmp_coef, DDIV, & ! (in)
                                       FLAG_FCT_MOMENTUM, FLAG_FCT_T,           & ! (in)
                                       FLAG_FCT_ALONG_STREAM,                   & ! (in)
                                       CDZ, FDZ, FDX, FDY,                      & ! (in)
                                       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,      & ! (in)
                                       PHI, GSQRT, J13G, J23G, J33G, MAPF,      & ! (in)
                                       NV_REF_dens, NV_REF_rhot,                & ! (in)
                                       BND_W, BND_E, BND_S, BND_N, TwoD,        & ! (in)
                                       dts, do_momflx                           ) ! (in)

         ! average over the short time steps as the mass flux
         if ( do_momflx ) call ATMOS_DYN_accumulate_momflx( momflx_av, momflx, rnstep, step==1 )
         if ( do_tflx ) call accumulate_tflx( tflx_av, tflx, rnstep, BND_W, BND_S, TwoD )
       end if
       call PROF_rapend  ("DYN_Short_Tinteg", 2)


       call FILE_HISTORY_set_disable( .false. )

       if ( Llast .and. step == nstep ) then
          ! the end of the large step: remove the rho*theta equivalent to the composition change, which the tracer
          ! step gives to the pressure (issue #4111); RHOT_tc of the last stage, integrated over the whole large step.
          ! Before the filter and the exchange of the state (RHOT_tc is zero in the halos).
          ! The subtraction is local: the advection, the nudging and the damping of rho*theta (and, without the
          ! split-explicit scheme, the numerical filter) of the stages acted on the part of X added so far, which
          ! leaves a residual of the first order in dtl (described in dynamical_process.tex)
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(JS,JE,IS,IE,KS,KE,NV_RHOT,VOL_XYZ,RHOT_tc,dtl_whole)
          !$acc kernels async
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             NV_RHOT(k,i,j) = NV_RHOT(k,i,j) - VOL_XYZ(k,i,j) * RHOT_tc(k,i,j) * dtl_whole
          end do
          end do
          end do
          !$acc end kernels
       end if

       ! With the split-explicit scheme, DENS to RHOT are reset to DENS0 + DDENS etc. at every short step, so that
       ! only the filter of the last short step of the last stage would remain: it is applied only there
       ! (the averages of USE_AVERAGE include it only in the last state)
       if ( ND_COEF > 0.0_RP .and. EVAL_TYPE_NUMFILTER == 'FILTER' &
            .and. ( ( .not. SplitExplicit_flag ) .or. ( Llast .and. step == nstep ) ) ) then

         call PROF_rapstart("DYN_Large_COMM_DYN",3)
         ! the filter is applied to the views of the new variables
         call COMM_vars8( NV_DENS(:,:,:), I_COMM_DENS )
         call COMM_vars8( NV_MOMZ(:,:,:), I_COMM_MOMZ )
         call COMM_vars8( NV_MOMX(:,:,:), I_COMM_MOMX )
         call COMM_vars8( NV_MOMY(:,:,:), I_COMM_MOMY )
         call COMM_vars8( NV_RHOT(:,:,:), I_COMM_RHOT )
         call COMM_wait ( NV_DENS(:,:,:), I_COMM_DENS, .false., async=.true. )
         call COMM_wait ( NV_MOMZ(:,:,:), I_COMM_MOMZ, .false., async=.true. )
         call COMM_wait ( NV_MOMX(:,:,:), I_COMM_MOMX, .false., async=.true. )
         call COMM_wait ( NV_MOMY(:,:,:), I_COMM_MOMY, .false., async=.true. )
         call COMM_wait ( NV_RHOT(:,:,:), I_COMM_RHOT, .false. )
         call ATMOS_DYN_FVM_massflux_to_views( DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    & ! (inout)
                                               NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, & ! (in)
                                               BND_W, BND_E, BND_S, BND_N, TwoD             ) ! (in)
         call PROF_rapend("DYN_Large_COMM_DYN",3)

         call PROF_rapstart("DYN_Large_Numfilter", 2)
         ! tflx and momflx are free here: they are reused for the fluxes of rho*theta and the momentum of the filter
         ! (the short step has been accumulated above; the slow terms of the split-explicit scheme are in tflx_av and momflx_av)
         call ATMOS_DYN_fvm_apply_numfilter( &
            DENS, MOMZ, MOMX, MOMY, RHOT,                      & ! (inout)
            mflx_nf, tflx, momflx,                             & ! (out)
            CDZ, CDX, CDY, FDZ, FDX, FDY,                      & ! (in)
            RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
            TwoD, BND_W, BND_E, BND_S, BND_N, dts,             & ! (in)
            GSQRT, MAPF, REF_dens, REF_pott,                   & ! (in)
            ND_COEF, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS, & ! (in)
            do_momflx                                          ) ! (in)

         ! the filtered state in the new variables (the halos at the lateral boundaries of the domain keep
         ! the values of the entry), and the fluxes of the filter in [kg/s] and [K kg/s]
         call ATMOS_DYN_FVM_massflux_to_nv( NV_DENS, NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, & ! (out)
                                            DENS,    MOMZ,    MOMX,    MOMY,    RHOT     ) ! (in)
         call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx_nf(:,:,:,ZDIR), ZDIR, KS, KE-1, IS, IE, JS, JE )
         if ( .not. TwoD ) &
         call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx_nf(:,:,:,XDIR), XDIR, KS, KE, IS-1, IE, JS, JE )
         call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx_nf(:,:,:,YDIR), YDIR, KS, KE, IS, IE, JS-1, JE )
         if ( do_tflx ) then
            call ATMOS_DYN_FVM_massflux_flux_to_kgs( tflx(:,:,:,ZDIR), ZDIR, KS-1, KE, IS, IE, JS, JE )
            if ( .not. TwoD ) &
            call ATMOS_DYN_FVM_massflux_flux_to_kgs( tflx(:,:,:,XDIR), XDIR, KS, KE, IS-1, IE, JS, JE )
            call ATMOS_DYN_FVM_massflux_flux_to_kgs( tflx(:,:,:,YDIR), YDIR, KS, KE, IS, IE, JS-1, JE )
         end if

         ! The filter changes DENS in flux form: its mass flux is a part of the mass flux, as that of num_diff
         ! with EVAL_TYPE_NUMFILTER = 'TENDENCY', for the tracer advection, the history and the monitor.
         !$omp parallel
         !$omp do OMP_SCHEDULE_ collapse(2)
         !$acc kernels async
         do j = JS, JE
         do i = IS, IE
         do k = KS, KE-1
            mflx_av(k,i,j,ZDIR) = mflx_av(k,i,j,ZDIR) + mflx_nf(k,i,j,ZDIR)
         end do
         end do
         end do
         !$acc end kernels
         !$omp end do nowait
         if ( .not. TwoD ) then
            !$omp do OMP_SCHEDULE_ collapse(2)
            !$acc kernels async
            do j = JS, JE
            do i = IS-1, IE
            do k = KS, KE
               mflx_av(k,i,j,XDIR) = mflx_av(k,i,j,XDIR) + mflx_nf(k,i,j,XDIR)
            end do
            end do
            end do
            !$acc end kernels
            !$omp end do nowait
         end if
         !$omp do OMP_SCHEDULE_ collapse(2)
         !$acc kernels async
         do j = JS-1, JE
         do i = IS, IE
         do k = KS, KE
            mflx_av(k,i,j,YDIR) = mflx_av(k,i,j,YDIR) + mflx_nf(k,i,j,YDIR)
         end do
         end do
         end do
         !$acc end kernels
         !$omp end do
         !$omp end parallel
         ! The fluxes of rho*theta and the momentum of the filter are a part of those for the history, with the
         ! weight of a short step as the mass flux (mflx = mflx_av * rnstep), in both the split and the non-split schemes
         if ( do_tflx ) call accumulate_tflx( tflx_av, tflx, rnstep, BND_W, BND_S, TwoD )
         if ( do_momflx ) then
            ! the momentum fluxes of the filter (per unit computational area of the face) integrated over the faces
            call momflx_times_area( momflx, CDZ, FDZ, CDX, FDX, CDY, FDY, TwoD )
            call ATMOS_DYN_accumulate_momflx( momflx_av, momflx, rnstep, .false. )
         end if
         call PROF_rapend("DYN_Large_Numfilter", 2)
       endif

       call PROF_rapstart("DYN_Large_post",2)
       if ( SplitExplicit_flag .and. step < nstep ) then
          ! the state in the new variables is formed at the last substep (the short step exchanges the deviations)
       else
       !$omp parallel do default(none) private(i,j) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JSB,JEB,ISB,IEB,KS,KE,KA,NV_MOMZ)
       !$acc parallel vector_length(32) async
       !$acc loop collapse(2)
       do j  = JSB, JEB
       do i  = ISB, IEB
          NV_MOMZ(   1:KS-1,i,j) = 0.0_RP
          NV_MOMZ(KE+1:KA,  i,j) = 0.0_RP
       enddo
       enddo
       !$acc end parallel
       end if
       call PROF_rapend("DYN_Large_post",2)

       ! the state; with the split-explicit scheme only at the last short step of the stage: before it, the deviations
       ! DDENS, DMOMX, DMOMY and DRHOT are exchanged in the short step, and DMOMZ is read only in the columns of the
       ! inner cells (the fast step, the state of the end of the stage and the averages of USE_AVERAGE) and is not
       ! exchanged
       if ( ( .not. SplitExplicit_flag ) .or. step == nstep ) then

         call PROF_rapstart("DYN_Large_COMM",3)
         call COMM_vars8( NV_DENS(:,:,:), I_COMM_DENS )
         call COMM_vars8( NV_MOMZ(:,:,:), I_COMM_MOMZ )
         call COMM_vars8( NV_MOMX(:,:,:), I_COMM_MOMX )
         call COMM_vars8( NV_MOMY(:,:,:), I_COMM_MOMY )
         call COMM_vars8( NV_RHOT(:,:,:), I_COMM_RHOT )
         do iv = 1, VA
            call COMM_vars8( PROG(:,:,:,iv), I_COMM_PROG(iv) )
         end do
         call COMM_wait ( NV_DENS(:,:,:), I_COMM_DENS, .false., async=.true. )
         call COMM_wait ( NV_MOMZ(:,:,:), I_COMM_MOMZ, .false., async=.true. )
         call COMM_wait ( NV_MOMX(:,:,:), I_COMM_MOMX, .false., async=.true. )
         call COMM_wait ( NV_MOMY(:,:,:), I_COMM_MOMY, .false., async=.true. )
         call COMM_wait ( NV_RHOT(:,:,:), I_COMM_RHOT, .false. )
         do iv = 1, VA
            call COMM_wait ( PROG(:,:,:,iv), I_COMM_PROG(iv), .false. )
         end do
         call PROF_rapend("DYN_Large_COMM",3)

         ! the view of DENS (the model array on the inner cells and in the halos toward the neighbour processes),
         ! which the pieces of the large step and of the next short step read; the other views are written after
         ! the short steps
         call PROF_rapstart("DYN_Large_post",2)
         call ATMOS_DYN_FVM_massflux_to_view_dens( DENS, NV_DENS,                    & ! (inout, in)
                                                   BND_W, BND_E, BND_S, BND_N, TwoD  ) ! (in)
         call PROF_rapend("DYN_Large_post",2)

       endif

       call PROF_rapstart("DYN_Large_post",2)
       if ( USE_AVERAGE .and. SplitExplicit_flag ) then
          ! the means of the states after the substeps in the new variables (the time n plus the deviations; the
          ! last one is the state of the end of the stage, after the filter), converted to the present form after
          ! the short steps
          if ( step < nstep ) then
             !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
             !$omp shared(JSB,JEB,ISB,IEB,KS,KE,rnstep,DENS_av,MOMZ_av,MOMX_av,MOMY_av,RHOT_av) &
             !$omp shared(DENS0,MOMZ0,MOMX0,MOMY0,RHOT0,DDENS,DMOMZ,DMOMX,DMOMY,DRHOT) &
             !$omp shared(VOL_XYZ,AREAZJ_XY,AREAX_UYZ,AREAY_XVZ)
             !$acc kernels async
             do j = JSB, JEB
             do i = ISB, IEB
             do k = KS, KE
                DENS_av(k,i,j) = DENS_av(k,i,j) + ( VOL_XYZ  (k,i,j) * DENS0(k,i,j) + DDENS(k,i,j) ) * rnstep
                MOMZ_av(k,i,j) = MOMZ_av(k,i,j) + ( AREAZJ_XY(  i,j) * MOMZ0(k,i,j) + DMOMZ(k,i,j) ) * rnstep
                MOMX_av(k,i,j) = MOMX_av(k,i,j) + ( AREAX_UYZ(k,i,j) * MOMX0(k,i,j) + DMOMX(k,i,j) ) * rnstep
                MOMY_av(k,i,j) = MOMY_av(k,i,j) + ( AREAY_XVZ(k,i,j) * MOMY0(k,i,j) + DMOMY(k,i,j) ) * rnstep
                RHOT_av(k,i,j) = RHOT_av(k,i,j) + ( VOL_XYZ  (k,i,j) * RHOT0(k,i,j) + DRHOT(k,i,j) ) * rnstep
             end do
             end do
             end do
             !$acc end kernels
          else
             !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
             !$omp shared(JSB,JEB,ISB,IEB,KS,KE,rnstep,DENS_av,MOMZ_av,MOMX_av,MOMY_av,RHOT_av) &
             !$omp shared(NV_DENS,NV_MOMZ,NV_MOMX,NV_MOMY,NV_RHOT)
             !$acc kernels async
             do j = JSB, JEB
             do i = ISB, IEB
             do k = KS, KE
                DENS_av(k,i,j) = DENS_av(k,i,j) + NV_DENS(k,i,j) * rnstep
                MOMZ_av(k,i,j) = MOMZ_av(k,i,j) + NV_MOMZ(k,i,j) * rnstep
                MOMX_av(k,i,j) = MOMX_av(k,i,j) + NV_MOMX(k,i,j) * rnstep
                MOMY_av(k,i,j) = MOMY_av(k,i,j) + NV_MOMY(k,i,j) * rnstep
                RHOT_av(k,i,j) = RHOT_av(k,i,j) + NV_RHOT(k,i,j) * rnstep
             end do
             end do
             end do
             !$acc end kernels
          end if
       else if ( USE_AVERAGE ) then
          ! the means of Z, X, Y and Theta, converted to the present form after the short steps
          !$omp parallel do
          !$acc kernels async
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KS, KE
             DENS_av(k,i,j) = DENS_av(k,i,j) + DENS(k,i,j) * rnstep
             MOMZ_av(k,i,j) = MOMZ_av(k,i,j) + NV_MOMZ(k,i,j) * rnstep
             MOMX_av(k,i,j) = MOMX_av(k,i,j) + NV_MOMX(k,i,j) * rnstep
             MOMY_av(k,i,j) = MOMY_av(k,i,j) + NV_MOMY(k,i,j) * rnstep
             RHOT_av(k,i,j) = RHOT_av(k,i,j) + NV_RHOT(k,i,j) * rnstep
          end do
          end do
          end do
          !$acc end kernels
       endif
       if ( SplitExplicit_flag ) then
         !$omp parallel
         !$acc kernels async
         do n = 1, 3
         !$omp do
         do j = JSB, JEB
         do i = ISB, IEB
         do k = KS, KE
            mflx_av(k,i,j,n) = mflx_av(k,i,j,n) + mflx(k,i,j,n) + mflx_se(k,i,j,n)
         end do
         end do
         end do
         !$omp end do nowait
         end do
         !$acc end kernels
         !$omp end parallel
       else
         !$omp parallel
         !$acc kernels async
         do n = 1, 3
         !$omp do
         do j = JSB, JEB
         do i = ISB, IEB
         do k = KS, KE
            mflx_av(k,i,j,n) = mflx_av(k,i,j,n) + mflx(k,i,j,n)
         end do
         end do
         end do
         !$omp end do nowait
         end do
         !$acc end kernels
         !$omp end parallel
       end if
       call PROF_rapend("DYN_Large_post",2)
    enddo ! dynamical steps

    call PROF_rapstart("DYN_Large_post",2)
    ! the views of MOMZ, MOMX, MOMY and RHOT, for the tracers, the history, the monitor and the caller
    call ATMOS_DYN_FVM_massflux_to_views_nodens( MOMZ,    MOMX,    MOMY,    RHOT,    & ! (inout)
                                                 NV_MOMZ, NV_MOMX, NV_MOMY, NV_RHOT, & ! (in)
                                                 BND_W, BND_E, BND_S, BND_N, TwoD    ) ! (in)
    if ( USE_AVERAGE .and. SplitExplicit_flag ) then
       ! the means of D, Z, X, Y and Theta in the present form (on all the points of the averages, the halos at the
       ! lateral boundaries of the domain included, where they are those of the state at the entry within rounding)
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JSB,JEB,ISB,IEB,KS,KE,DENS_av,MOMZ_av,MOMX_av,MOMY_av,RHOT_av) &
       !$omp shared(AREAZJ_XY,AREAX_UYZ,AREAY_XVZ,VOL_XYZ)
       !$acc kernels async
       do j = JSB, JEB
       do i = ISB, IEB
       do k = KS, KE
          DENS_av(k,i,j) = DENS_av(k,i,j) / VOL_XYZ  (k,i,j)
          MOMZ_av(k,i,j) = MOMZ_av(k,i,j) / AREAZJ_XY(  i,j)
          MOMX_av(k,i,j) = MOMX_av(k,i,j) / AREAX_UYZ(k,i,j)
          MOMY_av(k,i,j) = MOMY_av(k,i,j) / AREAY_XVZ(k,i,j)
          RHOT_av(k,i,j) = RHOT_av(k,i,j) / VOL_XYZ  (k,i,j)
       end do
       end do
       end do
       !$acc end kernels
    else if ( USE_AVERAGE ) then
       ! the means of Z, X, Y and Theta in the present form (on all the points of the averages, the halos at the
       ! lateral boundaries of the domain included, where they are those of the state at the entry within rounding)
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JSB,JEB,ISB,IEB,KS,KE,MOMZ_av,MOMX_av,MOMY_av,RHOT_av) &
       !$omp shared(AREAZJ_XY,AREAX_UYZ,AREAY_XVZ,VOL_XYZ)
       !$acc kernels async
       do j = JSB, JEB
       do i = ISB, IEB
       do k = KS, KE
          MOMZ_av(k,i,j) = MOMZ_av(k,i,j) / AREAZJ_XY(  i,j)
          MOMX_av(k,i,j) = MOMX_av(k,i,j) / AREAX_UYZ(k,i,j)
          MOMY_av(k,i,j) = MOMY_av(k,i,j) / AREAY_XVZ(k,i,j)
          RHOT_av(k,i,j) = RHOT_av(k,i,j) / VOL_XYZ  (k,i,j)
       end do
       end do
       end do
       !$acc end kernels
    end if
    if ( USE_AVERAGE ) then
       ! the rho*theta equivalent to the composition change removed also from the mean (issue #4111): the last short
       ! step (weight rnstep) is already corrected, so that the mean is consistent with the tracers of the end of the
       ! step, QTRC_av (the inner cells; ATMOS_DYN fills the halos of RHOT_av)
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JS,JE,IS,IE,KS,KE,RHOT_av,RHOT_tc,dtl_whole,rnstep)
       !$acc kernels async
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOT_av(k,i,j) = RHOT_av(k,i,j) - RHOT_tc(k,i,j) * dtl_whole * ( 1.0_RP - rnstep )
       end do
       end do
       end do
       !$acc end kernels
    end if
    call PROF_rapend("DYN_Large_post",2)


    !###########################################################################
    ! Update Tracers
    !###########################################################################

    call PROF_rapstart("DYN_Large_post",2)

    !$omp parallel
    !$acc kernels async
    do n = 1, 3
!OCL XFILL
      !$omp do
      do j = JSB, JEB
      do i = ISB, IEB
      do k = KS, KE
        mflx(k,i,j,n) = mflx_av(k,i,j,n) * rnstep
      end do
      end do
      end do
      !$omp end do nowait
    end do
    !$acc end kernels
    !$omp end parallel
    ! the mean mass flux stays in [kg/s] for the tracers (converted to the output form for the history and the
    ! monitor only)
    call PROF_rapend("DYN_Large_post",2)

    call PROF_rapstart("DYN_Large_COMM_MFLX",3)
    call COMM_vars8( mflx(:,:,:,ZDIR), I_COMM_mflx_z )
    if ( .not. TwoD ) call COMM_vars8( mflx(:,:,:,XDIR), I_COMM_mflx_x )
    call COMM_vars8( mflx(:,:,:,YDIR), I_COMM_mflx_y )
    ! the vertical mass flux is not calculated in the halo; fill it at the domain boundary,
    ! where the flux-corrected tracer advection refers to the column IS-1 (and IE+1, JS-1, JE+1)
    call COMM_wait ( mflx(:,:,:,ZDIR), I_COMM_mflx_z, .true. )
    if ( .not. TwoD ) call COMM_wait ( mflx(:,:,:,XDIR), I_COMM_mflx_x, .false. )
    call COMM_wait ( mflx(:,:,:,YDIR), I_COMM_mflx_y, .false. )
    call ATMOS_DYN_fill_mass_flux_halo( mflx, BND_W, BND_E, BND_S, BND_N, TwoD )
    ! the copies of the halos at the domain boundaries are those of the present form: scale them by the areas
    call ATMOS_DYN_FVM_massflux_scale_halo( mflx, BND_W, BND_E, BND_S, BND_N, TwoD )
    call PROF_rapend("DYN_Large_COMM_MFLX",3)

#ifndef DRY

    !------------------------------------------------------------------------
    ! Update each tracer
    !------------------------------------------------------------------------

    ! the mass of the cells at the beginning of the large step; that of its end is NV_DENS
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JS,JE,IS,IE,KS,KE,NV_DENS0,VOL_XYZ,DENS0)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       NV_DENS0(k,i,j) = VOL_XYZ(k,i,j) * DENS0(k,i,j)
    end do
    end do
    end do
    !$acc end kernels

    do iq = 1, QA

      if ( TRACER_ADVC(iq) ) then

        if ( FLAG_TRACER_SPLIT_TEND ) then
          call PROF_rapstart("DYN_Tracer_Split", 2)
          ! Apply the source once to the time-level-n tracer mass: the update base of
          ! each large-step RK stage. The fluxes of the first stage are calculated from
          ! it, and those of the later stages from the previous stage, still in QTRC
          ! (as without the split), so that the stages form the RK scheme (issue #4420).
          ! DENS0 is required here because the update base is multiplied by DENS0.
          !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
          !$omp shared(KA,IA,JA,iq,QTRC0,QTRC_split,RHOQ_t,DENS0,dtl)
          !$acc kernels async
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
            QTRC_split(k,i,j) = QTRC0(k,i,j,iq) + RHOQ_t(k,i,j,iq) * dtl / DENS0(k,i,j)
          end do
          end do
          end do
          !$acc end kernels
          if ( Lfirst ) then
            !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
            !$omp shared(KA,IA,JA,iq,QTRC,QTRC_split)
            !$acc kernels async
            do j = 1, JA
            do i = 1, IA
            do k = 1, KA
              QTRC(k,i,j,iq) = QTRC_split(k,i,j)
            end do
            end do
            end do
            !$acc end kernels
          end if
          RHOQ_tn => ZERO
          call PROF_rapend("DYN_Tracer_Split", 2)
        else
          RHOQ_tn => RHOQ_t(:,:,:,iq)
        end if

        if ( ND_COEF_Q > 0.0_RP ) then
          call PROF_rapstart("DYN_Large_Numfilter", 2)
          call ATMOS_DYN_FVM_numfilter_flux_q( num_diff_q(:,:,:,:),                           & ! (inout)
                                          DENS0, QTRC(:,:,:,iq), iq==I_QV, GSQRT,             & ! (in)
                                          FDZ, FDX, FDY, TwoD, dtl,                           & ! (in)
                                          REF_qv, iq,                                         & ! (in)
                                          ND_COEF_Q, ND_LAPLACIAN_NUM, ND_SFC_FACT, ND_USE_RS ) ! (in)
          call PROF_rapend  ("DYN_Large_Numfilter", 2)
        endif

        call PROF_rapstart("DYN_Tracer_Tinteg", 2)

        if ( TRACER_REF(iq) > 0 ) then

          if ( TRACER_REF(iq) .ne. ref_id ) then
            LOG_ERROR("ATMOS_DYN_Tstep_large_fvm_heve",*) "Reference ID is invalid!", TRACER_REF(iq), ref_id, iq
            call PRC_abort
          end if
          if ( FLAG_TRACER_SPLIT_TEND ) then
            ! Use the same source-updated reference as the saved reference flux.
            !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
            !$omp shared(KA,IA,JA,iq,QTRC0,QTRC_ref_split,RHOQ_t,DENS0,dtl,TRACER_REF)
            !$acc kernels async
            do j = 1, JA
            do i = 1, IA
            do k = 1, KA
              QTRC_ref_split(k,i,j) = QTRC0(k,i,j,TRACER_REF(iq)) &
                                   + RHOQ_t(k,i,j,TRACER_REF(iq)) * dtl / DENS0(k,i,j)
            end do
            end do
            end do
            !$acc end kernels
            call ATMOS_DYN_tstep_tracer_fvm_heve_ref( &
                QTRC(:,:,:,iq),              & ! (inout)
                qflx(:,:,:,:),               & ! (out)
                QTRC_split, RHOQ_tn,        & ! (in)
                QTRC_ref_split,             & ! (in)
                NV_DENS0, NV_DENS,           & ! (in)
                qflx_ref, num_diff_q,        & ! (in)
                CDZ,                         & ! (in)
                TwoD,                        & ! (in)
                dtl,                         & ! (in)
                ND_COEF_Q > 0.0_RP           ) ! (in) num_diff_q is zero otherwise

          else
            call ATMOS_DYN_tstep_tracer_fvm_heve_ref( &
                QTRC(:,:,:,iq),              & ! (inout)
                qflx(:,:,:,:),               & ! (out)
                QTRC0(:,:,:,iq), RHOQ_tn,    & ! (in)
                QTRC0(:,:,:,TRACER_REF(iq)), & ! (in)
                NV_DENS0, NV_DENS,           & ! (in)
                qflx_ref, num_diff_q,        & ! (in)
                CDZ,                         & ! (in)
                TwoD,                        & ! (in)
                dtl,                         & ! (in)
                ND_COEF_Q > 0.0_RP           ) ! (in) num_diff_q is zero otherwise

          end if

        else

          if ( FLAG_TRACER_SPLIT_TEND ) then
            ! EULER and LINRK copy the input with synchronous kernels.
            ! Complete the split update before handing it to the integrator.
            !$acc wait
            call ATMOS_DYN_tinteg_tracer( &
                QTRC(:,:,:,iq),              & ! (inout)
                qflx(:,:,:,:),               & ! (out)
                QTRC_split, RHOQ_tn,        & ! (in)
                NV_DENS0, NV_DENS,           & ! (in)
                DENS0, DENS,                 & ! (in)
                mflx, num_diff_q,            & ! (in)
                CDZ,                         & ! (in)
                BND_W, BND_E, BND_S, BND_N,  & ! (in)
                TwoD,                        & ! (in)
                dtl,                         & ! (in)
                Llast .AND. FLAG_FCT_TRACER, & ! (in)
                FLAG_FCT_ALONG_STREAM,       & ! (in)
                ND_COEF_Q > 0.0_RP           ) ! (in) num_diff_q is zero otherwise

          else
            call ATMOS_DYN_tinteg_tracer( &
                QTRC(:,:,:,iq),              & ! (inout)
                qflx(:,:,:,:),               & ! (out)
                QTRC0(:,:,:,iq), RHOQ_tn,    & ! (in)
                NV_DENS0, NV_DENS,           & ! (in)
                DENS0, DENS,                 & ! (in)
                mflx, num_diff_q,            & ! (in)
                CDZ,                         & ! (in)
                BND_W, BND_E, BND_S, BND_N,  & ! (in)
                TwoD,                        & ! (in)
                dtl,                         & ! (in)
                Llast .AND. FLAG_FCT_TRACER, & ! (in)
                FLAG_FCT_ALONG_STREAM,       & ! (in)
                ND_COEF_Q > 0.0_RP           ) ! (in) num_diff_q is zero otherwise

          end if

        end if

          call PROF_rapend  ("DYN_Tracer_Tinteg", 2)

          if ( ref_save(iq) ) then
            !$omp workshare
            !$acc kernels async
            qflx_ref(:,:,:,:) = qflx(:,:,:,:)
            !$acc end kernels
            !$omp end workshare
            ref_id = iq
          end if

          if ( Llast ) then
            call PROF_rapstart("DYN_Large_trc_post",2)
            do iv = 1, 3
              call FILE_HISTORY_query( HIST_qflx(iv,iq), do_put )
              if ( do_put .or. ( MONIT_lateral_flag_q(iv) .and. TRACER_MASS(iq) == 1.0_RP ) ) then
                call flux_to_output( iv, qflx, .false. )
                !$acc wait
                call FILE_HISTORY_put( HIST_qflx(iv,iq), qflx(:,:,:,iv) )
              end if
            end do

            if ( TRACER_MASS(iq) == 1.0_RP ) then
              if ( BND_W .and. MONIT_qflx_west > 0 ) then
                !$omp parallel do
                !$acc kernels async
                do j = JS, JE
                do k = KS, KE
                  qflx_west(k,j) = qflx_west(k,j) + qflx(k,IS-1,j,XDIR)
                end do
                end do
                !$acc end kernels
              end if
              if ( BND_E .and. MONIT_qflx_east > 0 ) then
                !$omp parallel do
                !$acc kernels async
                do j = JS, JE
                do k = KS, KE
                  qflx_east(k,j) = qflx_east(k,j) + qflx(k,IE,j,XDIR)
                end do
                end do
                !$acc end kernels
              end if
              if ( BND_S .and. MONIT_qflx_south > 0 ) then
                !$omp parallel do
                !$acc kernels async
                do i = IS, IE
                do k = KS, KE
                  qflx_south(k,i) = qflx_south(k,i) + qflx(k,i,JS-1,YDIR)
                end do
                end do
                !$acc end kernels
              end if
              if ( BND_N .and. MONIT_qflx_north > 0 ) then
                !$omp parallel do
                !$acc kernels async
                do i = IS, IE
                do k = KS, KE
                  qflx_north(k,i) = qflx_north(k,i) + qflx(k,i,JE,YDIR)
                end do
                end do
                !$acc end kernels
            end if

          end if
          call PROF_rapend("DYN_Large_trc_post",2)
        end if

      else

        !$omp parallel do
        !$acc kernels async
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
          QTRC(k,i,j,iq) = ( QTRC0(k,i,j,iq) * DENS0(k,i,j) &
                          + RHOQ_t(k,i,j,iq) * dtl          ) / DENS(k,i,j)
        end do
        end do
        end do
        !$acc end kernels

      end if

      call PROF_rapstart("DYN_Large_COMM_QTRC",2)
      call COMM_vars8( QTRC(:,:,:,iq), I_COMM_QTRC(iq) )
      call PROF_rapend("DYN_Large_COMM_QTRC",2)


    enddo ! scalar quantities loop

    call PROF_rapstart("DYN_Large_COMM_QTRC",2)
    do iq = 1, QA
      call COMM_wait ( QTRC(:,:,:,iq), I_COMM_QTRC(iq), .false. )
    enddo
    ! Tracers are an end-of-step snapshot, not a short-step average. Copy only
    ! after unpacking, including the lateral halos and the vertical boundary values.
    if ( USE_AVERAGE ) then
       !$omp parallel do private(k,i,j,iq) OMP_SCHEDULE_ collapse(3)
       !$acc kernels async
       ! collapse(4) explicitly: iq is passed by reference to COMM_wait above, and nvfortran otherwise
       ! schedules the loop over iq on QA gangs only
       !$acc loop independent collapse(4)
       do iq = 1, QA
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          QTRC_av(k,i,j,iq) = QTRC(min(max(k,KS),KE),i,j,iq)
       enddo
       enddo
       enddo
       enddo
       !$acc end kernels
    endif
    call PROF_rapend("DYN_Large_COMM_QTRC",2)
#endif

    if ( Llast ) then
       call PROF_rapstart("DYN_Large_hist",2)

       !- history ---------------------------------------
       !$acc wait
       call FILE_HISTORY_put( HIST_phys(1), DENS_tp )
       call FILE_HISTORY_put( HIST_phys(2), MOMZ_tp )
       call FILE_HISTORY_put( HIST_phys(3), MOMX_tp )
       call FILE_HISTORY_put( HIST_phys(4), MOMY_tp )
       call FILE_HISTORY_put( HIST_phys(5), RHOT_tp )
       call FILE_HISTORY_put( HIST_comp, RHOT_tc )

       call FILE_HISTORY_put( HIST_damp(1), damp_t_DENS )
       call FILE_HISTORY_put( HIST_damp(2), damp_t_MOMZ )
       call FILE_HISTORY_put( HIST_damp(3), damp_t_MOMX )
       call FILE_HISTORY_put( HIST_damp(4), damp_t_MOMY )
       call FILE_HISTORY_put( HIST_damp(5), damp_t_RHOT )

       do iv = 1, 3
         call FILE_HISTORY_query( HIST_mflx(iv), do_put )
         call FILE_HISTORY_query( HIST_mflx_old(iv), do_put_old )
         if ( do_put .or. do_put_old .or. MONIT_lateral_flag(iv) ) then
           call flux_to_output( iv, mflx, .true. )
           !$acc wait
           call FILE_HISTORY_put( HIST_mflx(iv), mflx(:,:,:,iv) )
           call FILE_HISTORY_put( HIST_mflx_old(iv), mflx(:,:,:,iv) )
         end if
       end do

       do iv = 1, 3
         call FILE_HISTORY_query( HIST_tflx(iv), do_put )
         if ( do_put ) then
           ! averaged over the short time steps (do_tflx is true); in [K kg/s] with the new variables
           call flux_to_output( iv, tflx_av, .false. )
           !$acc wait
           call FILE_HISTORY_put( HIST_tflx(iv), tflx_av(:,:,:,iv) )
         end if
       end do

       if ( do_momflx ) then
         do m = 1, 3
         do iv = 1, 3
           call put_momflx( HIST_momflx(iv,m), iv, m, momflx_av(:,:,:,iv,m), &
                            CDZ, FDZ, CDX, FDX, CDY, FDY, GSQRT, MAPF, TwoD )
         end do
         end do
       end if

       !- monitor mass budget ------------------------------------
       !$acc wait
       call MONITOR_put( MONIT_damp_mass, damp_t_DENS(:,:,:) )
       if ( IS>1 ) &
       call MONITOR_put_lateral_flux( MONIT_mflx_west, BND_W .and. MONIT_mflx_west > 0, mflx(:,IS-1,:,XDIR), zero_x )
       call MONITOR_put_lateral_flux( MONIT_mflx_east, BND_E .and. MONIT_mflx_east > 0, mflx(:,IE,:,XDIR), zero_x )
       if ( JS>1 ) &
       call MONITOR_put_lateral_flux( MONIT_mflx_south, BND_S .and. MONIT_mflx_south > 0, mflx(:,:,JS-1,YDIR), zero_y )
       call MONITOR_put_lateral_flux( MONIT_mflx_north, BND_N .and. MONIT_mflx_north > 0, mflx(:,:,JE,YDIR), zero_y )

       call MONITOR_put( MONIT_damp_qtot, DENS_tq(:,:,:) )
       call MONITOR_put_lateral_flux( MONIT_qflx_west, BND_W, qflx_west, zero_x )
       call MONITOR_put_lateral_flux( MONIT_qflx_east, BND_E, qflx_east, zero_x )
       call MONITOR_put_lateral_flux( MONIT_qflx_south, BND_S, qflx_south, zero_y )
       call MONITOR_put_lateral_flux( MONIT_qflx_north, BND_N, qflx_north, zero_y )

       call PROF_rapend("DYN_Large_hist",2)
    end if

    !$acc wait
    !$acc end data
    !$acc end data
    !$acc end data
    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve


  !-- private subroutines --------------------------------------------

  !-----------------------------------------------------------------------------
  !> The tendencies of the large step in the new variables of the large step: the tendencies of the new variables
  !! (D_t = VOL_XYZ DENS_t, Z_t = J33G AREAZ_XY MOMZ_t, X_t = AREAX_UYZ MOMX_t, Y_t = AREAY_XVZ MOMY_t,
  !! Theta_t = VOL_XYZ RHOT_t) are written in DENS_t to RHOT_t by the kernels that compute them, on the inner cells,
  !! before their exchanges. The damping and the nudging are those of the present form (on DENS, the velocities and
  !! POTT): they read the view DENS and the new variables MOMZ, MOMX, MOMY and RHOT (Z, X, Y, Theta) times the
  !! reciprocals of the coefficients (the views within rounding; one way, so no bias accumulates); the terms of the
  !! damping of the density on the momenta and RHOT use X / ( DENS + DENS ) etc. directly (one multiplication less:
  !! within rounding of the present form).
  !! The points not written by the kernels are 0 (the levels outside), or the exchanged values of the neighbour
  !! processes; those in the halos at the lateral boundaries of the domain are not set
  subroutine DYN_Large_Tendency_nv( &
    damp_t_DENS, damp_t_MOMZ, damp_t_MOMX, damp_t_MOMY, damp_t_RHOT, &
    DENS, MOMZ, MOMX, MOMY, RHOT,                                    &
    DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOT_tc,            &
    DENS_tqd, BND_QA, BND_IQ, BND_SMOOTHER_FACT,                     &
    DAMP_DENS, DAMP_VELZ, DAMP_VELX, DAMP_VELY, DAMP_POTT,           &
    DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,               &
    DAMP_alpha_VELY, DAMP_alpha_POTT,                                &
    spnudge_tend, diff, diff2, diff3,                                &
    TwoD, tavg_coef )

    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_file_history, only: &
       FILE_HISTORY_query
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_fill_halo
    use scale_spnudge, only: &
       SPNUDGE_uv, SPNUDGE_pt
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       VOL_XYZ,    &
       RVOL_XYZ,   &
       AREAX_UYZ,  &
       AREAY_XVZ,  &
       AREAZJ_XY,  &
       RAREAX_UYZ, &
       RAREAY_XVZ, &
       RAREAZ_XY
    implicit none

    real(RP), intent(inout) :: damp_t_DENS(KA,IA,JA)
    real(RP), intent(inout) :: damp_t_MOMZ(KA,IA,JA)
    real(RP), intent(out) :: damp_t_MOMX(KA,IA,JA)
    real(RP), intent(out) :: damp_t_MOMY(KA,IA,JA)
    real(RP), intent(out) :: damp_t_RHOT(KA,IA,JA)
    real(RP), intent(in)    :: DENS(KA,IA,JA) !< the view of D
    real(RP), intent(in)    :: MOMZ(KA,IA,JA) !< Z
    real(RP), intent(in)    :: MOMX(KA,IA,JA) !< X
    real(RP), intent(in)    :: MOMY(KA,IA,JA) !< Y
    real(RP), intent(in)    :: RHOT(KA,IA,JA) !< Theta
    real(RP), intent(in)    :: DENS_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tc(KA,IA,JA) ! the tendency of RHOT equivalent to the composition change (issue #4111)

    real(RP), intent(in)    :: DENS_tqd(KA,IA,JA) ! density tendency by the nudging of the mass tracers (weighted)
    integer,  intent(in)    :: BND_QA
    integer,  intent(in)    :: BND_IQ(QA)
    real(RP), intent(in)    :: BND_SMOOTHER_FACT
    real(RP), intent(in)    :: DAMP_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_POTT(KA,IA,JA)
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA) ! work variable
    real(RP), intent(out) :: diff(KA,IA,JA)   ! work variable
    real(RP), intent(out) :: diff2(KA,IA,JA)  ! work variable
    real(RP), intent(out) :: diff3(KA,IA,JA)  ! work variable
    logical, intent(in) :: TwoD
    real(RP), intent(in) :: tavg_coef

    real(RP) :: damp
    integer  :: i, j, k
#ifdef _OPENACC
    integer  :: kk
#endif

    logical :: do_put
    !---------------------------------------------------------

    !$acc data copy(damp_t_DENS,damp_t_MOMZ) &
    !$acc      copyout(damp_t_MOMX,damp_t_MOMY,damp_t_RHOT, &
    !$acc              spnudge_tend,diff,diff2,diff3) &
    !$acc      copyin(DENS,MOMZ,MOMX,MOMY,RHOT,DENS_tp,MOMZ_tp,MOMX_tp,MOMY_tp,RHOT_tp,RHOT_tc, &
    !$acc             DENS_tqd,BND_IQ,DAMP_DENS,DAMP_VELZ,DAMP_VELX,DAMP_POTT,DAMP_alpha_DENS,DAMP_alpha_VELZ,DAMP_alpha_VELX,DAMP_alpha_VELY,DAMP_alpha_POTT)

    !- < Density >-----

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
    !$acc kernels async
    do j = JS-1, JE+1
    do i = max(IS-1,1), min(IE+1,IA)
    do k = KS, KE
      diff(k,i,j) = DENS(k,i,j) - DAMP_DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    call FILE_HISTORY_query( HIST_damp(1), do_put )
    do_put = do_put .or. ( MONIT_damp_mass > 0 ) ! also accumulated for the monitor (MASSTND_DAMP)
    if ( ATMOS_DYN_denscol_enabled ) then
      ! nudging of the column-mass anomaly (ATMOS_BOUNDARY_DENS_COLUMN): its total over the domain is zero
      call ATMOS_DYN_denscol_tend( diff3,                                      & ! (out)
                                   diff, DAMP_alpha_DENS, BND_SMOOTHER_FACT, TwoD, & ! (in)
                                   diff2                                       ) ! (work)
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        DENS_damp(k,i,j) = diff3(k,i,j) &
            + DENS_tqd(k,i,j) ! density change due to rayleigh damping for tracers (see DYN_Large_Tendency_qtrc)
        DENS_t(k,i,j) = VOL_XYZ(k,i,j) &
                      * ( DENS_tp(k,i,j) & ! tendency from physical step
                        + DENS_damp(k,i,j) )
        if ( do_put ) damp_t_DENS(k,i,j) = damp_t_DENS(k,i,j) + DENS_damp(k,i,j) * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
    else if ( TwoD ) then
      !$omp parallel do default(none) OMP_SCHEDULE_ &
      !$omp private(j,k) &
      !$omp shared(IS,JS,JE,KS,KE) &
      !$omp shared(DAMP_alpha_DENS,diff,DENS_tqd,DENS_t,DENS_tp,BND_SMOOTHER_FACT,VOL_XYZ) &
      !$omp shared(damp_t_DENS,DENS_damp,do_put,tavg_coef)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do k = KS, KE
        DENS_damp(k,IS,j) = - DAMP_alpha_DENS(k,IS,j) &
            * ( diff(k,IS,j) & ! rayleigh damping
               - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
               * 0.25_RP * BND_SMOOTHER_FACT ) & ! horizontal smoother
            + DENS_tqd(k,IS,j) ! density change due to rayleigh damping for tracers (see DYN_Large_Tendency_qtrc)
        DENS_t(k,IS,j) = VOL_XYZ(k,IS,j) &
                       * ( DENS_tp(k,IS,j) & ! tendency from physical step
                         + DENS_damp(k,IS,j) )
         if ( do_put ) damp_t_DENS(k,IS,j) = damp_t_DENS(k,IS,j) + DENS_damp(k,IS,j) * tavg_coef
      enddo
      enddo
      !$acc end kernels
    else
      !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
      !$omp private(i,j,k) &
      !$omp shared(JS,JE,IS,IE,KS,KE) &
      !$omp shared(DAMP_alpha_DENS,diff,DENS_tqd,DENS_t,DENS_tp,BND_SMOOTHER_FACT,VOL_XYZ) &
      !$omp shared(damp_t_DENS,DENS_damp,do_put,tavg_coef)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        DENS_damp(k,i,j) = - DAMP_alpha_DENS(k,i,j) &
            * ( diff(k,i,j) & ! rayleigh damping
               - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
               * 0.125_RP * BND_SMOOTHER_FACT ) & ! horizontal smoother
            + DENS_tqd(k,i,j) ! density change due to rayleigh damping for tracers (see DYN_Large_Tendency_qtrc)
        DENS_t(k,i,j) = VOL_XYZ(k,i,j) &
                      * ( DENS_tp(k,i,j) & ! tendency from physical step
                        + DENS_damp(k,i,j) )
         if ( do_put ) damp_t_DENS(k,i,j) = damp_t_DENS(k,i,j) + DENS_damp(k,i,j) * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
    end if

    call COMM_vars8( DENS_damp(:,:,:), I_COMM_DENS_damp )
    call COMM_vars8( DENS_t(:,:,:), I_COMM_DENS_t )

    !- < MOMZ >-----

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS-1, JE+1
    do i = max(IS-1,1), min(IE+1,IA)
    do k = KS, KE-1
      diff(k,i,j) = MOMZ(k,i,j) * RAREAZ_XY(i,j) - DAMP_VELZ(k,i,j) * ( DENS(k,i,j)+DENS(k+1,i,j) ) * 0.5_RP
    enddo
    enddo
    enddo
    !$acc end kernels

    ! Z_t: AREAZJ_XY times the tendency of MOMZ, in which the view of Z is used
    call FILE_HISTORY_query( HIST_damp(2), do_put )
    if ( TwoD ) then
      !$omp parallel do default(none) OMP_SCHEDULE_ &
      !$omp private(j,k,damp) &
      !$omp shared(IS,JS,JE,KS,KE) &
      !$omp shared(DENS_damp,DENS,MOMZ,AREAZJ_XY,RAREAZ_XY) &
      !$omp shared(DAMP_alpha_VELZ,diff,BND_SMOOTHER_FACT,MOMZ_t,MOMZ_tp) &
      !$omp shared(damp_t_MOMZ,do_put,tavg_coef)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do k = KS, KE-1
        damp = - DAMP_alpha_VELZ(k,IS,j) &
               * ( diff(k,IS,j) & ! rayleigh damping
                  - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
                  * 0.25_RP * BND_SMOOTHER_FACT ) ! horizontal smoother

        MOMZ_t(k,IS,j) = AREAZJ_XY(IS,j) &
                       * ( MOMZ_tp(k,IS,j) & ! tendency from physical step
                         + damp &
                         + ( DENS_damp(k,IS,j) + DENS_damp(k+1,IS,j) ) * ( MOMZ(k,IS,j) * RAREAZ_XY(IS,j) ) &
                         / ( DENS(k,IS,j) + DENS(k+1,IS,j) ) )
        if ( do_put ) damp_t_MOMZ(k,IS,j) = damp_t_MOMZ(k,IS,j) + damp * tavg_coef
      enddo
      enddo
      !$acc end kernels
    else
#ifdef _OPENACC
      ! MOMZ_t at 1:KS-1 and KE:KA are set to zero in this kernel with merge(),
      ! instead of in a separate kernel over (i,j), in which the accesses are strided.
      ! kk is the level clamped to KS:KE-1.
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = 1, KA
        kk = min( max( k, KS ), KE-1 )
        damp = - DAMP_alpha_VELZ(kk,i,j) &
               * ( diff(kk,i,j) & ! rayleigh damping
                  - ( diff(kk,i-1,j) + diff(kk,i+1,j) + diff(kk,i,j-1) + diff(kk,i,j+1) - diff(kk,i,j)*4.0_RP ) &
                  * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother

        MOMZ_t(k,i,j) = merge( AREAZJ_XY(i,j) &
                             * ( MOMZ_tp(kk,i,j) & ! tendency from physical step
                               + damp &
                               + ( DENS_damp(kk,i,j) + DENS_damp(kk+1,i,j) ) * ( MOMZ(kk,i,j) * RAREAZ_XY(i,j) ) &
                               / ( DENS(kk,i,j) + DENS(kk+1,i,j) ) ), &
                               0.0_RP, KS <= k .and. k <= KE-1 )
        if ( do_put .and. KS <= k .and. k <= KE-1 ) damp_t_MOMZ(k,i,j) = damp_t_MOMZ(k,i,j) + damp * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
#else
      !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
      !$omp private(i,j,k,damp) &
      !$omp shared(JS,JE,IS,IE,KS,KE) &
      !$omp shared(DENS_damp,DENS,MOMZ,AREAZJ_XY,RAREAZ_XY) &
      !$omp shared(DAMP_alpha_VELZ,diff,BND_SMOOTHER_FACT,MOMZ_t,MOMZ_tp) &
      !$omp shared(damp_t_MOMZ,do_put,tavg_coef)
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE-1
        damp = - DAMP_alpha_VELZ(k,i,j) &
               * ( diff(k,i,j) & ! rayleigh damping
                  - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
                  * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother

        MOMZ_t(k,i,j) = AREAZJ_XY(i,j) &
                      * ( MOMZ_tp(k,i,j) & ! tendency from physical step
                        + damp &
                        + ( DENS_damp(k,i,j) + DENS_damp(k+1,i,j) ) * ( MOMZ(k,i,j) * RAREAZ_XY(i,j) ) &
                        / ( DENS(k,i,j) + DENS(k+1,i,j) ) )
        if ( do_put ) damp_t_MOMZ(k,i,j) = damp_t_MOMZ(k,i,j) + damp * tavg_coef
      enddo
      enddo
      enddo
#endif
    end if
#ifdef _OPENACC
    if ( TwoD ) then
#endif
    !$omp parallel do
    !$acc kernels copy(momz_t) async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
      MOMZ_t( 1:KS-1,i,j) = 0.0_RP
      MOMZ_t(KE:KA  ,i,j) = 0.0_RP
    enddo
    enddo
    !$acc end kernels
#ifdef _OPENACC
    end if
#endif
    call COMM_vars8( MOMZ_t(:,:,:), I_COMM_MOMZ_t )

    !- < MOMX >-----

    call COMM_wait( DENS_damp(:,:,:), I_COMM_DENS_damp )

    if ( TwoD ) then
      !$omp parallel do private(j,k) OMP_SCHEDULE_
      !$acc kernels async
!OCL XFILL
      do j = JS-1, JE+1
      do k = KS, KE
        diff(k,IS,j) = MOMX(k,IS,j) * RAREAX_UYZ(k,IS,j) - DAMP_VELX(k,IS,j) * DENS(k,IS,j)
      enddo
      enddo
      !$acc end kernels
    else
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS-1, JE+1
      do i = IS-1, IE+1
      do k = KS, KE
        diff(k,i,j) = MOMX(k,i,j) * RAREAX_UYZ(k,i,j) - DAMP_VELX(k,i,j) * ( DENS(k,i,j)+DENS(k,i+1,j) ) * 0.5_RP
      enddo
      enddo
      enddo
      !$acc end kernels
    end if

    ! X_t = AREAX_UYZ ( MOMX_tp + damp ) + ( DENS_damp_i + DENS_damp_i+1 ) X / ( DENS_i + DENS_i+1 )
    call FILE_HISTORY_query( HIST_damp(3), do_put )
    if ( TwoD ) then
!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ &
      !$omp private(j,k,damp) &
      !$omp shared(IS,JS,JE,KS,KE) &
      !$omp shared(MOMX_t,MOMX_tp, DENS_damp,DENS,MOMX,AREAX_UYZ) &
      !$omp shared(DAMP_alpha_VELX,diff,BND_SMOOTHER_FACT) &
      !$omp shared(damp_t_MOMX,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do k = KS, KE
        damp = - DAMP_alpha_VELX(k,IS,j) &
            * ( diff(k,IS,j) & ! rayleigh damping
               - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
               * 0.25_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        MOMX_t(k,IS,j) = AREAX_UYZ(k,IS,j) &
                       * ( MOMX_tp(k,IS,j) & ! tendency from physical step
                         + damp ) &
                       + DENS_damp(k,IS,j) * MOMX(k,IS,j) / DENS(k,IS,j)
         if ( do_put ) damp_t_MOMX(k,IS,j) = damp_t_MOMX(k,IS,j) + damp * tavg_coef
      enddo
      enddo
      !$acc end kernels
    else
      if( SPNUDGE_uv ) then
        call calc_spnudge_momx( spnudge_tend, diff2, diff3, &
            diff, DENS, MOMY, DAMP_VELY, .true. )
      endif

!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
      !$omp private(i,j,k,damp) &
      !$omp shared(JS,JE,IS,IE,KS,KE) &
      !$omp shared(MOMX_t,MOMX_tp, DENS_damp,DENS,MOMX,AREAX_UYZ) &
      !$omp shared(DAMP_alpha_VELX,diff,BND_SMOOTHER_FACT,SPNUDGE_uv,spnudge_tend) &
      !$omp shared(damp_t_MOMX,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        damp = - DAMP_alpha_VELX(k,i,j) &
            * ( diff(k,i,j) & ! rayleigh damping
               - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
               * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        if ( SPNUDGE_uv ) damp = damp + spnudge_tend(k,i,j)

        MOMX_t(k,i,j) = AREAX_UYZ(k,i,j) &
                      * ( MOMX_tp(k,i,j) & ! tendency from physical step
                        + damp ) &
                      + ( DENS_damp(k,i,j) + DENS_damp(k,i+1,j) ) * MOMX(k,i,j) / ( DENS(k,i,j) + DENS(k,i+1,j) )
         if ( do_put ) damp_t_MOMX(k,i,j) = damp_t_MOMX(k,i,j) + damp * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
    end if

    call ATMOS_DYN_fill_halo( MOMX_t, 0.0_RP, .false., .true. )
    call COMM_vars8( MOMX_t(:,:,:), I_COMM_MOMX_t )

    !- < MOMY >-----

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS-1, JE+1
    do i = max(IS-1,1), min(IE+1,IA)
    do k = KS, KE
      diff(k,i,j) = MOMY(k,i,j) * RAREAY_XVZ(k,i,j) - DAMP_VELY(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP
    enddo
    enddo
    enddo
    !$acc end kernels

    ! Y_t = AREAY_XVZ ( MOMY_tp + damp ) + ( DENS_damp_j + DENS_damp_j+1 ) Y / ( DENS_j + DENS_j+1 )
    call FILE_HISTORY_query( HIST_damp(4), do_put )
    if ( TwoD ) then
!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ &
      !$omp private(j,k,damp) &
      !$omp shared(IS,JS,JE,KS,KE) &
      !$omp shared(MOMY_t,MOMY_tp, DENS_damp,DENS,MOMY,AREAY_XVZ) &
      !$omp shared(DAMP_alpha_VELY,diff,BND_SMOOTHER_FACT) &
      !$omp shared(damp_t_MOMY,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do k = KS, KE
        damp = - DAMP_alpha_VELY(k,IS,j) &
            * ( diff(k,IS,j) & ! rayleigh damping
               - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
               * 0.25_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        MOMY_t(k,IS,j) = AREAY_XVZ(k,IS,j) &
                       * ( MOMY_tp(k,IS,j) & ! tendency from physical step
                         + damp ) &
                       + ( DENS_damp(k,IS,j) + DENS_damp(k,IS,j+1) ) * MOMY(k,IS,j) / ( DENS(k,IS,j) + DENS(k,IS,j+1) )
        if ( do_put ) damp_t_MOMY(k,IS,j) = damp_t_MOMY(k,IS,j) + damp * tavg_coef
      enddo
      enddo
      !$acc end kernels
    else
      if( SPNUDGE_uv ) then
         call calc_spnudge_momy( spnudge_tend, diff2, diff3, &
            diff, DENS )
      endif

!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
      !$omp private(i,j,k,damp) &
      !$omp shared(JS,JE,IS,IE,KS,KE) &
      !$omp shared(MOMY_t,MOMY_tp, DENS_damp,DENS,MOMY,AREAY_XVZ) &
      !$omp shared(DAMP_alpha_VELY,diff,BND_SMOOTHER_FACT,SPNUDGE_uv,spnudge_tend) &
      !$omp shared(damp_t_MOMY,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        damp = - DAMP_alpha_VELY(k,i,j) &
            * ( diff(k,i,j) & ! rayleigh damping
               - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
               * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        if ( SPNUDGE_uv ) damp = damp + spnudge_tend(k,i,j)

        MOMY_t(k,i,j) = AREAY_XVZ(k,i,j) &
                      * ( MOMY_tp(k,i,j) & ! tendency from physical step
                        + damp ) &
                      + ( DENS_damp(k,i,j) + DENS_damp(k,i,j+1) ) * MOMY(k,i,j) / ( DENS(k,i,j) + DENS(k,i,j+1) )
         if ( do_put ) damp_t_MOMY(k,i,j) = damp_t_MOMY(k,i,j) + damp * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
    end if

    call ATMOS_DYN_fill_halo( MOMY_t, 0.0_RP, .false., .true. )
    call COMM_vars8( MOMY_t(:,:,:), I_COMM_MOMY_t )

    !- < RHOT >-----

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS-1, JE+2
    do i = max(IS-1,1), min(IE+2,IA)
    do k = KS, KE
      diff(k,i,j) = RHOT(k,i,j) * RVOL_XYZ(k,i,j) - DAMP_POTT(k,i,j) * DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    ! Theta_t = VOL_XYZ ( RHOT_tp + RHOT_tc + damp ) + DENS_damp Theta / DENS
    call FILE_HISTORY_query( HIST_damp(5), do_put )
    if ( TwoD ) then
!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ &
      !$omp private(j,k,damp) &
      !$omp shared(IS,JS,JE,KS,KE) &
      !$omp shared(RHOT_t,RHOT_tp,RHOT_tc,DENS_damp,DENS,RHOT,VOL_XYZ) &
      !$omp shared(DAMP_alpha_POTT,diff,BND_SMOOTHER_FACT) &
      !$omp shared(damp_t_RHOT,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do k = KS, KE
        damp = - DAMP_alpha_POTT(k,IS,j) &
               * ( diff(k,IS,j) & ! rayleigh damping
                  - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
                  * 0.25_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        RHOT_t(k,IS,j) = VOL_XYZ(k,IS,j) &
                       * ( RHOT_tp(k,IS,j) & ! tendency from physical step
                         + RHOT_tc(k,IS,j) & ! the composition change by the tendencies of the tracers
                         + damp ) &
                       + DENS_damp(k,IS,j) * RHOT(k,IS,j) / DENS(k,IS,j)
        if ( do_put ) damp_t_RHOT(k,IS,j) = damp_t_RHOT(k,IS,j) + damp * tavg_coef
      enddo
      enddo
      !$acc end kernels
    else
      if( SPNUDGE_pt ) then
        call calc_spnudge_rhot( spnudge_tend, diff2, &
            diff, DENS )
      endif
!OCL XFILL
      !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
      !$omp private(i,j,k,damp) &
      !$omp shared(JS,JE,IS,IE,KS,KE) &
      !$omp shared(RHOT_t,RHOT_tp,RHOT_tc,DENS_damp,DENS,RHOT,VOL_XYZ) &
      !$omp shared(DAMP_alpha_POTT,diff,BND_SMOOTHER_FACT,SPNUDGE_pt,spnudge_tend) &
      !$omp shared(damp_t_RHOT,do_put,tavg_coef)
      !$acc kernels async
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        damp = - DAMP_alpha_POTT(k,i,j) &
               * ( diff(k,i,j) & ! rayleigh damping
                  - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
                  * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
        if ( SPNUDGE_pt ) damp = damp + spnudge_tend(k,i,j)

        RHOT_t(k,i,j) = VOL_XYZ(k,i,j) &
                      * ( RHOT_tp(k,i,j) & ! tendency from physical step
                        + RHOT_tc(k,i,j) & ! the composition change by the tendencies of the tracers
                        + damp ) &
                      + DENS_damp(k,i,j) * RHOT(k,i,j) / DENS(k,i,j)
        if ( do_put ) damp_t_RHOT(k,i,j) = damp_t_RHOT(k,i,j) + damp * tavg_coef
      enddo
      enddo
      enddo
      !$acc end kernels
    end if

    call ATMOS_DYN_fill_halo( RHOT_t, 0.0_RP, .false., .true. )
    call COMM_vars8( RHOT_t(:,:,:), I_COMM_RHOT_t )

    !-
    call COMM_wait ( DENS_t(:,:,:), I_COMM_DENS_t, .false. )
    call COMM_wait ( MOMZ_t(:,:,:), I_COMM_MOMZ_t, .false. )
    call COMM_wait ( MOMX_t(:,:,:), I_COMM_MOMX_t, .false. )
    call COMM_wait ( MOMY_t(:,:,:), I_COMM_MOMY_t, .false. )
    call COMM_wait ( RHOT_t(:,:,:), I_COMM_RHOT_t, .false. )

    !$acc end data

    return
  end subroutine DYN_Large_Tendency_nv

  subroutine DYN_Large_Tendency_qtrc( DENS_tq, DENS_tqd,    &
    RHOQ_tp, QTRC, DENS0,                                  &
    BND_QA, BND_IQ, BND_SMOOTHER_FACT,                     &
    DAMP_QTRC, DAMP_alpha_QTRC,                            &
    DAMP_alpha_DENS,                                       &
    damp_t_QTRC, spnudge_tend, diff, diff2,                &
    I_QV, TwoD, Llast )

    use scale_const, only: &
      EPS    => CONST_EPS
    use scale_comm_cartesC, only: &
      COMM_vars8, &
      COMM_wait
    use scale_file_history, only: &
      FILE_HISTORY_query, &
      FILE_HISTORY_Put
    use scale_atmos_dyn_common, only: &
      ATMOS_DYN_fill_halo
    use scale_spnudge, only: &
      SPNUDGE_qv
    implicit none

    real(RP), intent(out) :: DENS_tq(KA,IA,JA)  ! density tendency by the nudging of the mass tracers
    real(RP), intent(out) :: DENS_tqd(KA,IA,JA) ! the part of it added to the density tendency (see below)
    real(RP), intent(in) :: RHOQ_tp(KA,IA,JA,QA)
    real(RP), intent(in) :: QTRC(KA,IA,JA,QA)
    real(RP), intent(in) :: DENS0(KA,IA,JA)
    integer,  intent(in) :: BND_QA
    integer,  intent(in) :: BND_IQ(QA)
    real(RP), intent(in) :: BND_SMOOTHER_FACT
    real(RP), intent(in) :: DAMP_QTRC(KA,IA,JA,BND_QA)
    real(RP), intent(in) :: DAMP_alpha_QTRC(KA,IA,JA,BND_QA)
    real(RP), intent(in) :: DAMP_alpha_DENS(KA,IA,JA)
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA) ! work variable
    real(RP), intent(out) :: damp_t_QTRC(KA,IA,JA) ! work variable
    real(RP), intent(out) :: diff(KA,IA,JA)   ! work variable
    real(RP), intent(out) :: diff2(KA,IA,JA)  ! work variable (the level-wise part of alpha_DENS with ATMOS_BOUNDARY_DENS_COLUMN)
    integer, intent(in) :: I_QV
    logical, intent(in) :: TwoD
    logical, intent(in) :: Llast

    integer :: iq, iqb
    integer  :: i, j, k

    real(RP) :: damp
    real(RP) :: w
    real(RP) :: adens
    logical :: colm
    logical :: do_put
    logical :: spnudge
    logical :: active ! tqd_active (a local copy for the loops)
    integer :: nact
    !------------------------------------

    ! The mass of the mass tracers added by the nudging, DENS_tq, is added to the density with the weight
    ! w = 1 - alpha_DENS / alpha_QTRC (alpha_QTRC > alpha_DENS; otherwise 1 where alpha_DENS = 0 and 0 elsewhere),
    ! DENS_tqd: the dry air then relaxes to that of the boundary data without exchanging mass with the nudging of
    ! the tracers (to the order of the mixing ratio). w is 0 with the same coefficients (the default without
    ! ATMOS_BOUNDARY_DENS_ADJUST), non-zero where the relaxation of the density is weaker (alpha_DENS < alpha_QTRC),
    ! e.g. with ATMOS_BOUNDARY_DENS_ADJUST where its relaxation time is longer, or when ATMOS_BOUNDARY_TAU_DENS and
    ! TAU_QTRC or ALPHAFACT_DENS and ALPHAFACT_QTRC differ, and 1 without the nudging of the density. The tendency of the spectral nudging of QV is included in damp, with the same weight.
    ! With ATMOS_BOUNDARY_DENS_COLUMN, alpha_DENS in w is only the level-wise part of the coefficient, a_l = a - a_c
    ! (see scale_atmos_dyn_denscol): the column part only redistributes the mass among the columns and does not relax
    ! the local density, so the mass added by the nudging of the tracers is not absorbed by it. In the lateral buffer
    ! (a_l = 0) w is 1; in the upper sponge w is that with a_l.
    ! DENS_tq (not weighted) is the tendency of the mass of the tracers for the monitor.
    ! DENS_tqd is zero in all the inner cells when no nudged mass tracer has a non-zero weight with a non-zero
    ! tendency there (tqd_active is false): it is then neither filled nor accumulated, and the caller gives ZERO
    ! to DYN_Large_Tendency_nv instead (issue #3727). This is determined at the first call: DAMP_alpha_DENS,
    ! DAMP_alpha_QTRC and the level-wise part of the density nudging (ATMOS_BOUNDARY_DENS_COLUMN) must not
    ! change after the first step of the dynamics (they may be changed before it, e.g. in USER_setup).

    !$acc data copyout(DENS_tq,DENS_tqd, &
    !$acc              spnudge_tend,damp_t_QTRC,diff,diff2) &
    !$acc      copyin(RHOQ_tp,QTRC,DENS0,BND_IQ,DAMP_QTRC,DAMP_alpha_QTRC,DAMP_alpha_DENS)

    colm = ATMOS_DYN_denscol_enabled
    if ( colm .and. ( tqd_active .or. .not. tqd_checked ) ) then
      ! a_l on the inner cells (diff2 is not used otherwise in this routine)
      call ATMOS_DYN_denscol_alpha_level( DAMP_alpha_DENS(:,:,:), & ! (in)
                                          diff2(:,:,:)            ) ! (out)
    end if

    if ( .not. tqd_checked ) then
      ! a cell of a nudged mass tracer where the weight w is non-zero and the tendency may be non-zero
      ! (the conditions of w in the loops below)
      nact = 0
      do iq = 1, QA
        iqb = BND_IQ(iq)
        if ( iqb <= 0 ) cycle
        if ( TRACER_MASS(iq) == 0.0_RP ) cycle
        spnudge = ( iq == I_QV .and. SPNUDGE_qv .and. .not. TwoD )
        !$omp parallel do private(i,j,k,adens) OMP_SCHEDULE_ collapse(2) reduction(max:nact)
        !$acc parallel loop collapse(3) private(adens) reduction(max:nact)
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
          if ( colm ) then
             adens = diff2(k,i,j)
          else
             adens = DAMP_alpha_DENS(k,i,j)
          end if
          if ( DAMP_alpha_QTRC(k,i,j,iqb) > adens ) then
             nact = 1
          else if ( adens < EPS .and. ( DAMP_alpha_QTRC(k,i,j,iqb) /= 0.0_RP .or. spnudge ) ) then
             nact = 1
          end if
        enddo
        enddo
        enddo
      end do
      tqd_active  = ( nact > 0 )
      tqd_checked = .true.
      LOG_INFO("DYN_Large_Tendency_qtrc",*) 'The mass of the nudged mass tracers is added to the density in this process: ', &
                                            tqd_active
    end if
    active = tqd_active

    !$omp parallel workshare
    !$acc kernels async
!OCL XFILL
    DENS_tq (:,:,:) = 0.0_RP
    !$acc end kernels
    !$omp end parallel workshare
    if ( active ) then
      !$omp parallel workshare
      !$acc kernels async
!OCL XFILL
      DENS_tqd(:,:,:) = 0.0_RP
      !$acc end kernels
      !$omp end parallel workshare
    end if

    do iq = 1, QA

      iqb = BND_IQ(iq)

      if ( iqb > 0 ) then

        !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
        !$acc kernels async
!OCL XFILL
        do j = JS-1, JE+1
        do i = max(IS-1,1), min(IE+1,IA)
        do k = KS, KE
          diff(k,i,j) = QTRC(k,i,j,iq) - DAMP_QTRC(k,i,j,iqb)
        enddo
        enddo
        enddo
        !$acc end kernels

        call FILE_HISTORY_query( HIST_damp_QTRC(iq), do_put )
        if ( TwoD ) then
          !$omp parallel do default(none) OMP_SCHEDULE_ &
          !$omp private(j,k,damp,w,adens) &
          !$omp shared(IS,JS,JE,KS,KE,iq,iqb) &
          !$omp shared(RHOQ_t,RHOQ_tp,DENS_tq,DENS_tqd,DAMP_alpha_QTRC,DAMP_alpha_DENS,diff,BND_SMOOTHER_FACT,DENS0,TRACER_MASS,I_QV,EPS) &
          !$omp shared(colm,diff2,active) &
          !$omp shared(damp_t_QTRC,do_put)
          !$acc kernels async
   !OCL XFILL
          do j = JS, JE
          do k = KS, KE
            damp = - DAMP_alpha_QTRC(k,IS,j,iqb) &
               * ( diff(k,IS,j) & ! rayleigh damping
                  - ( diff(k,IS,j-1) + diff(k,IS,j+1) - diff(k,IS,j)*2.0_RP ) &
                  * 0.25_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
            damp = damp * DENS0(k,IS,j)
            if ( do_put ) damp_t_QTRC(k,IS,j) = damp
            RHOQ_t(k,IS,j,iq) = RHOQ_tp(k,IS,j,iq) + damp
            DENS_tq(k,IS,j) = DENS_tq(k,IS,j) + damp * TRACER_MASS(iq) ! only for mass tracer
            if ( active ) then
              if ( colm ) then
                 adens = diff2(k,IS,j)
              else
                 adens = DAMP_alpha_DENS(k,IS,j)
              end if
              if ( DAMP_alpha_QTRC(k,IS,j,iqb) > adens ) then
                 w = 1.0_RP - adens / DAMP_alpha_QTRC(k,IS,j,iqb)
              else if ( adens < EPS ) then
                 w = 1.0_RP
              else
                 w = 0.0_RP
              end if
              DENS_tqd(k,IS,j) = DENS_tqd(k,IS,j) + damp * TRACER_MASS(iq) * w
            end if
          enddo
          enddo
          !$acc end kernels
        else
          if( iq == I_QV .and. SPNUDGE_qv ) then
            call calc_spnudge_qv( spnudge_tend, &
              diff )
          end if

          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k,damp,w,adens) &
          !$omp shared(JS,JE,IS,IE,KS,KE,iq,iqb) &
          !$omp shared(RHOQ_t,RHOQ_tp,DENS_tq,DENS_tqd,DAMP_alpha_DENS,EPS,colm,diff2,active) &
          !$omp shared(DAMP_alpha_QTRC,diff,BND_SMOOTHER_FACT,DENS0,TRACER_MASS,I_QV,SPNUDGE_qv,spnudge_tend) &
          !$omp shared(damp_t_QTRC,do_put)
          !$acc kernels async
!OCL XFILL
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
            damp = - DAMP_alpha_QTRC(k,i,j,iqb) &
               * ( diff(k,i,j) & ! rayleigh damping
                  - ( diff(k,i-1,j) + diff(k,i+1,j) + diff(k,i,j-1) + diff(k,i,j+1) - diff(k,i,j)*4.0_RP ) &
                  * 0.125_RP * BND_SMOOTHER_FACT ) ! horizontal smoother
            if ( iq == I_QV .and. SPNUDGE_qv ) damp = damp + spnudge_tend(k,i,j)

            damp = damp * DENS0(k,i,j)
            if ( do_put ) damp_t_QTRC(k,i,j) = damp
            RHOQ_t(k,i,j,iq) = RHOQ_tp(k,i,j,iq) + damp
            DENS_tq(k,i,j) = DENS_tq(k,i,j) + damp * TRACER_MASS(iq) ! only for mass tracer
            if ( active ) then
              if ( colm ) then
                 adens = diff2(k,i,j)
              else
                 adens = DAMP_alpha_DENS(k,i,j)
              end if
              if ( DAMP_alpha_QTRC(k,i,j,iqb) > adens ) then
                 w = 1.0_RP - adens / DAMP_alpha_QTRC(k,i,j,iqb)
              else if ( adens < EPS ) then
                 w = 1.0_RP
              else
                 w = 0.0_RP
              end if
              DENS_tqd(k,i,j) = DENS_tqd(k,i,j) + damp * TRACER_MASS(iq) * w
            end if
          enddo
          enddo
          enddo
          !$acc end kernels
        end if

        if ( Llast ) then
          !$acc wait
          if ( do_put ) call FILE_HISTORY_put( HIST_damp_QTRC(iq), damp_t_QTRC(:,:,:) )
        end if

        call ATMOS_DYN_fill_halo( RHOQ_t(:,:,:,iq), 0.0_RP, .false., .true. )
        call COMM_vars8( RHOQ_t(:,:,:,iq), I_COMM_RHOQ_t(iq) )
        call COMM_wait ( RHOQ_t(:,:,:,iq), I_COMM_RHOQ_t(iq), .false. )

      else

        !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
        !$acc kernels async
!OCL XFILL
        do j = 1, JA
        do i = 1, IA
        do k = 1, KA
          RHOQ_t(k,i,j,iq) = RHOQ_tp(k,i,j,iq)
        enddo
        enddo
        enddo
        !$acc end kernels
      end if
    end do

    !$acc end data

    return
  end subroutine DYN_Large_Tendency_qtrc

  !> nv: MOMY is Y of the new variables of the large step (DYN_Large_Tendency_nv), its view is used
  subroutine calc_spnudge_momx( spnudge_tend, diff2, diff3, &
    diff, DENS, MOMY, DAMP_VELY, nv )
    use scale_spnudge, only: &
      SPNUDGE_uv_divfree, &
      SPNUDGE_uv_lm,      &
      SPNUDGE_uv_mm,      &
      SPNUDGE_u_alpha
    use scale_dft, only: &
      DFT_g2g_divfree, &
      DFT_g2g
    use scale_atmos_dyn_fvm_metric_massflux, only: &
      RAREAY_XVZ
    implicit none
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA)
    real(RP), intent(out) :: diff2(KA,IA,JA) !< Work variable
    real(RP), intent(out) :: diff3(KA,IA,JA) !< Work variable for SPNUDGE_uv_divfree=T which stores the output of DFT_g2g_divfree.
                                             !  The result will be used in calc_spnudging_momy.
    real(RP), intent(in) :: diff(KA,IA,JA)
    real(RP), intent(in) :: DENS(KA,IA,JA)
    real(RP), intent(in) :: MOMY(KA,IA,JA)
    real(RP), intent(in) :: DAMP_VELY(KA,IA,JA)
    logical,  intent(in) :: nv

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyout(spnudge_tend,diff2,diff3) &
    !$acc      copyin(diff,DENS,MOMY,DAMP_VELY)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      diff2(k,i,j) = diff(k,i,j) / ( ( DENS(k,i,j)+DENS(k,i+1,j) ) * 0.5_RP )
    enddo
    enddo
    enddo
    !$acc end kernels

    if( SPNUDGE_uv_divfree ) then

      !$omp parallel private(i,j,k)

      if ( nv ) then
        !$omp do OMP_SCHEDULE_ collapse(2)
        !$acc kernels async
!OCL XFILL
        do j = JS-1, JE+1
        do i = IS-1, IE+1
        do k = KS, KE
          diff3(k,i,j) = MOMY(k,i,j) * RAREAY_XVZ(k,i,j) - DAMP_VELY(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP
        enddo
        enddo
        enddo
        !$omp end do
        !$acc end kernels
      else
        !$omp do OMP_SCHEDULE_ collapse(2)
        !$acc kernels async
!OCL XFILL
        do j = JS-1, JE+1
        do i = IS-1, IE+1
        do k = KS, KE
          diff3(k,i,j) = MOMY(k,i,j) - DAMP_VELY(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP
        enddo
        enddo
        enddo
        !$omp end do
        !$acc end kernels
      end if

      !$omp do OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        diff3(k,i,j) = diff3(k,i,j) / ( ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP )
      enddo
      enddo
      enddo
      !$omp end do
      !$acc end kernels

      !$omp end parallel

      !$acc wait
      call DFT_g2g_divfree(KA,KS,KE,IA,IS,IE,JA,JS,JE,SPNUDGE_uv_lm,SPNUDGE_uv_mm,diff2,diff3)

    else

      !$acc wait
      call DFT_g2g(KA,KS,KE,IA,IS,IE,JA,JS,JE,SPNUDGE_uv_lm,SPNUDGE_uv_mm,diff2)
    endif

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      spnudge_tend(k,i,j) = - SPNUDGE_u_alpha(k,i,j) * diff2(k,i,j) * ( DENS(k,i,j)+DENS(k,i+1,j) ) * 0.5_RP
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    return
  end subroutine calc_spnudge_momx

  subroutine calc_spnudge_momy( spnudge_tend, diff2, diff3, &
    diff, DENS )
    use scale_spnudge, only: &
      SPNUDGE_uv_divfree, &
      SPNUDGE_uv_lm,      &
      SPNUDGE_uv_mm,      &
      SPNUDGE_v_alpha
    use scale_dft, only: &
      DFT_g2g
    implicit none
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA)
    real(RP), intent(out) :: diff2(KA,IA,JA) ! work variable
    real(RP), intent(in) :: diff3(KA,IA,JA)  ! work variable for SPNUDGE_uv_divfree=T (output variable from DFT_g2g_divfree)
    real(RP), intent(in) :: diff(KA,IA,JA)
    real(RP), intent(in) :: DENS(KA,IA,JA)

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyout(spnudge_tend,diff2) &
    !$acc      copyin(diff3,diff,DENS)

    if( SPNUDGE_uv_divfree ) then

      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        spnudge_tend(k,i,j) = - SPNUDGE_v_alpha(k,i,j) * diff3(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP
      enddo
      enddo
      enddo
      !$acc end kernels

    else
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        diff2(k,i,j) = diff(k,i,j) / ( ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP )
      enddo
      enddo
      enddo
      !$acc end kernels

      !$acc wait
      call DFT_g2g(KA,KS,KE,IA,IS,IE,JA,JS,JE,SPNUDGE_uv_lm,SPNUDGE_uv_mm,diff2)

      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
!OCL XFILL
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
        spnudge_tend(k,i,j) = - SPNUDGE_v_alpha(k,i,j) * diff2(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP
      enddo
      enddo
      enddo
      !$acc end kernels

    endif

    !$acc end data

    return
  end subroutine calc_spnudge_momy

  subroutine calc_spnudge_rhot( spnudge_tend, diff2, &
    diff, DENS )
    use scale_spnudge, only: &
      SPNUDGE_pt_lm,  &
      SPNUDGE_pt_mm,  &
      SPNUDGE_pt_alpha
    use scale_dft, only: &
      DFT_g2g
    implicit none
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA)
    real(RP), intent(out) :: diff2(KA,IA,JA) ! work variable
    real(RP), intent(in) :: diff(KA,IA,JA)
    real(RP), intent(in) :: DENS(KA,IA,JA)

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyout(spnudge_tend,diff2) &
    !$acc      copyin(diff,DENS)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      diff2(k,i,j) = diff(k,i,j) / DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait
    call DFT_g2g(KA,KS,KE,IA,IS,IE,JA,JS,JE,SPNUDGE_pt_lm,SPNUDGE_pt_mm,diff2)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      spnudge_tend(k,i,j) = - SPNUDGE_pt_alpha(k,i,j) * diff2(k,i,j) * DENS(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    return
  end subroutine calc_spnudge_rhot

  subroutine calc_spnudge_qv( spnudge_tend,  &
    diff )
    use scale_spnudge, only: &
       SPNUDGE_qv_lm,    &
       SPNUDGE_qv_mm,    &
       SPNUDGE_qv_alpha
    use scale_dft, only: &
       DFT_g2g
    implicit none
    real(RP), intent(out) :: spnudge_tend(KA,IA,JA)
    real(RP), intent(in) :: diff(KA,IA,JA)

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyout(spnudge_tend) &
    !$acc      copyin(diff)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      spnudge_tend(k,i,j) = diff(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc wait
    call DFT_g2g(KA,KS,KE,IA,IS,IE,JA,JS,JE,SPNUDGE_qv_lm,SPNUDGE_qv_mm,spnudge_tend)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
      spnudge_tend(k,i,j) = - SPNUDGE_qv_alpha(k,i,j) * spnudge_tend(k,i,j)
    enddo
    enddo
    enddo
    !$acc end kernels

    !$acc end data

    return
  end subroutine calc_spnudge_qv

  !> set the mass fluxes held at the lateral boundaries of the domain: X(IS-1) and X(IE) on the rows JS to JE,
  !! Y(JS-1) and Y(JE) on the columns IS to IE.
  !! In 3-D, in a direction that is not periodic (bnd_halo_x, bnd_halo_y), the held faces of the neighbour process
  !! are also given in the halo toward it: X(IS-1|IE, JE+1) from the northern neighbour and Y(IE+1, JS-1|JE)
  !! from the eastern one (exchanged, not recomputed, because the corner halos at the domain boundary are not
  !! consistent between the processes). All the processes take part in the exchange.
  !! The mass fluxes are in [kg/s] (the new variables): ( MOM + offset ) times the area of the face
  subroutine set_lateral_mass_flux( &
    MOMX, MOMY, MFLUX_OFFSET_X, MFLUX_OFFSET_Y, &
    BND_W, BND_E, BND_S, BND_N, TwoD )
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       AREAX_UYZ, &
       AREAY_XVZ
    implicit none
    real(RP), intent(in) :: MOMX(KA,IA,JA)
    real(RP), intent(in) :: MOMY(KA,IA,JA)
    real(RP), intent(in) :: MFLUX_OFFSET_X(KA,JA,2)
    real(RP), intent(in) :: MFLUX_OFFSET_Y(KA,IA,2)
    logical, intent(in) :: BND_W, BND_E, BND_S, BND_N
    logical, intent(in) :: TwoD

    integer :: k, i, j
    !------------------------------------------------------

    !$acc data copyin(MOMX,MOMY,MFLUX_OFFSET_X,MFLUX_OFFSET_Y)

    if ( BND_W .and. (.not. TwoD) ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS, JE
       do k = KS, KE
          mflx(k,IS-1,j,XDIR) = ( MOMX(k,IS-1,j) + MFLUX_OFFSET_X(k,j,1) ) * AREAX_UYZ(k,IS-1,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc kernels async
       do j = JS, JE
       do k = KS, KE
          mflx(k,IE,j,XDIR) = ( MOMX(k,IE,j) + MFLUX_OFFSET_X(k,j,2) ) * AREAX_UYZ(k,IE,j)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_S ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels async
       do i = IS, IE
       do k = KS, KE
          mflx(k,i,JS-1,YDIR) = ( MOMY(k,i,JS-1) + MFLUX_OFFSET_Y(k,i,1) ) * AREAY_XVZ(k,i,JS-1)
       enddo
       enddo
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$omp parallel do private(i,k) OMP_SCHEDULE_
       !$acc kernels async
       do i = IS, IE
       do k = KS, KE
          mflx(k,i,JE,YDIR) = ( MOMY(k,i,JE) + MFLUX_OFFSET_Y(k,i,2) ) * AREAY_XVZ(k,i,JE)
       enddo
       enddo
       !$acc end kernels
    end if

    if ( ( bnd_halo_x .or. bnd_halo_y ) .and. ( .not. TwoD ) ) then
       call PROF_rapstart("DYN_Large_COMM_BNDMFLX", 3)

       ! the held faces into the inner column (row) of the slots, which is exchanged with the N/S (E/W) neighbours
       if ( bnd_halo_x .and. BND_W ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels async
          !$acc loop independent collapse(2)
          do j = JS, JE
          do k = KS, KE
             bndX(k,IS,j,1) = mflx(k,IS-1,j,XDIR)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( bnd_halo_x .and. BND_E ) then
          !$omp parallel do private(j,k) OMP_SCHEDULE_
          !$acc kernels async
          !$acc loop independent collapse(2)
          do j = JS, JE
          do k = KS, KE
             bndX(k,IE,j,2) = mflx(k,IE,j,XDIR)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( bnd_halo_y .and. BND_S ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels async
          !$acc loop independent collapse(2)
          do i = IS, IE
          do k = KS, KE
             bndY(k,i,JS,1) = mflx(k,i,JS-1,YDIR)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( bnd_halo_y .and. BND_N ) then
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          !$acc kernels async
          !$acc loop independent collapse(2)
          do i = IS, IE
          do k = KS, KE
             bndY(k,i,JE,2) = mflx(k,i,JE,YDIR)
          enddo
          enddo
          !$acc end kernels
       end if

       if ( bnd_halo_x ) then
          call COMM_vars8( bndX(:,:,:,1), I_COMM_bndX(1) )
          call COMM_vars8( bndX(:,:,:,2), I_COMM_bndX(2) )
       end if
       if ( bnd_halo_y ) then
          call COMM_vars8( bndY(:,:,:,1), I_COMM_bndY(1) )
          call COMM_vars8( bndY(:,:,:,2), I_COMM_bndY(2) )
       end if
       if ( bnd_halo_x ) then
          call COMM_wait ( bndX(:,:,:,1), I_COMM_bndX(1), .false. )
          call COMM_wait ( bndX(:,:,:,2), I_COMM_bndX(2), .false. )
       end if
       if ( bnd_halo_y ) then
          call COMM_wait ( bndY(:,:,:,1), I_COMM_bndY(1), .false. )
          call COMM_wait ( bndY(:,:,:,2), I_COMM_bndY(2), .false. )
       end if

       ! the held faces of the neighbour: the row JE+1 comes from the northern neighbour, the column IE+1
       ! from the eastern one (no corner of the halo is used)
       if ( bnd_halo_x .and. ( .not. BND_N ) ) then
          if ( BND_W ) then
             !$acc kernels async
             !$acc loop independent
             do k = KS, KE
                mflx(k,IS-1,JE+1,XDIR) = bndX(k,IS,JE+1,1)
             enddo
             !$acc end kernels
          end if
          if ( BND_E ) then
             !$acc kernels async
             !$acc loop independent
             do k = KS, KE
                mflx(k,IE,JE+1,XDIR) = bndX(k,IE,JE+1,2)
             enddo
             !$acc end kernels
          end if
       end if
       if ( bnd_halo_y .and. ( .not. BND_E ) ) then
          if ( BND_S ) then
             !$acc kernels async
             !$acc loop independent
             do k = KS, KE
                mflx(k,IE+1,JS-1,YDIR) = bndY(k,IE+1,JS,1)
             enddo
             !$acc end kernels
          end if
          if ( BND_N ) then
             !$acc kernels async
             !$acc loop independent
             do k = KS, KE
                mflx(k,IE+1,JE,YDIR) = bndY(k,IE+1,JE,2)
             enddo
             !$acc end kernels
          end if
       end if

       call PROF_rapend  ("DYN_Large_COMM_BNDMFLX", 3)
    end if

    !$acc end data

    return
  end subroutine set_lateral_mass_flux

  subroutine MONITOR_put_lateral_flux( MONIT_ID, BND_flag, flx, flx_zero )
    use scale_monitor, only: &
      MONITOR_put
    implicit none

    integer, intent(in) :: MONIT_ID
    logical, intent(in) :: BND_flag
    real(RP), target, intent(in) :: flx(:,:)
    real(RP), target, intent(in) :: flx_zero(:,:)

    real(RP), pointer :: flx_ptr(:,:)
    !------------------------------------------

    !$acc data copyin(flx,flx_zero)

    if ( BND_flag ) then
      flx_ptr => flx
    else
      flx_ptr => flx_zero
    end if
    call MONITOR_put( MONIT_ID, flx_ptr(:,:) )

    !$acc end data

    return
  end subroutine MONITOR_put_lateral_flux

  !-----------------------------------------------------------------------------
  !> Convert a flux integrated over the face [kg/s] (mflx, qflx) to the output form, the flux per unit physical
  !! area of the face (rho vel: the present form times m1 m2 at the z-faces and times m2 / GSQRT, m1 / GSQRT at the
  !! x- and y-faces), in place, on the faces of the history and the lateral monitors
  subroutine flux_to_output( I_DIR, flx, halo )
    use scale_atmos_dyn_fvm_metric_massflux, only: &
       ATMOS_DYN_FVM_massflux_flux_to_output
    implicit none
    integer,  intent(in)    :: I_DIR
    real(RP), intent(inout) :: flx(KA,IA,JA,3)
    logical,  intent(in)    :: halo !< also the halos at the domain boundaries, ISB:IEB, JSB:JEB (defined there)
    !---------------------------------------------------

    if ( halo ) then
       ! the history with FILE_HISTORY_CARTESC_BOUNDARY outputs ISB:IEB, JSB:JEB
       select case( I_DIR )
       case( ZDIR )
          call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,ZDIR), ZDIR, KS-1, KE, ISB, IEB, JSB, JEB )
       case( XDIR )
          call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,XDIR), XDIR, KS, KE, ISB, IEB, JSB, JEB )
       case( YDIR )
          call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,YDIR), YDIR, KS, KE, ISB, IEB, JSB, JEB )
       end select
       return
    end if

    select case( I_DIR )
    case( ZDIR )
       call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,ZDIR), ZDIR, KS-1, KE, IS, IE, JS, JE )
    case( XDIR )
       call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,XDIR), XDIR, KS, KE, ISB, IEB, JS, JE )
    case( YDIR )
       call ATMOS_DYN_FVM_massflux_flux_to_output( flx(:,:,:,YDIR), YDIR, KS, KE, IS, IE, JSB, JEB )
    end select

    return
  end subroutine flux_to_output

  !-----------------------------------------------------------------------------
  !> Accumulate the flux of rho*theta with a weight
  !!
  !! tflx_av = tflx_av + tflx * coef, at the faces where the flux is calculated and output:
  !! the vertical flux at KS-1:KE, and the horizontal fluxes at IS:IE (JS:JE) and also at the western (southern)
  !! boundary face IS-1 (JS-1) of a non-periodic domain. The flux in x is not calculated in the 2-D case.
  subroutine accumulate_tflx( &
       tflx_av,      &
       tflx,         &
       coef,         &
       BND_W, BND_S, &
       TwoD          )
    implicit none
    real(RP), intent(inout) :: tflx_av(KA,IA,JA,3)
    real(RP), intent(in)    :: tflx   (KA,IA,JA,3)
    real(RP), intent(in)    :: coef
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: TwoD

    integer :: ISF, JSF
    integer :: i, j, k
    !---------------------------------------------------

    ISF = IS
    if ( BND_W ) ISF = IS - 1
    JSF = JS
    if ( BND_S ) JSF = JS - 1

    !$acc data copy(tflx_av) copyin(tflx)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JS, JE
    do i = IS, IE
    do k = KS-1, KE
       tflx_av(k,i,j,ZDIR) = tflx_av(k,i,j,ZDIR) + tflx(k,i,j,ZDIR) * coef
    end do
    end do
    end do
    !$acc end kernels

    if ( .not. TwoD ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JS, JE
       do i = ISF, IE
       do k = KS, KE
          tflx_av(k,i,j,XDIR) = tflx_av(k,i,j,XDIR) + tflx(k,i,j,XDIR) * coef
       end do
       end do
       end do
       !$acc end kernels
    end if

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = JSF, JE
    do i = IS, IE
    do k = KS, KE
       tflx_av(k,i,j,YDIR) = tflx_av(k,i,j,YDIR) + tflx(k,i,j,YDIR) * coef
    end do
    end do
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine accumulate_tflx

  !-----------------------------------------------------------------------------
  !> Put the momentum flux to the history
  !!
  !! The momentum flux from the dynamical core is integrated over the faces [N] (ATMOS_DYN_store_momflx_nv); it is
  !! put per unit physical area of the face (rho u_i u_j, ATMOS_DYN_momflx_to_output).
  !! The flux in the direction of the momentum is defined at the cell center, and it is stored with the index shifted by -1.
  !! The fluxes of MOMX (MOMY) other than in x (y) are not calculated at the western (southern) boundary face (IS-1 (JS-1)),
  !! where MOMX (MOMY) is not updated, so the missing value is output there.
  subroutine put_momflx( HIST_ID, I_DIR, I_MOM, flx, CDZ, FDZ, CDX, FDX, CDY, FDY, GSQRT, MAPF, TwoD )
    use scale_file_h, only: &
       RMISS => FILE_RMISS
    use scale_file_history, only: &
       FILE_HISTORY_query, &
       FILE_HISTORY_put
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_momflx_to_output
    implicit none
    integer,  intent(in) :: HIST_ID
    integer,  intent(in) :: I_DIR                     !< direction of the flux
    integer,  intent(in) :: I_MOM                     !< component of the momentum
    real(RP), intent(in) :: flx  (KA,IA,JA)
    real(RP), intent(in) :: CDZ(KA), FDZ(KA-1)
    real(RP), intent(in) :: CDX(IA), FDX(IA-1)
    real(RP), intent(in) :: CDY(JA), FDY(JA-1)
    real(RP), intent(in) :: GSQRT(KA,IA,JA,I_XYZ_MAX)
    real(RP), intent(in) :: MAPF (IA,JA,2,I_XY_MAX)
    logical,  intent(in) :: TwoD

    real(RP) :: work(KA,IA,JA)
    logical  :: do_put
    integer  :: ksta, ista, jsta
    integer  :: i, j, k
    !---------------------------------------------------

    call FILE_HISTORY_query( HIST_ID, do_put )
    if ( .not. do_put ) return

    ! the ranges of ATMOS_DYN_momflx_to_output
    ksta = KS
    if ( I_DIR == ZDIR .and. I_MOM /= ZDIR ) ksta = KS - 1
    ista = IS - 1 ! IS-1 = 0 for TwoD
    if ( I_DIR == XDIR .and. I_MOM == XDIR ) ista = max( IS-1, 2 )
    ista = max( ista, 1 )
    jsta = JS - 1
    if ( I_DIR == YDIR .and. I_MOM == YDIR ) jsta = max( JS-1, 2 )
    jsta = max( jsta, 1 )

    !$acc data create(work)

    call ATMOS_DYN_momflx_to_output( work, flx, I_DIR, I_MOM,             & ! (out, in)
                                     CDZ, FDZ, CDX, FDX, CDY, FDY,         & ! (in)
                                     GSQRT, MAPF, TwoD                     ) ! (in)

    if ( I_MOM == XDIR .and. I_DIR /= XDIR .and. IS > 1 ) then
       !$omp parallel do private(j,k)
       !$acc kernels async
       do j = jsta, JE
       do k = ksta, KE
          work(k,IS-1,j) = RMISS
       end do
       end do
       !$acc end kernels
    end if
    if ( I_MOM == YDIR .and. I_DIR /= YDIR ) then
       !$omp parallel do private(i,k)
       !$acc kernels async
       do i = ista, IE
       do k = ksta, KE
          work(k,i,JS-1) = RMISS
       end do
       end do
       !$acc end kernels
    end if

    !$acc wait
    call FILE_HISTORY_put( HIST_ID, work(:,:,:) )

    !$acc end data

    return
  end subroutine put_momflx

  !-----------------------------------------------------------------------------
  !> The momentum fluxes of the numerical filter (EVAL_TYPE_NUMFILTER = "FILTER"; per unit computational area of the
  !! face, ATMOS_DYN_fvm_apply_numfilter) integrated over the faces [N], the form of the short steps
  !! (ATMOS_DYN_store_momflx_nv): times the computational area of the face (ATMOS_DYN_momflx_widths), in place, on
  !! all the points
  subroutine momflx_times_area( momflx, CDZ, FDZ, CDX, FDX, CDY, FDY, TwoD )
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_momflx_widths
    implicit none
    real(RP), intent(inout) :: momflx(KA,IA,JA,3,3) !< (direction, MOMZ/MOMX/MOMY)
    real(RP), intent(in)    :: CDZ(KA), FDZ(KA-1)
    real(RP), intent(in)    :: CDX(IA), FDX(IA-1)
    real(RP), intent(in)    :: CDY(JA), FDY(JA-1)
    logical,  intent(in)    :: TwoD

    real(RP) :: ak(KA,3), ai(IA,3), aj(JA,3)
    integer  :: i, j, k, m
    !---------------------------------------------------

    do m = 1, 3
       call ATMOS_DYN_momflx_widths( m, TwoD, CDZ, FDZ, CDX, FDX, CDY, FDY, & ! (in)
                                     ak(:,m), ai(:,m), aj(:,m)              ) ! (out)
    end do

    !$acc data copy(momflx) copyin(ak, ai, aj)

    !$omp parallel do private(i,j,k,m) OMP_SCHEDULE_ collapse(3)
    !$acc kernels async
    do m = 1, 3
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       momflx(k,i,j,ZDIR,m) = momflx(k,i,j,ZDIR,m) * ( ai(i,m) * aj(j,m) )
       momflx(k,i,j,XDIR,m) = momflx(k,i,j,XDIR,m) * ( ak(k,m) * aj(j,m) )
       momflx(k,i,j,YDIR,m) = momflx(k,i,j,YDIR,m) * ( ak(k,m) * ai(i,m) )
    end do
    end do
    end do
    end do
    !$acc end kernels

    !$acc wait

    !$acc end data

    return
  end subroutine momflx_times_area

end module scale_atmos_dyn_tstep_large_fvm_heve
