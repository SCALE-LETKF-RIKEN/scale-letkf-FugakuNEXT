!-------------------------------------------------------------------------------
!> Regression for split tracer sources in the FVM large step (issue #3420).
!! Run in a fresh MPI job for each tracer integrator, so reference-tracer
!! registration and persistent communication do not affect the other unit tests.
!! Arguments: configuration file, tracer integrator (EULER, RK3WS2002, LINRK3s), and optionally a
!! configuration file of the communication (PARAM_COMM_CARTESC; e.g., comm_dyn.conf).
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
program test_atmos_dyn_split
  use mpi
  use scale
  use scale_index
  use scale_tracer
  use scale_atmos_grid_cartesC_index
  use scale_prc, only: PRC_myrank, PRC_LOCAL_COMM_WORLD
  use scale_prc_cartesC, only: PRC_CARTESC_setup, PRC_CARTESC_finalize, PRC_PERIODIC_X, PRC_PERIODIC_Y, &
       PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N
  use scale_file, only: FILE_setup
  use scale_comm_cartesC, only: COMM_setup, COMM_regist, COMM_finalize, COMM_vars8, COMM_wait
  use scale_atmos_grid_cartesC, only: &
     ATMOS_GRID_CARTESC_allocate, ATMOS_GRID_CARTESC_generate, ATMOS_GRID_CARTESC_finalize, &
     CDZ => ATMOS_GRID_CARTESC_CDZ, CDX => ATMOS_GRID_CARTESC_CDX, CDY => ATMOS_GRID_CARTESC_CDY, &
     FDZ => ATMOS_GRID_CARTESC_FDZ, FDX => ATMOS_GRID_CARTESC_FDX, FDY => ATMOS_GRID_CARTESC_FDY, &
     RCDZ => ATMOS_GRID_CARTESC_RCDZ, RCDX => ATMOS_GRID_CARTESC_RCDX, RCDY => ATMOS_GRID_CARTESC_RCDY, &
     RFDZ => ATMOS_GRID_CARTESC_RFDZ, RFDX => ATMOS_GRID_CARTESC_RFDX, RFDY => ATMOS_GRID_CARTESC_RFDY, &
     CZ => ATMOS_GRID_CARTESC_CZ, FZ => ATMOS_GRID_CARTESC_FZ
  use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_setup, ATMOS_HYDROMETEOR_regist, I_QV
  use scale_atmos_dyn, only: ATMOS_DYN_setup, ATMOS_DYN, ATMOS_DYN_finalize
  use scale_atmos_dyn_tstep_short, only: ATMOS_DYN_Tstep_short_regist
  use scale_atmos_dyn_tinteg_large, only: ATMOS_DYN_Tinteg_large_setup
  use dc_test, only: AssertEqual
  implicit none

  character(len=16), parameter :: large_types(3) = [ character(len=16) :: 'EULER', 'RK2', 'RK3WS2002' ]
  integer, parameter :: ndigit = precision(1.0_RP) - 1
  real(RP), parameter :: dt = 1.0_RP
  real(RP), parameter :: tol = 100.0_RP * epsilon(1.0_RP)
  character(len=H_SHORT) :: tracer_type, names(1), units(1)
  character(len=H_MID) :: descs(1)
  character(len=128) :: label
  ! state, q and prog are registered for the persistent communication (ATMOS_DYN_setup), which is
  ! bound to their addresses: without TARGET, an assignment to the whole array whose right-hand side
  ! has a transformational intrinsic (e.g., spread) may give it new storage
  real(RP), allocatable, target :: state(:,:,:,:), q(:,:,:,:), prog(:,:,:,:)
  real(RP), allocatable :: state_av(:,:,:,:), tend(:,:,:,:)
  real(RP), allocatable :: q_av(:,:,:,:), source(:,:,:,:), initial_q(:,:,:,:), answer(:,:,:,:)
  real(RP), allocatable :: nosplit_q(:,:,:,:), preapplied(:,:,:,:)
  real(RP), allocatable :: initial_state(:,:,:,:), damp(:,:,:,:), alpha(:,:,:,:)
  real(RP), allocatable :: phi(:,:,:), gsqrt(:,:,:,:), j13g(:,:,:,:), j23g(:,:,:,:), mapf(:,:,:,:)
  real(RP), allocatable :: ref_dens(:,:,:), ref_pott(:,:,:), ref_qv(:,:,:), ref_pres(:,:,:), coriolis(:,:)
  real(RP), allocatable :: offset_x(:,:,:), offset_y(:,:,:), aq_r(:), aq_cv(:), aq_cp(:), aq_mass(:)
  integer, allocatable :: bnd_iq(:)
  real(RP) :: phase, density_source, sign_source, filter_coef, qmin, qmax, bound(1), global_bound(1)
  real(DP) :: mass_before, mass_after
  integer :: gid, q0, parent, child, stationary, nlarge, ifct, isplit, idens, isign, step, ifilter
  integer :: iwall, nwall
  integer :: k, i, j, iq, ierr
  logical :: split, fct, periodic, walls
  character(len=H_LONG) :: comm_conf
  character(len=H_LONG) :: first_conf
  integer :: fid_comm, saved_conf, fid_first

  call SCALE_init('Split tracer source regression')
  call get_command_argument(2, tracer_type)
  call PRC_CARTESC_setup
  call FILE_setup(PRC_myrank)
  call ATMOS_GRID_CARTESC_INDEX_setup(KMAX=10, IMAX=10, JMAX=2, IBLOCK=5, JBLOCK=1)
  call ATMOS_HYDROMETEOR_setup
  call ATMOS_HYDROMETEOR_regist(1, 0, ['QV','QC'], ['QV','QC'], ['kg/kg','kg/kg'], q0)
  ! REF is a negative offset within the same registration group, not an absolute ID.
  call TRACER_regist(parent, 2, [character(len=6) :: 'PARENT', 'CHILD'], &
       [character(len=16) :: 'reference mass', 'reference number'], &
       [character(len=5) :: 'kg/kg', '1/kg'], REF=[0,-1])
  child = parent + 1
  call AssertEqual('Reference tracer registration', parent, TRACER_REF(child))
  call TRACER_regist(stationary, 1, ['STATIC'], ['stationary tracer'], ['kg/kg'], ADVC=[.false.])
  ! PARAM_COMM_CARTESC is read from the configuration file given as the argument 3 if any (it
  ! replaces the namelist in the first file); the other namelists are read from the first file
  saved_conf = IO_FID_CONF
  if ( command_argument_count() >= 3 ) then
     call get_command_argument( 3, comm_conf )
     LOG_INFO("test_atmos_dyn_split",*) 'communication configuration: ', trim(comm_conf)
     open( newunit=fid_comm, file=trim(comm_conf), status="old", form="formatted", action="read" )
     IO_FID_CONF = fid_comm
  end if
  call COMM_setup
  if ( command_argument_count() >= 3 ) then
     IO_FID_CONF = saved_conf
     close( fid_comm )
  end if
  ! the other namelists are read from the first file again: one read from the file of the
  ! communication would silently have its default values
  call get_command_argument( 1, first_conf )
  inquire( file=trim(first_conf), number=fid_first )
  call AssertEqual( 'configuration file connected after COMM_setup', fid_first, IO_FID_CONF )
  call COMM_regist(KA, IA, JA, IHALO, JHALO, gid)
  call ATMOS_GRID_CARTESC_allocate
  call ATMOS_GRID_CARTESC_generate(DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP)
  call ATMOS_DYN_Tstep_short_regist('FVM-HEVE', VA, names, descs, units)

  allocate(state(KA,IA,JA,5), state_av(KA,IA,JA,5), tend(KA,IA,JA,5), initial_state(KA,IA,JA,5))
  allocate(q(KA,IA,JA,QA), q_av(KA,IA,JA,QA), source(KA,IA,JA,QA))
  allocate(initial_q(KA,IA,JA,QA), answer(KA,IA,JA,QA), prog(KA,IA,JA,VA))
  allocate(nosplit_q(KA,IA,JA,QA), preapplied(KA,IA,JA,QA))
  allocate(damp(KA,IA,JA,5+QA), alpha(KA,IA,JA,5+QA), bnd_iq(QA))
  allocate(phi(KA,IA,JA), gsqrt(KA,IA,JA,I_XYZ_MAX), j13g(KA,IA,JA,I_XYZ_MAX), j23g(KA,IA,JA,I_XYZ_MAX))
  allocate(mapf(IA,JA,2,I_XY_MAX), coriolis(IA,JA), offset_x(KA,JA,2), offset_y(KA,IA,2))
  allocate(ref_dens(KA,IA,JA), ref_pott(KA,IA,JA), ref_qv(KA,IA,JA), ref_pres(KA,IA,JA))
  allocate(aq_r(QA), aq_cv(QA), aq_cp(QA), aq_mass(QA))
  prog = 0.0_RP
  damp = 0.0_RP
  alpha = 0.0_RP
  bnd_iq = -1
  phi = 0.0_RP
  gsqrt = 1.0_RP
  j13g = 0.0_RP
  j23g = 0.0_RP
  mapf = 1.0_RP
  coriolis = 0.0_RP
  offset_x = 0.0_RP
  offset_y = 0.0_RP
  aq_r = TRACER_R(1:QA)
  aq_cv = TRACER_CV(1:QA)
  aq_cp = TRACER_CP(1:QA)
  aq_mass = TRACER_MASS(1:QA)
  call initialize(.false.)
  periodic = PRC_PERIODIC_X .and. PRC_PERIODIC_Y
  ! A non-periodic grid is also run with walls at its lateral boundaries.
  nwall = merge(0, 1, periodic)

  ! One Euler short step keeps the zero-flow source test free of intermediate
  ! buoyancy-driven advection when the prescribed density source is nonzero.
  call ATMOS_DYN_setup('EULER', trim(tracer_type), 'EULER', 'FVM-HEVE', 'FVM-HEVE', 'FVM-HEVE', &
       'CD4', 'UD3KOREN1993', state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, &
       prog, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDX, RCDY, RFDX, RFDY, coriolis, mapf, gsqrt, &
       10.0_RP, 0.0_RP, CZ, FZ, dt, dt, J33G=1.0_RP, J13G=j13g, J23G=j23g)

  do nlarge = 1, size(large_types)
    call ATMOS_DYN_Tinteg_large_setup(trim(large_types(nlarge)))
    do ifct = 0, 1
      fct = ifct == 1
      ! The dynamics caches numerical-diffusion fluxes when its coefficient is zero.
      ! Flush the previous moving test's fluxes with a uniform, source-free state.
      call initialize(.false.)
      call advance(.false., .false., 0.01_RP)
      do isplit = 0, 1
        split = isplit == 1
        do idens = 0, 1
          density_source = real(idens,RP) * 0.2_RP
          do isign = -1, 1
            sign_source = real(isign,RP)
            write(label,'(A,1X,A,4(A,I0))') trim(tracer_type), trim(large_types(nlarge)), &
                 ' fct=', ifct, ' split=', isplit, ' density=', idens, ' source=', isign
            call initialize(.false.)
            source(:,:,:,parent) = sign_source * 0.01_RP
            source(:,:,:,child) = -sign_source * 0.003_RP
            source(:,:,:,stationary) = sign_source * 0.02_RP
            tend(:,:,:,1) = density_source
            answer = q
            do step = 1, 3
              ref_dens = state(:,:,:,1)
              do iq = parent, stationary
                answer(:,:,:,iq) = (answer(:,:,:,iq) * state(:,:,:,1) + dt * source(:,:,:,iq)) &
                                 / (state(:,:,:,1) + dt * density_source)
              end do
              call advance(split, fct, 0.0_RP)
              do iq = parent, stationary
                call AssertEqual(trim(label)//' no advection', answer(KS:KE,IS:IE,JS:JE,iq), &
                     q(KS:KE,IS:IE,JS:JE,iq), ndigit, -12)
              end do
              call AssertEqual(trim(label)//' density', 1.25_RP + real(step,RP)*dt*density_source, &
                   state(KS,IS,JS,1), ndigit, -12)
            end do
          end do
        end do
      end do

      do iwall = 0, nwall
        walls = iwall == 1
        if ( walls ) then
          ! num_diff_q is kept while ND_COEF_Q is zero; flush the fluxes of the open-boundary filter=1 test.
          call initialize(.false.)
          call advance(.false., .false., 0.01_RP)
        end if
        do ifilter = 0, 1
          filter_coef = real(ifilter,RP) * 0.01_RP
          call initialize(.true.)
          if ( walls ) call close_boundaries
          initial_state = state
          initial_q = q
          ! Nonuniform sources of opposite signs, including a source in the reference.
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
            phase = 2.0_RP * acos(-1.0_RP) * real(i-IS,RP) / real(IE-IS+1,RP)
            source(k,i,j,parent) = 0.015_RP * (1.0_RP + 0.5_RP*cos(phase))
            source(k,i,j,child) = -0.005_RP * (1.0_RP + 0.4_RP*sin(phase))
            source(k,i,j,stationary) = 0.002_RP
          end do
          end do
          end do
          do iq = parent, stationary
            answer(:,:,:,iq) = q(:,:,:,iq) + dt * source(:,:,:,iq) / state(:,:,:,1)
          end do
          bound(1) = minval(answer(KS:KE,IS:IE,JS:JE,parent))
          call MPI_Allreduce(bound, global_bound, 1, mpi_rp_type(), MPI_MIN, PRC_LOCAL_COMM_WORLD, ierr)
          qmin = global_bound(1)
          bound(1) = maxval(answer(KS:KE,IS:IE,JS:JE,parent))
          call MPI_Allreduce(bound, global_bound, 1, mpi_rp_type(), MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr)
          qmax = global_bound(1)
          write(label,'(A,1X,A,3(A,I0))') trim(tracer_type), trim(large_types(nlarge)), &
               ' fct=', ifct, ' filter=', ifilter, ' walls=', iwall
          call advance(.true., fct, filter_coef)
          if ( fct ) then
            call AssertEqual(trim(label)//' FCT bounds', .true., &
                 minval(q(KS:KE,IS:IE,JS:JE,parent)) >= qmin-tol .and. &
                 maxval(q(KS:KE,IS:IE,JS:JE,parent)) <= qmax+tol)
          end if
          ! Open boundaries pass tracers through the fixed halo values. At walls, the
          ! numerical diffusion flux through the boundary faces is not zero (as for
          ! all the prognostic variables). The preapplied-source check below covers both.
          do iq = parent, stationary
            if ( TRACER_ADVC(iq) .and. .not. periodic .and. ( .not. walls .or. ifilter == 1 ) ) cycle
            mass_before = total_mass(answer(:,:,:,iq), initial_state(:,:,:,1))
            mass_after = total_mass(q(:,:,:,iq), state(:,:,:,1))
            call AssertEqual(trim(label)//' mass', mass_before, mass_after, ndigit, -12)
          end do
          answer = q

          ! Without sources, the split must not change the transport: each stage of the large
          ! step takes the fluxes from the previous stage in both modes (issue #4420).
          state = initial_state
          q = initial_q
          preapplied = source
          source = 0.0_RP
          call exchange_tracers
          call advance(.false., fct, filter_coef)
          nosplit_q = q
          state = initial_state
          q = initial_q
          call exchange_tracers
          call advance(.true., fct, filter_coef)
          do iq = parent, stationary
            call AssertEqual(trim(label)//' split without source', nosplit_q(KS:KE,IS:IE,JS:JE,iq), &
                 q(KS:KE,IS:IE,JS:JE,iq), ndigit, -12)
          end do
          source = preapplied

          ! Independent preapplication: no source remains during transport. The stages of RK2 and
          ! RK3WS2002 take the fluxes from a previous stage that has only the source of its own time
          ! increment: the equality holds only for the single stage of EULER.
          if ( large_types(nlarge) /= 'EULER' ) cycle
          state = initial_state
          q = initial_q + dt * source / spread(state(:,:,:,1),4,QA)
          source = 0.0_RP
          call exchange_tracers
          call advance(.true., fct, filter_coef)
          do iq = parent, stationary
            call AssertEqual(trim(label)//' preapplied source', answer(KS:KE,IS:IE,JS:JE,iq), &
                 q(KS:KE,IS:IE,JS:JE,iq), ndigit, -12)
          end do
        end do
      end do
    end do
  end do

  call ATMOS_DYN_finalize
  call ATMOS_GRID_CARTESC_finalize
  call COMM_finalize
  call PRC_CARTESC_finalize
  call SCALE_finalize

contains

  subroutine initialize(moving)
    logical, intent(in) :: moving
    state = 0.0_RP
    state(:,:,:,1) = 1.25_RP
    state(:,:,:,5) = 300.0_RP
    if ( moving ) then
      state(:,:,:,3) = 62.5_RP
      state(:,:,:,4) = -25.0_RP
    end if
    q = 0.0_RP
    q(:,:,:,parent) = 0.2_RP
    q(:,:,:,child) = 0.1_RP
    q(:,:,:,stationary) = 0.3_RP
    if ( moving ) then
      do j = 1, JA
      do i = 1, IA
      do k = 1, KA
        phase = 2.0_RP * acos(-1.0_RP) * real(i-IS,RP) / real(IE-IS+1,RP)
        q(k,i,j,parent) = 0.2_RP + 0.05_RP*sin(phase)
        q(k,i,j,child) = 0.1_RP + 0.02_RP*cos(phase)
      end do
      end do
      end do
    end if
    source = 0.0_RP
    tend = 0.0_RP
    ref_dens = state(:,:,:,1)
    ref_pott = 240.0_RP
    ref_qv = 0.0_RP
    ref_pres = 1000.0_RP
    call exchange_tracers
  end subroutine initialize

  !> No mass flux through the non-periodic lateral boundaries
  subroutine close_boundaries
    integer :: n
    call zero_boundary_momentum
    ! Neighbour halos see the zeroed faces; the outer halos are zeroed again.
    do n = 3, 4
      call COMM_vars8(state(:,:,:,n), n-2)
      call COMM_wait(state(:,:,:,n), n-2, .false.)
    end do
    call zero_boundary_momentum
  end subroutine close_boundaries

  subroutine zero_boundary_momentum
    if ( .not. PRC_HAS_W ) state(:,1:IS-1,:,3) = 0.0_RP
    if ( .not. PRC_HAS_E ) state(:,IE:IA,:,3) = 0.0_RP
    if ( .not. PRC_HAS_S ) state(:,:,1:JS-1,4) = 0.0_RP
    if ( .not. PRC_HAS_N ) state(:,:,JE:JA,4) = 0.0_RP
  end subroutine zero_boundary_momentum

  subroutine exchange_tracers
    integer :: n
    do n = 1, QA
      call COMM_vars8(q(:,:,:,n), n)
      call COMM_wait(q(:,:,:,n), n, .false.)
    end do
  end subroutine exchange_tracers

  subroutine advance(split_source, limit_flux, nd_coef_q)
    logical, intent(in) :: split_source, limit_flux
    real(RP), intent(in) :: nd_coef_q
    call ATMOS_DYN(state(:,:,:,1), state(:,:,:,2), state(:,:,:,3), state(:,:,:,4), state(:,:,:,5), q, prog, &
         state_av(:,:,:,1), state_av(:,:,:,2), state_av(:,:,:,3), state_av(:,:,:,4), state_av(:,:,:,5), q_av, &
         tend(:,:,:,1), tend(:,:,:,2), tend(:,:,:,3), tend(:,:,:,4), tend(:,:,:,5), source, &
         coriolis, CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
         phi, gsqrt, j13g, j23g, 1.0_RP, mapf, aq_r, aq_cv, aq_cp, aq_mass, &
         ref_dens, ref_pott, ref_qv, ref_pres, 0.0_RP, nd_coef_q, 2, 1.0_RP, .true., &
         0, bnd_iq, 0.0_RP, damp(:,:,:,1), damp(:,:,:,2), damp(:,:,:,3), damp(:,:,:,4), damp(:,:,:,5), &
         damp(:,:,:,6:), alpha(:,:,:,1), alpha(:,:,:,2), alpha(:,:,:,3), alpha(:,:,:,4), alpha(:,:,:,5), &
         alpha(:,:,:,6:), offset_x, offset_y, 0.0_RP, split_source, .false., .false., limit_flux, .true., &
         .false., I_QV, real(dt,DP), real(dt,DP))
  end subroutine advance

  integer function mpi_rp_type()
    mpi_rp_type = MPI_DOUBLE_PRECISION
    if ( RP == SP ) mpi_rp_type = MPI_REAL
  end function mpi_rp_type

  real(DP) function total_mass(tracer, density)
    real(RP), intent(in) :: tracer(KA,IA,JA), density(KA,IA,JA)
    real(DP) :: local_mass
    local_mass = sum(real(tracer(KS:KE,IS:IE,JS:JE),DP) * real(density(KS:KE,IS:IE,JS:JE),DP))
    call MPI_Allreduce(local_mass, total_mass, 1, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr)
  end function total_mass

end program test_atmos_dyn_split
