#include "scalelib.h"
program unit
  use scale
  use scale_atmos_grid_cartesC_index
  use scale_tracer
  use scale_prc, only: &
     PRC_myrank
  use scale_io, only: &
     IO_UNIVERSALRANK, IO_LOCALRANK, IO_JOBID, IO_DOMAINID
  use scale_file, only: &
     FILE_setup
  use scale_prc_cartesC, only: &
     PRC_CARTESC_setup, &
     PRC_CARTESC_finalize
  use scale_comm_cartesC, only: &
     COMM_setup, &
     COMM_regist, &
     COMM_finalize
  use scale_atmos_grid_cartesC, only: &
     ATMOS_GRID_CARTESC_allocate, &
     ATMOS_GRID_CARTESC_generate, &
     ATMOS_GRID_CARTESC_finalize
  use scale_atmos_hydrometeor, only: &
     ATMOS_HYDROMETEOR_setup, &
     ATMOS_HYDROMETEOR_regist, &
     ATMOS_HYDROMETEOR_finalize
  use dc_test, only: &
     AssertEqual

  use test_atmos_phy_tb_smg
  use test_atmos_phy_mp_common
  use test_atmos_dyn
  use test_comm
  implicit none

  character(len=H_MID), parameter :: APPNAME = "Unit test"

  integer :: gid
  integer :: q0

  character(len=H_LONG) :: comm_conf
  character(len=H_LONG) :: first_conf
  integer :: fid_comm, saved_conf, fid_first
  integer :: env_status
  character(len=4096) :: selected_tests, pending_tests

  ! A space-separated list of test module names; an unset variable runs all tests.
  selected_tests = 'all'
  call get_environment_variable( 'SCALE_UNIT_TESTS', selected_tests, status=env_status )
  if ( env_status == -1 ) error stop 'SCALE_UNIT_TESTS is too long'
  if ( env_status /= 0 .or. len_trim(selected_tests) == 0 ) selected_tests = 'all'
  pending_tests = ' '//trim(selected_tests)//' '
  if ( trim(selected_tests) == 'all' ) pending_tests = ''

  ! scale setup
  call SCALE_init( APPNAME )

  ! setup process
  call PRC_CARTESC_setup

  ! setup file I/O
  call FILE_setup( PRC_myrank )

  call ATMOS_GRID_CARTESC_INDEX_setup( KMAX=10, IMAX=10, JMAX=2, IBLOCK=5, JBLOCK=1 )

  call ATMOS_HYDROMETEOR_setup
  call ATMOS_HYDROMETEOR_regist( 1, 0, &
                                 (/'QV','QC'/), (/'QV','QC'/), (/"kg/kg","kg/kg"/), &
                                 q0 )

  ! setup mpi communication.
  ! PARAM_COMM_CARTESC is read from the configuration file given as the argument 2 if any (it
  ! replaces the namelist in the first file); the other namelists are read from the first file
  saved_conf = IO_FID_CONF
  if ( command_argument_count() >= 2 ) then
     call get_command_argument( 2, comm_conf )
     LOG_INFO("unit",*) 'communication configuration: ', trim(comm_conf)
     open( newunit=fid_comm, file=trim(comm_conf), status="old", form="formatted", action="read" )
     IO_FID_CONF = fid_comm
  end if
  call COMM_setup
  if ( command_argument_count() >= 2 ) then
     IO_FID_CONF = saved_conf
     close( fid_comm )
  end if
  ! the other namelists are read from the first file again: one read from the file of the
  ! communication would silently have its default values
  call get_command_argument( 1, first_conf )
  inquire( file=trim(first_conf), number=fid_first )
  call AssertEqual( 'configuration file connected after COMM_setup', fid_first, IO_FID_CONF )
  call COMM_regist( KA, IA, JA, IHALO, JHALO, gid )

  ! setup horizontal/veritical grid system
  call ATMOS_GRID_CARTESC_allocate
  call ATMOS_GRID_CARTESC_generate( DZ=500.0_RP, DX=500.0_RP, DY=500.0_RP )

  if ( run_test( 'test_comm' ) ) call test_comm_run

  if ( run_test( 'test_atmos_phy_mp_common' ) ) call test_atmos_phy_mp_common_run

  if ( run_test( 'test_atmos_phy_tb_smg' ) ) call test_atmos_phy_tb_smg_run

  if ( run_test( 'test_atmos_dyn' ) ) call test_atmos_dyn_run

  if ( len_trim(pending_tests) /= 0 ) then
     LOG_ERROR("unit",*) 'Unknown tests in SCALE_UNIT_TESTS: ', trim(pending_tests)
     call PRC_abort
  end if

  call ATMOS_GRID_CARTESC_finalize

  call COMM_finalize

  call ATMOS_HYDROMETEOR_finalize

  call PRC_CARTESC_finalize

  call SCALE_finalize

contains

  logical function run_test( name )
    character(len=*), intent(in) :: name
    integer :: pos

    run_test = trim(selected_tests) == 'all' .or. index( ' '//trim(selected_tests)//' ', ' '//name//' ' ) > 0
    if ( .not. run_test ) return
    ! Consume every occurrence, so duplicate names are harmless and typos fail.
    do
       pos = index( pending_tests, ' '//name//' ' )
       if ( pos == 0 ) exit
       pending_tests(pos+1:pos+len(name)) = repeat( ' ', len(name) )
    end do
    if ( PRC_myrank == 0 ) then
       LOG_INFO("unit",*) 'Running ', name
    end if
  end function run_test

end program unit
