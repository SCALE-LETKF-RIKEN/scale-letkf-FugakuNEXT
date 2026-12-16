!-------------------------------------------------------------------------------
!> Standalone test of the one-sided communication of COMM_cartesC
!!
!! One-sided and two-sided exchanges are run in one process, with the same values, and
!! compared on every cell including the halos and corners.
!! A round of a group of three unbound IDs (COMM_vars8_unbound_init, issue #3632) is compared too:
!! with one-sided communication its members are exchanged alone with the packing buffers fixed by
!! their slots; they are posted and waited in orders that depend on the process. The one-sided
!! communication is then set up again twice (COMM_finalize and COMM_setup) with the group declared
!! again, whose IDs must differ from those of the last setup, and its round compared again.
!! The grid and the process layout come from the configuration file given as the argument;
!! the communication mode comes from comm_twosided.conf and comm_onesided.conf. comm_twosided.conf
!! sets COMM_NSEND_POSTED_MAX = 0 (no limit of the sends in progress, issue #3625): the posts of
!! the group differ among the processes. With one-sided communication no exchange is counted by
!! the limit (its default value).
!<
!-------------------------------------------------------------------------------
program test_comm_onesided
  use scale
  use scale_io, only: &
     IO_FID_CONF
  use scale_prc, only: &
     PRC_myrank
  use scale_prc_cartesC, only: &
     PRC_CARTESC_setup, &
     PRC_CARTESC_finalize
  use scale_atmos_grid_cartesC_index
  use scale_comm_cartesC, only: &
     COMM_setup, &
     COMM_regist, &
     COMM_finalize, &
     COMM_vars, &
     COMM_vars8, &
     COMM_wait, &
     COMM_vars8_unbound_init, &
     COMM_get_nsend_posted_info
  use dc_test, only: &
     AssertEqual
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none

  integer, parameter :: NSTEP = 6
  character(len=*), parameter :: STEP_NAME(NSTEP) = (/ &
       "4-direction, first use of the vid", &
       "8-direction                      ", &
       "4-direction, after 8-direction   ", &
       "8-direction, again               ", &
       "4-direction, FILL_BND            ", &
       "8-direction, FILL_BND            " /)

  integer, parameter :: NUB = 3 ! members of the group of unbound IDs

  real(RP), allocatable :: v3(:,:,:), v2(:,:)
  real(RP), allocatable :: rec3(:,:,:,:,:), rec2(:,:,:,:)
  real(RP), allocatable :: u3(:,:,:,:), recu(:,:,:,:,:)
  integer :: gid, n
  integer :: uids(NUB), uids_last(NUB)
  logical :: on_device

  call SCALE_init( "Unit test of one-sided communication" )
  call PRC_CARTESC_setup
  call ATMOS_GRID_CARTESC_INDEX_setup

  allocate( v3(KA,IA,JA), v2(IA,JA) )
  allocate( rec3(KA,IA,JA,NSTEP,2), rec2(IA,JA,NSTEP,2) )
  allocate( u3(KA,IA,JA,NUB), recu(KA,IA,JA,NUB,2) )

  call exchange_all( "comm_twosided.conf", 1 )
  uids_last(:) = uids(:)
  call exchange_all( "comm_onesided.conf", 2 )

  do n = 1, NSTEP
     call AssertEqual( "3D: "//trim(STEP_NAME(n)), rec3(:,:,:,n,1), rec3(:,:,:,n,2) )
     call AssertEqual( "2D: "//trim(STEP_NAME(n)), rec2(:,:,n,1), rec2(:,:,n,2) )
  end do
  do n = 1, NUB
     call AssertEqual( "group of unbound IDs", recu(:,:,:,n,1), recu(:,:,:,n,2) )
  end do

  ! one-sided communication set up again, with the group declared again
  do n = 1, 2
     close( IO_FID_CONF )
     open( IO_FID_CONF, file="comm_onesided.conf", status="old", form="formatted", action="read" )
     on_device = .true.
     uids_last(:) = uids(:)
     call COMM_setup
     call COMM_regist( KA, IA, JA, IHALO, JHALO, gid )
     call exchange_ub
     if ( any( uids(:) == uids_last(:) ) ) then
        call AssertEqual( "IDs of the group of unbound IDs differ from the last setup", .true., .false. )
     end if
     call AssertEqual( "group of unbound IDs, one-sided set up again", recu(:,:,:,:,1), u3(:,:,:,:) )
     call COMM_finalize
  end do
  if ( PRC_myrank == 0 ) write(*,*) 'test_comm_onesided: group of unbound IDs and setups again OK'

  call PRC_CARTESC_finalize
  call SCALE_finalize

contains

  subroutine exchange_all( conf, m )
    character(len=*), intent(in) :: conf
    integer,          intent(in) :: m

    integer :: nsend_max, nsend, nsend_peak, nsend_exch_max
    integer(int64) :: ndrain

    ! COMM_setup reads its namelist from IO_FID_CONF
    close( IO_FID_CONF )
    open( IO_FID_CONF, file=conf, status="old", form="formatted", action="read" )

    on_device = m == 2
    call COMM_setup
    call COMM_regist( KA, IA, JA, IHALO, JHALO, gid )

    call fill( -999.0_RP )
    call exchange( 1, .false., .false. )
    call store( 1, m )

    call fill( -555.0_RP )
    call exchange( 2, .true., .false. )
    call store( 2, m )

    ! the same vid: nothing of the last exchange may remain in the corners
    call fill( -999.0_RP )
    call exchange( 2, .false., .false. )
    call store( 3, m )

    call fill( -999.0_RP )
    call exchange( 2, .true., .false. )
    call store( 4, m )

    call fill( -999.0_RP )
    call exchange( 3, .false., .true. )
    call store( 5, m )

    call fill( -999.0_RP )
    call exchange( 3, .true., .true. )
    call store( 6, m )

    call exchange_ub
    recu(:,:,:,:,m) = u3(:,:,:,:)

    ! one-sided communication: no exchange is completed by the limit of the sends in progress
    ! (COMM_NSEND_POSTED_MAX, issue #3625; its default value here)
    if ( m == 2 ) then
       call COMM_get_nsend_posted_info( nsend_max, nsend, nsend_peak, ndrain, nsend_exch_max, gid=gid )
       if ( ndrain /= 0_int64 .or. nsend /= 0 .or. nsend_peak /= 0 ) then
          call AssertEqual( "no exchange counted by the limit of the sends in progress (one-sided)", .true., .false. )
       end if
    end if

    call COMM_finalize
  end subroutine exchange_all

  !> a round of a group of NUB unbound IDs (declared here), posted and waited in orders that depend
  !! on the process (reversed where the rank is odd), with FILL_BND
  subroutine exchange_ub
    integer :: i, j, k, mm, o

    call COMM_vars8_unbound_init( "onesided-ub", NUB, uids, gid=gid )
    do mm = 1, NUB
       call fill( -777.0_RP - real(mm,RP) )
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          u3(k,i,j,mm) = v3(k,i,j) + real(mm,RP) * 1.0E4_RP
       end do
       end do
       end do
    end do
    !$acc data copy(u3) if(on_device)
    do o = 1, NUB
       mm = o
       if ( mod( PRC_myrank, 2 ) == 1 ) mm = NUB - o + 1
       call COMM_vars8( u3(:,:,:,mm), uids(mm), gid=gid )
    end do
    do o = 1, NUB
       mm = o
       if ( mod( PRC_myrank, 2 ) == 0 ) mm = NUB - o + 1
       call COMM_wait( u3(:,:,:,mm), uids(mm), .true., gid=gid )
    end do
    !$acc end data
  end subroutine exchange_ub

  subroutine exchange( vid, eight, fill_bnd )
    integer, intent(in) :: vid
    logical, intent(in) :: eight, fill_bnd

    ! Match host-computed LETKF history: retain the mapping across posting and
    ! waiting, and make completed halos available to the host on leaving.
    !$acc data copy(v3, v2) if(on_device)
    if ( eight ) then
       call COMM_vars8( v3, vid, gid=gid )
       call COMM_wait ( v3, vid, fill_bnd, gid=gid )
       call COMM_vars8( v2, vid, gid=gid )
       call COMM_wait ( v2, vid, fill_bnd, gid=gid )
    else
       call COMM_vars ( v3, vid, gid=gid )
       call COMM_wait ( v3, vid, fill_bnd, gid=gid )
       call COMM_vars ( v2, vid, gid=gid )
       call COMM_wait ( v2, vid, fill_bnd, gid=gid )
    end if
    !$acc end data
  end subroutine exchange

  !> the inner cells have positive values unique in the domain; the halos have negative values
  !! that depend on the process and the position, so that a copy from a wrong position is detected
  subroutine fill( halo )
    real(RP), intent(in) :: halo
    integer :: i, j, k

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       v3(k,i,j) = halo - real(PRC_myrank,RP) * 1000.0_RP - real(i,RP) * 10.0_RP - real(j,RP) * 0.1_RP - real(k,RP) * 0.001_RP
    end do
    end do
    end do
    do j = 1, JA
    do i = 1, IA
       v2(i,j) = halo - real(PRC_myrank,RP) * 1000.0_RP - real(i,RP) * 10.0_RP - real(j,RP) * 0.1_RP
    end do
    end do
    do j = JS, JE
    do i = IS, IE
    do k = 1, KA
       v3(k,i,j) = real(PRC_myrank+1,RP) * 100.0_RP + real(i,RP) + real(j,RP) * 0.01_RP + real(k,RP) * 0.0001_RP
    end do
    end do
    end do
    do j = JS, JE
    do i = IS, IE
       v2(i,j) = real(PRC_myrank+1,RP) * 100.0_RP + real(i,RP) + real(j,RP) * 0.01_RP
    end do
    end do
  end subroutine fill

  subroutine store( n, m )
    integer, intent(in) :: n, m

    rec3(:,:,:,n,m) = v3(:,:,:)
    rec2(:,:,n,m)   = v2(:,:)
  end subroutine store

end program test_comm_onesided
