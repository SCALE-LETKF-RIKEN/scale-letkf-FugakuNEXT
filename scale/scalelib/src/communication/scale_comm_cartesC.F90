!-------------------------------------------------------------------------------
!> module COMMUNICATION
!!
!! @par Description
!!          MPI Communication module for Cartesian C-grid
!!          The array given to COMM_vars, COMM_vars8, COMM_wait, COMM_vars_init and
!!          COMM_vars8_init must always be contiguous: the N/S and corner exchanges use the
!!          consecutive memory from its first elements. This is checked only in debug and
!!          quick-debug builds (SCALE_DEBUG=T, SCALE_QUICKDEBUG=T), not in a normal build.
!!          The size of the array, in each dimension, must be that of the grid registered with
!!          COMM_regist (KA, IA, JA of the grid gid): (KA,IA,JA) for a 3-D array and (IA,JA) for a
!!          2-D one. This is checked in all builds (issue #3629); an array of another size needs its
!!          own grid (COMM_regist, gid), or the 2-D exchange of each layer.
!!          An array registered with COMM_vars_init or COMM_vars8_init is bound to persistent
!!          requests: it must stay allocated (and, in OpenACC builds, present on the device) until
!!          COMM_vars_finalize or COMM_finalize releases the persistent variables of its grid.
!!          Persistent 8-direction variables exchanged together may be declared as a group with
!!          COMM_vars_group_init (see there for the rule of the consecutive posts).
!!          A variable whose halo is read only at i = IE+1 and j = JE+1 may be registered with
!!          COMM_vars_EN_init for the persistent EN exchange (COMM_vars_EN), which receives only that
!!          column and that row (see there).
!!          Exchanges of 3-D arrays that cannot be registered (dummy arguments, arrays that change)
!!          may be put in a group with COMM_vars8_unbound_init (issue #3632), which returns IDs
!!          that are not bound to arrays: the group lives from the declaration to COMM_finalize,
!!          also without persistent communication, and its IDs are not those of the persistent
!!          variables nor the vids of the packing buffers, which the library chooses (see there).
!!          The kinds of the IDs given to COMM_vars, COMM_vars8 and COMM_wait:
!!            1 to COMM_vsize_max: the vid of a packing buffer (non-persistent exchange);
!!            above COMM_vsize_max, below 2**30: a persistent variable (COMM_vars_init,
!!              COMM_vars8_init, COMM_vars_EN_init);
!!            2**30 and above: an ID of COMM_vars8_unbound_init (3-D arrays, 8 directions only).
!!          With COMM_nsend_posted_max > 0 (PARAM_COMM_CARTESC, default 128), each post of a
!!          two-sided exchange counts its nominal sends (those of a process with all the neighbors),
!!          and when the sends of the exchanges in progress exceed the limit, it completes the
!!          messages of the oldest exchanges (not their unpacking, which stays in COMM_wait). The
!!          exchanges must then be posted in the same order in all the processes (it may hang
!!          otherwise; this is not detected). With 0 there is no limit, and the order of the posts
!!          and waits may differ among the processes. The limit keeps the messages not yet read by
!!          the neighbors within the fragments of the shared-memory transport of Open MPI
!!          (btl_sm_free_list_max, issue #3625).
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
! is_contiguous is not in gfortran before version 9
#if defined(QUICKDEBUG) && !( defined(__GFORTRAN__) && __GNUC__ < 9 )
#define COMM_CHECK_CONTIGUOUS_ENABLED
#define COMM_CHECK_CONTIGUOUS(name,var) call COMM_check_contiguous( name, is_contiguous(var) )
#else
#define COMM_CHECK_CONTIGUOUS(name,var)
#endif
module scale_comm_cartesC
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use, intrinsic :: iso_fortran_env, only: int64
#ifdef NO_MPI08
  use mpi
#else
  use mpi_f08
#endif
  use iso_c_binding
  use scale_precision
  use scale_io
  use scale_prof
  use scale_tracer
#ifdef _OPENACC
  use openacc
#endif

  use scale_prc_cartesC, only: &
     PRC_next, &
     PRC_W,    &
     PRC_N,    &
     PRC_E,    &
     PRC_S,    &
     PRC_NW,   &
     PRC_NE,   &
     PRC_SW,   &
     PRC_SE,   &
     PRC_HAS_W, &
     PRC_HAS_N, &
     PRC_HAS_E, &
     PRC_HAS_S
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: COMM_setup
  public :: COMM_regist
  public :: COMM_finalize
  public :: COMM_vars_init
  public :: COMM_vars8_init
  public :: COMM_vars_EN_init
  public :: COMM_vars_finalize
  public :: COMM_vars
  public :: COMM_vars8
  public :: COMM_vars_EN
  public :: COMM_wait
  public :: COMM_gather
  public :: COMM_bcast
  public :: COMM_get_vsize_max
  public :: COMM_get_pc_capacity
  public :: COMM_get_pc_info
  public :: COMM_vars_group_init
  public :: COMM_vars8_unbound_init
  public :: COMM_get_nsend_posted_info
  public :: COMM_progress
  public :: COMM_acc_wait

  interface COMM_address
     module procedure COMM_address_2D
     module procedure COMM_address_3D
  end interface COMM_address

  interface COMM_vars
     module procedure COMM_vars_2D
     module procedure COMM_vars_3D
  end interface COMM_vars

  interface COMM_vars8
     module procedure COMM_vars8_2D
     module procedure COMM_vars8_3D
  end interface COMM_vars8

  interface COMM_wait
     module procedure COMM_wait_2D
     module procedure COMM_wait_3D
  end interface COMM_WAIT

  interface COMM_gather
     module procedure COMM_gather_2D
     module procedure COMM_gather_3D
  end interface COMM_gather

  interface COMM_bcast
     module procedure COMM_bcast_SCR_SP
     module procedure COMM_bcast_SCR_DP
     module procedure COMM_bcast_1D_SP
     module procedure COMM_bcast_1D_DP
     module procedure COMM_bcast_2D_SP
     module procedure COMM_bcast_2D_DP
     module procedure COMM_bcast_3D_SP
     module procedure COMM_bcast_3D_DP
     module procedure COMM_bcast_4D_SP
     module procedure COMM_bcast_4D_DP
     module procedure COMM_bcast_INT_SCR
     module procedure COMM_bcast_INT_1D
     module procedure COMM_bcast_INT_2D
     module procedure COMM_bcast_LOGICAL_SCR
     module procedure COMM_bcast_LOGICAL_1D
     module procedure COMM_bcast_CHARACTER
  end interface COMM_bcast

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public :: COMM_datatype   !< datatype of variable
  integer, public :: COMM_world      !< communication world ID

  integer, public, parameter :: COMM_PC_GROUP_NONE  = 0 !< state of COMM_get_pc_info: the variable is not in a group
  integer, public, parameter :: COMM_PC_GROUP_CHECK = 1 !< state of COMM_get_pc_info: in a group, only checked (exchanged alone)
  integer, public, parameter :: COMM_PC_GROUP_BATCH = 2 !< state of COMM_get_pc_info: in a group exchanged in batch

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer,  private              :: COMM_vsize_max      !< # limit of communication variables at once
  integer,  private              :: COMM_vsize_max_pc   !< initial capacity of the variables for MPI PC (extended automatically)
  integer,  private              :: COMM_tag_ub         !< upper bound of the message tags (MPI_TAG_UB)
  ! COMM_tag_width must exceed the largest direction offset; the offsets are literals in the exchange routines
  integer,  private, parameter   :: COMM_tag_width = 100 !< # of tags per variable

  logical,  private              :: COMM_IsAllPeriodic  !< periodic boundary condition?

  integer,  private              :: COMM_datasize                !< size of one element [byte]

  logical,  private              :: COMM_USE_MPI_PC       = .true.  !< MPI persistent communication
#ifdef __FUJITSU
  logical,  private              :: COMM_USE_MPI_ONESIDED = .true.  !< MPI one-sided communication
#else
  logical,  private              :: COMM_USE_MPI_ONESIDED = .false. !< MPI one-sided communication
#endif
  !> layout 2 of the persistent 8-direction exchange (issue #3594): the N/S halos are exchanged
  !! with whole rows (i = 1:IA) from and to the variable, the W/E halos with one packed message
  !! in each direction and the corners with one packed block from each diagonal neighbor
  !! (16 requests at most, instead of 12 JHALO + 4). Not used in a grid with PRC_TwoD and IHALO > 0.
  !! The default is set in COMM_setup: .true. with OpenACC, where it shortens the exchange, and
  !! .false. otherwise, where it makes no difference (issue #3615)
  logical,  private              :: COMM_USE_PC_LAYOUT2
  !> batch of the persistent exchanges of a group (COMM_vars_group_init, issue #3594): the members
  !! are packed into the buffer of the group, and one message is sent in each direction for all of
  !! them when the last member is posted (16 requests at most for a group). It requires
  !! COMM_USE_PC_LAYOUT2. Not used in 2-D (PRC_TwoD), where the N/S halos, the only ones exchanged,
  !! are sent from and to the variables without packing: the groups are checked only.
  !! The default is set in COMM_setup: .true. with OpenACC, and .false. otherwise, where the
  !! packing of the members costs more than the messages saved (issue #3615)
  logical,  private              :: COMM_USE_BATCH
  !> layout 2 of the non-persistent 8-direction exchange of 3-D variables (issue #3624): the same
  !! messages as with COMM_USE_PC_LAYOUT2 (16 requests at most, instead of 12 JHALO + 4), packed
  !! and unpacked in one kernel each. The messages are told apart by the ID and the direction, as
  !! in the current layout. Not used with one-sided communication and in a grid with PRC_TwoD and
  !! IHALO > 0. The default is set in COMM_setup: .true. with OpenACC, and .false. otherwise
  logical,  private              :: COMM_USE_NONPC_LAYOUT2
  !> batch of the groups of IDs not bound to arrays (COMM_vars8_unbound_init, issues #3624 and
  !! #3632). With .false., such a group is checked only. It requires COMM_USE_BATCH
  !! (COMM_setup aborts otherwise). The default is set in COMM_setup as that of COMM_USE_BATCH
  !! (.true. with OpenACC, and .false. otherwise); it does not follow COMM_USE_BATCH given in the
  !! namelist, so that both are switched off together
  logical,  private              :: COMM_USE_NONPC_BATCH
  !> limit of the nominal sends of the two-sided exchanges in progress in each process (issue
  !! #3625): the sends that a process with all the neighbors makes in an exchange (ns8_cur, ns8_L2,
  !! ns4 of the grid, or ns8_L2 for a group in batch), so that the count is the same in all the
  !! processes. After a post, while the count exceeds the limit, the messages of the oldest
  !! exchange in progress are completed (MPI_WAITALL, PROF item COMM_mpi_drain), except those of
  !! the exchange just posted; their unpacking stays in COMM_wait.
  !! 0: no limit (nothing is counted). The default is set in COMM_setup
  integer,  private              :: COMM_nsend_posted_max
  !> progress of the two-sided exchanges in progress while the host waits for the device in
  !! COMM_acc_wait (issue #3664): the transfer of the messages of the rendezvous protocol (the
  !! large messages) is driven only inside the MPI calls, so that without it nothing moves while
  !! the device computes between a post and its wait. With .false., COMM_acc_wait is !$acc wait
  !! and COMM_progress does nothing. With a limit of the sends in progress (COMM_nsend_posted_max >
  !! 0), the progress is run only while an exchange is in progress (its count); with no limit, at
  !! every call. Default: .false.: in experiment_dx50vl90_32proc-1280x2560 (32 GB200, UCX), where
  !! the dynamics waits for each exchange right after its post, there is nothing to transfer during
  !! the waits for the device, and the polling only adds 2-4 us to each of them
  logical,  private              :: COMM_USE_PROGRESS
  integer,  private              :: COMM_nsend_posted      = 0 !< nominal sends of the exchanges in progress (counted)
  integer,  private              :: COMM_nsend_posted_peak = 0 !< largest COMM_nsend_posted after a post (and its drain)
  integer(int64), private        :: COMM_post_seq = 0          !< sequential number of the last exchange counted
  integer(int64), private        :: COMM_ndrain   = 0          !< number of the exchanges completed by the limit

  !> queue of the exchanges counted (COMM_nsend_posted_max > 0), in the order of the posts: a ring
  !! with lazy deletion, where an entry is live while its exchange (a packing buffer, or a group in
  !! batch) carries the same sequential number. A wait clears the number of its exchange, and the
  !! entries no longer live are removed from the head; a full ring is compacted, and extended to
  !! twice the size if the live entries fill more than half of it
  integer,  private, parameter   :: Q_PB   = 1  !< kind of an entry: an exchange with a packing buffer (pid)
  integer,  private, parameter   :: Q_GRP  = 2  !< kind of an entry: a group of persistent variables in batch
  integer,  private, parameter   :: Q_UGRP = 3  !< kind of an entry: a group of unbound IDs in batch
  integer,  private, parameter   :: COMM_POSTQ_INIT = 16 !< initial size of the queue
  type postq_t
     integer        :: gid  = 0
     integer        :: kind = 0
     integer        :: idx  = 0 !< pid, or index of the group in its table
     integer(int64) :: seq  = 0
  end type postq_t
  type(postq_t), allocatable, private :: COMM_postq(:)
  integer,  private              :: COMM_postq_head = 1 !< position of the oldest entry
  integer,  private              :: COMM_postq_n    = 0 !< number of the entries (live or not)

  ! directions of the messages of a group, by the direction in which they travel: a message to
  ! the neighbor in N is received from the neighbor in S, and so on
  integer,  private, parameter   :: G_N  = 1
  integer,  private, parameter   :: G_S  = 2
  integer,  private, parameter   :: G_W  = 3
  integer,  private, parameter   :: G_E  = 4
  integer,  private, parameter   :: G_NW = 5
  integer,  private, parameter   :: G_NE = 6
  integer,  private, parameter   :: G_SW = 7
  integer,  private, parameter   :: G_SE = 8
  integer,  private, parameter   :: G_NDIR = 8           !< number of the directions (the tags of a group)
  integer,  private, parameter   :: G_NREQ_MAX = 2 * G_NDIR !< number of the requests of a group at most

  ! kinds of the IDs given to the exchanges (COMM_id_kind)
  integer,  private, parameter   :: ID_INVALID = 0 !< below 1
  integer,  private, parameter   :: ID_VID     = 1 !< 1 to COMM_vsize_max: the vid of a packing buffer
  integer,  private, parameter   :: ID_PERS    = 2 !< a persistent variable
  integer,  private, parameter   :: ID_UNBOUND = 3 !< an ID of COMM_vars8_unbound_init

  !> IDs of COMM_vars8_unbound_init (issue #3632): COMM_UID_BASE + ( ( gid - 1 ) * COMM_UID_NGEN
  !! + generation ) * COMM_UID_USHIFT + u, with the number u (1 to COMM_UID_USHIFT - 1) of the ID on
  !! the grid gid (1 to COMM_gid_max = 20) and the generation of the setup (COMM_ugen, modulo
  !! COMM_UID_NGEN): below 2**31 at most, and above the IDs of the persistent variables (checked in
  !! COMM_setup)
  integer,  private, parameter   :: COMM_UID_BASE   = 2**30
  integer,  private, parameter   :: COMM_UID_USHIFT = 2**18
  integer,  private, parameter   :: COMM_UID_NGEN   = 128
  !> generation of the IDs of COMM_vars8_unbound_init, increased by COMM_finalize (modulo
  !! COMM_UID_NGEN), so that an ID of an earlier setup (a bulk-job iteration) is detected, except
  !! one of exactly a multiple of COMM_UID_NGEN setups before. It is not reset by COMM_setup
  integer,  private              :: COMM_ugen = 0

#ifdef NO_MPI08
  integer,            private :: COMM_datatype_t
  integer,            private :: COMM_world_t
#else
  type(MPI_Datatype), private :: COMM_datatype_t
  type(MPI_Comm),     private :: COMM_world_t
#endif

  !> group of persistent variables (COMM_vars_group_init), or of unbound IDs (COMM_vars8_unbound_init).
  !! The slot of a member is its position in the declaration. The buffers and requests exist only in
  !! the batch state; the persistent requests are bound to the buffers, which are never moved (a
  !! table of groups extended keeps them)
  type group_t
     character(len=H_MID) :: name = ''
     integer              :: state   = COMM_PC_GROUP_NONE
     integer              :: nmem    = 0       !< number of the members
     integer              :: nposted = 0       !< members posted in the round in progress
     integer              :: nwaited = 0       !< members waited in the round in progress
     logical              :: arrived = .false. !< the messages of the round have arrived (batch)
     integer              :: nreq    = 0       !< number of the requests (batch)
     integer              :: nsend   = 0       !< # of elements sent in a round (batch)
     integer              :: nbuf    = 0       !< size of each buffer (batch)
     integer, allocatable :: seq(:)            !< sequential numbers of the members, by slot (the numbers u of the IDs in a group of unbound IDs)
     integer, allocatable :: ids(:)            !< IDs of the members, by slot
     integer, allocatable :: mstat(:)          !< state of the members in the round, by slot: 0 not posted, 1 posted, 2 waited
     logical              :: batch_req = .true. !< batch given at the declaration (a group of unbound IDs)
     logical              :: host_warned = .false. !< the warning of a member not on the device is written (batch, OpenACC)
     integer(c_intptr_t), allocatable :: addr(:) !< address of the array posted, by slot (a group of unbound IDs)
     integer, allocatable :: pbuf(:)           !< packing buffer of the member exchanged alone, by slot (a group of unbound IDs; 0: none)
     real(RP), pointer, contiguous :: sendbuf(:) => null() !< buffer of the messages sent (batch)
     real(RP), pointer, contiguous :: recvbuf(:) => null() !< buffer of the messages received (batch)
     integer(int64)       :: post_seq   = 0    !< sequential number of the round started and counted (COMM_nsend_posted_max; 0: none)
     integer              :: post_nsend = 0    !< nominal sends counted for that round
#ifdef NO_MPI08
     integer                        :: req(G_NREQ_MAX)
#else
     type(MPI_Request)              :: req(G_NREQ_MAX)
#endif
  end type group_t

  type ginfo_t
     integer              :: KA
     integer              :: IA, IS, IE, IHALO
     integer              :: JA, JS, JE, JHALO
     integer              :: nreq_max             !< # limit of communication request at once
     integer              :: size2D_NS4           !< 2D data size (W/E    HALO, 4/8-direction comm.)
     integer              :: size2D_NS8           !< 2D data size (N/S    HALO,   4-direction comm.)
     integer              :: size2D_WE            !< 2D data size (N/S    HALO,   8-direction comm.)
     integer              :: size2D_4C            !< 2D data size (corner HALO,   8-direction comm.)
     integer              :: vars_num = 0         !< numbers of variables for persistent comm.
     logical              :: pc_layout2 = .false. !< the persistent 8-direction variables use the layout 2 (COMM_USE_PC_LAYOUT2)
     logical              :: np_layout2 = .false. !< the non-persistent 8-direction exchange of 3-D variables uses the layout 2 (COMM_USE_NONPC_LAYOUT2)
     integer              :: size_L2 = 0          !< size of the packing buffer of the layout 2 for a vid
     real(RP),    pointer, contiguous :: recvpack_L2(:,:) => null() !< packing buffer of the layout 2 (receive, from W, E and the corners)
     real(RP),    pointer, contiguous :: sendpack_L2(:,:) => null() !< packing buffer of the layout 2 (send,    to   W, E and the corners)
     real(RP),    pointer, contiguous :: recvpack_WE2P(:,:,:) !< packing packet (receive, from W and E)
     real(RP),    pointer, contiguous :: sendpack_P2WE(:,:,:) !< packing packet (send,    to   W and E)
     type(c_ptr), allocatable :: recvbuf_WE(:)    !< receive buffer for MPI_Put (from W and E)
     type(c_ptr), allocatable :: recvbuf_NS(:)    !< receive buffer for MPI_Put (from N and S)
     logical,     allocatable :: put_corner(:)    !< the corners are put in the exchange (8-direction)
     integer,     allocatable :: req_cnt (:)      !< request ID of each MPI send/recv
     integer,     allocatable :: send_cnt(:)      !< # of elements sent by each MPI send/recv
     logical,     allocatable :: req_L2(:)        !< the 3-D exchange in progress with the vid is in the layout 2
     integer,     allocatable :: preq_cnt (:)     !< request ID of each MPI PC
     integer,     allocatable :: psend_cnt(:)     !< # of elements sent by each MPI PC
     integer,     allocatable :: packid(:)        !< ID of pack
     integer(c_intptr_t), allocatable :: pc_addr(:) !< address of the array registered for MPI PC
     integer,     allocatable :: pc_ndir(:)       !< 4 or 8: the exchange registered for MPI PC (COMM_vars(8)_init); 2: the EN exchange (COMM_vars_EN_init)
     integer,     allocatable :: pc_group(:)      !< group of the persistent variable (0: none)
     integer,     allocatable :: pc_slot(:)       !< slot of the persistent variable in its group
     integer                  :: grp_num = 0      !< number of the groups
     type(group_t), allocatable :: grp(:)         !< groups of persistent variables
     logical                  :: comm_grp_dup = .false. !< comm_grp is made (COMM_USE_BATCH)
     integer                  :: ugrp_num = 0     !< number of the groups of unbound IDs
     type(group_t), allocatable :: ugrp(:)        !< groups of unbound IDs (COMM_vars8_unbound_init)
     integer                  :: uid_num = 0      !< number of the unbound IDs (u = 1 to uid_num)
     integer,     allocatable :: uid_grp(:)       !< group of the unbound ID u
     integer,     allocatable :: uid_slot(:)      !< slot of the unbound ID u in its group
     logical                  :: comm_ugrp_dup = .false. !< comm_ugrp is made (COMM_ugrp_batch)
#ifdef NO_MPI08
     integer                        :: comm           !< communicator of the grid for non-persistent communication
     integer                        :: comm_pc        !< communicator of the grid for MPI PC
     integer                        :: comm_grp       !< communicator of the grid for the groups in batch
     integer                        :: comm_ugrp      !< communicator of the grid for the groups of unbound IDs in batch
     integer,           allocatable :: req_list(:,:)  !< request ID set of each variables
     integer,           allocatable :: preq_list(:,:) !< request ID set of each variables for MPI PC
     integer,           allocatable :: win_packWE(:)  !< window ID for MPI onesided
     integer,           allocatable :: win_packNS(:)  !< window ID for MPI onesided
#else
     type(MPI_Comm)                 :: comm           !< communicator of the grid for non-persistent communication
     type(MPI_Comm)                 :: comm_pc        !< communicator of the grid for MPI PC
     type(MPI_Comm)                 :: comm_grp       !< communicator of the grid for the groups in batch
     type(MPI_Comm)                 :: comm_ugrp      !< communicator of the grid for the groups of unbound IDs in batch
     type(MPI_Request), allocatable :: req_list(:,:)  !< request ID set of each variables
     type(MPI_Request), allocatable :: preq_list(:,:) !< request ID set of each variables for MPI PC
     type(MPI_Win),     allocatable :: win_packWE(:)  !< window ID for MPI onesided
     type(MPI_Win),     allocatable :: win_packNS(:)  !< window ID for MPI onesided
#endif
     integer,       allocatable :: packbuf_owner(:)   !< ID of the exchange using the packing buffer (0: not in use)
     integer,       allocatable :: packbuf_rank(:)    !< rank of the array of that exchange (2 or 3)
     integer(c_intptr_t), allocatable :: packbuf_addr(:) !< address of the array of that exchange
     integer(int64), allocatable :: pb_seq(:)    !< sequential number of the exchange in progress with the packing buffer, counted (COMM_nsend_posted_max; 0: none)
     integer,       allocatable :: pb_nsend(:)    !< nominal sends counted for that exchange
     integer                  :: ns8_cur = 0      !< nominal sends of an 8-direction exchange in the current layout (6 JHALO + 2; 2 JHALO with PRC_TwoD)
     integer                  :: ns8_L2  = 0      !< nominal sends of an 8-direction exchange in the layout 2, and of a group in batch (8; 2 with IHALO = 0)
     integer                  :: ns4     = 0      !< nominal sends of a 4-direction exchange (4; 2 with PRC_TwoD)
     integer                  :: nsEN    = 0      !< nominal sends of an EN exchange (2: S and W; 1 with PRC_TwoD or IHALO = 0)
  end type ginfo_t

  integer, private, parameter  :: COMM_gid_max = 20
  integer, private             :: COMM_gid = 0
  type(ginfo_t), private       :: ginfo(COMM_gid_max)

#ifdef NO_MPI08
  integer,         private     :: group_packWE !< MPI_Group for pack
  integer,         private     :: group_packNS !< MPI_Group for vars
#else
  type(MPI_Group), private     :: group_packWE !< MPI_Group for pack
  type(MPI_Group), private     :: group_packNS !< MPI_Group for vars
#endif
  logical, private             :: group_packWE_created = .false.
  logical, private             :: group_packNS_created = .false.

  logical, private             :: initialized = .false.

  !> number of the groups whose posts are not complete (the first member is posted, the last is not),
  !! on all the grids: COMM_wait of a member of such a group is not allowed then (COMM_group_wait_check)
  integer, private             :: COMM_grp_posting = 0

  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine COMM_setup
    use scale_prc, only: &
       PRC_abort, &
       PRC_LOCAL_COMM_WORLD
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    ! the unit test reads this namelist again with its own copies (read_layout2 in
    ! scalelib/test/unit/test_comm_order.f90 and read_batch in test_atmos_dyn_average.f90):
    ! add an item there too when one is added here
    namelist / PARAM_COMM_CARTESC / &
       COMM_vsize_max, &
       COMM_vsize_max_pc, &
       COMM_USE_MPI_PC, &
       COMM_USE_MPI_ONESIDED, &
       COMM_USE_PC_LAYOUT2, &
       COMM_USE_BATCH, &
       COMM_USE_NONPC_LAYOUT2, &
       COMM_USE_NONPC_BATCH, &
       COMM_nsend_posted_max, &
       COMM_USE_PROGRESS

    integer         :: ranks(8)
#ifdef NO_MPI08
    integer         :: group
#else
    type(MPI_Group) :: group
#endif

    integer(kind=MPI_ADDRESS_KIND) :: tag_ub
    logical :: flag

    integer :: n, m
    integer :: ierr
    !---------------------------------------------------------------------------

    if ( initialized ) return

    LOG_NEWLINE
    LOG_INFO("COMM_setup",*) 'Setup'

    COMM_vsize_max = max( 10 + QA*2, 25 )
    COMM_vsize_max_pc = 50 + QA*2

    ! set the namelist items to the default values here (those of COMM_USE_MPI_PC and
    ! COMM_USE_MPI_ONESIDED are the same as in the declaration, which implies SAVE), because this
    ! routine is called repeatedly in the bulk-job iterations
    COMM_USE_MPI_PC = .true.
#ifdef __FUJITSU
    COMM_USE_MPI_ONESIDED = .true.
#else
    COMM_USE_MPI_ONESIDED = .false.
#endif
#ifdef _OPENACC
    COMM_USE_MPI_ONESIDED = .false.
    COMM_USE_PC_LAYOUT2   = .true.
    COMM_USE_BATCH        = .true.
    COMM_USE_NONPC_LAYOUT2 = .true.
    COMM_USE_NONPC_BATCH   = .true.
#else
    COMM_USE_PC_LAYOUT2   = .false.
    COMM_USE_BATCH        = .false.
    COMM_USE_NONPC_LAYOUT2 = .false.
    COMM_USE_NONPC_BATCH   = .false.
#endif
    COMM_nsend_posted_max = 128
    COMM_USE_PROGRESS     = .false.

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_COMM_CARTESC,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("COMM_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("COMM_setup",*) 'Not appropriate names in namelist PARAM_COMM_CARTESC. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_COMM_CARTESC)

    ! by the namelist only, so that a configuration is rejected also where persistent communication
    ! is not used (e.g., one-sided communication, the default of some systems)
    if ( COMM_USE_BATCH .and. .not. COMM_USE_PC_LAYOUT2 ) then
       LOG_ERROR("COMM_setup",*) 'COMM_USE_BATCH = .true. requires COMM_USE_PC_LAYOUT2 = .true.'
#ifdef _OPENACC
       LOG_ERROR_CONT(*) 'COMM_USE_BATCH is .true. by default with OpenACC: set it to .false. together with COMM_USE_PC_LAYOUT2.'
#endif
       call PRC_abort
    end if
    if ( COMM_USE_NONPC_BATCH .and. .not. COMM_USE_BATCH ) then
       LOG_ERROR("COMM_setup",*) 'COMM_USE_NONPC_BATCH = .true. requires COMM_USE_BATCH = .true.'
#ifdef _OPENACC
       LOG_ERROR_CONT(*) 'COMM_USE_NONPC_BATCH is .true. by default with OpenACC: set it to .false. together with COMM_USE_BATCH.'
#endif
       call PRC_abort
    end if
    if ( COMM_nsend_posted_max < 0 ) then
       LOG_ERROR("COMM_setup",*) 'COMM_nsend_posted_max must be 0 (no limit) or positive: ', COMM_nsend_posted_max
       call PRC_abort
    end if

    if ( PRC_HAS_N .AND. PRC_HAS_S .AND. PRC_HAS_W .AND. PRC_HAS_E ) then
       COMM_IsAllPeriodic = .true.
    else
       COMM_IsAllPeriodic = .false.
    endif

    COMM_world = PRC_LOCAL_COMM_WORLD

    COMM_datasize = storage_size(0.0_RP) / 8

    if ( RP == kind(0.D0) ) then
       COMM_datatype_t = MPI_DOUBLE_PRECISION
    elseif( RP == kind(0.0) ) then
       COMM_datatype_t = MPI_REAL
    else
       LOG_ERROR("COMM_setup",*) 'precision is not supportd'
       call PRC_abort
    endif

#ifdef NO_MPI08
    COMM_world_t = COMM_world
    COMM_datatype = COMM_datatype_t
#else
    COMM_world_t%MPI_VAL = COMM_world
    COMM_datatype = COMM_datatype_t%MPI_VAL
#endif

    COMM_gid = 0

#ifdef _OPENACC
    if ( COMM_USE_MPI_ONESIDED ) then
       LOG_WARN("COMM_setup",*) "Open MPI does not support one-sided APIs with CUDA-aware UCX"
    end if
#endif

    if ( COMM_USE_MPI_ONESIDED ) then

       COMM_USE_MPI_PC = .false.

       call MPI_Comm_group( COMM_world_t, group, ierr )

       n = 0
       if ( PRC_HAS_S ) then
          n = 1
          ranks(n) = PRC_next(PRC_S)
       end if
       if ( PRC_HAS_N ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_N) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_N)
          end if
       end if
       if ( PRC_HAS_N .and. PRC_HAS_W ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_NW) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_NW)
          end if
       else if ( PRC_HAS_N ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_N) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_N)
          end if
       else if ( PRC_HAS_W ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_W) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_W)
          end if
       end if
       if ( PRC_HAS_N .and. PRC_HAS_E ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_NE) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_NE)
          end if
       else if ( PRC_HAS_N ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_N) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_N)
          end if
       else if ( PRC_HAS_E ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_E) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_E)
          end if
       end if
       if ( PRC_HAS_S .and. PRC_HAS_W ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_SW) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_SW)
          end if
       else if ( PRC_HAS_S ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_S) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_S)
          end if
       else if ( PRC_HAS_W ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_W) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_W)
          end if
       end if
       if ( PRC_HAS_S .and. PRC_HAS_E ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_SE) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_SE)
          end if
       else if ( PRC_HAS_S ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_S) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_S)
          end if
       else if ( PRC_HAS_E ) then
          do m = 1, n
             if ( ranks(m) == PRC_next(PRC_E) ) exit
          end do
          if ( m == n + 1 ) then
             n = n + 1
             ranks(n) = PRC_next(PRC_E)
          end if
       end if
       if ( n > 0 ) then
          call MPI_Group_incl( group, n, ranks, group_packNS, ierr )
          group_packNS_created = .true.
       else
          group_packNS = MPI_GROUP_EMPTY
          group_packNS_created = .false.
       end if

       n = 0
       if ( .not. PRC_TwoD ) then
          if ( PRC_HAS_W ) then
             n = 1
             ranks(n) = PRC_next(PRC_W)
          end if
          if ( PRC_HAS_E ) then
             if ( n == 0 .or. ranks(1) .ne. PRC_next(PRC_E) ) then
                n = n + 1
                ranks(n) = PRC_next(PRC_E)
             end if
          end if
       end if
       if ( n > 0 ) then
          call MPI_Group_incl( group, n, ranks, group_packWE, ierr )
          group_packWE_created = .true.
       else
          group_packWE = MPI_GROUP_EMPTY
          group_packWE_created = .false.
       end if

       call MPI_Group_free( group, ierr )
    end if

    ! MPI_TAG_UB is an attribute of MPI_COMM_WORLD
    call MPI_Comm_get_attr( MPI_COMM_WORLD, MPI_TAG_UB, tag_ub, flag, ierr )
    COMM_tag_ub = 32767 ! the minimum in the MPI standard
    if ( flag ) COMM_tag_ub = int( min( tag_ub, int( huge(0), MPI_ADDRESS_KIND ) ) )

    ! the IDs of the persistent variables (COMM_vsize_max + the sequential number, whose tags are
    ! below MPI_TAG_UB) are below those of COMM_vars8_unbound_init
    if ( int( COMM_vsize_max, kind=int64 ) + COMM_tag_ub / COMM_tag_width >= COMM_UID_BASE ) then
       LOG_ERROR("COMM_setup",*) 'COMM_vsize_max is too large: ', COMM_vsize_max
       call PRC_abort
    end if

    LOG_NEWLINE
    LOG_INFO("COMM_setup",*) 'Communication information'
    LOG_INFO_CONT(*)         'Maximum number of vars for one communication: ', COMM_vsize_max
    LOG_INFO_CONT(*)         'All side is periodic?                       : ', COMM_IsAllPeriodic
    LOG_INFO_CONT(*)         'Upper bound of the message tags             : ', COMM_tag_ub
    LOG_INFO_CONT(*)         'Layout 2 of the persistent exchange?        : ', COMM_USE_MPI_PC .and. COMM_USE_PC_LAYOUT2
    LOG_INFO_CONT(*)         'Layout 2 of the non-persistent exchange?    : ', COMM_USE_NONPC_LAYOUT2 .and. .not. COMM_USE_MPI_ONESIDED
    LOG_INFO_CONT(*)         'Batch of the groups of persistent variables?: ', COMM_USE_MPI_PC .and. COMM_USE_BATCH &
                                                                               .and. .not. PRC_TwoD
    if ( COMM_USE_MPI_PC .and. COMM_USE_BATCH .and. PRC_TwoD ) then
       LOG_INFO_CONT(*)      'COMM_USE_BATCH is not used in 2-D: the groups are checked only'
    end if
    LOG_INFO_CONT(*)         'Batch of the groups with unbound members?   : ', COMM_ugrp_batch() .and. .not. PRC_TwoD
    if ( .not. COMM_USE_MPI_ONESIDED ) then
       LOG_INFO_CONT(*)      'Maximum number of the sends in progress (0: no limit): ', COMM_nsend_posted_max
    else
       LOG_INFO_CONT(*)      'Maximum number of the sends in progress: not used with one-sided communication'
    end if
    LOG_INFO_CONT(*)         'Progress of the exchanges in COMM_acc_wait? : ', COMM_USE_PROGRESS .and. .not. COMM_USE_MPI_ONESIDED

    COMM_nsend_posted      = 0
    COMM_nsend_posted_peak = 0
    COMM_post_seq          = 0
    COMM_ndrain            = 0
    COMM_postq_head        = 1
    COMM_postq_n           = 0

    initialized = .true.

    return
  end subroutine COMM_setup

  !-----------------------------------------------------------------------------
  !> Regist grid
  !! This is collective over the local communicator: all the processes must call it in the same order.
  subroutine COMM_regist( &
       KA, IA, JA, IHALO, JHALO, &
       gid )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer, intent(in)  :: KA, IA, JA, IHALO, JHALO
    integer, intent(out) :: gid

    integer :: IMAX, JMAX
    integer :: nreq_NS, nreq_WE, nreq_4C

#ifdef NO_MPI08
    integer        :: win_info
#else
    type(MPI_Info) :: win_info
#endif

    integer(kind=MPI_ADDRESS_KIND) :: size
    integer(int64) :: datasize_k !< size of one column [byte]
    integer(int64) :: bytes_vids !< size of the packing buffers of the vids [byte]

    integer :: ierr
    integer :: n

    if ( .not. initialized ) then
       LOG_ERROR("COMM_regist",*) 'COMM_setup must be called before calling COMM_regist'
       call PRC_abort
    end if

    COMM_gid = COMM_gid + 1
    if ( COMM_gid > COMM_gid_max ) then
       LOG_ERROR("COMM_regist",*) 'number of registed grid size exceeds the limit'
       call PRC_abort
    end if
    gid = COMM_gid

    if ( IA < IHALO * 3 ) then
       LOG_ERROR("COMM_regist",*) 'IA must be >= IHALO * 3'
       call PRC_abort
    end if
    if ( JA < JHALO * 3 ) then
       LOG_ERROR("COMM_regist",*) 'JA must be >= JHALO * 3'
       call PRC_abort
    end if
    if ( .not. COMM_USE_MPI_ONESIDED .and. JHALO > 10 ) then ! the direction offsets of the message tags overlap otherwise
       LOG_ERROR("COMM_regist",*) 'JHALO must be <= 10'
       call PRC_abort
    end if

    IMAX = IA - IHALO * 2
    JMAX = JA - JHALO * 2

    ginfo(gid)%KA    = KA
    ginfo(gid)%IA    = IA
    ginfo(gid)%IS    = IHALO + 1
    ginfo(gid)%IE    = IA - IHALO
    ginfo(gid)%IHALO = IHALO
    ginfo(gid)%JA    = JA
    ginfo(gid)%JS    = JHALO + 1
    ginfo(gid)%JE    = JA - JHALO
    ginfo(gid)%JHALO = JHALO

    nreq_NS  = 2 * JHALO !--- send x JHALO, recv x JHALO
    nreq_WE  = 2         !--- send x 1    , recv x 1
    nreq_4C  = 2 * JHALO !--- send x JHALO, recv x JHALO

    if ( COMM_USE_MPI_PC ) then
       ginfo(gid)%nreq_MAX = 2 * nreq_NS + 2 * nreq_WE + 4 * nreq_4C + 1
    else
       ginfo(gid)%nreq_MAX = 2 * nreq_NS + 2 * nreq_WE + 4 * nreq_4C
    end if

    ginfo(gid)%size2D_NS4 = IA   * JHALO
    ginfo(gid)%size2D_NS8 = IMAX
    ginfo(gid)%size2D_WE  = JMAX * IHALO
    ginfo(gid)%size2D_4C  =        IHALO

    allocate( ginfo(gid)%sendpack_P2WE(ginfo(gid)%size2D_WE * KA, 2, COMM_vsize_max) )
    !$acc enter data create(ginfo(gid)%sendpack_P2WE)

    allocate( ginfo(gid)%packbuf_owner(COMM_vsize_max) )
    allocate( ginfo(gid)%packbuf_rank (COMM_vsize_max) )
    allocate( ginfo(gid)%packbuf_addr (COMM_vsize_max) )
    ginfo(gid)%packbuf_owner(:) = 0
    ginfo(gid)%packbuf_rank (:) = 0
    ginfo(gid)%packbuf_addr (:) = 0

    ! the limit of the sends in progress (COMM_nsend_posted_max): the nominal sends of each kind of
    ! exchange, those of a process with all the neighbors, the same in all the processes
    allocate( ginfo(gid)%pb_seq  (COMM_vsize_max) )
    allocate( ginfo(gid)%pb_nsend(COMM_vsize_max) )
    ginfo(gid)%pb_seq  (:) = 0
    ginfo(gid)%pb_nsend(:) = 0
    if ( PRC_TwoD ) then
       ginfo(gid)%ns8_cur = 2 * JHALO ! N/S rows only
       ginfo(gid)%ns4     = 2
    else
       ginfo(gid)%ns8_cur = 6 * JHALO + 2 ! N/S rows, W/E, and the rows of the four corners
       ginfo(gid)%ns4     = 4
    end if
    if ( IHALO > 0 ) then
       ginfo(gid)%ns8_L2 = 8 ! N, S, W, E and the four corners
    else
       ginfo(gid)%ns8_L2 = 2 ! N and S
    end if
    if ( PRC_TwoD .or. IHALO == 0 ) then
       ginfo(gid)%nsEN = 1 ! the row to S
    else
       ginfo(gid)%nsEN = 2 ! the row to S and the column to W
    end if

    ! the groups of unbound IDs (COMM_vars8_unbound_init) exist in all the communication modes: the
    ! tables are allocated here and freed in COMM_finalize outside the conditions of the modes; the
    ! communicator of their batch is made and freed on the condition of the batch (COMM_ugrp_batch),
    ! which only COMM_setup changes
    if ( allocated( ginfo(gid)%ugrp ) .or. allocated( ginfo(gid)%uid_grp ) .or. allocated( ginfo(gid)%uid_slot ) ) then
       LOG_ERROR("COMM_regist",*) 'the table of the groups of unbound IDs is not freed: grid', gid
       call PRC_abort
    end if
    call COMM_grow_grp( ginfo(gid)%ugrp, gid )
    ginfo(gid)%ugrp_num = 0
    call COMM_grow_uid( gid, 1 )
    ginfo(gid)%uid_num = 0
    if ( COMM_ugrp_batch() ) then
       if ( ginfo(gid)%comm_ugrp_dup ) then
          LOG_ERROR("COMM_regist",*) 'the communicator of the groups of unbound IDs is not freed: grid', gid
          call PRC_abort
       end if
       call MPI_Comm_dup( COMM_world_t, ginfo(gid)%comm_ugrp, ierr )
       ginfo(gid)%comm_ugrp_dup = .true.
    end if

    if ( COMM_USE_MPI_ONESIDED ) then

       allocate( ginfo(gid)%recvbuf_WE(COMM_vsize_max) )
       allocate( ginfo(gid)%recvbuf_NS(COMM_vsize_max) )
       allocate( ginfo(gid)%put_corner(COMM_vsize_max) )
       ginfo(gid)%put_corner(:) = .false.

       allocate( ginfo(gid)%win_packWE(COMM_vsize_max) )
       allocate( ginfo(gid)%win_packNS(COMM_vsize_max) )

       call MPI_Info_create(win_info, ierr)
       call MPI_Info_set(win_info, "no_locks", "true", ierr)
       call MPI_Info_set(win_info, "same_size", "true", ierr)
       call MPI_Info_set(win_info, "same_disp_unit", "true", ierr)

       do n = 1, COMM_vsize_max
          size = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * KA * 2 * COMM_datasize
#ifdef _OPENACC
          block
            real(RP), pointer, contiguous :: pack(:)
            call MPI_Alloc_mem(size, MPI_INFO_NULL, ginfo(gid)%recvbuf_WE(n), ierr)
            call C_F_pointer(ginfo(gid)%recvbuf_WE(n), pack, (/ ginfo(gid)%size2D_WE*KA*2 /))
            !$acc enter data create(pack)
            !$acc host_data use_device(pack)
            call MPI_Win_create(pack, size, COMM_datasize, &
                                win_info, COMM_world_t, &
                                ginfo(gid)%win_packWE(n), ierr)
            !$acc end host_data
          end block
#else
          call MPI_Win_allocate(size, COMM_datasize, &
                                win_info, COMM_world_t, &
                                ginfo(gid)%recvbuf_WE(n), ginfo(gid)%win_packWE(n), ierr)
#endif
          size = int( ginfo(gid)%size2D_NS4, kind=MPI_ADDRESS_KIND ) * KA * 2 * COMM_datasize
#ifdef _OPENACC
          block
            real(RP), pointer, contiguous :: pack(:)
            call MPI_Alloc_mem(size, MPI_INFO_NULL, ginfo(gid)%recvbuf_NS(n), ierr)
            call C_F_pointer(ginfo(gid)%recvbuf_NS(n), pack, (/ ginfo(gid)%size2D_NS4*KA*2 /))
            !$acc enter data create(pack)
            !$acc host_data use_device(pack)
            call MPI_Win_create(pack, size, COMM_datasize, &
                                win_info, COMM_world_t, &
                                ginfo(gid)%win_packNS(n), ierr)
            !$acc end host_data
          end block
#else
          call MPI_Win_allocate(size, COMM_datasize, &
                                win_info, COMM_world_t, &
                                ginfo(gid)%recvbuf_NS(n), ginfo(gid)%win_packNS(n), ierr)
#endif
       end do

       call MPI_Info_free(win_info, ierr)

       do n = 1, COMM_vsize_max
          call MPI_Win_post( group_packWE, MPI_MODE_NOSTORE, ginfo(gid)%win_packWE(n), ierr )
          call MPI_Win_post( group_packNS, MPI_MODE_NOSTORE, ginfo(gid)%win_packNS(n), ierr )
       end do

       ginfo(gid)%vars_num = 0

    else

       allocate( ginfo(gid)%recvpack_WE2P(ginfo(gid)%size2D_WE * KA, 2, COMM_vsize_max) )
       !$acc enter data create(ginfo(gid)%recvpack_WE2P)

       allocate( ginfo(gid)%req_cnt (                     COMM_vsize_max) )
       allocate( ginfo(gid)%send_cnt(                     COMM_vsize_max) )
       allocate( ginfo(gid)%req_list(ginfo(gid)%nreq_MAX, COMM_vsize_max) )
       allocate( ginfo(gid)%req_L2  (                     COMM_vsize_max) )
       ginfo(gid)%req_cnt (:)   = -1
       ginfo(gid)%send_cnt(:)   = 0
       ginfo(gid)%req_L2  (:)   = .false.
       ginfo(gid)%req_list(:,:) = MPI_REQUEST_NULL

       ! each grid has its own communicators, which separate the message tags between the
       ! grids and between persistent and non-persistent communication
       call MPI_Comm_dup( COMM_world_t, ginfo(gid)%comm, ierr )

       if ( COMM_USE_MPI_PC ) then
          call MPI_Comm_dup( COMM_world_t, ginfo(gid)%comm_pc, ierr )

          ginfo(gid)%vars_num = 0
          call COMM_grow_pc( gid ) ! allocate the arrays for the persistent variables

          ! the groups: the table is allocated at the first declaration and freed in COMM_finalize;
          ! the communicator of the groups in batch is made and freed on the same condition, which
          ! only COMM_setup changes
          if ( allocated( ginfo(gid)%grp ) ) then
             LOG_ERROR("COMM_regist",*) 'the table of the groups is not freed: grid', gid
             call PRC_abort
          end if
          ginfo(gid)%grp_num = 0
          if ( COMM_USE_BATCH ) then
             if ( ginfo(gid)%comm_grp_dup ) then
                LOG_ERROR("COMM_regist",*) 'the communicator of the groups is not freed: grid', gid
                call PRC_abort
             end if
             call MPI_Comm_dup( COMM_world_t, ginfo(gid)%comm_grp, ierr )
             ginfo(gid)%comm_grp_dup = .true.
          end if
       end if

    end if

    ! the layout 2 of the 8-direction exchange, persistent and non-persistent. In 2-D (PRC_TwoD)
    ! the exchange in x is skipped, which the whole rows in y would not keep (IHALO > 0): the
    ! current layout is used.
    ! The buffers are allocated (with size 0 where they are not used) and freed in COMM_finalize
    ! on the same condition (COMM_L2_buffers), which only COMM_setup changes
    ginfo(gid)%pc_layout2 = COMM_USE_MPI_PC .and. COMM_USE_PC_LAYOUT2 .and. .not. ( PRC_TwoD .and. IHALO > 0 )
    ginfo(gid)%np_layout2 = COMM_USE_NONPC_LAYOUT2 .and. ( .not. COMM_USE_MPI_ONESIDED ) &
                            .and. .not. ( PRC_TwoD .and. IHALO > 0 )
    ginfo(gid)%size_L2 = 0
    if ( COMM_L2_buffers() ) then
       if ( associated( ginfo(gid)%sendpack_L2 ) .or. associated( ginfo(gid)%recvpack_L2 ) ) then
          LOG_ERROR("COMM_regist",*) 'the packing buffers of the layout 2 are not freed: grid', gid
          call PRC_abort
       end if
       ! W and E (JA rows at most), and the four corners
       if ( ginfo(gid)%pc_layout2 .or. ginfo(gid)%np_layout2 ) ginfo(gid)%size_L2 = KA * IHALO * ( 2 * JA + 4 * JHALO )
       allocate( ginfo(gid)%sendpack_L2(ginfo(gid)%size_L2, COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_L2(ginfo(gid)%size_L2, COMM_vsize_max) )
       !$acc enter data create(ginfo(gid)%sendpack_L2, ginfo(gid)%recvpack_L2)

    end if


    datasize_k = int( COMM_datasize, kind=int64 ) * KA

    ! the packing buffers of the vids allocated above (issue #3632): W/E send (and receive with
    ! two-sided communication, or the windows of W/E and N/S with one-sided communication), and the
    ! layout 2 (send and receive), for each of COMM_vsize_max vids. The buffers of the groups in
    ! batch are written at their declarations (COMM_vars_group_init, COMM_vars8_unbound_init)
    if ( COMM_USE_MPI_ONESIDED ) then
       bytes_vids = datasize_k * 2 * ( 2 * ginfo(gid)%size2D_WE + ginfo(gid)%size2D_NS4 )
    else
       bytes_vids = datasize_k * 4 * ginfo(gid)%size2D_WE
    end if
    bytes_vids = ( bytes_vids + int( COMM_datasize, kind=int64 ) * 2 * ginfo(gid)%size_L2 ) * COMM_vsize_max

    LOG_NEWLINE
    LOG_INFO("COMM_regist",*) 'Register grid: id=', gid
    LOG_INFO_CONT(*)          'Data size of var (3D,including halo) [byte] : ', datasize_k*IA*JA
    LOG_INFO_CONT(*)          'Data size of halo                    [byte] : ', datasize_k*(2*IA*JHALO+2*JMAX*IHALO)
    LOG_INFO_CONT(*)          'Ratio of halo against the whole 3D grid     : ', real(2*IA*JHALO+2*JMAX*IHALO) / real(IA*JA)
    LOG_INFO_CONT(*)          'Layout 2 of the persistent 8-dir. exchange? : ', ginfo(gid)%pc_layout2
    LOG_INFO_CONT(*)          'Layout 2 of the non-pers. 8-dir. exchange?  : ', ginfo(gid)%np_layout2
    LOG_INFO_CONT(*)          'Packing buffers of the vids          [byte] : ', bytes_vids, &
                              ' (COMM_vsize_max = ', COMM_vsize_max, ')'

    return
  end subroutine COMM_regist

  !-----------------------------------------------------------------------------
  !> Finalize
  subroutine COMM_finalize
    use scale_prc, only: &
       PRC_abort
    implicit none

    integer :: gid
    integer :: i, ierr
    !---------------------------------------------------------------------------

    ! a round of a group of unbound IDs in progress (some members are posted, and not all are
    ! waited): its messages may be active, or its members hold packing buffers (found also by the
    ! check below; this one names the group)
    do gid = 1, COMM_gid
       do i = 1, ginfo(gid)%ugrp_num
          if ( ginfo(gid)%ugrp(i)%nposted > 0 ) then
             LOG_ERROR("COMM_finalize",*) 'a round of the group of unbound IDs is in progress at COMM_finalize: ', &
                                          trim(ginfo(gid)%ugrp(i)%name)
             LOG_ERROR_CONT(*) 'grid, members posted, members waited: ', gid, ginfo(gid)%ugrp(i)%nposted, &
                               ginfo(gid)%ugrp(i)%nwaited
             call PRC_abort
          end if
       end do
    end do

    ! an exchange posted but never waited: its requests or windows are still active
    do gid = 1, COMM_gid
       if ( any( ginfo(gid)%packbuf_owner(:) /= 0 ) ) then
          LOG_ERROR("COMM_finalize",*) 'an exchange was posted but never waited (COMM_wait) on grid', gid
          do i = 1, COMM_vsize_max
             if ( ginfo(gid)%packbuf_owner(i) /= 0 ) then
                LOG_ERROR_CONT(*) 'vid of the packing buffer, ID posted: ', i, ginfo(gid)%packbuf_owner(i)
             end if
          end do
          call PRC_abort
       end if
    end do

    do gid = 1, COMM_gid

       ! the groups of unbound IDs, in all the communication modes (the condition in COMM_regist)
       do i = 1, ginfo(gid)%ugrp_num
          call COMM_group_free( ginfo(gid)%ugrp(i) )
       end do
       if ( ginfo(gid)%ugrp_num > 0 ) then
          LOG_INFO("COMM_finalize",*) 'Release the groups of unbound IDs (grid ID, number): ', gid, ginfo(gid)%ugrp_num
       end if
       deallocate( ginfo(gid)%ugrp )
       deallocate( ginfo(gid)%uid_grp )
       deallocate( ginfo(gid)%uid_slot )
       ginfo(gid)%ugrp_num = 0
       ginfo(gid)%uid_num  = 0
       if ( COMM_ugrp_batch() ) then ! the condition in COMM_regist
          call MPI_Comm_free( ginfo(gid)%comm_ugrp, ierr )
          ginfo(gid)%comm_ugrp_dup = .false.
       end if

       if ( COMM_USE_MPI_ONESIDED ) then

          do i = 1, COMM_vsize_max
             call MPI_Win_start( group_packWE, 0, ginfo(gid)%win_packWE(i), ierr )
             call MPI_Win_start( group_packNS, 0, ginfo(gid)%win_packNS(i), ierr )
         end do

          do i = 1, COMM_vsize_max
             call MPI_Win_complete( ginfo(gid)%win_packWE(i), ierr )
             call MPI_Win_complete( ginfo(gid)%win_packNS(i), ierr )
          end do

          do i = 1, COMM_vsize_max
             call MPI_Win_wait( ginfo(gid)%win_packWE(i), ierr )
             call MPI_Win_wait( ginfo(gid)%win_packNS(i), ierr )
          end do

          do i = 1, COMM_vsize_max
             call MPI_Win_free(ginfo(gid)%win_packWE(i), ierr)
             call MPI_Win_free(ginfo(gid)%win_packNS(i), ierr)
#ifdef _OPENACC
             block
               real(RP), pointer, contiguous :: pack(:)
               integer :: KA
               KA = ginfo(gid)%KA
               call C_F_pointer( ginfo(gid)%recvbuf_WE(i), pack, (/ginfo(gid)%size2D_WE*KA*2/) )
               !$acc exit data delete(pack)
               call MPI_Free_mem(pack, ierr)
               call C_F_pointer( ginfo(gid)%recvbuf_NS(i), pack, (/ginfo(gid)%size2D_NS4*KA*2/) )
               !$acc exit data delete(pack)
               call MPI_Free_mem(pack, ierr)
             end block
#endif
          end do

          ginfo(gid)%vars_num = 0

          deallocate( ginfo(gid)%win_packWE )
          deallocate( ginfo(gid)%win_packNS )

          deallocate( ginfo(gid)%recvbuf_WE )
          deallocate( ginfo(gid)%recvbuf_NS )
          deallocate( ginfo(gid)%put_corner )

       else

          if ( COMM_USE_MPI_PC ) then

             call COMM_pc_free( "COMM_finalize", gid ) ! persistent variables not released by COMM_vars_finalize
             deallocate( ginfo(gid)%preq_cnt )
             deallocate( ginfo(gid)%psend_cnt )
             deallocate( ginfo(gid)%preq_list )
             deallocate( ginfo(gid)%packid )
             deallocate( ginfo(gid)%pc_addr )
             deallocate( ginfo(gid)%pc_ndir )
             deallocate( ginfo(gid)%pc_group )
             deallocate( ginfo(gid)%pc_slot )
             ! the buffers and the requests of the groups are freed in COMM_pc_free
             if ( allocated( ginfo(gid)%grp ) ) then
                do i = 1, size( ginfo(gid)%grp )
                   if ( associated( ginfo(gid)%grp(i)%sendbuf ) .or. associated( ginfo(gid)%grp(i)%recvbuf ) ) then
                      LOG_ERROR("COMM_finalize",*) 'the buffers of a group are not freed: grid, group', gid, i
                      call PRC_abort
                   end if
                end do
                deallocate( ginfo(gid)%grp )
             end if
             ginfo(gid)%grp_num = 0

             call MPI_Comm_free( ginfo(gid)%comm_pc, ierr )

             if ( COMM_USE_BATCH ) then ! the condition in COMM_regist
                call MPI_Comm_free( ginfo(gid)%comm_grp, ierr )
                ginfo(gid)%comm_grp_dup = .false.
             end if

             ginfo(gid)%pc_layout2 = .false.

          end if

          call MPI_Comm_free( ginfo(gid)%comm, ierr )

          deallocate( ginfo(gid)%req_cnt )
          deallocate( ginfo(gid)%send_cnt )
          deallocate( ginfo(gid)%req_list )
          deallocate( ginfo(gid)%req_L2 )

          !$acc exit data delete(ginfo(gid)%recvpack_WE2P)
          deallocate( ginfo(gid)%recvpack_WE2P )

       end if

       if ( COMM_L2_buffers() ) then ! the condition of the allocation in COMM_regist
          !$acc exit data delete(ginfo(gid)%sendpack_L2, ginfo(gid)%recvpack_L2)
          deallocate( ginfo(gid)%sendpack_L2 )
          deallocate( ginfo(gid)%recvpack_L2 )
          nullify( ginfo(gid)%sendpack_L2, ginfo(gid)%recvpack_L2 )
       end if
       ginfo(gid)%np_layout2 = .false.
       ginfo(gid)%size_L2    = 0

       !$acc exit data delete(ginfo(gid)%sendpack_P2WE)
       deallocate( ginfo(gid)%sendpack_P2WE )
       deallocate( ginfo(gid)%packbuf_owner )
       deallocate( ginfo(gid)%packbuf_rank  )
       deallocate( ginfo(gid)%packbuf_addr  )
       deallocate( ginfo(gid)%pb_seq   )
       deallocate( ginfo(gid)%pb_nsend )

    end do

    ! the limit of the sends in progress (no exchange is in progress here: checked above)
    if ( COMM_nsend_posted_max > 0 .and. .not. COMM_USE_MPI_ONESIDED ) then
       LOG_INFO("COMM_finalize",*) 'Sends in progress (COMM_nsend_posted_max = ', COMM_nsend_posted_max, &
                                   '): peak = ', COMM_nsend_posted_peak, ', exchanges completed by the limit = ', COMM_ndrain
    end if
    COMM_nsend_posted      = 0
    COMM_nsend_posted_peak = 0
    COMM_post_seq          = 0
    COMM_ndrain            = 0
    COMM_postq_head        = 1
    COMM_postq_n           = 0
    if ( allocated( COMM_postq ) ) deallocate( COMM_postq )

    if ( COMM_USE_MPI_ONESIDED ) then
       if ( group_packWE_created ) then
          call MPI_Group_free(group_packWE, ierr)
          group_packWE_created = .false.
       end if
       if ( group_packNS_created ) then
          call MPI_Group_free(group_packNS, ierr)
          group_packNS_created = .false.
       end if
    end if


    COMM_gid = 0
    COMM_grp_posting = 0

    ! the IDs of COMM_vars8_unbound_init of this setup become stale
    COMM_ugen = mod( COMM_ugen + 1, COMM_UID_NGEN )

    initialized = .false.

    return
  end subroutine COMM_finalize

  !-----------------------------------------------------------------------------
  !> Register a variable for the persistent 4-direction exchange (COMM_vars)
  !! The vid given here selects the packing buffer of the variable, which is shared with the
  !! other persistent variables registered with that vid and the non-persistent exchanges of
  !! that vid: no other exchange with the same vid may be in progress on the grid at the same time.
  !! This is checked in all builds: the buffer is taken by the ID given when an exchange is posted
  !! (COMM_vars, COMM_vars8) and released only by COMM_wait with the same ID, so a post that is not
  !! followed by COMM_wait aborts at the next post with that vid, and a wait with another ID or
  !! without a post aborts. 2D and 3D exchanges share the buffer of a vid.
  !! On return, vid is the ID of the persistent variable (> COMM_vsize_max), or unchanged if the
  !! variable is not registered (persistent communication is not used, or, in OpenACC builds,
  !! the array is not on the device).
  !! The persistent requests are bound to var: it must stay allocated (and, in OpenACC builds,
  !! present on the device) until COMM_vars_finalize or COMM_finalize releases the persistent
  !! variables of the grid. The code that owns the grid calls COMM_vars_finalize before the
  !! components that registered variables free their arrays.
  !! It must also stay at the same address: an allocatable array without the TARGET attribute may
  !! be given new storage by an assignment to the whole array (an exchange then aborts).
  !! The size of var must be that of the grid (KA,IA,JA); this is checked here, and again in
  !! each exchange and wait, in all builds.
  subroutine COMM_vars_init( &
       varname, &
       var,     &
       vid,     &
       gid      )
    implicit none

    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID

    integer,          intent(in), optional :: gid
    !---------------------------------------------------------------------------

    call COMM_pc_regist( "COMM_vars_init", varname, var, vid, gid, 4 )

    return
  end subroutine COMM_vars_init

  !-----------------------------------------------------------------------------
  !> Register a variable for the persistent 8-direction exchange (COMM_vars8); see COMM_vars_init
  subroutine COMM_vars8_init( &
       varname, &
       var,     &
       vid,     &
       gid      )
    implicit none

    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID

    integer,          intent(in), optional :: gid
    !---------------------------------------------------------------------------

    call COMM_pc_regist( "COMM_vars8_init", varname, var, vid, gid, 8 )

    return
  end subroutine COMM_vars8_init

  !-----------------------------------------------------------------------------
  !> Register a 3-D variable for the persistent EN exchange (COMM_vars_EN, issue #4244): only the
  !! first halo column on the east (i = IE+1, j = JS:JE) and the first halo row on the north
  !! (i = IS:IE, j = JE+1), all k, are received, from the neighbors in E and in N (also through the
  !! periodic boundaries); the other halo points are not changed. It is for a variable whose
  !! halo is read only there, e.g., by a difference between i and i+1 (j and j+1) at i = IE (j = JE).
  !! In 2-D (PRC_TwoD) or with IHALO = 0, only the row on the north is received.
  !! Without persistent communication, or in OpenACC builds with an array not on the device, vid
  !! stays the vid of a packing buffer, and COMM_vars_EN makes the non-persistent 8-direction
  !! exchange instead (all the halo points). Wait with COMM_wait and FILL_BND = .false.: the halos
  !! outside the non-periodic lateral boundaries are then kept as they are.
  subroutine COMM_vars_EN_init( &
       varname, &
       var,     &
       vid,     &
       gid      )
    implicit none

    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID

    integer,          intent(in), optional :: gid
    !---------------------------------------------------------------------------

    call COMM_pc_regist( "COMM_vars_EN_init", varname, var, vid, gid, 2 )

    return
  end subroutine COMM_vars_EN_init


  !-----------------------------------------------------------------------------
  !> Declare a group of nmem IDs for the 8-direction exchange (COMM_vars8, COMM_wait) of 3-D arrays
  !! that are not bound to arrays (issue #3632), and return the IDs in vids (by slot: the position
  !! in the group). Any 3-D array of the grid (KA,IA,JA) may be given with an ID, a different one in
  !! each exchange (the same one to COMM_vars8 and to its COMM_wait); COMM_vars (4 directions) and
  !! 2-D arrays are not allowed (they abort). The size of the array is checked in each exchange and
  !! wait. The members follow the rule of the consecutive posts of COMM_vars_group_init: all the
  !! members are posted in a round before any of them is waited, and a member waited may not be
  !! posted again before all the members are waited (it aborts). The completion of the oldest
  !! exchanges at a post (COMM_nsend_posted_max) is allowed between the posts: it is made at the
  !! same posts in all the processes, and only for exchanges already started in all of them, never
  !! for the messages of a group in batch that is not started yet; with it, the members must be
  !! posted in the same order in all the processes.
  !! This is collective over the local communicator when it makes a group: all the processes must
  !! call it in the same order, with the same name, nmem, gid and batch (it aborts otherwise).
  !! It is idempotent: if the grid has a group with the name, it returns its IDs without
  !! communication (it aborts if nmem or batch differs). So the first call must be at the same point
  !! in all the processes (a call where it makes the group in some processes and not in the others
  !! hangs in MPI_Allreduce instead of aborting): a routine without a setup that declares its group
  !! at each call must be called first at such a point.
  !! The state of the group (see COMM_get_pc_info):
  !!   batch (COMM_PC_GROUP_BATCH): batch = .true. (the default), persistent communication with
  !!     COMM_USE_BATCH and COMM_USE_NONPC_BATCH, two or more members, and not in 2-D (PRC_TwoD).
  !!     The members are packed into the buffer of the group, and one message is sent in each
  !!     direction for all the members when the last member is posted, on a communicator of the
  !!     groups of unbound IDs of the grid. No packing buffer of a vid is used.
  !!   checked (COMM_PC_GROUP_CHECK) otherwise, also without persistent communication and with
  !!     one-sided communication: the rule is checked, and each member is exchanged alone with a
  !!     packing buffer chosen at its post: with two-sided communication, the first one not in use
  !!     from COMM_vsize_max down (it aborts if all are in use, with the value of COMM_vsize_max
  !!     needed), so that it may differ among the processes, and the tags of the messages are
  !!     those of COMM_vsize_max + the number u of the ID on the grid (on the communicator of the
  !!     non-persistent exchanges, where the vids have the tags up to that of COMM_vsize_max); with
  !!     one-sided communication, the windows of the buffer must be the same in all the processes:
  !!     the buffer COMM_vsize_max - slot + 1 (it aborts if it is in use, as a vid given twice), so
  !!     that two groups exchanged alone must not be in progress at the same time there.
  !!     A group with more members than COMM_vsize_max aborts at the declaration. The vids posted
  !!     while members are in progress must be below their buffers: COMM_vsize_max must be at
  !!     least nmem + the highest such vid (the post of the vid aborts otherwise, with that value).
  !! The tags are checked against MPI_TAG_UB at the declaration.
  !! The group and its IDs live from the declaration to COMM_finalize: COMM_vars_finalize does not
  !! change them, and may be called while an exchange of the group is in progress (posted and not
  !! waited), in both states. COMM_finalize aborts if a round of the group is in progress. After
  !! COMM_finalize (and COMM_setup again, e.g., in the bulk jobs) an ID of an earlier setup aborts,
  !! unless it is exactly a multiple of 128 setups earlier; an ID of another grid aborts.
  !! The IDs are 2**30 or above: they are neither vids (1 to COMM_vsize_max) nor IDs of persistent
  !! variables, whose numbers they do not change.
  subroutine COMM_vars8_unbound_init( &
       name,  &
       nmem,  &
       vids,  &
       gid,   &
       batch  )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    character(len=*), intent(in)  :: name       !< name of the group, unique on the grid
    integer,          intent(in)  :: nmem       !< number of the members (1 or more)
    integer,          intent(out) :: vids(nmem) !< IDs of the members, for COMM_vars8 and COMM_wait

    integer,          intent(in), optional :: gid
    logical,          intent(in), optional :: batch !< the group may be in batch (default: .true.)

    integer :: gid_
    logical :: batch_
    integer :: ig, m, u0, state, n
    integer, allocatable :: key(:), key_min(:), key_max(:)
    integer(int64) :: bytes
    integer :: ierr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars8_unbound_init",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if
    batch_ = .true.
    if ( present(batch) ) batch_ = batch

    if ( nmem < 1 ) then
       LOG_ERROR("COMM_vars8_unbound_init",*) 'the number of the members must be 1 or more: ', trim(name), nmem
       call PRC_abort
    end if
    n = len_trim(name)
    if ( n == 0 .or. n > H_MID ) then
       LOG_ERROR("COMM_vars8_unbound_init",*) 'the name of the group must have 1 to ', H_MID, ' characters: ', trim(name)
       call PRC_abort
    end if

    ! the group of the name on the grid: its IDs (no communication)
    do ig = 1, ginfo(gid_)%ugrp_num
       if ( ginfo(gid_)%ugrp(ig)%name == name ) then
          if ( nmem /= ginfo(gid_)%ugrp(ig)%nmem .or. ( batch_ .neqv. ginfo(gid_)%ugrp(ig)%batch_req ) ) then
             LOG_ERROR("COMM_vars8_unbound_init",*) 'the group of unbound IDs is declared again with another number of ', &
                                                    'the members or batch: ', trim(name)
             LOG_ERROR_CONT(*) 'grid, number of the members (declared, given), batch (declared, given): ', gid_, &
                               ginfo(gid_)%ugrp(ig)%nmem, nmem, ginfo(gid_)%ugrp(ig)%batch_req, batch_
             call PRC_abort
          end if
          vids(:) = ginfo(gid_)%ugrp(ig)%ids(:)
          return
       end if
    end do

    ! a new group: the definition must be the same in all the processes
    allocate( key(4+H_MID), key_min(4+H_MID), key_max(4+H_MID) )
    key(:) = 0
    key(1) = nmem
    key(2) = gid_
    if ( batch_ ) key(3) = 1
    key(4) = n
    do m = 1, n
       key(4+m) = ichar( name(m:m) )
    end do
    call MPI_Allreduce( key, key_min, 4+H_MID, MPI_INTEGER, MPI_MIN, COMM_world_t, ierr )
    call MPI_Allreduce( key, key_max, 4+H_MID, MPI_INTEGER, MPI_MAX, COMM_world_t, ierr )
    if ( any( key_min(:) /= key_max(:) ) ) then
       LOG_ERROR("COMM_vars8_unbound_init",*) 'the group of unbound IDs differs among the processes: ', trim(name)
       LOG_ERROR_CONT(*) 'number of the members (min, max): ', key_min(1), key_max(1)
       LOG_ERROR_CONT(*) 'grid ID (min, max): ', key_min(2), key_max(2)
       LOG_ERROR_CONT(*) 'batch (min, max): ', key_min(3), key_max(3)
       LOG_ERROR_CONT(*) 'the name differs: ', any( key_min(4:) /= key_max(4:) )
       call PRC_abort
    end if
    deallocate( key, key_min, key_max )

    ! from here the same in all the processes
    if ( batch_ .and. COMM_ugrp_batch() .and. nmem >= 2 .and. .not. PRC_TwoD ) then
       state = COMM_PC_GROUP_BATCH
    else
       state = COMM_PC_GROUP_CHECK
    end if

    ig = ginfo(gid_)%ugrp_num + 1
    u0 = ginfo(gid_)%uid_num
    if ( u0 + nmem > COMM_UID_USHIFT - 1 ) then
       LOG_ERROR("COMM_vars8_unbound_init",*) 'the number of the unbound IDs on the grid exceeds the limit: ', &
                                              trim(name), gid_, u0 + nmem, COMM_UID_USHIFT - 1
       call PRC_abort
    end if
    if ( state == COMM_PC_GROUP_BATCH ) then
       if ( ( ig + 1 ) * G_NDIR - 1 > COMM_tag_ub ) then
          LOG_ERROR("COMM_vars8_unbound_init",*) 'message tags of the groups of unbound IDs exceed MPI_TAG_UB: ', &
                                                 'number of the groups, MPI_TAG_UB = ', ig, COMM_tag_ub
          call PRC_abort
       end if
    else
       if ( nmem > COMM_vsize_max ) then
          LOG_ERROR("COMM_vars8_unbound_init",*) 'the group exchanged alone has more members than COMM_vsize_max: ', &
                                                 trim(name), nmem, COMM_vsize_max
          LOG_ERROR_CONT(*) '(the members may be in progress at the same time, each with a packing buffer: ', &
                            'set COMM_vsize_max of PARAM_COMM_CARTESC to ', nmem, ' or more)'
          call PRC_abort
       end if
       if ( .not. COMM_USE_MPI_ONESIDED ) then ! one-sided communication uses no tags
          if ( ( int( COMM_vsize_max, kind=int64 ) + u0 + nmem + 1 ) * COMM_tag_width - 1 > COMM_tag_ub ) then
             LOG_ERROR("COMM_vars8_unbound_init",*) 'message tags of the unbound IDs exceed MPI_TAG_UB: ', &
                                                    trim(name), u0 + nmem, COMM_tag_ub
             call PRC_abort
          end if
       end if
    end if

    if ( ig > size( ginfo(gid_)%ugrp ) ) call COMM_grow_grp( ginfo(gid_)%ugrp, gid_ )
    if ( u0 + nmem > size( ginfo(gid_)%uid_grp ) ) call COMM_grow_uid( gid_, u0 + nmem )
    ginfo(gid_)%ugrp_num = ig
    ginfo(gid_)%uid_num  = u0 + nmem

    ginfo(gid_)%ugrp(ig)%name      = name
    ginfo(gid_)%ugrp(ig)%state     = state
    ginfo(gid_)%ugrp(ig)%nmem      = nmem
    ginfo(gid_)%ugrp(ig)%nposted   = 0
    ginfo(gid_)%ugrp(ig)%nwaited   = 0
    ginfo(gid_)%ugrp(ig)%arrived   = .false.
    ginfo(gid_)%ugrp(ig)%nreq      = 0
    ginfo(gid_)%ugrp(ig)%nsend     = 0
    ginfo(gid_)%ugrp(ig)%nbuf      = 0
    ginfo(gid_)%ugrp(ig)%batch_req = batch_
    ginfo(gid_)%ugrp(ig)%host_warned = .false.
    ginfo(gid_)%ugrp(ig)%req(:)    = MPI_REQUEST_NULL
    allocate( ginfo(gid_)%ugrp(ig)%seq  (nmem) )
    allocate( ginfo(gid_)%ugrp(ig)%ids  (nmem) )
    allocate( ginfo(gid_)%ugrp(ig)%mstat(nmem) )
    allocate( ginfo(gid_)%ugrp(ig)%addr (nmem) )
    allocate( ginfo(gid_)%ugrp(ig)%pbuf (nmem) )
    ginfo(gid_)%ugrp(ig)%mstat(:) = 0
    ginfo(gid_)%ugrp(ig)%addr (:) = 0
    ginfo(gid_)%ugrp(ig)%pbuf (:) = 0
    do m = 1, nmem
       ginfo(gid_)%ugrp(ig)%seq(m) = u0 + m
       ginfo(gid_)%ugrp(ig)%ids(m) = COMM_uid( gid_, u0 + m )
       ginfo(gid_)%uid_grp (u0+m) = ig
       ginfo(gid_)%uid_slot(u0+m) = m
    end do

    if ( state == COMM_PC_GROUP_BATCH ) then
       call COMM_group_init_batch( gid_, ginfo(gid_)%ugrp(ig), ig, .true. )
       bytes = int( ginfo(gid_)%ugrp(ig)%nbuf, kind=int64 ) * 2 * COMM_datasize
       LOG_INFO("COMM_vars8_unbound_init",*) 'Group ', trim(name), ' of unbound IDs (grid ID = ', gid_, '): batch, members = ', &
                                             nmem, ', requests = ', ginfo(gid_)%ugrp(ig)%nreq, ', buffers [byte] = ', bytes
    else
       LOG_INFO("COMM_vars8_unbound_init",*) 'Group ', trim(name), ' of unbound IDs (grid ID = ', gid_, '): checked, members = ', &
                                             nmem
    end if
    LOG_INFO_CONT(*) 'IDs of the members: ', ginfo(gid_)%ugrp(ig)%ids(:)

    vids(:) = ginfo(gid_)%ugrp(ig)%ids(:)

    return
  end subroutine COMM_vars8_unbound_init

  !-----------------------------------------------------------------------------
  !> Release the persistent variables (COMM_vars_init, COMM_vars8_init) of a grid, or of all the
  !! grids if gid is omitted: their persistent requests are freed, so the registered arrays may be
  !! freed afterwards. The IDs returned by COMM_vars_init and COMM_vars8_init become invalid, and
  !! the next registration on the grid starts again from the first ID. No persistent exchange may
  !! be in progress on the grid. All the processes must call it at the same point.
  !! It does nothing for a grid without persistent variables (e.g., at the second call), and
  !! nothing at all before COMM_setup or after COMM_finalize.
  !! The groups of unbound IDs (COMM_vars8_unbound_init) and their IDs are not changed: their
  !! exchanges may be in progress (posted and not waited).
  subroutine COMM_vars_finalize( gid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    integer, intent(in), optional :: gid

    integer :: g
    !---------------------------------------------------------------------------

    if ( COMM_gid == 0 ) return

    if ( present(gid) ) then
       if ( gid < 1 .or. gid > COMM_gid ) then
          LOG_ERROR("COMM_vars_finalize",*) 'gid is invalid', gid, COMM_gid
          call PRC_abort
       end if
       call COMM_pc_free( "COMM_vars_finalize", gid )
    else
       do g = 1, COMM_gid
          call COMM_pc_free( "COMM_vars_finalize", g )
       end do
    end if

    return
  end subroutine COMM_vars_finalize

  !-----------------------------------------------------------------------------
  subroutine COMM_vars_3D(var, vid, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication

    integer,  intent(in)    :: vid        !< request ID

    integer,  intent(in), optional :: gid

    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars_3D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_3D( "COMM_vars_3D", vid, gid_, size(var,1), size(var,2), size(var,3) )

    COMM_CHECK_CONTIGUOUS("COMM_vars_3D",var)
    addr = COMM_address( var )
    call COMM_check_vid( "COMM_vars_3D", vid, gid_, .true., 4, addr, pid )
    call COMM_packbuf_acquire( "COMM_vars_3D", gid_, pid, vid, 3, addr )

    if ( COMM_id_kind( vid ) == ID_PERS ) then
       call PROF_rapstart('COMM_vars_pers', 2)
       call vars_3D_mpi_pc(var, gid_, vid-COMM_vsize_max, pid)
       call PROF_rapend  ('COMM_vars_pers', 2)
    else
       call PROF_rapstart('COMM_vars', 2)
       call COMM_acc_wait
       if ( COMM_USE_MPI_ONESIDED ) then
          call vars_3D_mpi_onesided(var, gid_, vid)
       else
          ginfo(gid_)%req_L2(vid) = .false.
          call vars_3D_mpi(var, gid_, vid)
       end if
       call PROF_rapend  ('COMM_vars', 2)
    end if

    return
  end subroutine COMM_vars_3D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars8_3D(var, vid, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:,:)

    integer,  intent(in)    :: vid

    integer,  intent(in), optional :: gid

    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars8_3D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_3D( "COMM_vars8_3D", vid, gid_, size(var,1), size(var,2), size(var,3) )

    COMM_CHECK_CONTIGUOUS("COMM_vars8_3D",var)
    addr = COMM_address( var )

    ! an ID of COMM_vars8_unbound_init: the member of its group
    if ( COMM_id_kind( vid ) == ID_UNBOUND ) then
       call COMM_ub_post( var, vid, gid_, addr )
       return
    end if

    call COMM_check_vid( "COMM_vars8_3D", vid, gid_, .true., 8, addr, pid )
    call COMM_packbuf_acquire( "COMM_vars8_3D", gid_, pid, vid, 3, addr )

    if ( COMM_id_kind( vid ) == ID_PERS ) then
       call PROF_rapstart('COMM_vars_pers', 2)
       call vars_3D_mpi_pc(var, gid_, vid-COMM_vsize_max, pid)
       call PROF_rapend  ('COMM_vars_pers', 2)
    else
       call PROF_rapstart('COMM_vars', 2)
       call COMM_acc_wait
       if ( COMM_USE_MPI_ONESIDED ) then
          call vars8_3D_mpi_onesided(var, gid_, vid)
       else
          call vars8_3D_nonpc(var, gid_, vid, COMM_tag_base( vid ))
       end if
       call PROF_rapend  ('COMM_vars', 2)
    end if

    return
  end subroutine COMM_vars8_3D

  !-----------------------------------------------------------------------------
  !> Post the EN exchange of a 3-D variable registered with COMM_vars_EN_init (see there); wait for
  !! it with COMM_wait. Without its registration (vid of a packing buffer), the non-persistent
  !! 8-direction exchange is made (all the halo points).
  subroutine COMM_vars_EN(var, vid, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:,:)

    integer,  intent(in)    :: vid

    integer,  intent(in), optional :: gid

    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    if ( COMM_id_kind( vid ) == ID_UNBOUND ) then
       LOG_ERROR("COMM_vars_EN",*) 'vid is invalid: an unbound ID (COMM_vars8_unbound_init) is for COMM_vars8', vid
       call PRC_abort
    else if ( COMM_id_kind( vid ) /= ID_PERS ) then
       ! not registered for persistent communication: all the halos
       call COMM_vars8_3D(var, vid, gid)
       return
    end if

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars_EN",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_3D( "COMM_vars_EN", vid, gid_, size(var,1), size(var,2), size(var,3) )

    COMM_CHECK_CONTIGUOUS("COMM_vars_EN",var)
    addr = COMM_address( var )

    call COMM_check_vid( "COMM_vars_EN", vid, gid_, .true., 2, addr, pid )
    call COMM_packbuf_acquire( "COMM_vars_EN", gid_, pid, vid, 3, addr )

    call PROF_rapstart('COMM_vars_pers', 2)
    call vars_3D_mpi_pc(var, gid_, vid-COMM_vsize_max, pid)
    call PROF_rapend  ('COMM_vars_pers', 2)

    return
  end subroutine COMM_vars_EN

  !-----------------------------------------------------------------------------
  !> Wait for the exchange of a 3-D variable and unpack its halos.
  !! With async = .true., the kernel unpacking a member of a group in batch (COMM_vars_group_init) that
  !! is on the device is left in the default queue: var may be read only by the kernels in that queue
  !! until the next COMM_wait without it (or !$acc wait). It is for all the members waited
  !! consecutively but the last, so that the device is waited for once. It has no effect otherwise.
  subroutine COMM_wait_3D(var, vid, FILL_BND, gid, async)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:,:)

    integer, intent(in)     :: vid

    logical, intent(in), optional :: FILL_BND
    integer, intent(in), optional :: gid
    logical, intent(in), optional :: async

    logical :: FILL_BND_
    logical :: async_
    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    logical :: pers
    integer :: idk, ig, m
    !---------------------------------------------------------------------------

    FILL_BND_ = .true.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    async_ = .false.
    if ( present(async) ) async_ = async

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_wait_3D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_3D( "COMM_wait_3D", vid, gid_, size(var,1), size(var,2), size(var,3) )

    COMM_CHECK_CONTIGUOUS("COMM_wait_3D",var)
    addr = COMM_address( var )
    idk = COMM_id_kind( vid )
    if ( idk == ID_UNBOUND ) then
       ! an ID of COMM_vars8_unbound_init: the member of its group
       call COMM_ub_wait_check( "COMM_wait_3D", vid, gid_, addr, ig, m )
       pers = .false. ! counted in COMM_wait also in batch (see COMM_ub_post)
    else
       call COMM_check_vid( "COMM_wait_3D", vid, gid_, .true., 0, addr, pid )
       if ( COMM_grp_posting > 0 ) call COMM_group_wait_check( "COMM_wait_3D", vid, gid_ )
       call COMM_packbuf_release( "COMM_wait_3D", gid_, pid, vid, 3, addr )
       pers = idk == ID_PERS
    end if

    if ( pers ) then
       call PROF_rapstart('COMM_wait_pers', 2)
    else
       call PROF_rapstart('COMM_wait', 2)
    end if
    if ( idk == ID_UNBOUND ) then
       call COMM_ub_wait( var, gid_, ig, m )
    else if ( idk == ID_PERS ) then
       call wait_3D_mpi_pc(var, gid_, vid-COMM_vsize_max, pid, async_)
    else
       if ( COMM_USE_MPI_ONESIDED ) then
          call wait_3D_mpi_onesided(var, gid_, vid)
       else
          call wait_3D_mpi(var, gid_, vid)
       end if
    end if

    ! copy inner data to boundary
    if ( .NOT. COMM_IsAllPeriodic ) then
       if ( FILL_BND_ ) then
          ! no barrier: this item is not called in the processes that have all the neighbors
          call PROF_rapstart('COMM_copy_bnd', 3, disable_barrier=.true.)
          call copy_boundary_3D(var, gid_)
          call PROF_rapend  ('COMM_copy_bnd', 3, disable_barrier=.true.)
       end if
    end if

    if ( pers ) then
       call PROF_rapend  ('COMM_wait_pers', 2)
    else
       call PROF_rapend  ('COMM_wait', 2)
    end if

    return
  end subroutine COMM_wait_3D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars_2D(var, vid, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:)

    integer,  intent(in)    :: vid

    integer,  intent(in), optional :: gid

    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars_2D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_2D( "COMM_vars_2D", vid, gid_, size(var,1), size(var,2) )

    COMM_CHECK_CONTIGUOUS("COMM_vars_2D",var)
    addr = COMM_address( var )
    call COMM_check_vid( "COMM_vars_2D", vid, gid_, .false., 4, addr, pid )
    call COMM_packbuf_acquire( "COMM_vars_2D", gid_, pid, vid, 2, addr )

    call PROF_rapstart('COMM_vars', 2)
    call COMM_acc_wait
    if ( COMM_USE_MPI_ONESIDED ) then
       call vars_2D_mpi_onesided(var, gid_, vid)
    else
       call vars_2D_mpi(var, gid_, vid)
    end if
    call PROF_rapend  ('COMM_vars', 2)

    return
  end subroutine COMM_vars_2D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars8_2D(var, vid, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:)

    integer,  intent(in)    :: vid

    integer,  intent(in), optional :: gid

    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars8_2D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_2D( "COMM_vars8_2D", vid, gid_, size(var,1), size(var,2) )

    COMM_CHECK_CONTIGUOUS("COMM_vars8_2D",var)
    addr = COMM_address( var )
    call COMM_check_vid( "COMM_vars8_2D", vid, gid_, .false., 8, addr, pid )
    call COMM_packbuf_acquire( "COMM_vars8_2D", gid_, pid, vid, 2, addr )

    call PROF_rapstart('COMM_vars', 2)
    call COMM_acc_wait
    if ( COMM_USE_MPI_ONESIDED ) then
       call vars8_2D_mpi_onesided(var, gid_, vid)
    else
       call vars8_2D_mpi(var, gid_, vid)
    end if
    call PROF_rapend  ('COMM_vars', 2)

    return
  end subroutine COMM_vars8_2D

  !-----------------------------------------------------------------------------
  subroutine COMM_wait_2D(var, vid, FILL_BND, gid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP), intent(inout) :: var(:,:)

    integer,  intent(in)    :: vid

    logical,  intent(in), optional :: FILL_BND
    integer,  intent(in), optional :: gid

    logical :: FILL_BND_
    integer :: gid_
    integer :: pid
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    FILL_BND_ = .true.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_wait_2D",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    call COMM_check_size_2D( "COMM_wait_2D", vid, gid_, size(var,1), size(var,2) )

    COMM_CHECK_CONTIGUOUS("COMM_wait_2D",var)
    addr = COMM_address( var )
    call COMM_check_vid( "COMM_wait_2D", vid, gid_, .false., 0, addr, pid )
    if ( COMM_grp_posting > 0 ) call COMM_group_wait_check( "COMM_wait_2D", vid, gid_ )
    call COMM_packbuf_release( "COMM_wait_2D", gid_, pid, vid, 2, addr )

    call PROF_rapstart('COMM_wait', 2)
    if ( COMM_USE_MPI_ONESIDED ) then
       call wait_2D_mpi_onesided(var, gid_, vid)
    else
       call wait_2D_mpi(var, gid_, vid)
    end if

    if( .NOT. COMM_IsAllPeriodic ) then
       if ( FILL_BND_ ) then
          ! no barrier: this item is not called in the processes that have all the neighbors
          call PROF_rapstart('COMM_copy_bnd', 3, disable_barrier=.true.)
          call copy_boundary_2D(var, gid_)
          call PROF_rapend  ('COMM_copy_bnd', 3, disable_barrier=.true.)
       end if
    end if
    call PROF_rapend  ('COMM_wait', 2)

    return
  end subroutine COMM_wait_2D

  !-----------------------------------------------------------------------------
  !> Get data from whole process value in 2D field
  subroutine COMM_gather_2D( &
       IA, JA, &
       send, &
       recv  )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)  :: IA, JA      !< dimension size
    real(RP), intent(in)  :: send(IA,JA) !< send buffer

    real(RP), intent(out) :: recv(:,:,:) !< receive buffer (IA,JA,nprcs)

    integer :: sendcounts, recvcounts
    integer :: ierr
    !---------------------------------------------------------------------------

    sendcounts = IA * JA
    recvcounts = IA * JA

    !$acc host_data use_device(send, recv) if(acc_is_present(send))
    call PROF_rapstart('COMM_Gather', 2)
    call MPI_GATHER( send(:,:),       &
                     sendcounts,      &
                     COMM_datatype_t, &
                     recv(:,:,:),     &
                     recvcounts,      &
                     COMM_datatype_t, &
                     PRC_masterrank,  &
                     COMM_world_t,    &
                     ierr             )
    call PROF_rapend  ('COMM_Gather', 2)
    !$acc end host_data

    return
  end subroutine COMM_gather_2D

  !-----------------------------------------------------------------------------
  !> Get data from whole process value in 3D field
  subroutine COMM_gather_3D( &
       KA, IA, JA, &
       send, &
       recv  )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)  :: KA, IA, JA     !< dimension size
    real(RP), intent(in)  :: send(KA,IA,JA) !< send buffer

    real(RP), intent(out) :: recv(:,:,:,:) !< receive buffer(KA,IA,JA,nprcs)

    integer :: sendcounts, recvcounts
    integer :: ierr
    !---------------------------------------------------------------------------

    sendcounts = KA * IA * JA
    recvcounts = KA * IA * JA

    !$acc host_data use_device(send, recv) if(acc_is_present(send))
    call PROF_rapstart('COMM_Gather', 2)
    call MPI_GATHER( send(:,:,:),     &
                     sendcounts,      &
                     COMM_datatype_t, &
                     recv(:,:,:,:),   &
                     recvcounts,      &
                     COMM_datatype_t, &
                     PRC_masterrank,  &
                     COMM_world_t,    &
                     ierr             )
    call PROF_rapend  ('COMM_Gather', 2)
    !$acc end host_data

    return
  end subroutine COMM_gather_3D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar field
  subroutine COMM_bcast_SCR_SP( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    real(SP), intent(inout) :: var  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_REAL,       &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_SCR_SP
  subroutine COMM_bcast_SCR_DP( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    real(DP), intent(inout) :: var  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_DOUBLE_PRECISION, &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_SCR_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 1D field
  subroutine COMM_bcast_1D_SP( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA       !< dimension size

    real(SP), intent(inout) :: var(IA)  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:),         &
                    counts,         &
                    MPI_REAL,       &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_1D_SP
  subroutine COMM_bcast_1D_DP( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA       !< dimension size

    real(DP), intent(inout) :: var(IA)  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:),         &
                    counts,         &
                    MPI_DOUBLE_PRECISION, &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_1D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 2D field
  subroutine COMM_bcast_2D_SP( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA, JA     !< dimension size

    real(SP), intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA * JA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    MPI_REAL,       &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_2D_SP
  subroutine COMM_bcast_2D_DP( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA, JA     !< dimension size

    real(DP), intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA * JA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    MPI_DOUBLE_PRECISION, &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_2D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 3D field
  subroutine COMM_bcast_3D_SP( KA, IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA    !< dimension size

    real(SP), intent(inout) :: var(KA,IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = KA * IA * JA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:,:),     &
                    counts,         &
                    MPI_REAL,       &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_3D_SP
  subroutine COMM_bcast_3D_DP( KA, IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA    !< dimension size

    real(DP), intent(inout) :: var(KA,IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = KA * IA * JA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:,:),     &
                    counts,         &
                    MPI_DOUBLE_PRECISION, &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_3D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 4D field
  subroutine COMM_bcast_4D_SP( KA, IA, JA, NT, var )
    use scale_prc, only: &
       PRC_abort, &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA, NT   !< dimension size

    real(SP), intent(inout) :: var(KA,IA,JA,NT) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = KA * IA * JA * NT
    if ( KA>0 .AND. IA>0 .AND. JA>0 .AND. NT>0 .AND. &
         counts < 0 ) then
       LOG_ERROR("COMM_bcast_4D",*) 'counts overflow'
       call PRC_abort
    end if

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:,:,:),   &
                    counts,         &
                    MPI_REAL,       &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_4D_SP
  subroutine COMM_bcast_4D_DP( KA, IA, JA, NT, var )
    use scale_prc, only: &
       PRC_abort, &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA, NT   !< dimension size

    real(DP), intent(inout) :: var(KA,IA,JA,NT) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = KA * IA * JA * NT
    if ( KA>0 .AND. IA>0 .AND. JA>0 .AND. NT>0 .AND. &
         counts < 0 ) then
       LOG_ERROR("COMM_bcast_4D",*) 'counts overflow'
       call PRC_abort
    end if

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:,:,:),   &
                    counts,         &
                    MPI_DOUBLE_PRECISION, &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_4D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar (integer)
  subroutine COMM_bcast_INT_SCR( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(inout) :: var !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_INT_SCR

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 1D field (integer)
  subroutine COMM_bcast_INT_1D( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(in)    :: IA      !< dimension size
    integer, intent(inout) :: var(IA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA

    call MPI_BCAST( var(:),         &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_INT_1D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 2D field (integer)
  subroutine COMM_bcast_INT_2D( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(in)    :: IA, JA     !< dimension size

    integer, intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA * JA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_INT_2D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar (logical)
  subroutine COMM_bcast_LOGICAL_SCR( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    logical, intent(inout) :: var   !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_LOGICAL,    &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_LOGICAL_SCR

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 1D (logical)
  subroutine COMM_bcast_LOGICAL_1D( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(in)    :: IA      !< dimension size
    logical, intent(inout) :: var(IA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = IA

    !$acc host_data use_device(var) if(acc_is_present(var))
    call MPI_BCAST( var(:),         &
                    counts,         &
                    MPI_LOGICAL,    &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )
    !$acc end host_data

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_LOGICAL_1D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in character
  subroutine COMM_bcast_CHARACTER( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    character(len=*), intent(inout) :: var   !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 2)

    counts = len(var)

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_CHARACTER,  &
                    PRC_masterrank, &
                    COMM_world_t,   &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 2)

    return
  end subroutine COMM_bcast_CHARACTER

!-------------------------------------------------------------------------------
! private routines
!-------------------------------------------------------------------------------
  !> Base of the message tags of a variable: the tag of a message is id * 100 + the offset of
  !> the direction (0 to 59 for the corners and N/S, 60 for E, 70 for W in 8 directions, 1 to 4 in
  !> 4 directions). The whole width of 100 is reserved for a variable and checked against
  !> MPI_TAG_UB. id is vid in a non-persistent exchange and the sequential number for a persistent
  !> variable. The grid and the kind of exchange are identified by the communicator.
  pure function COMM_tag_base( id ) result( tag )
    implicit none
    integer, intent(in) :: id
    integer :: tag

    tag = id * COMM_tag_width

    return
  end function COMM_tag_base

#ifdef COMM_CHECK_CONTIGUOUS_ENABLED
  !-----------------------------------------------------------------------------
  !> Stop if the array given to the communication is not contiguous
  subroutine COMM_check_contiguous( routine_name, contiguous )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    logical,          intent(in) :: contiguous
    !---------------------------------------------------------------------------

    if ( .not. contiguous ) then
       LOG_ERROR(routine_name,*) 'the array must be contiguous: copy it to a work array, if it is a section with a stride'
       call PRC_abort
    end if

    return
  end subroutine COMM_check_contiguous
#endif

  !-----------------------------------------------------------------------------
  !> Address of the first element of an array, as an integer (0 for an empty array)
  !! (an integer, not a c_ptr, is kept: the actual argument usually lacks the target attribute)
  function COMM_address_3D( var ) result(addr)
    implicit none

    real(RP), intent(in), target :: var(:,:,:)
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    addr = 0
    if ( size(var) > 0 ) addr = transfer( c_loc(var(1,1,1)), 0_c_intptr_t )

    return
  end function COMM_address_3D

  function COMM_address_2D( var ) result(addr)
    implicit none

    real(RP), intent(in), target :: var(:,:)
    integer(c_intptr_t) :: addr
    !---------------------------------------------------------------------------

    addr = 0
    if ( size(var) > 0 ) addr = transfer( c_loc(var(1,1)), 0_c_intptr_t )

    return
  end function COMM_address_2D

  !-----------------------------------------------------------------------------
  !> Check the variable ID given to an exchange or a wait routine, for a valid gid, and return the
  !> ID of its packing buffer (pid).
  !> An ID above COMM_vsize_max is checked against the number of persistent variables initialized
  !> on the grid, against the direction of its registration (4 or 8, for an exchange), and against
  !> the address of the array registered with the ID:
  !> this detects an ID obtained on another grid and a non-persistent vid in the range of
  !> COMM_vsize_max + 1 to COMM_vsize_max + that number, unless the very array registered with
  !> that ID is given. Not detected: such a vid given with the registered array, which is then
  !> exchanged as the persistent variable, and an ID of another grid on which the same array is
  !> registered with the same sequential number, which is then exchanged as the persistent
  !> variable of the grid given.
  !> An ID of COMM_vars8_unbound_init is not given here by the 3-D 8-direction exchange and wait
  !> (COMM_ub_post, COMM_ub_wait_check): it aborts here, in the 4-direction exchange and with a 2-D
  !> array.
  subroutine COMM_check_vid( routine_name, vid, gid, allow_persistent, ndir, addr, pid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: vid
    integer,          intent(in) :: gid
    logical,          intent(in) :: allow_persistent !< the ID of a persistent variable is allowed
    integer,          intent(in) :: ndir             !< 4, 8 or 2 (EN): the direction of the exchange posted (0 for a wait)
    integer(c_intptr_t), intent(in) :: addr          !< address of the array given with the ID
    integer,          intent(out) :: pid             !< ID of the packing buffer
    !---------------------------------------------------------------------------

    if ( COMM_id_kind( vid ) == ID_UNBOUND ) then
       if ( .not. allow_persistent ) then
          LOG_ERROR(routine_name,*) 'vid is invalid: an unbound ID (COMM_vars8_unbound_init) is for the exchange of 3-D arrays', &
                                    vid, gid
       else
          LOG_ERROR(routine_name,*) 'vid is invalid: an unbound ID (COMM_vars8_unbound_init) is for the 8-direction exchange', &
                                    vid, gid
          LOG_ERROR_CONT(*) '(COMM_vars8 and COMM_wait; directions of the exchange: ', ndir, ')'
       end if
       call PRC_abort
    else if ( vid < 1 ) then
       LOG_ERROR(routine_name,*) 'vid is invalid', vid, COMM_vsize_max, gid
       call PRC_abort
    else if ( vid <= COMM_vsize_max ) then
       if ( .not. COMM_USE_MPI_ONESIDED ) then ! one-sided communication uses no tags
          if ( COMM_tag_base( vid ) + COMM_tag_width - 1 > COMM_tag_ub ) then
             LOG_ERROR(routine_name,*) 'message tags exceed MPI_TAG_UB: ID, MPI_TAG_UB = ', vid, COMM_tag_ub
             call PRC_abort
          end if
       end if
       pid = vid
    else
       if ( .not. allow_persistent ) then
          LOG_ERROR(routine_name,*) 'vid is invalid', vid, COMM_vsize_max, gid
          call PRC_abort
       else if ( .not. COMM_USE_MPI_PC ) then
          LOG_ERROR(routine_name,*) 'vid is invalid: persistent communication is not used', vid, COMM_vsize_max, gid
          call PRC_abort
       else if ( vid - COMM_vsize_max > ginfo(gid)%vars_num ) then
          LOG_ERROR(routine_name,*) 'vid is invalid: not initialized', vid, COMM_vsize_max, ginfo(gid)%vars_num, gid
          call PRC_abort
       else if ( addr /= ginfo(gid)%pc_addr(vid-COMM_vsize_max) ) then
          LOG_ERROR(routine_name,*) 'vid is invalid: the array is not the one registered with this ID', vid, gid
          LOG_ERROR_CONT(*) '(an ID of another grid, a non-persistent vid above COMM_vsize_max, or the registered array was moved,'
          LOG_ERROR_CONT(*) ' e.g., an allocatable array without TARGET given new storage by an assignment to the whole array)'
          call PRC_abort
       else if ( ndir /= 0 .and. ndir /= ginfo(gid)%pc_ndir(vid-COMM_vsize_max) ) then
          LOG_ERROR(routine_name,*) 'vid is invalid: the persistent variable is registered for the other direction', vid, gid
          LOG_ERROR_CONT(*) 'directions of the registration and of the exchange: ', &
                            ginfo(gid)%pc_ndir(vid-COMM_vsize_max), ndir
          call PRC_abort
       end if
       pid = ginfo(gid)%packid(vid-COMM_vsize_max)
    end if

    return
  end subroutine COMM_check_vid

  !-----------------------------------------------------------------------------
  !> Check the size of a 3-D array given to an exchange, a wait or a registration against the grid
  !! (KA,IA,JA of the grid gid), in each dimension (issue #3629). The sizes are passed as scalars
  !! (size(var,n)) so that no temporary array is made.
  subroutine COMM_check_size_3D( routine_name, vid, gid, n1, n2, n3 )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: vid
    integer,          intent(in) :: gid
    integer,          intent(in) :: n1, n2, n3 !< size of the array in each dimension
    !---------------------------------------------------------------------------

    if ( n1 /= ginfo(gid)%KA .or. n2 /= ginfo(gid)%IA .or. n3 /= ginfo(gid)%JA ) then
       LOG_ERROR(routine_name,*) 'size of the array differs from that of the grid: vid, gid = ', vid, gid
       LOG_ERROR_CONT(*) 'size of the array given   (K,I,J): ', n1, n2, n3
       LOG_ERROR_CONT(*) 'size of the grid       (KA,IA,JA): ', ginfo(gid)%KA, ginfo(gid)%IA, ginfo(gid)%JA
       LOG_ERROR_CONT(*) '(an array of another size needs its own grid (COMM_regist, gid), or the 2-D exchange of each layer)'
       call PRC_abort
    end if

    return
  end subroutine COMM_check_size_3D

  !-----------------------------------------------------------------------------
  !> Check the size of a 2-D array given to an exchange or a wait against the grid (IA,JA of the
  !! grid gid), in each dimension (issue #3629)
  subroutine COMM_check_size_2D( routine_name, vid, gid, n1, n2 )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: vid
    integer,          intent(in) :: gid
    integer,          intent(in) :: n1, n2 !< size of the array in each dimension
    !---------------------------------------------------------------------------

    if ( n1 /= ginfo(gid)%IA .or. n2 /= ginfo(gid)%JA ) then
       LOG_ERROR(routine_name,*) 'size of the array differs from that of the grid: vid, gid = ', vid, gid
       LOG_ERROR_CONT(*) 'size of the array given   (I,J): ', n1, n2
       LOG_ERROR_CONT(*) 'size of the grid      (IA,JA): ', ginfo(gid)%IA, ginfo(gid)%JA
       LOG_ERROR_CONT(*) '(an array of another size needs its own grid (COMM_regist, gid))'
       call PRC_abort
    end if

    return
  end subroutine COMM_check_size_2D


  !-----------------------------------------------------------------------------
  !> Allocate the arrays for the persistent variables of the grid (COMM_vsize_max_pc), or extend
  !! them to twice the size. The request handles are copied as values;
  !! the persistent requests are bound to the registered arrays and the packing buffers,
  !! which are not moved.
  subroutine COMM_grow_pc( gid )
    implicit none

    integer, intent(in) :: gid

    integer,           allocatable :: packid(:)
    integer(c_intptr_t), allocatable :: pc_addr(:)
    integer,           allocatable :: pc_ndir  (:)
    integer,           allocatable :: pc_group (:)
    integer,           allocatable :: pc_slot  (:)
    integer,           allocatable :: preq_cnt (:)
    integer,           allocatable :: psend_cnt(:)
#ifdef NO_MPI08
    integer,           allocatable :: preq_list(:,:)
#else
    type(MPI_Request), allocatable :: preq_list(:,:)
#endif

    integer :: nold, nnew
    !---------------------------------------------------------------------------

    if ( allocated( ginfo(gid)%packid ) ) then
       nold = size(ginfo(gid)%packid)
       nnew = max( nold * 2, 1 )
    else
       nold = 0
       nnew = max( COMM_vsize_max_pc, 1 )
    end if

    allocate( packid   (                      nnew) )
    allocate( pc_addr  (                      nnew) )
    allocate( pc_ndir  (                      nnew) )
    allocate( pc_group (                      nnew) )
    allocate( pc_slot  (                      nnew) )
    allocate( preq_cnt (                      nnew) )
    allocate( psend_cnt(                      nnew) )
    allocate( preq_list(ginfo(gid)%nreq_MAX+1,nnew) )

    if ( nold > 0 ) then
       packid   (     1:nold) = ginfo(gid)%packid   (     1:nold)
       pc_addr  (     1:nold) = ginfo(gid)%pc_addr  (     1:nold)
       pc_ndir  (     1:nold) = ginfo(gid)%pc_ndir  (     1:nold)
       pc_group (     1:nold) = ginfo(gid)%pc_group (     1:nold)
       pc_slot  (     1:nold) = ginfo(gid)%pc_slot  (     1:nold)
       preq_cnt (     1:nold) = ginfo(gid)%preq_cnt (     1:nold)
       psend_cnt(     1:nold) = ginfo(gid)%psend_cnt(     1:nold)
       preq_list(:,   1:nold) = ginfo(gid)%preq_list(:,   1:nold)
    end if

    ! initial values (no request: COMM_pc_free frees only the requests made)
    packid   (  nold+1:nnew) = 0
    pc_addr  (  nold+1:nnew) = 0
    pc_ndir  (  nold+1:nnew) = 0
    pc_group (  nold+1:nnew) = 0
    pc_slot  (  nold+1:nnew) = 0
    preq_cnt (  nold+1:nnew) = -1
    psend_cnt(  nold+1:nnew) = 0
    preq_list(:,nold+1:nnew) = MPI_REQUEST_NULL

    call move_alloc( packid,    ginfo(gid)%packid    )
    call move_alloc( pc_addr,   ginfo(gid)%pc_addr   )
    call move_alloc( pc_ndir,   ginfo(gid)%pc_ndir   )
    call move_alloc( pc_group,  ginfo(gid)%pc_group  )
    call move_alloc( pc_slot,   ginfo(gid)%pc_slot   )
    call move_alloc( preq_cnt,  ginfo(gid)%preq_cnt  )
    call move_alloc( psend_cnt, ginfo(gid)%psend_cnt )
    call move_alloc( preq_list, ginfo(gid)%preq_list )

    if ( nold > 0 ) then
       LOG_INFO("COMM_grow_pc",*) 'The capacity of the variables for MPI PC is extended (grid ID, size): ', gid, nnew
    end if

    return
  end subroutine COMM_grow_pc

  !-----------------------------------------------------------------------------
  !> Take the packing buffer pid for the exchange posted with the ID vid (pid itself,
  !! COMM_vsize_max + the sequential number of a persistent variable registered with pid, or an ID
  !! of COMM_vars8_unbound_init exchanged alone with the buffer pid chosen in COMM_ub_post) of an
  !! array of rank rank (2 or 3) at address addr
  subroutine COMM_packbuf_acquire( routine_name, gid, pid, vid, rank, addr )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: gid
    integer,          intent(in) :: pid  !< ID of the packing buffer
    integer,          intent(in) :: vid  !< ID given to the exchange
    integer,          intent(in) :: rank !< rank of the array (2 or 3)
    integer(c_intptr_t), intent(in) :: addr !< address of the array

    integer :: owner, ub_id, ig, m
    !---------------------------------------------------------------------------

    owner = ginfo(gid)%packbuf_owner(pid)
    if ( owner /= 0 ) then
       LOG_ERROR(routine_name,*) 'packing buffer of vid is already in use on grid: ', pid, gid
       if ( COMM_id_kind( owner ) == ID_UNBOUND .and. COMM_id_kind( vid ) == ID_UNBOUND ) then
          ! one-sided communication: the buffer is fixed by the slot
          call COMM_ub_lookup( routine_name, owner, gid, ig, m )
          LOG_ERROR_CONT(*) 'the buffer is in use by a member of the group of unbound IDs ', trim(ginfo(gid)%ugrp(ig)%name), &
                            ' (COMM_vars8_unbound_init)'
          LOG_ERROR_CONT(*) '(with one-sided communication, the members of the groups exchanged alone take the buffers ', &
                            'by their slots: two such groups must not be in progress at the same time)'
       else if ( COMM_id_kind( owner ) == ID_UNBOUND .or. COMM_id_kind( vid ) == ID_UNBOUND ) then
          ! a member of a group of unbound IDs exchanged alone, which takes a buffer from
          ! COMM_vsize_max down, and an exchange with the vid of that buffer are in progress
          ub_id = owner
          if ( COMM_id_kind( vid ) == ID_UNBOUND ) ub_id = vid
          call COMM_ub_lookup( routine_name, ub_id, gid, ig, m )
          if ( ub_id == owner ) then
             LOG_ERROR_CONT(*) 'the buffer is in use by a member of the group of unbound IDs ', trim(ginfo(gid)%ugrp(ig)%name), &
                               ' (COMM_vars8_unbound_init), exchanged alone'
          else
             LOG_ERROR_CONT(*) 'the buffer of a member of the group of unbound IDs ', trim(ginfo(gid)%ugrp(ig)%name), &
                               ' (COMM_vars8_unbound_init), exchanged alone, is in use by another exchange'
          end if
          LOG_ERROR_CONT(*) '(the members take the packing buffers from COMM_vsize_max down: COMM_vsize_max is too small ', &
                            'for the vids in progress at the same time as the members)'
          LOG_ERROR_CONT(*) 'set COMM_vsize_max of PARAM_COMM_CARTESC to ', ginfo(gid)%ugrp(ig)%nmem + pid, &
                            ' or more (the number of the members of the group + the highest vid in progress at the same time); ', &
                            'COMM_vsize_max = ', COMM_vsize_max
       else
          LOG_ERROR_CONT(*) 'another exchange with the same vid is in progress'
       end if
       LOG_ERROR_CONT(*) 'ID of the exchange in progress, ID posted: ', owner, vid
       call PRC_abort
    end if
    ginfo(gid)%packbuf_owner(pid) = vid
    ginfo(gid)%packbuf_rank (pid) = rank
    ginfo(gid)%packbuf_addr (pid) = addr

    return
  end subroutine COMM_packbuf_acquire

  !-----------------------------------------------------------------------------
  !> Release the packing buffer pid at the wait with the ID vid of an array of rank rank at address
  !! addr: the exchange in progress with the buffer must be the one posted with the same ID and array
  subroutine COMM_packbuf_release( routine_name, gid, pid, vid, rank, addr )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: gid
    integer,          intent(in) :: pid  !< ID of the packing buffer
    integer,          intent(in) :: vid  !< ID given to the wait
    integer,          intent(in) :: rank !< rank of the array (2 or 3)
    integer(c_intptr_t), intent(in) :: addr !< address of the array
    !---------------------------------------------------------------------------

    if ( ginfo(gid)%packbuf_owner(pid) == 0 ) then
       LOG_ERROR(routine_name,*) 'wait without a matching post: no exchange with this ID is in progress on grid', vid, gid
       call PRC_abort
    else if ( ginfo(gid)%packbuf_owner(pid) /= vid ) then
       LOG_ERROR(routine_name,*) 'packing buffer of vid is in use by another ID: ', pid, gid
       LOG_ERROR_CONT(*) 'the wait does not match the exchange in progress'
       LOG_ERROR_CONT(*) 'ID of the exchange in progress, ID waited: ', ginfo(gid)%packbuf_owner(pid), vid
       call PRC_abort
    else if ( ginfo(gid)%packbuf_rank(pid) /= rank ) then
       LOG_ERROR(routine_name,*) 'the rank of the array waited differs from that of the exchange in progress (2D/3D)', pid, gid
       LOG_ERROR_CONT(*) 'rank of the array posted, rank of the array waited: ', ginfo(gid)%packbuf_rank(pid), rank
       call PRC_abort
    else if ( ginfo(gid)%packbuf_addr(pid) /= addr ) then
       LOG_ERROR(routine_name,*) 'the array waited is not the array posted with this ID', vid, gid
       call PRC_abort
    end if
    ginfo(gid)%packbuf_owner(pid) = 0
    ginfo(gid)%packbuf_rank (pid) = 0
    ginfo(gid)%packbuf_addr (pid) = 0

    return
  end subroutine COMM_packbuf_release

  !-----------------------------------------------------------------------------
  !> COMM_vsize_max: the IDs of non-persistent exchanges (and of the packing buffers) are 1 to it
  function COMM_get_vsize_max() result(vsize_max)
    implicit none
    integer :: vsize_max
    !---------------------------------------------------------------------------

    vsize_max = COMM_vsize_max

    return
  end function COMM_get_vsize_max

  !-----------------------------------------------------------------------------
  !> Current capacity of the persistent variables of the grid (0 without persistent communication)
  function COMM_get_pc_capacity( gid ) result(capacity)
    use scale_prc, only: &
       PRC_abort
    implicit none
    integer, intent(in) :: gid
    integer :: capacity
    !---------------------------------------------------------------------------

    if ( gid < 1 .or. gid > COMM_gid ) then
       LOG_ERROR("COMM_get_pc_capacity",*) 'gid is invalid', gid, COMM_gid
       call PRC_abort
    end if

    capacity = 0
    if ( allocated( ginfo(gid)%packid ) ) capacity = size( ginfo(gid)%packid )

    return
  end function COMM_get_pc_capacity

  !-----------------------------------------------------------------------------
  !> Information of the persistent exchange of a variable, for tests and measurements: nreq is the
  !! number of the persistent requests of the variable, started by an exchange of the variable
  !! unless it is in a group in batch (0 for the vid of a non-persistent exchange); state is the
  !! state of its group (COMM_PC_GROUP_NONE: not in a group, or in a group that is not checked;
  !! COMM_PC_GROUP_CHECK: in a group, exchanged alone; COMM_PC_GROUP_BATCH: in a group exchanged in
  !! batch); nreq_group is the number of the requests of its group in batch, started once in a
  !! round of the group (0 otherwise), and nmem_group the number of the members of its group (0
  !! if it is not in a group). It does not change the communication.
  !! For an ID of COMM_vars8_unbound_init, nreq is 0 and state is that of its group
  !! (COMM_PC_GROUP_CHECK or COMM_PC_GROUP_BATCH), with or without persistent communication.
  subroutine COMM_get_pc_info( &
       vid,        &
       nreq,       &
       state,      &
       nreq_group, &
       nmem_group, &
       gid         )
    use scale_prc, only: &
       PRC_abort
    implicit none
    integer, intent(in)  :: vid   !< ID of the exchange (COMM_vars_init, COMM_vars8_init, COMM_vars8_unbound_init, or a vid)
    integer, intent(out) :: nreq  !< number of the persistent requests
    integer, intent(out) :: state !< state of the group of the variable
    integer, intent(out), optional :: nreq_group !< number of the requests of the group in batch
    integer, intent(out), optional :: nmem_group !< number of the members of the group
    integer, intent(in),  optional :: gid

    integer :: gid_
    integer :: ig, m
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_get_pc_info",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    nreq  = 0
    state = COMM_PC_GROUP_NONE

    if ( COMM_id_kind( vid ) == ID_UNBOUND ) then
       call COMM_ub_lookup( "COMM_get_pc_info", vid, gid_, ig, m )
       state = ginfo(gid_)%ugrp(ig)%state
       if ( present(nreq_group) ) nreq_group = ginfo(gid_)%ugrp(ig)%nreq
       if ( present(nmem_group) ) nmem_group = ginfo(gid_)%ugrp(ig)%nmem
       return
    else if ( vid < 1 ) then
       LOG_ERROR("COMM_get_pc_info",*) 'vid is invalid', vid, COMM_vsize_max, gid_
       call PRC_abort
    else if ( vid > COMM_vsize_max ) then
       if ( .not. COMM_USE_MPI_PC ) then
          LOG_ERROR("COMM_get_pc_info",*) 'vid is invalid: persistent communication is not used', vid, COMM_vsize_max, gid_
          call PRC_abort
       else if ( vid - COMM_vsize_max > ginfo(gid_)%vars_num ) then
          LOG_ERROR("COMM_get_pc_info",*) 'vid is invalid: not initialized', vid, COMM_vsize_max, ginfo(gid_)%vars_num, gid_
          call PRC_abort
       end if
       nreq = ginfo(gid_)%preq_cnt(vid-COMM_vsize_max)
       ig = ginfo(gid_)%pc_group(vid-COMM_vsize_max)
       if ( ig > 0 ) then
          state = ginfo(gid_)%grp(ig)%state
          if ( present(nreq_group) ) nreq_group = ginfo(gid_)%grp(ig)%nreq
          if ( present(nmem_group) ) nmem_group = ginfo(gid_)%grp(ig)%nmem
          return
       end if
    end if
    if ( present(nreq_group) ) nreq_group = 0
    if ( present(nmem_group) ) nmem_group = 0

    return
  end subroutine COMM_get_pc_info

  !-----------------------------------------------------------------------------
  !> Information of the limit of the sends in progress (COMM_nsend_posted_max, issue #3625), for
  !! tests and measurements: nsend_max is the limit (0: no limit), nsend the nominal sends of the
  !! two-sided exchanges in progress now, nsend_peak the largest count after a post (and its drain),
  !! ndrain the number of the exchanges completed by the limit (the counts are those since
  !! COMM_setup, and only with a limit), and nsend_exch_max the largest nominal sends of an exchange
  !! on the grid gid (6 JHALO + 2, or 2 JHALO with PRC_TwoD). It does not change the communication.
  subroutine COMM_get_nsend_posted_info( &
       nsend_max,      &
       nsend,          &
       nsend_peak,     &
       ndrain,         &
       nsend_exch_max, &
       gid             )
    use scale_prc, only: &
       PRC_abort
    implicit none
    integer,        intent(out) :: nsend_max      !< limit of the nominal sends in progress (0: no limit)
    integer,        intent(out) :: nsend          !< nominal sends of the exchanges in progress
    integer,        intent(out) :: nsend_peak     !< largest count after a post
    integer(int64), intent(out) :: ndrain         !< number of the exchanges completed by the limit
    integer,        intent(out) :: nsend_exch_max !< largest nominal sends of an exchange on the grid
    integer,        intent(in), optional :: gid

    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_get_nsend_posted_info",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    nsend_max      = COMM_nsend_posted_max
    nsend          = COMM_nsend_posted
    nsend_peak     = COMM_nsend_posted_peak
    ndrain         = COMM_ndrain
    nsend_exch_max = ginfo(gid_)%ns8_cur

    return
  end subroutine COMM_get_nsend_posted_info

  !-----------------------------------------------------------------------------
  !> Run the progress of the two-sided exchanges in progress (issue #3664), without waiting for
  !! anything. The messages of the rendezvous protocol (the large ones, e.g. the halos of 3-D
  !! arrays with UCX) are transferred only while the process is in an MPI call: started at a post
  !! (COMM_vars, COMM_vars8, the last member of a group in batch), they are otherwise moved only
  !! in COMM_wait. It may be called anywhere between the posts and the waits, also when no
  !! exchange is in progress; it does not complete or change the exchanges, only the progress of
  !! the MPI library (MPI_IPROBE). It does nothing with one-sided communication, with
  !! COMM_USE_PROGRESS = .false., and when no two-sided exchange is in progress (known only with a
  !! limit of the sends in progress, COMM_nsend_posted_max > 0)
  subroutine COMM_progress
    implicit none

    logical :: flag
    integer :: ierr
    !---------------------------------------------------------------------------

    if ( .not. COMM_progress_needed() ) return

    call MPI_Iprobe( MPI_ANY_SOURCE, MPI_ANY_TAG, COMM_world_t, flag, MPI_STATUS_IGNORE, ierr )

    return
  end subroutine COMM_progress

  !-----------------------------------------------------------------------------
  !> Wait for the asynchronous operations of the device, as !$acc wait (all the queues), running
  !! the progress of the exchanges in progress (COMM_progress) while the device is busy (issue
  !! #3664). Use it instead of !$acc wait where exchanges may be in progress, so that their
  !! messages are transferred while the device computes. Without OpenACC, with
  !! COMM_USE_PROGRESS = .false. or one-sided communication, and when no exchange is in progress
  !! (COMM_progress_needed), it is !$acc wait: polling the device and the MPI library costs more
  !! than the blocking wait when there is nothing to transfer
  subroutine COMM_acc_wait
    implicit none
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    if ( COMM_progress_needed() ) then
       do while ( .not. acc_async_test_all() )
          call COMM_progress
       end do
    end if
#endif
    !$acc wait

    return
  end subroutine COMM_acc_wait

  !-----------------------------------------------------------------------------
  !> Whether COMM_progress and COMM_acc_wait run the progress of the MPI library: COMM_USE_PROGRESS,
  !! two-sided communication, and a two-sided exchange in progress. Without a limit of the sends in
  !! progress (COMM_nsend_posted_max = 0) the exchanges are not counted, and it is assumed that one
  !! is in progress
  logical function COMM_progress_needed()
    implicit none
    !---------------------------------------------------------------------------

    COMM_progress_needed = COMM_USE_PROGRESS .and. .not. COMM_USE_MPI_ONESIDED &
                           .and. ( COMM_nsend_posted_max <= 0 .or. COMM_nsend_posted > 0 )

    return
  end function COMM_progress_needed

  !-----------------------------------------------------------------------------
  !> Declare a group of persistent variables of the 8-direction exchange (COMM_vars8_init) on a
  !! grid, which are exchanged together. This is collective over the local communicator: all the
  !! processes must call it in the same order, with the same IDs (it aborts otherwise).
  !! The rule of the consecutive posts: between the post (COMM_vars8) of the first member of the
  !! group in a round and that of the last member,
  !!   - no member of the group may be waited (it aborts), and
  !!   - no operation that waits for other processes (a COMM_wait of another exchange, a collective
  !!     communication, a barrier, the completion of a message) may be placed where the processes
  !!     differ (it may hang; this is not detected): the messages of a batch are started only at
  !!     the post of the last member. The same calls at the same place in all the processes are
  !!     allowed, e.g., an exchange of a variable outside the group that is posted and waited
  !!     between the posts of the members in all the processes.
  !!     The completion of the oldest exchanges at a post (COMM_nsend_posted_max) is allowed there:
  !!     it is made at the same posts in all the processes, and only for exchanges already started
  !!     in all of them, never for the messages of a group in batch that is not started yet; with
  !!     it, the members must be posted in the same order in all the processes.
  !! A member posted must not be changed until it is waited: in a batch it is packed by a kernel in
  !! the queue, which is waited only at the post of the last member.
  !! All the members are posted in a round before they are waited; the order of the posts and of
  !! the waits may differ among the processes when COMM_nsend_posted_max = 0. A member waited may
  !! not be posted again before all the members are waited (it aborts).
  !! The state of the group (see COMM_get_pc_info):
  !!   not checked (COMM_PC_GROUP_NONE): persistent communication is not used, or a member is not a
  !!     persistent variable (e.g., the array is not on the device in OpenACC builds), or no member
  !!   checked (COMM_PC_GROUP_CHECK): the rule is checked, and the members are exchanged alone
  !!     (COMM_USE_BATCH = .false., or one member, or in 2-D (PRC_TwoD))
  !!   batch (COMM_PC_GROUP_BATCH): the rule is checked, the members are packed into the buffer of
  !!     the group, and one message is sent in each direction for all the members when the last
  !!     member is posted (COMM_USE_BATCH = .true., not in 2-D)
  !! The group lives as long as its members: COMM_vars_finalize and COMM_finalize release it. A
  !! variable may be in one group only, and must not be in an exchange in progress (posted and not
  !! waited) at the declaration (it aborts). The IDs of the variables do not change.
  !! An unbound ID (COMM_vars8_unbound_init) aborts, also without persistent communication.
  !! In 2-D (PRC_TwoD), a member that is not exchanged in 2-D must not be in the group.
  subroutine COMM_vars_group_init( &
       name, &
       vids, &
       gid   )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    character(len=*), intent(in) :: name    !< name of the group
    integer,          intent(in) :: vids(:) !< IDs of the members (COMM_vars8_init)

    integer,          intent(in), optional :: gid

    integer :: gid_
    integer :: n, m, m2, seq, ig, state
    integer :: hdr(2), hdr_min(2), hdr_max(2)
    integer, allocatable :: key(:), key_min(:), key_max(:)
    integer(int64) :: bytes
    integer :: ierr
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR("COMM_vars_group_init",*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    n = size(vids)

    ! an unbound ID is rejected also without persistent communication, where the groups of
    ! unbound IDs exist too
    do m = 1, n
       if ( COMM_id_kind( vids(m) ) == ID_UNBOUND ) then
          LOG_ERROR("COMM_vars_group_init",*) 'an unbound ID (COMM_vars8_unbound_init) is given: ', trim(name), vids(m), gid_
          LOG_ERROR_CONT(*) '(its group is declared by COMM_vars8_unbound_init)'
          call PRC_abort
       end if
    end do

    if ( .not. COMM_USE_MPI_PC ) then ! the same in all the processes
       LOG_INFO("COMM_vars_group_init",*) 'Group ', trim(name), ' (grid ID = ', gid_, &
                                          '): not checked (persistent communication is not used)'
       return
    end if

    ! the IDs
    do m = 1, n
       if ( vids(m) < 1 .or. vids(m) > COMM_vsize_max + ginfo(gid_)%vars_num ) then
          LOG_ERROR("COMM_vars_group_init",*) 'vid of a member is invalid: ', trim(name), vids(m), gid_
          call PRC_abort
       else if ( vids(m) > COMM_vsize_max ) then
          if ( ginfo(gid_)%pc_ndir(vids(m)-COMM_vsize_max) /= 8 ) then
             LOG_ERROR("COMM_vars_group_init",*) 'a member is not registered for the 8-direction exchange: ', trim(name), vids(m), gid_
             call PRC_abort
          end if
       end if
    end do

    ! the definition must be the same in all the processes
    hdr(1) = n
    hdr(2) = gid_
    call MPI_Allreduce( hdr, hdr_min, 2, MPI_INTEGER, MPI_MIN, COMM_world_t, ierr )
    call MPI_Allreduce( hdr, hdr_max, 2, MPI_INTEGER, MPI_MAX, COMM_world_t, ierr )
    if ( any( hdr_min(:) /= hdr_max(:) ) ) then
       LOG_ERROR("COMM_vars_group_init",*) 'the group differs among the processes: ', trim(name)
       LOG_ERROR_CONT(*) 'number of the members (min, max): ', hdr_min(1), hdr_max(1)
       LOG_ERROR_CONT(*) 'grid ID (min, max): ', hdr_min(2), hdr_max(2)
       call PRC_abort
    end if
    if ( n > 0 ) then
       ! the IDs (the sequential numbers, and whether persistent), and the directions
       allocate( key(2*n), key_min(2*n), key_max(2*n) )
       do m = 1, n
          key(m) = vids(m)
          key(n+m) = 0
          if ( vids(m) > COMM_vsize_max ) key(n+m) = ginfo(gid_)%pc_ndir(vids(m)-COMM_vsize_max)
       end do
       call MPI_Allreduce( key, key_min, 2*n, MPI_INTEGER, MPI_MIN, COMM_world_t, ierr )
       call MPI_Allreduce( key, key_max, 2*n, MPI_INTEGER, MPI_MAX, COMM_world_t, ierr )
       if ( any( key_min(:) /= key_max(:) ) ) then
          LOG_ERROR("COMM_vars_group_init",*) 'the IDs of the members differ among the processes: ', trim(name)
          do m = 1, n
             LOG_ERROR_CONT(*) 'member, ID (min, max), direction (min, max): ', m, key_min(m), key_max(m), &
                                                                                key_min(n+m), key_max(n+m)
          end do
          call PRC_abort
       end if
       deallocate( key, key_min, key_max )
    end if

    ! not checked: the same in all the processes from here
    if ( n == 0 ) then
       LOG_INFO("COMM_vars_group_init",*) 'Group ', trim(name), ' (grid ID = ', gid_, '): not checked (no member)'
       return
    end if
    if ( any( vids(:) <= COMM_vsize_max ) ) then
       LOG_INFO("COMM_vars_group_init",*) 'Group ', trim(name), ' (grid ID = ', gid_, &
                                          '): not checked (a member is not a persistent variable)'
       return
    end if

    ! local checks
    do m = 1, n
       seq = vids(m) - COMM_vsize_max
       if ( ginfo(gid_)%pc_group(seq) /= 0 ) then
          LOG_ERROR("COMM_vars_group_init",*) 'a member is already in another group: ', trim(name), vids(m), gid_
          LOG_ERROR_CONT(*) 'the other group: ', trim(ginfo(gid_)%grp(ginfo(gid_)%pc_group(seq))%name)
          call PRC_abort
       end if
       ! posted and not waited: its wait would be taken as a wait in a round of the group
       if ( ginfo(gid_)%packbuf_owner( ginfo(gid_)%packid(seq) ) == vids(m) ) then
          LOG_ERROR("COMM_vars_group_init",*) 'a member is in an exchange in progress (posted and not waited): ', &
                                              trim(name), vids(m), gid_
          call PRC_abort
       end if
       do m2 = 1, m - 1
          if ( vids(m2) == vids(m) ) then
             LOG_ERROR("COMM_vars_group_init",*) 'a member is given twice: ', trim(name), vids(m), gid_
             call PRC_abort
          else if ( ginfo(gid_)%packid(vids(m2)-COMM_vsize_max) == ginfo(gid_)%packid(seq) ) then
             LOG_ERROR("COMM_vars_group_init",*) 'two members share the packing buffer of vid: ', trim(name), &
                                                 ginfo(gid_)%packid(seq), gid_
             LOG_ERROR_CONT(*) 'IDs of the members: ', vids(m2), vids(m)
             call PRC_abort
          end if
       end do
    end do

    ig = ginfo(gid_)%grp_num + 1
    if ( ( ig + 1 ) * G_NDIR - 1 > COMM_tag_ub ) then
       LOG_ERROR("COMM_vars_group_init",*) 'message tags of the groups exceed MPI_TAG_UB: number of the groups, MPI_TAG_UB = ', &
                                           ig, COMM_tag_ub
       call PRC_abort
    end if
    if ( .not. allocated( ginfo(gid_)%grp ) ) then
       call COMM_grow_grp( ginfo(gid_)%grp, gid_ )
    else if ( ig > size( ginfo(gid_)%grp ) ) then
       call COMM_grow_grp( ginfo(gid_)%grp, gid_ )
    end if
    ginfo(gid_)%grp_num = ig

    ! not in batch in 2-D: only the N/S halos are exchanged, from and to the variables without
    ! packing, and the packing of the batch costs more than the messages saved (issue #3615)
    if ( COMM_USE_BATCH .and. n >= 2 .and. .not. PRC_TwoD ) then
       state = COMM_PC_GROUP_BATCH
    else
       state = COMM_PC_GROUP_CHECK
    end if

    ginfo(gid_)%grp(ig)%name    = name
    ginfo(gid_)%grp(ig)%state   = state
    ginfo(gid_)%grp(ig)%nmem    = n
    ginfo(gid_)%grp(ig)%nposted = 0
    ginfo(gid_)%grp(ig)%nwaited = 0
    ginfo(gid_)%grp(ig)%arrived = .false.
    ginfo(gid_)%grp(ig)%nreq    = 0
    ginfo(gid_)%grp(ig)%nsend   = 0
    ginfo(gid_)%grp(ig)%nbuf    = 0
    ginfo(gid_)%grp(ig)%host_warned = .false.
    ginfo(gid_)%grp(ig)%req(:)  = MPI_REQUEST_NULL
    allocate( ginfo(gid_)%grp(ig)%seq(n) )
    allocate( ginfo(gid_)%grp(ig)%ids(n) )
    allocate( ginfo(gid_)%grp(ig)%mstat(n) )
    ginfo(gid_)%grp(ig)%mstat(:) = 0
    ginfo(gid_)%grp(ig)%ids(:) = vids(:)
    do m = 1, n
       seq = vids(m) - COMM_vsize_max
       ginfo(gid_)%grp(ig)%seq(m) = seq
       ginfo(gid_)%pc_group(seq) = ig
       ginfo(gid_)%pc_slot (seq) = m
    end do

    if ( state == COMM_PC_GROUP_BATCH ) then
       call COMM_group_init_batch( gid_, ginfo(gid_)%grp(ig), ig, .false. )
       bytes = int( ginfo(gid_)%grp(ig)%nbuf, kind=int64 ) * 2 * COMM_datasize
       LOG_INFO("COMM_vars_group_init",*) 'Group ', trim(name), ' (grid ID = ', gid_, '): batch, members = ', n, &
                                          ', requests = ', ginfo(gid_)%grp(ig)%nreq, ', buffers [byte] = ', bytes
    else
       LOG_INFO("COMM_vars_group_init",*) 'Group ', trim(name), ' (grid ID = ', gid_, '): checked, members = ', n
    end if
    LOG_INFO_CONT(*) 'IDs of the members: ', vids(:)

    return
  end subroutine COMM_vars_group_init

  !-----------------------------------------------------------------------------
  !> Allocate a table of the groups of the grid gid (of persistent variables, or of unbound IDs), or
  !! extend it to twice the size. The request handles are copied as values, and the buffers are not
  !! moved (pointer components)
  subroutine COMM_grow_grp( tbl, gid )
    implicit none

    type(group_t), allocatable, intent(inout) :: tbl(:)
    integer,                    intent(in)    :: gid

    type(group_t), allocatable :: grp(:)
    integer :: nold, n
    !---------------------------------------------------------------------------

    if ( allocated( tbl ) ) then
       nold = size( tbl )
       allocate( grp(nold*2) )
       grp(1:nold) = tbl(1:nold)
       call move_alloc( grp, tbl )
       LOG_INFO("COMM_grow_grp",*) 'The capacity of the groups is extended (grid ID, size): ', gid, nold*2
    else
       nold = 0
       allocate( tbl(4) )
    end if
    do n = nold + 1, size( tbl )
       tbl(n)%req(:) = MPI_REQUEST_NULL
    end do

    return
  end subroutine COMM_grow_grp

  !-----------------------------------------------------------------------------
  !> Elements of a member in the message of each direction of a group (by the direction in which
  !! the message travels: see G_N etc.), offsets of the sections of the directions in the buffers,
  !! and the size of each buffer. A section has the slots of the members one after another, so
  !! that the message of a direction is contiguous. N/S: whole rows (i = IS:IE in 2-D);
  !! W/E: the rows of L2_range_WE; corners: IHALO x JHALO blocks. No W/E and corners with
  !! PRC_TwoD or IHALO = 0 (see pack8_sections). The sections have the largest sizes, independent
  !! of the neighbors
  subroutine G_layout( gid, nmem, elem, off, nbuf )
    implicit none

    integer, intent(in)  :: gid
    integer, intent(in)  :: nmem
    integer, intent(out) :: elem(G_NDIR)
    integer, intent(out) :: off (G_NDIR)
    integer, intent(out) :: nbuf

    integer :: KA, IA, JA, IHALO, JHALO
    integer :: i0, i1, jw0, jw1
    logical :: with_x, has_N, has_S, has_W, has_E
    integer :: emax(G_NDIR)
    integer :: d
    !---------------------------------------------------------------------------

    KA    = ginfo(gid)%KA
    IA    = ginfo(gid)%IA
    JA    = ginfo(gid)%JA
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    call pack8_sections( gid, with_x, has_N, has_S, has_W, has_E, i0, i1 )

    elem(G_N) = KA * ( i1 - i0 + 1 ) * JHALO
    elem(G_S) = elem(G_N)
    emax(G_N) = KA * IA * JHALO
    emax(G_S) = emax(G_N)

    if ( with_x ) then
       call L2_range_WE( gid, jw0, jw1 )
       elem(G_W) = KA * IHALO * ( jw1 - jw0 + 1 )
       emax(G_W) = KA * IHALO * JA
       elem(G_NW) = KA * IHALO * JHALO
       emax(G_NW) = elem(G_NW)
    else
       elem(G_W)  = 0
       emax(G_W)  = 0
       elem(G_NW) = 0
       emax(G_NW) = 0
    end if
    elem(G_E) = elem(G_W)
    emax(G_E) = emax(G_W)
    elem(G_NE:G_SE) = elem(G_NW)
    emax(G_NE:G_SE) = emax(G_NW)

    off(1) = 0
    do d = 2, G_NDIR
       off(d) = off(d-1) + nmem * emax(d-1)
    end do
    nbuf = off(G_NDIR) + nmem * emax(G_NDIR)

    return
  end subroutine G_layout

  !-----------------------------------------------------------------------------
  !> Sections of the packed 8-direction exchange of a grid (the layout 2 and the groups in batch),
  !! for both the requests and the packing: with_x is false with PRC_TwoD or IHALO = 0 (no W/E
  !! halos and no corners), has_* tell the neighbors with which the messages are exchanged (the
  !! corners with the diagonal neighbors, where the neighbors in x and in y exist), and i0:i1 are
  !! the columns of the whole rows in y (the inner columns only in 2-D)
  subroutine pack8_sections( gid, with_x, has_N, has_S, has_W, has_E, i0, i1 )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    integer, intent(in)  :: gid
    logical, intent(out) :: with_x
    logical, intent(out) :: has_N, has_S, has_W, has_E
    integer, intent(out) :: i0, i1
    !---------------------------------------------------------------------------

    with_x = ( .not. PRC_TwoD ) .and. ginfo(gid)%IHALO > 0
    has_N  = PRC_HAS_N
    has_S  = PRC_HAS_S
    has_W  = with_x .and. PRC_HAS_W
    has_E  = with_x .and. PRC_HAS_E

    if ( PRC_TwoD ) then
       i0 = ginfo(gid)%IS
       i1 = ginfo(gid)%IE
    else
       i0 = 1
       i1 = ginfo(gid)%IA
    end if

    return
  end subroutine pack8_sections

  !-----------------------------------------------------------------------------
  !> Offsets of the sections of a member of a group in batch (slot m) in the buffer of the group,
  !! by the neighbor of each direction (see pack8_3D and unpack8_3D): to the neighbor for the
  !! sending buffer, and from the neighbor for the receiving one (the section of the message in
  !! the opposite direction)
  subroutine G_offsets( gid, nmem, m, recv, off )
    implicit none
    integer, intent(in)  :: gid
    integer, intent(in)  :: nmem      !< number of the members
    integer, intent(in)  :: m         !< slot of the member
    logical, intent(in)  :: recv      !< offsets in the receiving buffer
    integer, intent(out) :: off(G_NDIR)

    integer :: elem(G_NDIR), offd(G_NDIR), nbuf
    integer :: d
    !---------------------------------------------------------------------------

    call G_layout( gid, nmem, elem, offd, nbuf )
    do d = 1, G_NDIR
       offd(d) = offd(d) + ( m - 1 ) * elem(d)
    end do

    if ( recv ) then
       off(G_N ) = offd(G_S )
       off(G_S ) = offd(G_N )
       off(G_W ) = offd(G_E )
       off(G_E ) = offd(G_W )
       off(G_NW) = offd(G_SE)
       off(G_NE) = offd(G_SW)
       off(G_SW) = offd(G_NE)
       off(G_SE) = offd(G_NW)
    else
       off(:) = offd(:)
    end if

    return
  end subroutine G_offsets

  !-----------------------------------------------------------------------------
  !> Buffers and persistent requests of a group in batch: one message in each direction with a
  !! neighbor, for all the members (16 requests at most). The tags are those of the directions of
  !! the group, on the communicator of the groups: a neighbor in more than one direction (e.g., the
  !! process itself) is told apart. The communicator is comm_grp for a group of persistent
  !! variables and comm_ugrp for a group of unbound IDs, so that the tables of the two kinds of
  !! groups use the same tags. The buffers must not be associated (they are freed in COMM_group_free)
  subroutine COMM_group_init_batch( gid, grp, ig, unbound )
    use scale_prc, only: &
       PRC_abort
    implicit none

    integer,       intent(in)    :: gid
    type(group_t), intent(inout) :: grp     !< the group (in its table)
    integer,       intent(in)    :: ig      !< number of the group in its table (the tags)
    logical,       intent(in)    :: unbound !< a group of unbound IDs (COMM_vars8_unbound_init)

    integer :: elem(G_NDIR), off(G_NDIR)
    integer :: n, nbuf, tag, ireq, nsend
    integer :: i0, i1
    logical :: with_x, has_N, has_S, has_W, has_E
    logical :: flag
    integer :: i, ierr

    real(RP), pointer, contiguous :: ptr(:)
#ifdef NO_MPI08
    integer        :: comm
#else
    type(MPI_Comm) :: comm
#endif
    !---------------------------------------------------------------------------

    if ( unbound ) then
       comm = ginfo(gid)%comm_ugrp
    else
       comm = ginfo(gid)%comm_grp
    end if

    if ( associated( grp%sendbuf ) .or. associated( grp%recvbuf ) ) then
       LOG_ERROR("COMM_group_init_batch",*) 'the buffers of the group are not freed: grid, group, unbound', gid, ig, unbound
       call PRC_abort
    end if

    n = grp%nmem
    call G_layout( gid, n, elem, off, nbuf )
    grp%nbuf = nbuf

    allocate( grp%sendbuf(nbuf) )
    allocate( grp%recvbuf(nbuf) )
    grp%sendbuf(:) = 0.0_RP
    grp%recvbuf(:) = 0.0_RP
    ptr => grp%sendbuf
    !$acc enter data copyin(ptr)
    ptr => grp%recvbuf
    !$acc enter data copyin(ptr)

    ! the same sections as in the packing (pack8_3D, unpack8_3D)
    call pack8_sections( gid, with_x, has_N, has_S, has_W, has_E, i0, i1 )

    tag   = ig * G_NDIR - 1 ! + direction
    ireq  = 0
    nsend = 0

    !--- receive, from the neighbor opposite to the direction of the message
    ptr => grp%recvbuf
    !$acc host_data use_device(ptr)
    if ( has_S ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_N)+1), n*elem(G_N), COMM_datatype_t, PRC_next(PRC_S), tag+G_N, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_N ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_S)+1), n*elem(G_S), COMM_datatype_t, PRC_next(PRC_N), tag+G_S, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_E ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_W)+1), n*elem(G_W), COMM_datatype_t, PRC_next(PRC_E), tag+G_W, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_W ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_E)+1), n*elem(G_E), COMM_datatype_t, PRC_next(PRC_W), tag+G_E, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_S .and. has_E ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_NW)+1), n*elem(G_NW), COMM_datatype_t, PRC_next(PRC_SE), tag+G_NW, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_S .and. has_W ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_NE)+1), n*elem(G_NE), COMM_datatype_t, PRC_next(PRC_SW), tag+G_NE, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_N .and. has_E ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_SW)+1), n*elem(G_SW), COMM_datatype_t, PRC_next(PRC_NE), tag+G_SW, &
                           comm, grp%req(ireq), ierr )
    end if
    if ( has_N .and. has_W ) then
       ireq = ireq + 1
       call MPI_RECV_INIT( ptr(off(G_SE)+1), n*elem(G_SE), COMM_datatype_t, PRC_next(PRC_NW), tag+G_SE, &
                           comm, grp%req(ireq), ierr )
    end if
    !$acc end host_data

    !--- send
    ptr => grp%sendbuf
    !$acc host_data use_device(ptr)
    if ( has_N ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_N)+1), n*elem(G_N), COMM_datatype_t, PRC_next(PRC_N), tag+G_N, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_N)
    end if
    if ( has_S ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_S)+1), n*elem(G_S), COMM_datatype_t, PRC_next(PRC_S), tag+G_S, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_S)
    end if
    if ( has_W ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_W)+1), n*elem(G_W), COMM_datatype_t, PRC_next(PRC_W), tag+G_W, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_W)
    end if
    if ( has_E ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_E)+1), n*elem(G_E), COMM_datatype_t, PRC_next(PRC_E), tag+G_E, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_E)
    end if
    if ( has_N .and. has_W ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_NW)+1), n*elem(G_NW), COMM_datatype_t, PRC_next(PRC_NW), tag+G_NW, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_NW)
    end if
    if ( has_N .and. has_E ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_NE)+1), n*elem(G_NE), COMM_datatype_t, PRC_next(PRC_NE), tag+G_NE, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_NE)
    end if
    if ( has_S .and. has_W ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_SW)+1), n*elem(G_SW), COMM_datatype_t, PRC_next(PRC_SW), tag+G_SW, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_SW)
    end if
    if ( has_S .and. has_E ) then
       ireq = ireq + 1
       call MPI_SEND_INIT( ptr(off(G_SE)+1), n*elem(G_SE), COMM_datatype_t, PRC_next(PRC_SE), tag+G_SE, &
                           comm, grp%req(ireq), ierr )
       nsend = nsend + n*elem(G_SE)
    end if
    !$acc end host_data

    grp%nreq  = ireq
    grp%nsend = nsend

    ! to finish initial processes of MPI
    do i = 1, 32
       call MPI_TESTALL( ireq, grp%req(1:ireq), flag, MPI_STATUSES_IGNORE, ierr )
    enddo

    return
  end subroutine COMM_group_init_batch

  !-----------------------------------------------------------------------------
  !> Free the requests and the buffers of a group, and reset its entry (COMM_pc_free for the groups
  !! of persistent variables, COMM_finalize for the groups of unbound IDs)
  subroutine COMM_group_free( grp )
    implicit none

    type(group_t), intent(inout) :: grp

    real(RP), pointer, contiguous :: ptr(:)
    integer :: i, ierr
    !---------------------------------------------------------------------------

    do i = 1, grp%nreq
       if ( grp%req(i) /= MPI_REQUEST_NULL ) then
          call MPI_REQUEST_FREE( grp%req(i), ierr )
       end if
    end do
    grp%req(:) = MPI_REQUEST_NULL

    if ( associated( grp%sendbuf ) ) then
       ptr => grp%sendbuf
       !$acc exit data delete(ptr)
       deallocate( grp%sendbuf )
    end if
    if ( associated( grp%recvbuf ) ) then
       ptr => grp%recvbuf
       !$acc exit data delete(ptr)
       deallocate( grp%recvbuf )
    end if
    nullify( grp%sendbuf, grp%recvbuf )

    if ( allocated( grp%seq   ) ) deallocate( grp%seq   )
    if ( allocated( grp%ids   ) ) deallocate( grp%ids   )
    if ( allocated( grp%mstat ) ) deallocate( grp%mstat )
    if ( allocated( grp%addr  ) ) deallocate( grp%addr  )
    if ( allocated( grp%pbuf  ) ) deallocate( grp%pbuf  )
    grp%batch_req = .true.
    grp%host_warned = .false.
    grp%name    = ''
    grp%state   = COMM_PC_GROUP_NONE
    grp%nmem    = 0
    grp%nposted = 0
    grp%nwaited = 0
    grp%arrived = .false.
    grp%nreq    = 0
    grp%nsend   = 0
    grp%nbuf    = 0
    grp%post_seq   = 0
    grp%post_nsend = 0

    return
  end subroutine COMM_group_free

  !-----------------------------------------------------------------------------
  !> A member of a group is posted (vars_3D_mpi_pc, COMM_ub_post): the round of the group is checked and counted
  subroutine COMM_group_post( grp, m, gid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    type(group_t), intent(inout) :: grp !< group of the member
    integer,       intent(in)    :: m   !< slot of the member
    integer,       intent(in)    :: gid
    !---------------------------------------------------------------------------

    if ( grp%mstat(m) /= 0 ) then
       LOG_ERROR("COMM_vars8_3D",*) 'a member of the group is posted again before all the members are waited: ', &
                                    trim(grp%name)
       LOG_ERROR_CONT(*) 'grid, ID posted, members posted, members waited: ', gid, grp%ids(m), &
                         grp%nposted, grp%nwaited
       call PRC_abort
    end if

    grp%mstat(m) = 1
    grp%nposted = grp%nposted + 1
    if ( grp%nmem > 1 ) then
       if ( grp%nposted == 1 ) COMM_grp_posting = COMM_grp_posting + 1
       if ( grp%nposted == grp%nmem ) COMM_grp_posting = COMM_grp_posting - 1
    end if

    return
  end subroutine COMM_group_post

  !-----------------------------------------------------------------------------
  !> A member of a group is waited (wait_3D_mpi_pc, COMM_ub_wait): the round ends when all the members are waited
  subroutine COMM_group_waited( grp, m )
    implicit none

    type(group_t), intent(inout) :: grp !< group of the member
    integer,       intent(in)    :: m   !< slot of the member
    !---------------------------------------------------------------------------

    grp%mstat(m) = 2
    grp%nwaited = grp%nwaited + 1
    if ( grp%nwaited == grp%nmem ) then
       grp%mstat(:) = 0
       grp%nposted = 0
       grp%nwaited = 0
       grp%arrived = .false.
    end if

    return
  end subroutine COMM_group_waited

  !-----------------------------------------------------------------------------
  !> COMM_wait while the posts of a group are not complete (COMM_grp_posting > 0): abort if the
  !! exchange waited is that of a member of such a group of persistent variables
  !! (COMM_group_wait_abort). Not for an ID of COMM_vars8_unbound_init (see COMM_ub_wait_check)
  subroutine COMM_group_wait_check( routine_name, vid, gid )
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: vid
    integer,          intent(in) :: gid

    integer :: ig
    !---------------------------------------------------------------------------

    ig = 0
    if ( COMM_id_kind( vid ) == ID_PERS .and. COMM_USE_MPI_PC ) then ! vid is checked (COMM_check_vid)
       ig = ginfo(gid)%pc_group(vid-COMM_vsize_max)
    end if

    ! an exchange outside the groups may be waited
    if ( ig == 0 ) return

    call COMM_group_wait_abort( routine_name, ginfo(gid)%grp(ig), vid, gid )

    return
  end subroutine COMM_group_wait_check

  !-----------------------------------------------------------------------------
  !> COMM_wait of a member of a group (ID vid): abort if the posts of the group are not complete,
  !! with the group and the members not posted
  subroutine COMM_group_wait_abort( routine_name, grp, vid, gid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    type(group_t),    intent(in) :: grp !< group of the member
    integer,          intent(in) :: vid
    integer,          intent(in) :: gid

    integer :: g, m
    !---------------------------------------------------------------------------

    ! an exchange of a group with posts not complete may not be waited; the others may (at the same
    ! place in all the processes: see COMM_vars_group_init)
    if ( grp%nposted == 0 .or. grp%nposted == grp%nmem ) return

    LOG_ERROR(routine_name,*) 'a member of the group is waited before all its members are posted: ', &
                              trim(grp%name)
    LOG_ERROR_CONT(*) 'grid, ID waited: ', gid, vid
    do m = 1, grp%nmem
       if ( grp%mstat(m) == 0 ) then
          LOG_ERROR_CONT(*) 'ID of a member not posted: ', grp%ids(m)
       end if
    end do
    do g = 1, COMM_gid
       do m = 1, ginfo(g)%grp_num
          if ( ginfo(g)%grp(m)%nposted > 0 .and. ginfo(g)%grp(m)%nposted < ginfo(g)%grp(m)%nmem ) then
             LOG_ERROR_CONT(*) 'group with posts not complete (name, grid, members posted, members): ', &
                               trim(ginfo(g)%grp(m)%name), g, ginfo(g)%grp(m)%nposted, ginfo(g)%grp(m)%nmem
          end if
       end do
       do m = 1, ginfo(g)%ugrp_num
          if ( ginfo(g)%ugrp(m)%nposted > 0 .and. ginfo(g)%ugrp(m)%nposted < ginfo(g)%ugrp(m)%nmem ) then
             LOG_ERROR_CONT(*) 'group of unbound IDs with posts not complete (name, grid, members posted, members): ', &
                               trim(ginfo(g)%ugrp(m)%name), g, ginfo(g)%ugrp(m)%nposted, ginfo(g)%ugrp(m)%nmem
          end if
       end do
    end do
    call PRC_abort

    return
  end subroutine COMM_group_wait_abort

  !-----------------------------------------------------------------------------
  !> Post of a member of a group in batch (slot m, after COMM_group_post): the member is packed into
  !! its slot, and all the messages of the group are started when its last member is posted. This is
  !! decided by the group, not by the layout of the grid (a grid with PRC_TwoD and IHALO > 0 does
  !! not use the layout 2). With a limit of the sends in progress, the caller queues the group and
  !! completes the oldest exchanges (COMM_queued_grp) after the return, when started is .true.: the
  !! queue reaches the group through ginfo, which is not allowed while it is associated with grp
  subroutine COMM_group_pack_start( var, gid, grp, m, started )
    implicit none

    integer,       intent(in)    :: gid
    real(RP),      intent(in)    :: var(ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    type(group_t), intent(inout) :: grp     !< group of the member
    integer,       intent(in)    :: m       !< slot of the member
    logical,       intent(out)   :: started !< the messages of the group are started

    integer :: off(G_NDIR) ! offsets of the sections of the member
    logical :: var_dev     ! the member is on the device
    integer :: ierr
    !---------------------------------------------------------------------------

    call G_offsets( gid, grp%nmem, m, .false., off )
    call pack8_3D( ginfo(gid)%KA, ginfo(gid)%IA, ginfo(gid)%IS, ginfo(gid)%IE, &
                   ginfo(gid)%JA, ginfo(gid)%JS, ginfo(gid)%JE,                &
                   ginfo(gid)%IHALO, ginfo(gid)%JHALO,                         &
                   var, grp%sendbuf, grp%nbuf,                                 &
                   gid, .true., off, var_dev_out=var_dev                       )
#ifdef _OPENACC
    ! a member not on the device (possible with an ID of COMM_vars8_unbound_init) is copied whole
    ! for the kernels of the packing and the unpacking (issue #3632): written once for each group
    ! (in each process that posts such a member), from the query of pack8_3D
    if ( .not. var_dev .and. .not. grp%host_warned ) then
       LOG_WARN("COMM_vars8_3D",*) 'an array not on the device is exchanged in the group in batch: ', trim(grp%name)
       LOG_WARN_CONT(*) '(the whole array is copied between the host and the device at each post and wait; ', &
                        'written once for each group)'
       grp%host_warned = .true.
    end if
#endif
    if ( grp%nposted == grp%nmem ) then
       ! the packing kernels of all the members are waited once, before the messages are started
       ! (COMM_pack of pack8_3D is the time to queue the kernel only)
#ifdef _OPENACC
       call PROF_rapstart('COMM_pack_wait', 3)
       call COMM_acc_wait
       call PROF_rapend  ('COMM_pack_wait', 3)
#endif
       call PROF_rapstart('COMM_mpi_post', 3)
       call MPI_STARTALL( grp%nreq, grp%req(1:grp%nreq), ierr )
       call COMM_posted_grp( gid, grp )
       call PROF_rapend  ('COMM_mpi_post', 3)
       started = .true.
    else
       started = .false.
    end if

    return
  end subroutine COMM_group_pack_start

  !-----------------------------------------------------------------------------
  !> Wait of a member of a group in batch (slot m, before COMM_group_waited): all the messages of
  !! the group are waited at the first wait of the round, and the member is unpacked from its slot
  subroutine COMM_group_wait_unpack( var, gid, grp, m, rapname, async )
    implicit none

    integer,          intent(in)    :: gid
    real(RP),         intent(inout) :: var(ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    type(group_t),    intent(inout) :: grp     !< group of the member
    integer,          intent(in)    :: m       !< slot of the member
    character(len=*), intent(in)    :: rapname !< PROF item of the data size of the group (that of its members)
    logical,          intent(in), optional :: async !< the unpacking may be left in the queue (default: .false.)

    integer :: off(G_NDIR) ! offsets of the sections of the member
    integer :: ierr
    !---------------------------------------------------------------------------

    if ( .not. grp%arrived ) then
       call COMM_waited_grp( grp )
       call PROF_rapstart('COMM_mpi_wait', 3)
       call MPI_WAITALL( grp%nreq,             &
                         grp%req(1:grp%nreq),  &
                         MPI_STATUSES_IGNORE,  &
                         ierr                  )
       call PROF_rapend  ('COMM_mpi_wait', 3)
       call count_bytes( rapname, 'COMM_mpi_wait', grp%nsend )
       grp%arrived = .true.
    end if
    call G_offsets( gid, grp%nmem, m, .true., off )
    call unpack8_3D( ginfo(gid)%KA, ginfo(gid)%IA, ginfo(gid)%IS, ginfo(gid)%IE, &
                     ginfo(gid)%JA, ginfo(gid)%JS, ginfo(gid)%JE,                &
                     ginfo(gid)%IHALO, ginfo(gid)%JHALO,                         &
                     var, grp%recvbuf, grp%nbuf,                                 &
                     gid, .true., off, async                                     )

    return
  end subroutine COMM_group_wait_unpack

  !-----------------------------------------------------------------------------
  !> Kind of an ID given to an exchange or a wait: ID_INVALID (below 1), ID_VID (1 to
  !! COMM_vsize_max: the vid of a packing buffer), ID_PERS (above it and below COMM_UID_BASE: a
  !! persistent variable), ID_UNBOUND (an ID of COMM_vars8_unbound_init). The ID is checked further by COMM_check_vid or COMM_ub_lookup
  elemental function COMM_id_kind( vid ) result(idk)
    implicit none
    integer, intent(in) :: vid
    integer :: idk
    !---------------------------------------------------------------------------

    if ( vid >= COMM_UID_BASE ) then
       idk = ID_UNBOUND
    else if ( vid > COMM_vsize_max ) then
       idk = ID_PERS
    else if ( vid >= 1 ) then
       idk = ID_VID
    else
       idk = ID_INVALID
    end if

    return
  end function COMM_id_kind

  !-----------------------------------------------------------------------------
  !> The groups of unbound IDs (COMM_vars8_unbound_init) may be in batch: the condition of their
  !! communicator (COMM_regist, COMM_finalize), which only COMM_setup changes (COMM_USE_MPI_PC is
  !! .false. with one-sided communication)
  function COMM_ugrp_batch() result(used)
    implicit none
    logical :: used
    !---------------------------------------------------------------------------

    used = COMM_USE_MPI_PC .and. COMM_USE_BATCH .and. COMM_USE_NONPC_BATCH

    return
  end function COMM_ugrp_batch

  !-----------------------------------------------------------------------------
  !> The ID of COMM_vars8_unbound_init of the number u on the grid gid, in the current generation
  function COMM_uid( gid, u ) result(vid)
    implicit none
    integer, intent(in) :: gid
    integer, intent(in) :: u
    integer :: vid
    !---------------------------------------------------------------------------

    vid = COMM_UID_BASE + ( ( gid - 1 ) * COMM_UID_NGEN + COMM_ugen ) * COMM_UID_USHIFT + u

    return
  end function COMM_uid

  !-----------------------------------------------------------------------------
  !> Allocate the table of the unbound IDs of the grid (16 at first), or extend it to twice the size
  !! or more, to n IDs at least
  subroutine COMM_grow_uid( gid, n )
    implicit none
    integer, intent(in) :: gid
    integer, intent(in) :: n

    integer, allocatable :: grp(:), slot(:)
    integer :: nold, nnew
    !---------------------------------------------------------------------------

    nold = 0
    if ( allocated( ginfo(gid)%uid_grp ) ) nold = size( ginfo(gid)%uid_grp )
    nnew = max( nold * 2, n, 16 )

    allocate( grp(nnew), slot(nnew) )
    grp (:) = 0
    slot(:) = 0
    if ( nold > 0 ) then
       grp (1:nold) = ginfo(gid)%uid_grp (1:nold)
       slot(1:nold) = ginfo(gid)%uid_slot(1:nold)
    end if
    call move_alloc( grp,  ginfo(gid)%uid_grp  )
    call move_alloc( slot, ginfo(gid)%uid_slot )

    return
  end subroutine COMM_grow_uid

  !-----------------------------------------------------------------------------
  !> Check an ID of COMM_vars8_unbound_init (COMM_id_kind is ID_UNBOUND) given with the grid gid,
  !! and return its group ig and its slot m: it must be of the grid, of the current setup (an ID of
  !! an earlier setup is stale, unless it is exactly a multiple of COMM_UID_NGEN setups earlier),
  !! and declared
  subroutine COMM_ub_lookup( routine_name, vid, gid, ig, m )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in)  :: routine_name
    integer,          intent(in)  :: vid
    integer,          intent(in)  :: gid
    integer,          intent(out) :: ig
    integer,          intent(out) :: m

    integer :: r, u, q, gen, g
    !---------------------------------------------------------------------------

    r   = vid - COMM_UID_BASE
    u   = mod( r, COMM_UID_USHIFT )
    q   = r / COMM_UID_USHIFT
    gen = mod( q, COMM_UID_NGEN )
    g   = q / COMM_UID_NGEN + 1

    if ( g /= gid ) then
       LOG_ERROR(routine_name,*) 'vid is invalid: an unbound ID of another grid (COMM_vars8_unbound_init): ', vid
       LOG_ERROR_CONT(*) 'grid of the ID, grid given: ', g, gid
       call PRC_abort
    else if ( gen /= COMM_ugen ) then
       LOG_ERROR(routine_name,*) 'vid is invalid: an unbound ID of an earlier COMM_setup (stale): ', vid, gid
       LOG_ERROR_CONT(*) '(the IDs of COMM_vars8_unbound_init live until COMM_finalize; declare the group again)'
       LOG_ERROR_CONT(*) 'setup of the ID, current setup (modulo 128): ', gen, COMM_ugen
       call PRC_abort
    else if ( u < 1 .or. u > ginfo(gid)%uid_num ) then
       LOG_ERROR(routine_name,*) 'vid is invalid: the unbound ID is not declared (COMM_vars8_unbound_init): ', vid, gid
       call PRC_abort
    end if

    ig = ginfo(gid)%uid_grp (u)
    m  = ginfo(gid)%uid_slot(u)

    return
  end subroutine COMM_ub_lookup

  !-----------------------------------------------------------------------------
  !> Post of a member of a group of unbound IDs (COMM_vars8 of a 3-D array, after the checks of the
  !! grid and the size): the round of the group is checked, and the member is packed into the
  !! buffer of the group in batch, or exchanged alone with a packing buffer chosen here (see
  !! COMM_vars8_unbound_init). The exchange is counted in COMM_vars also in batch (as the
  !! non-persistent exchanges), so that its calls and its data size do not move between the items
  !! with COMM_USE_NONPC_BATCH
  subroutine COMM_ub_post( var, vid, gid, addr )
    use scale_prc, only: &
       PRC_abort
    implicit none

    real(RP),            intent(inout) :: var(:,:,:)
    integer,             intent(in)    :: vid
    integer,             intent(in)    :: gid
    integer(c_intptr_t), intent(in)    :: addr !< address of the array

    integer :: ig, m, pid, p
    logical :: started
    !---------------------------------------------------------------------------

    call COMM_ub_lookup( "COMM_vars8_3D", vid, gid, ig, m )
    call COMM_group_post( ginfo(gid)%ugrp(ig), m, gid )
    ginfo(gid)%ugrp(ig)%addr(m) = addr

    if ( ginfo(gid)%ugrp(ig)%state == COMM_PC_GROUP_BATCH ) then
       call PROF_rapstart('COMM_vars', 2)
       call COMM_group_pack_start( var, gid, ginfo(gid)%ugrp(ig), m, started )
       if ( started ) call COMM_queued_grp( gid, Q_UGRP, ig )
       call PROF_rapend  ('COMM_vars', 2)
       return
    end if

    ! exchanged alone
    if ( COMM_USE_MPI_ONESIDED ) then
       ! the windows of the buffer must be the same in all the processes: fixed by the slot
       pid = COMM_vsize_max - m + 1
    else
       ! the first buffer not in use from the top: it may differ among the processes (the tags are
       ! those of the ID)
       pid = 0
       do p = COMM_vsize_max, 1, -1
          if ( ginfo(gid)%packbuf_owner(p) == 0 ) then
             pid = p
             exit
          end if
       end do
       if ( pid == 0 ) then
          LOG_ERROR("COMM_vars8_3D",*) 'no packing buffer is free for the exchange of the unbound ID: ', vid, gid, &
                                       trim(ginfo(gid)%ugrp(ig)%name)
          LOG_ERROR_CONT(*) '(all the vids 1 to COMM_vsize_max are in use: set COMM_vsize_max of PARAM_COMM_CARTESC to ', &
                            COMM_vsize_max + 1, ' or more)'
          call PRC_abort
       end if
    end if
    call COMM_packbuf_acquire( "COMM_vars8_3D", gid, pid, vid, 3, addr )
    ginfo(gid)%ugrp(ig)%pbuf(m) = pid

    call PROF_rapstart('COMM_vars', 2)
    call COMM_acc_wait
    if ( COMM_USE_MPI_ONESIDED ) then
       call vars8_3D_mpi_onesided(var, gid, pid)
    else
       call vars8_3D_nonpc(var, gid, pid, COMM_tag_base( COMM_vsize_max + ginfo(gid)%ugrp(ig)%seq(m) ))
    end if
    call PROF_rapend  ('COMM_vars', 2)

    return
  end subroutine COMM_ub_post

  !-----------------------------------------------------------------------------
  !> Checks of the wait of a member of a group of unbound IDs (COMM_wait of a 3-D array, after the
  !! checks of the grid and the size): its group ig and slot m are returned. The posts of the group
  !! must be complete, the member posted and not waited, and the array that posted; the packing
  !! buffer of a member exchanged alone is released
  subroutine COMM_ub_wait_check( routine_name, vid, gid, addr, ig, m )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*),    intent(in)  :: routine_name
    integer,             intent(in)  :: vid
    integer,             intent(in)  :: gid
    integer(c_intptr_t), intent(in)  :: addr !< address of the array
    integer,             intent(out) :: ig
    integer,             intent(out) :: m
    !---------------------------------------------------------------------------

    call COMM_ub_lookup( routine_name, vid, gid, ig, m )
    if ( COMM_grp_posting > 0 ) call COMM_group_wait_abort( routine_name, ginfo(gid)%ugrp(ig), vid, gid )

    associate( grp => ginfo(gid)%ugrp(ig) )
    if ( grp%mstat(m) /= 1 ) then
       LOG_ERROR(routine_name,*) 'wait without a matching post: the member of the group of unbound IDs is not posted, ', &
                                 'or waited already: ', trim(grp%name)
       LOG_ERROR_CONT(*) 'grid, ID waited, state of the member: ', gid, vid, grp%mstat(m)
       call PRC_abort
    else if ( grp%nposted /= grp%nmem ) then ! with COMM_grp_posting > 0 (two or more members)
       LOG_ERROR(routine_name,*) 'the round of the group is not in the state of a wait: ', trim(grp%name)
       LOG_ERROR_CONT(*) 'grid, ID waited, members posted, members: ', gid, vid, grp%nposted, grp%nmem
       call PRC_abort
    else if ( grp%addr(m) /= addr ) then
       LOG_ERROR(routine_name,*) 'the array waited is not the array posted with this ID', vid, gid
       call PRC_abort
    end if
    if ( grp%state /= COMM_PC_GROUP_BATCH ) then
       call COMM_packbuf_release( routine_name, gid, grp%pbuf(m), vid, 3, addr )
    end if
    end associate

    return
  end subroutine COMM_ub_wait_check

  !-----------------------------------------------------------------------------
  !> Wait of a member of a group of unbound IDs (after COMM_ub_wait_check): the member is unpacked
  !! from the buffer of the group in batch, or its exchange alone is waited with its packing buffer
  subroutine COMM_ub_wait( var, gid, ig, m )
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: ig
    integer,  intent(in)    :: m

    integer :: pid
    !---------------------------------------------------------------------------

    if ( ginfo(gid)%ugrp(ig)%state == COMM_PC_GROUP_BATCH ) then
       call COMM_group_wait_unpack( var, gid, ginfo(gid)%ugrp(ig), m, 'COMM_wait' )
    else
       pid = ginfo(gid)%ugrp(ig)%pbuf(m)
       ginfo(gid)%ugrp(ig)%pbuf(m) = 0
       if ( COMM_USE_MPI_ONESIDED ) then
          call wait_3D_mpi_onesided(var, gid, pid)
       else
          call wait_3D_mpi(var, gid, pid)
       end if
    end if
    ginfo(gid)%ugrp(ig)%addr(m) = 0
    call COMM_group_waited( ginfo(gid)%ugrp(ig), m )

    return
  end subroutine COMM_ub_wait

  !-----------------------------------------------------------------------------
  !> Register a variable for persistent communication (COMM_vars_init, COMM_vars8_init, COMM_vars_EN_init)
  subroutine COMM_pc_regist( routine_name, varname, var, vid, gid, ndir )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in)    :: routine_name
    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID
    integer,          intent(in), optional :: gid
    integer,          intent(in)    :: ndir       !< 8: 8-direction exchange, 4: 4-direction exchange, 2: EN exchange

    integer :: gid_
    integer :: vars_id
    !---------------------------------------------------------------------------

    COMM_CHECK_CONTIGUOUS(routine_name,var)

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ < 1 .or. gid_ > COMM_gid ) then
       LOG_ERROR(routine_name,*) 'gid is invalid', gid_, COMM_gid
       call PRC_abort
    end if

    ! before the returns below: also with one-sided communication and arrays not on the device
    call COMM_check_size_3D( routine_name, vid, gid_, size(var,1), size(var,2), size(var,3) )

    if ( vid < 1 .or. vid > COMM_vsize_max ) then
       LOG_ERROR(routine_name,*) 'vid is invalid', vid, COMM_vsize_max, gid_
       call PRC_abort
    end if

    if ( .not. COMM_USE_MPI_PC ) return
#ifdef _OPENACC
    if ( .not. acc_is_present(var) ) return
#endif

    call PROF_rapstart('COMM_init_pers', 2)

    ginfo(gid_)%vars_num = ginfo(gid_)%vars_num + 1
    if ( ginfo(gid_)%vars_num > size(ginfo(gid_)%packid) ) call COMM_grow_pc( gid_ )

    vars_id = ginfo(gid_)%vars_num
    ginfo(gid_)%packid(vars_id) = vid
    ginfo(gid_)%pc_addr(vars_id) = COMM_address( var )
    ginfo(gid_)%pc_ndir(vars_id) = ndir

    if ( COMM_tag_base( vars_id ) + COMM_tag_width - 1 > COMM_tag_ub ) then
       LOG_ERROR(routine_name,*) 'message tags exceed MPI_TAG_UB: sequential number, MPI_TAG_UB = ', vars_id, COMM_tag_ub
       call PRC_abort
    end if

    if ( ndir == 8 .and. ginfo(gid_)%pc_layout2 ) then
       call vars8_init_mpi_pc_L2(var, gid_, vars_id, vid)
    else if ( ndir == 8 ) then
       call vars8_init_mpi_pc(var, gid_, vars_id, vid)
    else if ( ndir == 4 ) then
       call vars_init_mpi_pc(var, gid_, vars_id, vid)
    else
       call varsEN_init_mpi_pc(var, gid_, vars_id, vid)
    end if

    vid = vars_id + COMM_vsize_max

    LOG_INFO(routine_name,'(1x,A,I3.3,A,I0,2A)') 'Initialize variable (grid ID = ', gid_, '): ID = ', vid, &
                                                                               ', name = ', trim(varname)

    call PROF_rapend  ('COMM_init_pers', 2)

    return
  end subroutine COMM_pc_regist

  !-----------------------------------------------------------------------------
  !> Free the persistent requests of all the persistent variables of the grid and reset their
  !! slots (COMM_vars_finalize, COMM_finalize). The tables keep their capacity.
  subroutine COMM_pc_free( routine_name, gid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: gid

    integer :: nvars
    integer :: i, n, ierr
    !---------------------------------------------------------------------------

    if ( .not. COMM_USE_MPI_PC ) return
    nvars = ginfo(gid)%vars_num
    if ( nvars == 0 ) return

    ! a round of a group in progress (some members are posted, and not all are waited). A member
    ! posted and not waited is also found by the check below; this one names the group
    do n = 1, ginfo(gid)%grp_num
       if ( ginfo(gid)%grp(n)%nposted > 0 ) then
          LOG_ERROR(routine_name,*) 'a round of the group is in progress at the release: ', trim(ginfo(gid)%grp(n)%name)
          LOG_ERROR_CONT(*) 'grid, members posted, members waited: ', gid, ginfo(gid)%grp(n)%nposted, ginfo(gid)%grp(n)%nwaited
          call PRC_abort
       end if
    end do

    ! a persistent exchange posted and not waited: its requests are still active. An exchange of an
    ! ID of COMM_vars8_unbound_init may be in progress: its group is not released here
    if ( any( COMM_id_kind( ginfo(gid)%packbuf_owner(:) ) == ID_PERS ) ) then
       LOG_ERROR(routine_name,*) 'a persistent exchange is still active at the release: grid', gid
       LOG_ERROR_CONT(*) '(posted without COMM_wait before ', trim(routine_name), ')'
       do i = 1, COMM_vsize_max
          if ( COMM_id_kind( ginfo(gid)%packbuf_owner(i) ) == ID_PERS ) then
             LOG_ERROR_CONT(*) 'vid of the packing buffer, ID posted: ', i, ginfo(gid)%packbuf_owner(i)
          end if
       end do
       call PRC_abort
    end if

    ! the groups: their lifetime is that of the members
    do n = 1, ginfo(gid)%grp_num
       call COMM_group_free( ginfo(gid)%grp(n) )
    end do
    if ( ginfo(gid)%grp_num > 0 ) then
       LOG_INFO(routine_name,*) 'Release the groups (grid ID, number): ', gid, ginfo(gid)%grp_num
    end if
    ginfo(gid)%grp_num = 0

    do n = 1, nvars
       do i = 1, ginfo(gid)%nreq_MAX+1
          if ( ginfo(gid)%preq_list(i,n) /= MPI_REQUEST_NULL ) then
             call MPI_REQUEST_FREE( ginfo(gid)%preq_list(i,n), ierr )
          end if
       end do
    end do

    ginfo(gid)%packid   (  1:nvars) = 0
    ginfo(gid)%pc_addr  (  1:nvars) = 0
    ginfo(gid)%pc_ndir  (  1:nvars) = 0
    ginfo(gid)%pc_group (  1:nvars) = 0
    ginfo(gid)%pc_slot  (  1:nvars) = 0
    ginfo(gid)%preq_cnt (  1:nvars) = -1
    ginfo(gid)%psend_cnt(  1:nvars) = 0
    ginfo(gid)%preq_list(:,1:nvars) = MPI_REQUEST_NULL
    ginfo(gid)%vars_num = 0

    LOG_INFO(routine_name,*) 'Release the persistent variables (grid ID, number): ', gid, nvars

    return
  end subroutine COMM_pc_free

  !-----------------------------------------------------------------------------
  subroutine vars_init_mpi_pc(var, gid, seqid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: seqid
    integer,  intent(in) :: vid

    integer :: ireq, tag, ierr
    integer :: nsend
    logical :: flag

    integer :: KA
    integer :: JA, JS, JE, JHALO

    integer :: nreq
    integer :: i

#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif

    tag  = COMM_tag_base( seqid )
    ireq = 1
    nsend = 0

    KA    = ginfo(gid)%KA
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    !$acc host_data use_device(var)

    ! register whole array to inner table of MPI and/or lower library
    ! otherwise a lot of sub small segments would be registered
    call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype_t,                 &
                        MPI_PROC_NULL, tag, ginfo(gid)%comm_pc,                 &
                        ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,seqid), ierr )

    !--- From 4-Direction HALO communicate
    ! From S
    if ( PRC_HAS_S ) then
       call MPI_RECV_INIT( var(:,:,1:JS-1), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                        &
                           PRC_next(PRC_S), tag+1, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
       ireq = ireq + 1
    end if
    ! From N
    if ( PRC_HAS_N ) then
       call MPI_RECV_INIT( var(:,:,JE+1:JA), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                       &
                           PRC_next(PRC_N), tag+2, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
       ireq = ireq + 1
    end if
    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
       !$acc host_data use_device(ptr)
#endif

       ! From E
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_RECV_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#endif
                              PRC_next(PRC_E), tag+3, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          ireq = ireq + 1
       end if
       ! From W
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_RECV_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#endif
                              PRC_next(PRC_W), tag+4, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if

    !--- To 4-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
       !$acc host_data use_device(ptr)
#endif
       ! To W HALO
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_SEND_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#endif
                              PRC_next(PRC_W), tag+3, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
       end if
       ! To E HALO
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_SEND_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#endif
                              PRC_next(PRC_E), tag+4, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if
    ! To N HALO
    if ( PRC_HAS_N ) then
       call MPI_SEND_INIT( var(:,:,JE-JHALO+1:JE), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                 &
                           PRC_next(PRC_N), tag+1, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
       ireq = ireq + 1
    end if
    ! To S HALO
    if ( PRC_HAS_S ) then
       call MPI_SEND_INIT( var(:,:,JS:JS+JHALO-1), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                 &
                           PRC_next(PRC_S), tag+2, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
       ireq = ireq + 1
    end if

    ginfo(gid)%preq_cnt(seqid) = ireq - 1
    ginfo(gid)%psend_cnt(seqid) = nsend

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(seqid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,seqid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    !$acc end host_data

    return
  end subroutine vars_init_mpi_pc

  subroutine vars8_init_mpi_pc(var, gid, seqid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: seqid
    integer,  intent(in) :: vid

    integer :: ireq, tag, tagc
    integer :: ierr
    integer :: nsend
    logical :: flag

    integer :: KA
    integer :: IS, IE, IHALO
    integer :: JA, JS, JE, JHALO

    integer :: nreq
    integer :: i, j

#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif

    KA    = ginfo(gid)%KA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    tag  = COMM_tag_base( seqid )
    ireq = 1
    nsend = 0

    !$acc host_data use_device(var)

    ! register whole array to inner table of MPI and/or lower library
    ! otherwise a lot of sub small segments would be registered
    call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype_t,                 &
                        MPI_PROC_NULL, tag, ginfo(gid)%comm_pc,                 &
                        ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,seqid), ierr )


    if ( COMM_IsAllPeriodic ) then ! periodic condition

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          tagc = 0
          do j = 1, JS-1
             call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                               &
                                 PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From SW
          tagc = 10
          do j = 1, JS-1
             call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                   &
                                  PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From NE
          tagc = 20
          do j = JE+1, JA
             call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                               &
                                 PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From NW
          tagc = 30
          do j = JE+1, JE+JHALO
             call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                  &
                                 PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From E
          tagc = 60
#ifdef _OPENACC
          ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
          !$acc host_data use_device(ptr)
          call MPI_RECV_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
          call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                              PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          ireq = ireq + 1
          ! From W
          tagc = 70
#ifdef _OPENACC
          call MPI_RECV_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
          call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                              PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          !$acc end host_data
          ireq = ireq + 1
       end if
       ! From S
       tagc = 40
       do j = 1, JS-1
          call MPI_RECV_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                               &
                              PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          ireq = ireq + 1
          tagc = tagc + 1
       enddo
       ! From N
       tagc = 50
       do j = JE+1, JA
          call MPI_RECV_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                               &
                              PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          ireq = ireq + 1
          tagc = tagc + 1
       enddo

       !--- To 8-Direction HALO communicate
       ! To N HALO
       tagc = 40
       do j = JE-JHALO+1, JE
          call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                          PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
          ireq = ireq + 1
          tagc = tagc + 1
       enddo
       ! To S HALO
       tagc = 50
       do j = JS, JS+JHALO-1
          call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                          PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
          ireq = ireq + 1
          tagc = tagc + 1
       enddo
       if ( .not. PRC_TwoD ) then
          ! To W HALO
          tagc = 60
#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
          call MPI_SEND_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                              PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
          ! To E HALO
          tagc = 70
#ifdef _OPENACC
          call MPI_SEND_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                              PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          !$acc end host_data
          ireq = ireq + 1
          ! To NW HALO
          tagc = 0
          do j = JE-JHALO+1, JE
             call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                 PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To NE HALO
          tagc = 10
          do j = JE-JHALO+1, JE
             call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                 PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To SW HALO
          tagc = 20
          do j = JS, JS+JHALO-1
             call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                 PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To SE HALO
          tagc = 30
          do j = JS, JS+JHALO-1
             call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                 PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       end if

    else ! non-periodic condition

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                               &
                                    PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From SW
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                  &
                                    PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From NE
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                               &
                                    PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From NW
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                  &
                                    PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_RECV_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
#ifdef _OPENACC
          ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
          !$acc host_data use_device(ptr)
#endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 60
#ifdef _OPENACC
             call MPI_RECV_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
             call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                                 PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 70
#ifdef _OPENACC
             call MPI_RECV_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
             call MPI_RECV_INIT( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                                 PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
          endif
          !$acc end host_data
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 40
          do j = 1, JS-1
             call MPI_RECV_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 50
          do j = JE+1, JA
             call MPI_RECV_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif

       !--- To 8-Direction HALO communicate
       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 40
          do j = JE-JHALO+1, JE
             call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 50
          do j = JS, JS+JHALO-1
             call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif
       if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
#endif
          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 60
#ifdef _OPENACC
             call MPI_SEND_INIT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                                 PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 70
#ifdef _OPENACC
             call MPI_SEND_INIT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,   &
#else
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,          &
#endif
                                 PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
             ireq = ireq + 1
          endif
          !$acc end host_data
          ! To NW HALO
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 0
             do j = JE-JHALO+1, JE
                call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 10
             do j = JE-JHALO+1, JE
                call MPI_SEND_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                &
                                    PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To NE HALO
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 10
             do j = JE-JHALO+1, JE
                call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                    PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 0
             do j = JE-JHALO+1, JE
                call MPI_SEND_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                    PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To SW HALO
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 20
             do j = JS, JS+JHALO-1
                call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 30
             do j = JS, JS+JHALO-1
                call MPI_SEND_INIT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                 &
                                    PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_SEND_INIT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                                &
                                    PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To SE HALO
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 30
             do j = JS, JS+JHALO-1
                call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                    PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 20
             do j = JS, JS+JHALO-1
                call MPI_SEND_INIT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                              &
                                    PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_SEND_INIT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                    PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm_pc, ginfo(gid)%preq_list(ireq,seqid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
       end if

    endif

    ginfo(gid)%preq_cnt(seqid) = ireq - 1
    ginfo(gid)%psend_cnt(seqid) = nsend

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(seqid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,seqid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    !$acc end host_data

    return
  end subroutine vars8_init_mpi_pc

  !-----------------------------------------------------------------------------
  !> The packing buffers of the layout 2 are allocated (COMM_regist, COMM_finalize): the layout 2
  !! is used in the persistent or in the non-persistent exchange
  function COMM_L2_buffers() result(used)
    implicit none
    logical :: used

    used = ( COMM_USE_MPI_PC .and. COMM_USE_PC_LAYOUT2 ) &
      .or. ( COMM_USE_NONPC_LAYOUT2 .and. .not. COMM_USE_MPI_ONESIDED )

    return
  end function COMM_L2_buffers

  !-----------------------------------------------------------------------------
  !> Range in y of the W/E halos exchanged in the layout 2: the inner rows on the side with a
  !! neighbor in y (its halo rows come with the whole rows from that neighbor and the corners from
  !! the diagonal one), and the halo rows too on the side without it. The neighbors in x have the
  !! same neighbors in y, so the range is the same in the sender and the receiver
  subroutine L2_range_WE( gid, jw0, jw1 )
    implicit none
    integer, intent(in)  :: gid
    integer, intent(out) :: jw0, jw1

    jw0 = 1
    if ( PRC_HAS_S ) jw0 = ginfo(gid)%JS
    jw1 = ginfo(gid)%JA
    if ( PRC_HAS_N ) jw1 = ginfo(gid)%JE

    return
  end subroutine L2_range_WE

  !-----------------------------------------------------------------------------
  !> Offsets in the packing buffer of the layout 2 of a vid, by direction (G_N etc.: see pack8_3D
  !! and unpack8_3D): W (from W, to W), E, and the corners NW, NE, SW, SE (from or to the diagonal
  !! neighbor in that direction). N and S are not in the buffer (the rows in y are sent from and
  !! received into the variable), and W is at the start of the buffer: their offsets are 0
  subroutine L2_offsets( gid, off )
    implicit none
    integer, intent(in)  :: gid
    integer, intent(out) :: off(G_NDIR)

    integer :: KA, IHALO, JA, JHALO

    KA    = ginfo(gid)%KA
    IHALO = ginfo(gid)%IHALO
    JA    = ginfo(gid)%JA
    JHALO = ginfo(gid)%JHALO

    off(G_N:G_W) = 0
    off(G_E ) = KA * IHALO * JA
    off(G_NW) = 2 * KA * IHALO * JA
    off(G_NE) = off(G_NW) + KA * IHALO * JHALO
    off(G_SW) = off(G_NE) + KA * IHALO * JHALO
    off(G_SE) = off(G_SW) + KA * IHALO * JHALO

    return
  end subroutine L2_offsets

  !-----------------------------------------------------------------------------
  !> Pack the W/E halos and the corners of a variable into the packing buffer of the layout 2 (the
  !! N/S rows are sent from the variable). Nothing with IHALO = 0. The kernel is left in the queue
  !! (see pack8_3D): the caller waits for it before the messages are started
  subroutine L2_pack( var, sbuf, gid )
    implicit none

    integer,  intent(in)    :: gid
    real(RP), intent(in)    :: var (ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    real(RP), intent(inout) :: sbuf(ginfo(gid)%size_L2) !< packing buffer of the layout 2 (send)

    integer :: off(G_NDIR)
    !---------------------------------------------------------------------------

    if ( ginfo(gid)%IHALO > 0 ) then
       call L2_offsets( gid, off )
       call pack8_3D( ginfo(gid)%KA, ginfo(gid)%IA, ginfo(gid)%IS, ginfo(gid)%IE, &
                      ginfo(gid)%JA, ginfo(gid)%JS, ginfo(gid)%JE,                &
                      ginfo(gid)%IHALO, ginfo(gid)%JHALO,                         &
                      var, sbuf, ginfo(gid)%size_L2,                              &
                      gid, .false., off                                           )
    end if

    return
  end subroutine L2_pack

  !-----------------------------------------------------------------------------
  !> Unpack the W/E halos and the corners of a variable from the packing buffer of the layout 2,
  !! after all the requests have completed (the N/S halos, whole rows, are in the variable).
  !! Nothing with IHALO = 0
  subroutine L2_unpack( var, rbuf, gid )
    implicit none

    integer,  intent(in)    :: gid
    real(RP), intent(inout) :: var (ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    real(RP), intent(in)    :: rbuf(ginfo(gid)%size_L2) !< packing buffer of the layout 2 (receive)

    integer :: off(G_NDIR)
    !---------------------------------------------------------------------------

    if ( ginfo(gid)%IHALO > 0 ) then
       call L2_offsets( gid, off )
       call unpack8_3D( ginfo(gid)%KA, ginfo(gid)%IA, ginfo(gid)%IS, ginfo(gid)%IE, &
                        ginfo(gid)%JA, ginfo(gid)%JS, ginfo(gid)%JE,                &
                        ginfo(gid)%IHALO, ginfo(gid)%JHALO,                         &
                        var, rbuf, ginfo(gid)%size_L2,                              &
                        gid, .false., off                                           )
    end if

    return
  end subroutine L2_unpack

  !-----------------------------------------------------------------------------
  !> Requests of the 8-direction exchange in the layout 2, persistent (COMM_USE_PC_LAYOUT2) and
  !! non-persistent (COMM_USE_NONPC_LAYOUT2):
  !! N/S: the whole JHALO rows (i = 1:IA) from and to the variable, without packing;
  !! W/E: one packed message (rows in L2_range_WE); corners: one packed IHALO x JHALO block, only
  !! from and to the diagonal neighbors (where the neighbors in x and in y exist).
  !! The tags are those of the current layout without the row offset, one for each direction of
  !! the message, so that a neighbor in more than one direction (e.g., the process itself) is
  !! told apart. The W/E halos and the corners are unpacked after all the requests complete
  !! (wait_3D_mpi_pc, wait_3D_mpi): the N/S messages also write the corners, which the corner
  !! blocks overwrite.
  !! The persistent requests are only made here; the non-persistent ones are started, and the
  !! W/E halos and the corners are packed between the receives and the sends
  subroutine L2_requests(var, rbuf, sbuf, gid, persistent, tag, req, nreq, nsend)
    implicit none

    ! explicit shape: the elements of var, rbuf and sbuf are given to L2_request as arrays
    ! (not allowed for the elements of an assumed-shape or a pointer array)
    integer,  intent(in)    :: gid
    real(RP), intent(inout) :: var (ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    real(RP), intent(inout) :: rbuf(ginfo(gid)%size_L2) !< packing buffer of the layout 2 (receive)
    real(RP), intent(inout) :: sbuf(ginfo(gid)%size_L2) !< packing buffer of the layout 2 (send)
    logical,  intent(in)    :: persistent !< persistent requests
    integer,  intent(in)    :: tag        !< base of the tags
#ifdef NO_MPI08
    integer,           intent(inout) :: req(:)
#else
    type(MPI_Request), intent(inout) :: req(:)
#endif
    integer,  intent(out)   :: nreq       !< number of the requests
    integer,  intent(out)   :: nsend      !< # of elements sent

    integer :: ireq

    integer :: KA
    integer :: IHALO
    integer :: JS, JE, JHALO
    integer :: jw0, jw1
    integer :: n_NS, n_WE, n_C
    integer :: off(G_NDIR)

    logical :: flag_device
    !---------------------------------------------------------------------------

    KA    = ginfo(gid)%KA
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    call L2_range_WE( gid, jw0, jw1 )
    call L2_offsets( gid, off )
    n_NS = ginfo(gid)%size2D_NS4 * KA       ! IA * JHALO * KA
    n_WE = KA * IHALO * ( jw1 - jw0 + 1 )
    n_C  = KA * IHALO * JHALO

    ireq = 1
    nsend = 0

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#else
    flag_device = .false.
#endif

    !$acc host_data use_device(var) if(flag_device)

    !--- receive
    ! From S
    if ( PRC_HAS_S ) then
       call L2_request( persistent, .true. , var(1,1,1), n_NS, PRC_next(PRC_S), tag+40, gid, req(ireq) )
       ireq = ireq + 1
    end if
    ! From N
    if ( PRC_HAS_N ) then
       call L2_request( persistent, .true. , var(1,1,JE+1), n_NS, PRC_next(PRC_N), tag+50, gid, req(ireq) )
       ireq = ireq + 1
    end if

    !$acc end host_data

    if ( IHALO > 0 ) then
       !$acc host_data use_device(rbuf) if(flag_device)
       ! From E
       if ( PRC_HAS_E ) then
          call L2_request( persistent, .true. , rbuf(off(G_E)+1), n_WE, PRC_next(PRC_E), tag+60, gid, req(ireq) )
          ireq = ireq + 1
       end if
       ! From W
       if ( PRC_HAS_W ) then
          call L2_request( persistent, .true. , rbuf(1), n_WE, PRC_next(PRC_W), tag+70, gid, req(ireq) )
          ireq = ireq + 1
       end if
       ! From NW
       if ( PRC_HAS_N .and. PRC_HAS_W ) then
          call L2_request( persistent, .true. , rbuf(off(G_NW)+1), n_C, PRC_next(PRC_NW), tag+30, gid, req(ireq) )
          ireq = ireq + 1
       end if
       ! From NE
       if ( PRC_HAS_N .and. PRC_HAS_E ) then
          call L2_request( persistent, .true. , rbuf(off(G_NE)+1), n_C, PRC_next(PRC_NE), tag+20, gid, req(ireq) )
          ireq = ireq + 1
       end if
       ! From SW
       if ( PRC_HAS_S .and. PRC_HAS_W ) then
          call L2_request( persistent, .true. , rbuf(off(G_SW)+1), n_C, PRC_next(PRC_SW), tag+10, gid, req(ireq) )
          ireq = ireq + 1
       end if
       ! From SE
       if ( PRC_HAS_S .and. PRC_HAS_E ) then
          call L2_request( persistent, .true. , rbuf(off(G_SE)+1), n_C, PRC_next(PRC_SE), tag+0, gid, req(ireq) )
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if

    if ( .not. persistent .and. IHALO > 0 ) then
       ! the W/E halos and the corners (the N/S rows are sent from the variable)
       call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
       call L2_pack( var, sbuf, gid )
#ifdef _OPENACC
       ! the packing kernel is waited before the messages are started
       call PROF_rapstart('COMM_pack_wait', 3, disable_barrier=.true.)
       call COMM_acc_wait
       call PROF_rapend  ('COMM_pack_wait', 3, disable_barrier=.true.)
#endif
       call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)
    end if

    !--- send
    !$acc host_data use_device(var) if(flag_device)
    ! To N
    if ( PRC_HAS_N ) then
       call L2_request( persistent, .false., var(1,1,JE-JHALO+1), n_NS, PRC_next(PRC_N), tag+40, gid, req(ireq) )
       nsend = nsend + n_NS
       ireq = ireq + 1
    end if
    ! To S
    if ( PRC_HAS_S ) then
       call L2_request( persistent, .false., var(1,1,JS), n_NS, PRC_next(PRC_S), tag+50, gid, req(ireq) )
       nsend = nsend + n_NS
       ireq = ireq + 1
    end if
    !$acc end host_data

    if ( IHALO > 0 ) then
       !$acc host_data use_device(sbuf) if(flag_device)
       ! To W
       if ( PRC_HAS_W ) then
          call L2_request( persistent, .false., sbuf(1), n_WE, PRC_next(PRC_W), tag+60, gid, req(ireq) )
          nsend = nsend + n_WE
          ireq = ireq + 1
       end if
       ! To E
       if ( PRC_HAS_E ) then
          call L2_request( persistent, .false., sbuf(off(G_E)+1), n_WE, PRC_next(PRC_E), tag+70, gid, req(ireq) )
          nsend = nsend + n_WE
          ireq = ireq + 1
       end if
       ! To NW
       if ( PRC_HAS_N .and. PRC_HAS_W ) then
          call L2_request( persistent, .false., sbuf(off(G_NW)+1), n_C, PRC_next(PRC_NW), tag+0, gid, req(ireq) )
          nsend = nsend + n_C
          ireq = ireq + 1
       end if
       ! To NE
       if ( PRC_HAS_N .and. PRC_HAS_E ) then
          call L2_request( persistent, .false., sbuf(off(G_NE)+1), n_C, PRC_next(PRC_NE), tag+10, gid, req(ireq) )
          nsend = nsend + n_C
          ireq = ireq + 1
       end if
       ! To SW
       if ( PRC_HAS_S .and. PRC_HAS_W ) then
          call L2_request( persistent, .false., sbuf(off(G_SW)+1), n_C, PRC_next(PRC_SW), tag+20, gid, req(ireq) )
          nsend = nsend + n_C
          ireq = ireq + 1
       end if
       ! To SE
       if ( PRC_HAS_S .and. PRC_HAS_E ) then
          call L2_request( persistent, .false., sbuf(off(G_SE)+1), n_C, PRC_next(PRC_SE), tag+30, gid, req(ireq) )
          nsend = nsend + n_C
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if

    nreq = ireq - 1

    return
  end subroutine L2_requests

  !-----------------------------------------------------------------------------
  !> A request of L2_requests: persistent (made, not started) or non-persistent (started), to
  !! receive or to send n elements from buf. buf is the array itself (an element of the variable or
  !! of the packing buffer is given: no copy is made), on the device inside host_data
  subroutine L2_request( persistent, recv, buf, n, rank, tag, gid, req )
    implicit none

    logical,  intent(in)    :: persistent
    logical,  intent(in)    :: recv
    integer,  intent(in)    :: n
    real(RP), intent(inout) :: buf(n)
#ifdef _OPENACC
    ! buf is given inside host_data (an address on the device), and passed on to MPI as it is
    !dir$ ignore_tkr (d) buf
#endif
    integer,  intent(in)    :: rank !< neighbor
    integer,  intent(in)    :: tag
    integer,  intent(in)    :: gid
#ifdef NO_MPI08
    integer,           intent(inout) :: req
#else
    type(MPI_Request), intent(inout) :: req
#endif

    integer :: ierr
    !---------------------------------------------------------------------------

    if ( persistent ) then
       if ( recv ) then
          call MPI_RECV_INIT( buf, n, COMM_datatype_t, rank, tag, ginfo(gid)%comm_pc, req, ierr )
       else
          call MPI_SEND_INIT( buf, n, COMM_datatype_t, rank, tag, ginfo(gid)%comm_pc, req, ierr )
       end if
    else
       if ( recv ) then
          call MPI_IRECV( buf, n, COMM_datatype_t, rank, tag, ginfo(gid)%comm, req, ierr )
       else
          call MPI_ISEND( buf, n, COMM_datatype_t, rank, tag, ginfo(gid)%comm, req, ierr )
       end if
    end if

    return
  end subroutine L2_request

  !-----------------------------------------------------------------------------
  !> Persistent requests of the 8-direction exchange in the layout 2 (see L2_requests)
  subroutine vars8_init_mpi_pc_L2(var, gid, seqid, pid)
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: seqid
    integer,  intent(in) :: pid   !< ID of the packing buffer

    integer :: tag
    integer :: ierr
    integer :: nsend
    logical :: flag

    integer :: nreq
    integer :: i
    !---------------------------------------------------------------------------

    tag = COMM_tag_base( seqid )

    !$acc host_data use_device(var)

    ! register whole array to inner table of MPI and/or lower library
    ! otherwise a lot of sub small segments would be registered
    call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype_t,                 &
                        MPI_PROC_NULL, tag, ginfo(gid)%comm_pc,                 &
                        ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,seqid), ierr )

    !$acc end host_data

    call L2_requests( var, ginfo(gid)%recvpack_L2(:,pid), ginfo(gid)%sendpack_L2(:,pid), gid, .true., tag, &
                      ginfo(gid)%preq_list(:,seqid), nreq, nsend )

    ginfo(gid)%preq_cnt(seqid) = nreq
    ginfo(gid)%psend_cnt(seqid) = nsend

    ! to finish initial processes of MPI
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,seqid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine vars8_init_mpi_pc_L2

  !-----------------------------------------------------------------------------
  !> Persistent requests of the EN exchange (COMM_vars_EN_init): the row j = JE+1 (i = IS:IE) is
  !! received from N into the variable, and the row j = JS sent to S from it (KA IMAX contiguous
  !! elements, without packing); the column i = IE+1 (j = JS:JE) is received from E into the
  !! packing buffer recvpack_WE2P(:,2,pid), and the column i = IS sent to W from sendpack_P2WE(:,1,pid)
  !! (3-D with IHALO > 0 only). The tags are those of the N/S rows and of the W/E halos of the
  !! layout 2 (one message in each direction)
  subroutine varsEN_init_mpi_pc(var, gid, seqid, pid)
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: seqid
    integer,  intent(in) :: pid   !< ID of the packing buffer

    integer :: tag
    integer :: ierr
    integer :: nsend
    logical :: flag

    integer :: nreq
    integer :: i
    !---------------------------------------------------------------------------

    tag = COMM_tag_base( seqid )

    !$acc host_data use_device(var)

    ! register whole array to inner table of MPI and/or lower library
    call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype_t,                 &
                        MPI_PROC_NULL, tag, ginfo(gid)%comm_pc,                 &
                        ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,seqid), ierr )

    !$acc end host_data

    call EN_requests( var, ginfo(gid)%recvpack_WE2P(:,2,pid), ginfo(gid)%sendpack_P2WE(:,1,pid), gid, tag, &
                      ginfo(gid)%preq_list(:,seqid), nreq, nsend )

    ginfo(gid)%preq_cnt(seqid) = nreq
    ginfo(gid)%psend_cnt(seqid) = nsend

    ! to finish initial processes of MPI
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,seqid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine varsEN_init_mpi_pc

  !-----------------------------------------------------------------------------
  !> Persistent requests of the EN exchange (see varsEN_init_mpi_pc)
  subroutine EN_requests(var, rbuf, sbuf, gid, tag, req, nreq, nsend)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    ! explicit shape: the elements of var, rbuf and sbuf are given to L2_request as arrays
    integer,  intent(in)    :: gid
    real(RP), intent(inout) :: var (ginfo(gid)%KA,ginfo(gid)%IA,ginfo(gid)%JA)
    real(RP), intent(inout) :: rbuf(ginfo(gid)%KA*(ginfo(gid)%JE-ginfo(gid)%JS+1)) !< column from E
    real(RP), intent(inout) :: sbuf(ginfo(gid)%KA*(ginfo(gid)%JE-ginfo(gid)%JS+1)) !< column to W
    integer,  intent(in)    :: tag        !< base of the tags
#ifdef NO_MPI08
    integer,           intent(inout) :: req(:)
#else
    type(MPI_Request), intent(inout) :: req(:)
#endif
    integer,  intent(out)   :: nreq       !< number of the requests
    integer,  intent(out)   :: nsend      !< # of elements sent

    integer :: ireq
    integer :: IS, IE, JS, JE
    integer :: n_NS, n_WE
    logical :: with_WE
    logical :: flag_device
    !---------------------------------------------------------------------------

    IS = ginfo(gid)%IS
    IE = ginfo(gid)%IE
    JS = ginfo(gid)%JS
    JE = ginfo(gid)%JE

    n_NS = ginfo(gid)%KA * ( IE - IS + 1 )
    n_WE = ginfo(gid)%KA * ( JE - JS + 1 )
    with_WE = ginfo(gid)%IHALO > 0 .and. .not. PRC_TwoD

    ireq = 1
    nsend = 0

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#else
    flag_device = .false.
#endif

    !--- receive
    !$acc host_data use_device(var) if(flag_device)
    ! From N
    if ( PRC_HAS_N ) then
       call L2_request( .true., .true. , var(1,IS,JE+1), n_NS, PRC_next(PRC_N), tag+50, gid, req(ireq) )
       ireq = ireq + 1
    end if
    !$acc end host_data
    if ( with_WE ) then
       !$acc host_data use_device(rbuf) if(flag_device)
       ! From E
       if ( PRC_HAS_E ) then
          call L2_request( .true., .true. , rbuf(1), n_WE, PRC_next(PRC_E), tag+60, gid, req(ireq) )
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if

    !--- send
    !$acc host_data use_device(var) if(flag_device)
    ! To S
    if ( PRC_HAS_S ) then
       call L2_request( .true., .false., var(1,IS,JS), n_NS, PRC_next(PRC_S), tag+50, gid, req(ireq) )
       nsend = nsend + n_NS
       ireq = ireq + 1
    end if
    !$acc end host_data
    if ( with_WE ) then
       !$acc host_data use_device(sbuf) if(flag_device)
       ! To W
       if ( PRC_HAS_W ) then
          call L2_request( .true., .false., sbuf(1), n_WE, PRC_next(PRC_W), tag+60, gid, req(ireq) )
          nsend = nsend + n_WE
          ireq = ireq + 1
       end if
       !$acc end host_data
    end if

    nreq = ireq - 1

    return
  end subroutine EN_requests

  !-----------------------------------------------------------------------------
  !> Non-persistent two-sided 8-direction exchange of a 3-D variable with the packing buffer vid,
  !! in the layout of the grid (COMM_USE_NONPC_LAYOUT2), which wait_3D_mpi takes from req_L2.
  !! tag is the base of the tags of the messages (COMM_tag_base): that of vid, or that of the
  !! unbound ID exchanged with the buffer (COMM_ub_post), which does not depend on the buffer
  subroutine vars8_3D_nonpc(var, gid, vid, tag)
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid
    integer,  intent(in)    :: tag
    !---------------------------------------------------------------------------

    ginfo(gid)%req_L2(vid) = ginfo(gid)%np_layout2
    if ( ginfo(gid)%np_layout2 ) then
       call vars8_3D_mpi_L2(var, gid, vid, tag)
    else
       call vars8_3D_mpi(var, gid, vid, tag)
    end if

    return
  end subroutine vars8_3D_nonpc

  !-----------------------------------------------------------------------------
  !> Non-persistent 8-direction exchange of a 3-D variable in the layout 2 (see L2_requests):
  !! the requests are waited and the halos unpacked in wait_3D_mpi
  subroutine vars8_3D_mpi_L2(var, gid, vid, tag)
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid !< packing buffer
    integer,  intent(in)    :: tag !< base of the tags

    integer :: nreq, nsend
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_mpi_post', 3)

    call L2_requests( var, ginfo(gid)%recvpack_L2(:,vid), ginfo(gid)%sendpack_L2(:,vid), gid, .false., &
                      tag, ginfo(gid)%req_list(:,vid), nreq, nsend )

    ginfo(gid)%req_cnt (vid) = nreq
    ginfo(gid)%send_cnt(vid) = nsend ! counted in COMM_wait

    call COMM_posted_pb( gid, vid, ginfo(gid)%ns8_L2 )

    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars8_3D_mpi_L2

  subroutine vars_3D_mpi(var, gid, vid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication
    integer,  intent(in)    :: gid        !< grid ID
    integer,  intent(in)    :: vid        !< request ID


    integer :: ireq, tag

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer :: ierr
    integer :: nsend
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
    logical :: flag_device
#endif
    !---------------------------------------------------------------------------

    tag  = COMM_tag_base( vid )
    ireq = 1
    nsend = 0

    call PROF_rapstart('COMM_mpi_post', 3)

    KA    = ginfo(gid)%KA
    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#endif

    !$acc host_data use_device(var) if(flag_device)

    !--- From 4-Direction HALO communicate
    ! From S
    if ( PRC_HAS_S ) then
       call MPI_IRECV( var(:,:,1:JS-1), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                  &
                       PRC_next(PRC_S), tag+1, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       call MPI_IRECV( var(:,:,JE+1:JA), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,                 &
                       PRC_next(PRC_N), tag+2, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
       !$acc host_data use_device(ptr) if(flag_device)
#endif
       ! From E
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                          PRC_next(PRC_E), tag+3, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                          PRC_next(PRC_W), tag+4, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       !$acc end host_data
    end if

    !$acc end host_data

    !--- To 4-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
       call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                       IHALO, &
                       var, gid, vid)
       call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)
    end if

    !$acc host_data use_device(var) if(flag_device)

    ! To N HALO
    if ( PRC_HAS_N ) then
       call MPI_ISEND( var(:,:,JE-JHALO+1:JE), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,           &
                       PRC_next(PRC_N), tag+1, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
       ireq = ireq + 1
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       call MPI_ISEND( var(:,:,JS:JS+JHALO-1), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t,           &
                       PRC_next(PRC_S), tag+2, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
       ireq = ireq + 1
    endif

    !$acc end host_data

    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
       !$acc host_data use_device(ptr) if(flag_device)
#endif
       ! To W HALO
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                          PRC_next(PRC_W), tag+3, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                          PRC_next(PRC_E), tag+4, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
       endif

       !$acc end host_data
    end if

    ginfo(gid)%send_cnt(vid) = nsend ! counted in COMM_wait

    ginfo(gid)%req_cnt(vid) = ireq - 1

    call COMM_posted_pb( gid, vid, ginfo(gid)%ns4 )

    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars_3D_mpi

  subroutine vars_3D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication
    integer,  intent(in)    :: gid        !< grid ID
    integer,  intent(in)    :: vid        !< request ID

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer(kind=MPI_ADDRESS_KIND) :: disp

    integer :: ierr
    integer :: nsend
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif
    !---------------------------------------------------------------------------

    KA    = ginfo(gid)%KA
    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    !$acc data copyin(var)

    nsend = 0
    ginfo(gid)%put_corner(vid) = .false.
    call PROF_rapstart('COMM_mpi_post', 3)
    call MPI_Win_start( group_packWE, 0, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_start( group_packNS, 0, ginfo(gid)%win_packNS(vid), ierr )

    !--- To 4-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
       call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                       IHALO, &
                       var, gid, vid)
       call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)
    end if

    !$acc host_data use_device(var)

    ! To N HALO
    if ( PRC_HAS_N ) then
       disp = 0
       call MPI_PUT( var(1,1,JE-JHALO+1), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t, &
                     PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS4*KA, COMM_datatype_t, &
                     ginfo(gid)%win_packNS(vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       disp = KA * IA * JHALO
       call MPI_PUT( var(1,1,JS), ginfo(gid)%size2D_NS4*KA, COMM_datatype_t, &
                     PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS4*KA, COMM_datatype_t, &
                     ginfo(gid)%win_packNS(vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4*KA
    endif

    !$acc end host_data

    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
       !$acc host_data use_device(ptr)
#endif

       ! To W HALO
       if ( PRC_HAS_W ) then
          disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * KA
#ifdef _OPENACC
          call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                        PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          disp = 0
#ifdef _OPENACC
          call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                        PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
       endif

       !$acc end host_data
    end if

    call MPI_Win_complete( ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_complete( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_post', 3)

    ! the data is transferred until MPI_Win_complete
    call count_bytes( 'COMM_vars', 'COMM_mpi_post', nsend )

    !$acc end data

    return
  end subroutine vars_3D_mpi_onesided

  subroutine vars8_3D_mpi(var, gid, vid, tagbase)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid     !< packing buffer
    integer,  intent(in)    :: tagbase !< base of the tags (see vars8_3D_nonpc)

    integer :: ireq, tag, tagc

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer :: ierr
    integer :: nsend
    integer :: j
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
    logical :: flag_device
#endif
    !---------------------------------------------------------------------------

    tag  = tagbase
    ireq = 1
    nsend = 0

    call PROF_rapstart('COMM_mpi_post', 3)

    KA    = ginfo(gid)%KA
    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#endif

    if ( COMM_IsAllPeriodic ) then ! periodic condition

       !$acc host_data use_device(var) if(flag_device)

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          tagc = 0
          do j = 1, JS-1
             call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From SW
          tagc = 10
          do j = 1, JS-1
             call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                            &
                             PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From NE
          tagc = 20
          do j = JE+1, JA
             call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! From NW
          tagc = 30
          do j = JE+1, JA
             call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                            &
                             PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
#ifdef _OPENACC
          ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
          !$acc host_data use_device(ptr) if(flag_device)
#endif
          ! From E
          tagc = 60
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
          ! From W
          tagc = 70
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
          !$acc end host_data
       end if
       ! From S
       tagc = 40
       do j = 1, JS-1
          call MPI_IRECV( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                          PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
          tagc = tagc + 1
       enddo
       ! From N
       tagc = 50
       do j = JE+1, JA
          call MPI_IRECV( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                          PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
          tagc = tagc + 1
       enddo

       !--- To 8-Direction HALO communicate
       ! To N HALO
       tagc = 40
       do j = JE-JHALO+1, JE
          call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                          PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
          ireq = ireq + 1
          tagc = tagc + 1
       enddo
       ! To S HALO
       tagc = 50
       do j = JS, JS+JHALO-1
          call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                          PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
          ireq = ireq + 1
          tagc = tagc + 1
       enddo

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var) if(flag_device)

          ! To NW HALO
          tagc = 0
          do j = JE-JHALO+1, JE
             call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To NE HALO
          tagc = 10
          do j = JE-JHALO+1, JE
             call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                   &
                             PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To SW HALO
          tagc = 20
          do j = JS, JS+JHALO-1
             call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                             PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
          ! To SE HALO
          tagc = 30
          do j = JS, JS+JHALO-1
             call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                   &
                             PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo

          !$acc end host_data

#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr) if(flag_device)
#endif
          ! To W HALO
          tagc = 60
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ireq = ireq + 1
          ! To E HALO
          tagc = 70
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          !$acc end host_data
          ireq = ireq + 1

       end if

    else ! non-periodic condition

       !$acc host_data use_device(var) if(flag_device)

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From SW
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                            &
                                PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From NE
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                         &
                                PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_IRECV( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! From NW
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                            &
                                PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_IRECV( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
#ifdef _OPENACC
          ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
          !$acc host_data use_device(ptr) if(flag_device)
#endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 60
#ifdef _OPENACC
             call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
             call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                             PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 70
#ifdef _OPENACC
             call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
             call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                             PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          !$acc end host_data
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 40
          do j = 1, JS-1
             call MPI_IRECV( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 50
          do j = JE+1, JA
             call MPI_IRECV( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif

       !--- To 8-Direction HALO communicate
       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 40
          do j = JE-JHALO+1, JE
             call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 50
          do j = JS, JS+JHALO-1
             call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t,                         &
                             PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
             ireq = ireq + 1
             tagc = tagc + 1
          enddo
       endif

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var) if(flag_device)

          ! To NW HALO
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 0
             do j = JE-JHALO+1, JE
                call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_NW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 10
             do j = JE-JHALO+1, JE
                call MPI_ISEND( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 20
             do j = JE+1, JA
                call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                          &
                                PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To NE HALO
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 10
             do j = JE-JHALO+1, JE
                call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                   &
                                PRC_next(PRC_NE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_N ) then
             tagc = 0
             do j = JE-JHALO+1, JE
                call MPI_ISEND( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_N), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 30
             do j = JE+1, JA
                call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                  &
                                PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To SW HALO
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 20
             do j = JS, JS+JHALO-1
                call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_SW), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 30
             do j = JS, JS+JHALO-1
                call MPI_ISEND( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                           &
                                PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_W ) then
             tagc = 0
             do j = 1, JS-1
                call MPI_ISEND( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                          &
                                PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif
          ! To SE HALO
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 30
             do j = JS, JS+JHALO-1
                call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                   &
                                PRC_next(PRC_SE), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_S ) then
             tagc = 20
             do j = JS, JS+JHALO-1
                call MPI_ISEND( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                        &
                                PRC_next(PRC_S), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          else if ( PRC_HAS_E ) then
             tagc = 10
             do j = 1, JS-1
                call MPI_ISEND( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t,                  &
                                PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
                ireq = ireq + 1
                tagc = tagc + 1
             enddo
          endif

          !$acc end host_data

#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr) if(flag_device)
#endif

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 60
#ifdef _OPENACC
             call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
             call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                             PRC_next(PRC_W), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 70
#ifdef _OPENACC
             call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#else
             call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t,    &
#endif
                             PRC_next(PRC_E), tag+tagc, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
             ireq = ireq + 1
          endif
          !$acc end host_data

       end if

    endif

    ginfo(gid)%send_cnt(vid) = nsend ! counted in COMM_wait

    ginfo(gid)%req_cnt(vid) = ireq - 1

    call COMM_posted_pb( gid, vid, ginfo(gid)%ns8_cur )

    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars8_3D_mpi

  subroutine vars8_3D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer(kind=MPI_ADDRESS_KIND) :: disp

    integer :: ierr
    integer :: nsend
    integer :: j
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif
    !---------------------------------------------------------------------------

    KA    = ginfo(gid)%KA
    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    !$acc data copyin(var)
    nsend = 0
    ginfo(gid)%put_corner(vid) = .true.
    call PROF_rapstart('COMM_mpi_post', 3)
    call MPI_Win_start( group_packWE, 0, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_start( group_packNS, 0, ginfo(gid)%win_packNS(vid), ierr )

    if ( COMM_IsAllPeriodic ) then ! periodic condition

       !$acc host_data use_device(var)

       !--- To 8-Direction HALO communicate
       ! To N HALO
       do j = JE-JHALO+1, JE
          disp = KA * ( IHALO + IA * ( j - JE+JHALO-1 ) )
          call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                        PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packNS(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
       enddo
       ! To S HALO
       do j = JS, JS+JHALO-1
          disp = KA * ( IHALO + IA * ( j - JS + JHALO ) )
          call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                        PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packNS(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8*KA
       enddo

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var)
          ! To NW HALO
          do j = JE-JHALO+1, JE
             disp = KA * ( IE + IA * ( j - JE+JHALO-1 ) )
             call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           PRC_next(PRC_NW), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
          enddo
          ! To NE HALO
          do j = JE-JHALO+1, JE
             disp = KA * ( IA * ( j - JE+JHALO-1 ) )
             call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           PRC_next(PRC_NE), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
          enddo
          ! To SW HALO
          do j = JS, JS+JHALO-1
             disp = KA * ( IE + IA * ( j - JS + JHALO ) )
             call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           PRC_next(PRC_SW), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
          enddo
          ! To SE HALO
          do j = JS, JS+JHALO-1
             disp = KA * ( IA * ( j - JS + JHALO ) )
             call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           PRC_next(PRC_SE), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C*KA
          enddo

          !$acc end host_data

#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
#endif
          ! To W HALO
          disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * KA
#ifdef _OPENACC
          call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                        PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          ! To E HALO
          disp = 0
#ifdef _OPENACC
          call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                        PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE*KA
          !$acc end host_data

       end if

    else ! non-periodic condition

       !$acc host_data use_device(var)

       !--- To 8-Direction HALO communicate
       ! To N HALO
       if ( PRC_HAS_N ) then
          do j = JE-JHALO+1, JE
             disp = KA * ( IHALO + IA * ( j - JE+JHALO-1 ) )
             call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                           PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
          enddo
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          do j = JS, JS+JHALO-1
             disp = KA * ( IHALO + IA * ( j - JS + JHALO ) )
             call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                           PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS8*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8*KA
          enddo
       endif

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var)

          ! To NW HALO
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             do j = JE-JHALO+1, JE
                disp = KA * ( IE + IA * ( j - JE+JHALO-1 ) )
                call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_NW), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_N ) then
             do j = JE-JHALO+1, JE
                disp = KA * ( IA * ( j - JE+JHALO-1 ) )
                call MPI_PUT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_N), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_W ) then
             do j = JE+1, JA
                disp = KA * ( IE + IA * ( j - JE-1 + JHALO ) )
                call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_W), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          endif
          ! To NE HALO
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             do j = JE-JHALO+1, JE
                disp = KA * ( IA * ( j - JE+JHALO-1 ) )
                call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_NE), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_N ) then
             do j = JE-JHALO+1, JE
                disp = KA * ( IE + IA * ( j - JE+JHALO-1 ) )
                call MPI_PUT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_N), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_E ) then
             do j = JE+1, JA
                disp = KA * IA * ( j - JE-1 + JHALO )
                call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_E), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          endif
          ! To SW HALO
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             do j = JS, JS+JHALO-1
                disp = KA * ( IE + IA * ( j - JS + JHALO ) )
                call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_SW), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_S ) then
             do j = JS, JS+JHALO-1
                disp = KA * ( IA * ( j - JS + JHALO ) )
                call MPI_PUT( var(1,1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_S), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_W ) then
             do j = 1, JS-1
                disp = KA * ( IE + IA * (j-1) )
                call MPI_PUT( var(1,IS,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_W), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          endif
          ! To SE HALO
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             do j = JS, JS+JHALO-1
                disp = KA * ( IA * ( j - JS + JHALO ) )
                call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_SE), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_S ) then
             do j = JS, JS+JHALO-1
                disp = KA * ( IE + IA * ( j - JS + JHALO ) )
                call MPI_PUT( var(1,IE+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_S), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          else if ( PRC_HAS_E ) then
             do j = 1, JS-1
                disp = KA * ( IA * ( j - 1 ) )
                call MPI_PUT( var(1,IE-IHALO+1,j), ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              PRC_next(PRC_E), disp, ginfo(gid)%size2D_4C*KA, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C*KA
             enddo
          endif

          !$acc end host_data

#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
#endif

          ! To W HALO
          if ( PRC_HAS_W ) then
             disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * KA
#ifdef _OPENACC
             call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
             call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                           PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packWE(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             disp = 0
#ifdef _OPENACC
             call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#else
             call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
#endif
                           PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE*KA, COMM_datatype_t, &
                           ginfo(gid)%win_packWE(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE*KA
          endif
          !$acc end host_data

       end if

    endif

    call MPI_Win_complete( ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_complete( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_post', 3)

    ! the data is transferred until MPI_Win_complete
    call count_bytes( 'COMM_vars', 'COMM_mpi_post', nsend )

    !$acc end data

    return
  end subroutine vars8_3D_mpi_onesided

  subroutine vars_2D_mpi(var, gid, vid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid

    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer :: ireq, tag
    integer :: ierr
    integer :: nsend
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
    logical :: flag_device
#endif
    !---------------------------------------------------------------------------

    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    tag  = COMM_tag_base( vid )
    ireq = 1
    nsend = 0

    call PROF_rapstart('COMM_mpi_post', 3)

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#endif

    !$acc host_data use_device(var) if(flag_device)

    !--- From 4-Direction HALO communicate
    ! From S
    if ( PRC_HAS_S ) then
       call MPI_IRECV( var(:,1:JS-1), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                       PRC_next(PRC_S), tag+1, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       call MPI_IRECV( var(:,JE+1:JA), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                       PRC_next(PRC_N), tag+2, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if ( .not. PRC_TwoD ) then
#ifdef _OPENACC
       ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
       !$acc host_data use_device(ptr) if(flag_device)
#endif
       ! From E
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_E), tag+3, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_W), tag+4, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       !$acc end host_data
    end if

    !$acc end host_data

    !--- To 4-Direction HALO communicate
    if ( .not. PRC_TwoD ) then

       call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
       call packWE_2D( IA, IS, IE, JA, JS, JE, &
                       IHALO, &
                       var, gid, vid)
       call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

#ifdef _OPENACC
       ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
       !$acc host_data use_device(ptr) if(flag_device)
#endif

       ! To W HALO communicate
       if ( PRC_HAS_W ) then
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_W), tag+3, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
          ireq = ireq + 1
       endif
       ! To E HALO communicate
       if ( PRC_HAS_E ) then
#ifdef _OPENACC
          call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, COMM_datatype_t,    &
#endif
                          PRC_next(PRC_E), tag+4, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
          ireq = ireq + 1
       endif

       !$acc end host_data

    end if

    !$acc host_data use_device(var) if(flag_device)

    ! To N HALO communicate
    if ( PRC_HAS_N ) then
       call MPI_ISEND( var(:,JE-JHALO+1:JE), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
            PRC_next(PRC_N), tag+1, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4
       ireq = ireq + 1
    endif
    ! To S HALO communicate
    if ( PRC_HAS_S ) then
       call MPI_ISEND( var(:,JS:JS+JHALO-1), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
            PRC_next(PRC_S), tag+2, ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4
       ireq = ireq + 1
    endif

    !$acc end host_data

    ginfo(gid)%send_cnt(vid) = nsend ! counted in COMM_wait

    ginfo(gid)%req_cnt(vid) = ireq - 1

    call COMM_posted_pb( gid, vid, ginfo(gid)%ns4 )

    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars_2D_mpi

  subroutine vars_2D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid

    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer(kind=MPI_ADDRESS_KIND) :: disp

    integer :: ierr
    integer :: nsend
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif
    !---------------------------------------------------------------------------

    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    !$acc data copyin(var)

    nsend = 0
    ginfo(gid)%put_corner(vid) = .false.
    call PROF_rapstart('COMM_mpi_post', 3)
    call MPI_Win_start( group_packWE, 0, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_start( group_packNS, 0, ginfo(gid)%win_packNS(vid), ierr )

    !--- To 4-Direction HALO communicate

    if ( .not. PRC_TwoD ) then

       call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
       call packWE_2D( IA, IS, IE, JA, JS, JE, &
                       IHALO, &
                       var, gid, vid)
       call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

#ifdef _OPENACC
       ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
       !$acc host_data use_device(ptr)
#endif

       ! To W HALO communicate
       if ( PRC_HAS_W ) then
          disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * ginfo(gid)%KA
#ifdef _OPENACC
          call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
                        PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
       endif
       ! To E HALO communicate
       if ( PRC_HAS_E ) then
          disp = 0
#ifdef _OPENACC
          call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
                        PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
       endif

       !$acc end host_data

    end if

    !$acc host_data use_device(var)

    ! To N HALO communicate
    if ( PRC_HAS_N ) then
       disp = 0
       call MPI_PUT( var(1,JE-JHALO+1), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                     PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                     ginfo(gid)%win_packNS(vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4
    endif
    ! To S HALO communicate
    if ( PRC_HAS_S ) then
       disp = IA * JHALO
       call MPI_PUT( var(1,JS), ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                     PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS4, COMM_datatype_t, &
                     ginfo(gid)%win_packNS(vid), ierr )
       nsend = nsend + ginfo(gid)%size2D_NS4
    endif

    !$acc end host_data

    call MPI_Win_complete( ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_complete( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_post', 3)

    ! the data is transferred until MPI_Win_complete
    call count_bytes( 'COMM_vars', 'COMM_mpi_post', nsend )

    !$acc end data

    return
  end subroutine vars_2D_mpi_onesided

  subroutine vars8_2D_mpi(var, gid, vid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    integer :: ireq, tag, tagc

    integer :: ierr
    integer :: nsend
    integer :: j
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
    logical :: flag_device
#endif
    !---------------------------------------------------------------------------

    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    tag  = COMM_tag_base( vid )
    ireq = 1
    nsend = 0

    call PROF_rapstart('COMM_mpi_post', 3)

#ifdef _OPENACC
    flag_device = acc_is_present(var)
#endif

    if ( COMM_IsAllPeriodic ) then
    !--- periodic condition
        !--- From 8-Direction HALO communicate
        !$acc host_data use_device(var) if(flag_device)

        if ( .not. PRC_TwoD ) then
           ! From SE
           tagc = 0
           do j = 1, JS-1
              call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                              COMM_datatype_t, PRC_next(PRC_SE), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
           ! From SW
           tagc = 10
           do j = 1, JS-1
              call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                              COMM_datatype_t, PRC_next(PRC_SW), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
           ! From NE
           tagc = 20
           do j = JE+1, JA
              call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                              COMM_datatype_t, PRC_next(PRC_NE), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
           ! From NW
           tagc = 30
           do j = JE+1, JA
              call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                              COMM_datatype_t, PRC_next(PRC_NW), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
#ifdef _OPENACC
           ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
           !$acc host_data use_device(ptr) if(flag_device)
#endif
           ! From E
#ifdef _OPENACC
           call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE, &
#else
           call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE, &
#endif
                           COMM_datatype_t, PRC_next(PRC_E), tag+60,                &
                           ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
           ireq = ireq + 1
           ! From W
#ifdef _OPENACC
           call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE, &
#else
           call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE, &
#endif
                           COMM_datatype_t, PRC_next(PRC_W), tag+70,                &
                           ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
           ireq = ireq + 1
           !$acc end host_data
        end if
        ! From S
        tagc = 40
        do j = 1, JS-1
            call MPI_IRECV( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                            COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                            ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
             tagc = tagc + 1
        enddo
        ! From N
        tagc = 50
        do j = JE+1, JA
            call MPI_IRECV( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                            COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                            ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
            ireq = ireq + 1
            tagc = tagc + 1
        enddo


        !--- To 8-Direction HALO communicate

        ! To N HALO communicate
        tagc = 40
        do j = JE-JHALO+1, JE
            call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                            COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                            ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
            nsend = nsend + ginfo(gid)%size2D_NS8
            ireq = ireq + 1
            tagc = tagc + 1
        enddo

        ! To S HALO communicate
        tagc = 50
        do j = JS, JS+JHALO-1
            call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                            COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                            ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
            nsend = nsend + ginfo(gid)%size2D_NS8
            ireq = ireq + 1
            tagc = tagc + 1
        enddo

        !$acc end host_data

        if ( .not. PRC_TwoD ) then

           call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
           call packWE_2D( IA, IS, IE, JA, JS, JE, &
                           IHALO, &
                           var, gid, vid)
           call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

           !$acc host_data use_device(var) if(flag_device)
#ifdef _OPENACC
           ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
           !$acc host_data use_device(ptr) if(flag_device)
#endif

           ! To W HALO communicate
#ifdef _OPENACC
           call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE, &
#else
           call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, &
#endif
                           COMM_datatype_t, PRC_next(PRC_W), tag+60,                &
                           ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
           nsend = nsend + ginfo(gid)%size2D_WE
           ireq = ireq + 1

           ! To E HALO communicate
#ifdef _OPENACC
           call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE, &
#else
           call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, &
#endif
                           COMM_datatype_t, PRC_next(PRC_E), tag+70,                &
                           ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
           nsend = nsend + ginfo(gid)%size2D_WE
           ireq = ireq + 1
           !$acc end host_data

           ! To NW HALO communicate
           tagc = 0
           do j = JE-JHALO+1, JE
              call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                              COMM_datatype_t, PRC_next(PRC_NW), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_4C
              ireq = ireq + 1
              tagc = tagc + 1
           enddo

           ! To NE HALO communicate
           tagc = 10
           do j = JE-JHALO+1, JE
              call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                              COMM_datatype_t, PRC_next(PRC_NE), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_4C
              ireq = ireq + 1
              tagc = tagc + 1
           enddo

           ! To SW HALO communicate
           tagc = 20
           do j = JS, JS+JHALO-1
              call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                              COMM_datatype_t, PRC_next(PRC_SW), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_4C
              ireq = ireq + 1
              tagc = tagc + 1
           enddo

           ! To SE HALO communicate
           tagc = 30
           do j = JS, JS+JHALO-1
              call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                              COMM_datatype_t, PRC_next(PRC_SE), tag+tagc,         &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_4C
              ireq = ireq + 1
              tagc = tagc + 1
           enddo

           !$acc end host_data

        end if

    else
    !--- non-periodic condition
        !--- From 8-Direction HALO communicate

        !$acc host_data use_device(var) if(flag_device)

        if ( .not. PRC_TwoD ) then
           ! From SE
           if ( PRC_HAS_S .AND. PRC_HAS_E ) then
              tagc = 0
              do j = 1, JS-1
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_SE), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_S ) then
              tagc = 0
              do j = 1, JS-1
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_E ) then
              tagc = 0
              do j = 1, JS-1
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_E), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! From SW
           if ( PRC_HAS_S .AND. PRC_HAS_W ) then
              tagc = 10
              do j = 1, JS-1
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_SW), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_S ) then
              tagc = 10
              do j = 1, JS-1
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_W ) then
              tagc = 10
              do j = 1, JS-1
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_W), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! From NE
           if ( PRC_HAS_N .AND. PRC_HAS_E ) then
              tagc = 20
              do j = JE+1, JE+JHALO
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_NE), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_N ) then
              tagc = 20
              do j = JE+1, JA
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_E ) then
              tagc = 20
              do j = JE+1, JA
                 call MPI_IRECV( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_E), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! From NW
           if ( PRC_HAS_N .AND. PRC_HAS_W ) then
              tagc = 30
              do j = JE+1, JA
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_NW), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_N ) then
              tagc = 30
              do j = JE+1, JA
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_W ) then
              tagc = 30
              do j = JE+1, JA
                 call MPI_IRECV( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_W), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

#ifdef _OPENACC
           ptr => ginfo(gid)%recvpack_WE2P(:,:,vid)
           !$acc host_data use_device(ptr) if(flag_device)
#endif
           ! From E
           if ( PRC_HAS_E ) then
#ifdef _OPENACC
              call MPI_IRECV( ptr(:,2), ginfo(gid)%size2D_WE, &
#else
              call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,2,vid), ginfo(gid)%size2D_WE, &
#endif
                              COMM_datatype_t, PRC_next(PRC_E), tag+60,                &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
              ireq = ireq + 1
           endif

           ! From W
           if ( PRC_HAS_W ) then
#ifdef _OPENACC
              call MPI_IRECV( ptr(:,1), ginfo(gid)%size2D_WE, &
#else
              call MPI_IRECV( ginfo(gid)%recvpack_WE2P(:,1,vid), ginfo(gid)%size2D_WE, &
#endif
                              COMM_datatype_t, PRC_next(PRC_W), tag+70,                &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
              ireq = ireq + 1
           endif
           !$acc end host_data

        end if

        ! From S
        if ( PRC_HAS_S ) then
           tagc = 40
           do j = 1, JS-1
              call MPI_IRECV( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                              COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
        endif

        ! From N
        if ( PRC_HAS_N ) then
           tagc = 50
           do j = JE+1, JA
              call MPI_IRECV( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                              COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
        endif


        !! RECEIVE

        ! To N HALO communicate
        if ( PRC_HAS_N ) then
           tagc = 40
           do j = JE-JHALO+1, JE
              call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                              COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_NS8
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
        endif

        ! To S HALO communicate
        if ( PRC_HAS_S ) then
           tagc = 50
           do j = JS, JS+JHALO-1
              call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_NS8,                    &
                              COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
              nsend = nsend + ginfo(gid)%size2D_NS8
              ireq = ireq + 1
              tagc = tagc + 1
           enddo
        endif

        !$acc end host_data

        if ( .not. PRC_TwoD ) then

           call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
           call packWE_2D( IA, IS, IE, JA, JS, JE, &
                           IHALO, &
                           var, gid, vid)
           call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

           !$acc host_data use_device(var) if(flag_device)
#ifdef _OPENACC
           ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
           !$acc host_data use_device(ptr) if(flag_device)
#endif

           ! To W HALO communicate
           if ( PRC_HAS_W ) then
#ifdef _OPENACC
              call MPI_ISEND( ptr(:,1), ginfo(gid)%size2D_WE, &
#else
              call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, &
#endif
                              COMM_datatype_t, PRC_next(PRC_W), tag+60,                &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
              nsend = nsend + ginfo(gid)%size2D_WE
              ireq = ireq + 1
           endif

           ! To E HALO communicate
           if ( PRC_HAS_E ) then
#ifdef _OPENACC
              call MPI_ISEND( ptr(:,2), ginfo(gid)%size2D_WE, &
#else
              call MPI_ISEND( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, &
#endif
                              COMM_datatype_t, PRC_next(PRC_E), tag+70,                &
                              ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr     )
              nsend = nsend + ginfo(gid)%size2D_WE
              ireq = ireq + 1
           endif
           !$acc end host_data

           ! To NW HALO communicate
           if ( PRC_HAS_N .AND. PRC_HAS_W ) then
              tagc = 0
              do j = JE-JHALO+1, JE
                 call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                                 COMM_datatype_t, PRC_next(PRC_NW), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_N ) then
              tagc = 10
              do j = JE-JHALO+1, JE
                 call MPI_ISEND( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_W ) then
              tagc = 20
              do j = JE+1, JA
                 call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                                 COMM_datatype_t, PRC_next(PRC_W), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! To NE HALO communicate
           if ( PRC_HAS_N .AND. PRC_HAS_E ) then
              tagc = 10
              do j = JE-JHALO+1, JE
                 call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                                 COMM_datatype_t, PRC_next(PRC_NE), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_N ) then
              tagc = 0
              do j = JE-JHALO+1, JE
                 call MPI_ISEND( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_N), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_E ) then
              tagc = 30
              do j = JE+1, JA
                 call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                                 COMM_datatype_t, PRC_next(PRC_E), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! To SW HALO communicate
           if ( PRC_HAS_S .AND. PRC_HAS_W ) then
              tagc = 20
              do j = JS, JS+JHALO-1
                 call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                                 COMM_datatype_t, PRC_next(PRC_SW), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_S ) then
              tagc = 30
              do j = JS, JS+JHALO-1
                 call MPI_ISEND( var(1,j), ginfo(gid)%size2D_4C,                      &
                                 COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_W ) then
              tagc = 0
              do j = 1, JS-1
                 call MPI_ISEND( var(IS,j), ginfo(gid)%size2D_4C,                     &
                                 COMM_datatype_t, PRC_next(PRC_W), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           ! To SE HALO communicate
           if ( PRC_HAS_S .AND. PRC_HAS_E ) then
              tagc = 30
              do j = JS, JS+JHALO-1
                 call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                                 COMM_datatype_t, PRC_next(PRC_SE), tag+tagc,         &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_S ) then
              tagc = 20
              do j = JS, JS+JHALO-1
                 call MPI_ISEND( var(IE+1,j), ginfo(gid)%size2D_4C,                   &
                                 COMM_datatype_t, PRC_next(PRC_S), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           else if ( PRC_HAS_E ) then
              tagc = 10
              do j = 1, JS-1
                 call MPI_ISEND( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C,             &
                                 COMM_datatype_t, PRC_next(PRC_E), tag+tagc,          &
                                 ginfo(gid)%comm, ginfo(gid)%req_list(ireq,vid), ierr )
                 nsend = nsend + ginfo(gid)%size2D_4C
                 ireq = ireq + 1
                 tagc = tagc + 1
              enddo
           endif

           !$acc end host_data

        end if

    endif

    ginfo(gid)%send_cnt(vid) = nsend ! counted in COMM_wait

    ginfo(gid)%req_cnt(vid) = ireq - 1

    call COMM_posted_pb( gid, vid, ginfo(gid)%ns8_cur )

    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars8_2D_mpi

  subroutine vars8_2D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: IA, IS, IE, IHALO
    integer :: JA, JS, JE, JHALO

    integer(kind=MPI_ADDRESS_KIND) :: disp

    integer :: ierr
    integer :: nsend
    integer :: j
#ifdef _OPENACC
    real(RP), pointer, contiguous :: ptr(:,:)
#endif
    !---------------------------------------------------------------------------

    IA    = ginfo(gid)%IA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JA    = ginfo(gid)%JA
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    !$acc data copyin(var)

    nsend = 0
    ginfo(gid)%put_corner(vid) = .true.
    call PROF_rapstart('COMM_mpi_post', 3)
    call MPI_Win_start( group_packWE, 0, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_start( group_packNS, 0, ginfo(gid)%win_packNS(vid), ierr )

    if ( COMM_IsAllPeriodic ) then
    !--- periodic condition

       !--- To 8-Direction HALO communicate

       !$acc host_data use_device(var)

       ! To N HALO communicate
       do j = JE-JHALO+1, JE
          disp = IHALO + IA * ( j - JE+JHALO-1 )
          call MPI_PUT( var(IS,j), ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                        PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                        ginfo(gid)%win_packNS(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8
       enddo
       ! To S HALO communicate
       do j = JS, JS+JHALO-1
          disp = IHALO + IA * ( j - JS + JHALO )
          call MPI_PUT( var(IS,j), ginfo(gid)%size2D_NS8, COMM_datatype_t, &
               PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS8, COMM_datatype_t, &
               ginfo(gid)%win_packNS(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_NS8
       enddo

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_2D( IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var)
#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
#endif

          ! To W HALO communicate
          disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * ginfo(gid)%KA
#ifdef _OPENACC
          call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
                        PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
                        ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
          ! To E HALO communicate
          disp = 0
#ifdef _OPENACC
          call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
          call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
               PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
               ginfo(gid)%win_packWE(vid), ierr )
          nsend = nsend + ginfo(gid)%size2D_WE
          !$acc end host_data
          ! To NW HALO communicate
          do j = JE-JHALO+1, JE
             disp = IE + IA * ( j - JE+JHALO-1 )
             call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           PRC_next(PRC_NW), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C
          enddo
          ! To NE HALO communicate
          do j = JE-JHALO+1, JE
             disp = IA * ( j - JE+JHALO-1 )
             call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           PRC_next(PRC_NE), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C
          enddo
          ! To SW HALO communicate
          do j = JS, JS+JHALO-1
             disp = IE + IA * ( j - JS + JHALO )
             call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           PRC_next(PRC_SW), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C
          enddo
          ! To SE HALO communicate
          do j = JS, JS+JHALO-1
             disp = IA * ( j - JS + JHALO )
             call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           PRC_next(PRC_SE), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_4C
          enddo

          !$acc end host_data

       end if
    else
    !--- non-periodic condition

       !$acc host_data use_device(var)

       ! To N HALO communicate
       if ( PRC_HAS_N ) then
          do j = JE-JHALO+1, JE
             disp = IHALO + IA * ( j - JE+JHALO-1 )
             call MPI_PUT( var(IS,j), ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                           PRC_next(PRC_N), disp, ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8
          enddo
       endif
       ! To S HALO communicate
       if ( PRC_HAS_S ) then
          do j = JS, JS+JHALO-1
             disp = IHALO + IA * ( j - JS + JHALO )
             call MPI_PUT( var(IS,j), ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                           PRC_next(PRC_S), disp, ginfo(gid)%size2D_NS8, COMM_datatype_t, &
                           ginfo(gid)%win_packNS(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_NS8
          enddo
       endif

       !$acc end host_data

       if ( .not. PRC_TwoD ) then

          call PROF_rapend  ('COMM_mpi_post', 3, disable_barrier=.true.)
          call packWE_2D( IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, gid, vid)
          call PROF_rapstart('COMM_mpi_post', 3, disable_barrier=.true.)

          !$acc host_data use_device(var)
#ifdef _OPENACC
          ptr => ginfo(gid)%sendpack_P2WE(:,:,vid)
          !$acc host_data use_device(ptr)
#endif

          ! To W HALO communicate
          if ( PRC_HAS_W ) then
             disp = int( ginfo(gid)%size2D_WE, kind=MPI_ADDRESS_KIND ) * ginfo(gid)%KA
#ifdef _OPENACC
             call MPI_PUT( ptr(:,1), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
             call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,1,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
                           PRC_next(PRC_W), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
                           ginfo(gid)%win_packWE(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE
          endif
          ! To E HALO communicate
          if ( PRC_HAS_E ) then
             disp = 0
#ifdef _OPENACC
             call MPI_PUT( ptr(:,2), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#else
             call MPI_PUT( ginfo(gid)%sendpack_P2WE(:,2,vid), ginfo(gid)%size2D_WE, COMM_datatype_t, &
#endif
                           PRC_next(PRC_E), disp, ginfo(gid)%size2D_WE, COMM_datatype_t, &
                           ginfo(gid)%win_packWE(vid), ierr )
             nsend = nsend + ginfo(gid)%size2D_WE
          endif
          !$acc end host_data
          ! To NW HALO communicate
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             do j = JE-JHALO+1, JE
                disp = IE + IA * ( j - JE+JHALO-1 )
                call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_NW), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_N ) then
             do j = JE-JHALO+1, JE
                disp = IA * ( j - JE+JHALO-1 )
                call MPI_PUT( var(1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_N), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_W ) then
             do j = JE+1, JA
                disp = IE + IA * ( j - JE-1 + JHALO )
                call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_W), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          endif
          ! To NE HALO communicate
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             do j = JE-JHALO+1, JE
                disp = IA * ( j - JE+JHALO-1 )
                call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_NE), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_N ) then
             do j = JE-JHALO+1, JE
                disp = IE + IA * ( j - JE+JHALO-1 )
                call MPI_PUT( var(IE+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_N), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_E ) then
             do j = JE+1, JA
                disp = IA * ( j - JE-1 + JHALO )
                call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_E), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          endif
          ! To SW HALO communicate
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             do j = JS, JS+JHALO-1
                disp = IE + IA * ( j - JS + JHALO )
                call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_SW), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_S ) then
             do j = JS, JS+JHALO-1
                disp = IA * ( j - JS + JHALO )
                call MPI_PUT( var(1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_S), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_W ) then
             do j = 1, JS-1
                disp = IE + IA * ( j - 1 )
                call MPI_PUT( var(IS,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_W), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          endif
          ! To SE HALO communicate
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             do j = JS, JS+JHALO-1
                disp = IA * ( j - JS + JHALO )
                call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_SE), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_S ) then
             do j = JS, JS+JHALO-1
                disp = IE + IA * ( j - JS + JHALO )
                call MPI_PUT( var(IE+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_S), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          else if ( PRC_HAS_E ) then
             do j = 1, JS-1
                disp = IA * ( j - 1 )
                call MPI_PUT( var(IE-IHALO+1,j), ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              PRC_next(PRC_E), disp, ginfo(gid)%size2D_4C, COMM_datatype_t, &
                              ginfo(gid)%win_packNS(vid), ierr )
                nsend = nsend + ginfo(gid)%size2D_4C
             enddo
          endif

          !$acc end host_data
       end if

    endif

    call MPI_Win_complete( ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_complete( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_post', 3)

    ! the data is transferred until MPI_Win_complete
    call count_bytes( 'COMM_vars', 'COMM_mpi_post', nsend )

    !$acc end data

    return
  end subroutine vars8_2D_mpi_onesided

  subroutine vars_3D_mpi_pc(var, gid, vid, pid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid        !< sequential number of the persistent variable
    integer, intent(in)     :: pid        !< ID of the packing buffer of the variable

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO
    integer :: ig
    logical :: started

    integer :: ierr
    !---------------------------------------------------------------------------

    KA = ginfo(gid)%KA
    IA = ginfo(gid)%IA
    IS = ginfo(gid)%IS
    IE = ginfo(gid)%IE
    JA = ginfo(gid)%JA
    JS = ginfo(gid)%JS
    JE = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO

    ig = ginfo(gid)%pc_group(vid)
    if ( ig > 0 ) then
       call COMM_group_post( ginfo(gid)%grp(ig), ginfo(gid)%pc_slot(vid), gid )
       if ( ginfo(gid)%grp(ig)%state == COMM_PC_GROUP_BATCH ) then
          call COMM_group_pack_start( var, gid, ginfo(gid)%grp(ig), ginfo(gid)%pc_slot(vid), started )
          if ( started ) call COMM_queued_grp( gid, Q_GRP, ig )
          return
       end if
    end if

    if ( ginfo(gid)%pc_ndir(vid) == 2 ) then
       ! the column to W (the row to S is sent from the variable)
       if ( PRC_HAS_W .and. IHALO > 0 .and. .not. PRC_TwoD ) then
          call packEN_3D( KA, IA, IS, JA, JS, JE, &
                          var, ginfo(gid)%sendpack_P2WE(:,1,pid) )
       end if
    else if ( ginfo(gid)%pc_layout2 .and. ginfo(gid)%pc_ndir(vid) == 8 ) then
       ! the W/E halos and the corners (the N/S rows are sent from the variable)
       call L2_pack( var, ginfo(gid)%sendpack_L2(:,pid), gid )
    else if ( .not. PRC_TwoD ) then
       call packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                       IHALO, &
                       var, gid, pid)
    end if

#ifdef _OPENACC
    call PROF_rapstart('COMM_pack_wait', 3)
    call COMM_acc_wait
    call PROF_rapend  ('COMM_pack_wait', 3)
#endif
    call PROF_rapstart('COMM_mpi_post', 3)
    call MPI_STARTALL(ginfo(gid)%preq_cnt(vid), ginfo(gid)%preq_list(1:ginfo(gid)%preq_cnt(vid),vid), ierr)
    if ( ginfo(gid)%pc_ndir(vid) == 4 ) then
       call COMM_posted_pb( gid, pid, ginfo(gid)%ns4 )
    else if ( ginfo(gid)%pc_ndir(vid) == 2 ) then
       call COMM_posted_pb( gid, pid, ginfo(gid)%nsEN )
    else if ( ginfo(gid)%pc_layout2 ) then
       call COMM_posted_pb( gid, pid, ginfo(gid)%ns8_L2 )
    else
       call COMM_posted_pb( gid, pid, ginfo(gid)%ns8_cur )
    end if
    call PROF_rapend  ('COMM_mpi_post', 3)

    call COMM_drain

    return
  end subroutine vars_3D_mpi_pc

  subroutine wait_3D_mpi(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO

    integer :: ierr
    !---------------------------------------------------------------------------

    call COMM_waited_pb( gid, vid )

    !--- wait packets
    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_WAITALL( ginfo(gid)%req_cnt (vid),                           &
                      ginfo(gid)%req_list(1:ginfo(gid)%req_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                &
                      ierr                                                )
    call PROF_rapend  ('COMM_mpi_wait', 3)

    call count_bytes( 'COMM_wait', 'COMM_mpi_wait', ginfo(gid)%send_cnt(vid) )
    if ( ginfo(gid)%req_L2(vid) ) then
       ! all the requests have completed: the N/S halos (whole rows) are in var
       call L2_unpack( var, ginfo(gid)%recvpack_L2(:,vid), gid )
    else if ( .not. PRC_TwoD ) then
       KA = ginfo(gid)%KA
       IA = ginfo(gid)%IA
       IS = ginfo(gid)%IS
       IE = ginfo(gid)%IE
       JA = ginfo(gid)%JA
       JS = ginfo(gid)%JS
       JE = ginfo(gid)%JE
       IHALO = ginfo(gid)%IHALO
       call unpackWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, &
                         var, ginfo(gid)%recvpack_WE2P(:,:,vid) )
    end if

    return
  end subroutine wait_3D_mpi

  subroutine wait_3D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    real(RP), pointer, contiguous :: pack(:)

    integer :: ierr
    !---------------------------------------------------------------------------

    KA = ginfo(gid)%KA
    IA = ginfo(gid)%IA
    IS = ginfo(gid)%IS
    IE = ginfo(gid)%IE
    JA = ginfo(gid)%JA
    JS = ginfo(gid)%JS
    JE = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_wait( ginfo(gid)%win_packWE(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)
    if ( .not. PRC_TwoD ) then
       call C_F_pointer( ginfo(gid)%recvbuf_WE(vid), pack, (/ginfo(gid)%size2D_WE*KA*2/) )
       call unpackWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, &
                         var, pack )
    end if

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_wait( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)
    call C_F_pointer( ginfo(gid)%recvbuf_NS(vid), pack, (/ginfo(gid)%size2D_NS4*KA*2/) )
    call unpackNS_3D( KA, IA, IS, IE, JA, JS, JE, &
                      JHALO, ginfo(gid)%put_corner(vid), &
                      var, pack )

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_post( group_packWE, MPI_MODE_NOSTORE, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_post( group_packNS, MPI_MODE_NOSTORE, ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)

    return
  end subroutine wait_3D_mpi_onesided

  subroutine wait_2D_mpi(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO

    integer :: ierr
    !---------------------------------------------------------------------------

    call COMM_waited_pb( gid, vid )

    !--- wait packets
    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_WAITALL( ginfo(gid)%req_cnt(vid),                            &
                      ginfo(gid)%req_list(1:ginfo(gid)%req_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                &
                      ierr                                                )
    call PROF_rapend  ('COMM_mpi_wait', 3)

    call count_bytes( 'COMM_wait', 'COMM_mpi_wait', ginfo(gid)%send_cnt(vid) )
    if ( .not. PRC_TwoD ) then
       KA = ginfo(gid)%KA
       IA = ginfo(gid)%IA
       IS = ginfo(gid)%IS
       IE = ginfo(gid)%IE
       JA = ginfo(gid)%JA
       JS = ginfo(gid)%JS
       JE = ginfo(gid)%JE
       IHALO = ginfo(gid)%IHALO
       call unpackWE_2D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, &
                         var, ginfo(gid)%recvpack_WE2P(:,:,vid) )
    end if

    return
  end subroutine wait_2D_mpi

  subroutine wait_2D_mpi_onesided(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO, JHALO

    real(RP), pointer, contiguous :: pack(:)

    integer :: ierr
    !---------------------------------------------------------------------------

    KA = ginfo(gid)%KA
    IA = ginfo(gid)%IA
    IS = ginfo(gid)%IS
    IE = ginfo(gid)%IE
    JA = ginfo(gid)%JA
    JS = ginfo(gid)%JS
    JE = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    JHALO = ginfo(gid)%JHALO

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_wait( ginfo(gid)%win_packWE(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)
    if ( .not. PRC_TwoD ) then
       call C_F_pointer( ginfo(gid)%recvbuf_WE(vid), pack, (/ginfo(gid)%size2D_WE*KA*2/)  )
       call unpackWE_2D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, &
                         var, pack )
    end if

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_wait( ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)
    call C_F_pointer( ginfo(gid)%recvbuf_NS(vid), pack, (/ginfo(gid)%size2D_NS4*KA*2/)  )
    call unpackNS_2D( IA, IS, IE, JA, JS, JE, &
                      JHALO, ginfo(gid)%put_corner(vid), &
                      var, pack )

    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_Win_post( group_packWE, MPI_MODE_NOSTORE, ginfo(gid)%win_packWE(vid), ierr )
    call MPI_Win_post( group_packNS, MPI_MODE_NOSTORE, ginfo(gid)%win_packNS(vid), ierr )
    call PROF_rapend  ('COMM_mpi_wait', 3)

    return
  end subroutine wait_2D_mpi_onesided

  subroutine wait_3D_mpi_pc(var, gid, vid, pid, async)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none
    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid        !< sequential number of the persistent variable
    integer,  intent(in)    :: pid        !< ID of the packing buffer of the variable
    logical,  intent(in)    :: async      !< the unpacking of a member of a group in batch may be left in the queue

    integer :: KA
    integer :: IA, IS, IE
    integer :: JA, JS, JE
    integer :: IHALO
    integer :: ig, m

    integer :: ierr
    !---------------------------------------------------------------------------

    ig = ginfo(gid)%pc_group(vid)
    if ( ig > 0 ) then
       m = ginfo(gid)%pc_slot(vid)
       ! the member is waited in a round of its group with all the members posted (the checks of
       ! COMM_wait and of the declaration ensure it; the messages of a batch are not waited otherwise)
       if ( ginfo(gid)%grp(ig)%mstat(m) /= 1 .or. ginfo(gid)%grp(ig)%nposted /= ginfo(gid)%grp(ig)%nmem ) then
          LOG_ERROR("COMM_wait_3D",*) 'the round of the group is not in the state of a wait: ', trim(ginfo(gid)%grp(ig)%name)
          LOG_ERROR_CONT(*) 'grid, ID waited, state of the member, members posted, members: ', gid, vid + COMM_vsize_max, &
                            ginfo(gid)%grp(ig)%mstat(m), ginfo(gid)%grp(ig)%nposted, ginfo(gid)%grp(ig)%nmem
          call PRC_abort
       end if
       if ( ginfo(gid)%grp(ig)%state == COMM_PC_GROUP_BATCH ) then
          call COMM_group_wait_unpack( var, gid, ginfo(gid)%grp(ig), m, 'COMM_wait_pers', async )
          call COMM_group_waited( ginfo(gid)%grp(ig), m )
          return
       end if
       call COMM_group_waited( ginfo(gid)%grp(ig), m )
    end if

    call COMM_waited_pb( gid, pid )

    !--- wait packets
    call PROF_rapstart('COMM_mpi_wait', 3)
    call MPI_WAITALL( ginfo(gid)%preq_cnt (vid),                            &
                      ginfo(gid)%preq_list(1:ginfo(gid)%preq_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                  &
                      ierr                                                  )
    call PROF_rapend  ('COMM_mpi_wait', 3)

    call count_bytes( 'COMM_wait_pers', 'COMM_mpi_wait', ginfo(gid)%psend_cnt(vid) )
    KA = ginfo(gid)%KA
    IA = ginfo(gid)%IA
    IS = ginfo(gid)%IS
    IE = ginfo(gid)%IE
    JA = ginfo(gid)%JA
    JS = ginfo(gid)%JS
    JE = ginfo(gid)%JE
    IHALO = ginfo(gid)%IHALO
    if ( ginfo(gid)%pc_ndir(vid) == 2 ) then
       ! the row from N is in var
       if ( PRC_HAS_E .and. IHALO > 0 .and. .not. PRC_TwoD ) then
          call unpackEN_3D( KA, IA, IE, JA, JS, JE, &
                            var, ginfo(gid)%recvpack_WE2P(:,2,pid) )
       end if
    else if ( ginfo(gid)%pc_layout2 .and. ginfo(gid)%pc_ndir(vid) == 8 ) then
       ! all the requests have completed: the N/S halos (whole rows) are in var
       call L2_unpack( var, ginfo(gid)%recvpack_L2(:,pid), gid )
    else if ( .not. PRC_TwoD ) then
       call unpackWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, &
                         var, ginfo(gid)%recvpack_WE2P(:,:,pid) )
    end if

    return
  end subroutine wait_3D_mpi_pc

  !-----------------------------------------------------------------------------
  !> A two-sided exchange with the packing buffer pid is posted (at the end of the post, in the PROF
  !! item COMM_mpi_post; the requests are those of the owner of the buffer). With a limit of the
  !! sends in progress (COMM_nsend_posted_max > 0, issue #3625), it is counted with its nominal
  !! sends and queued. The completion of the oldest exchanges (COMM_drain) follows the PROF item
  subroutine COMM_posted_pb( gid, pid, nominal )
    implicit none

    integer, intent(in) :: gid
    integer, intent(in) :: pid     !< packing buffer of the exchange
    integer, intent(in) :: nominal !< nominal sends of the exchange

    integer :: nreq
    !---------------------------------------------------------------------------

    if ( COMM_nsend_posted_max <= 0 ) return

    nreq = COMM_pb_nreq( gid, pid )
    call COMM_check_nominal( "COMM_posted_pb", nreq, nominal, gid )

    COMM_post_seq = COMM_post_seq + 1
    ginfo(gid)%pb_seq  (pid) = COMM_post_seq
    ginfo(gid)%pb_nsend(pid) = nominal
    COMM_nsend_posted = COMM_nsend_posted + nominal
    call COMM_postq_push( gid, Q_PB, pid, COMM_post_seq )

    return
  end subroutine COMM_posted_pb

  !-----------------------------------------------------------------------------
  !> The messages of a group in batch are started (COMM_group_pack_start, the post of its last
  !! member, in the PROF item COMM_mpi_post): with a limit, the group is counted with the nominal
  !! sends of the layout 2 (ns8_L2). It is queued by COMM_queued_grp, after the return of
  !! COMM_group_pack_start
  subroutine COMM_posted_grp( gid, grp )
    implicit none

    integer,       intent(in)    :: gid
    type(group_t), intent(inout) :: grp !< the group
    !---------------------------------------------------------------------------

    if ( COMM_nsend_posted_max <= 0 ) return

    call COMM_check_nominal( "COMM_posted_grp", grp%nreq, ginfo(gid)%ns8_L2, gid )

    COMM_post_seq = COMM_post_seq + 1
    grp%post_seq   = COMM_post_seq
    grp%post_nsend = ginfo(gid)%ns8_L2
    COMM_nsend_posted = COMM_nsend_posted + grp%post_nsend

    return
  end subroutine COMM_posted_grp

  !-----------------------------------------------------------------------------
  !> A group in batch whose messages were just started and counted (COMM_posted_grp) is queued, and
  !! the oldest exchanges are completed by the limit (COMM_drain). Called by the post of the last
  !! member after COMM_group_pack_start returns, outside its PROF item COMM_mpi_post
  subroutine COMM_queued_grp( gid, qkind, ig )
    implicit none

    integer, intent(in) :: gid
    integer, intent(in) :: qkind !< Q_GRP or Q_UGRP
    integer, intent(in) :: ig    !< index of the group in its table
    !---------------------------------------------------------------------------

    if ( COMM_nsend_posted_max <= 0 ) return

    call COMM_postq_push( gid, qkind, ig, COMM_post_seq )
    call COMM_drain

    return
  end subroutine COMM_queued_grp

  !-----------------------------------------------------------------------------
  !> Completion (MPI_WAITALL) of the requests of a group in batch whose messages are started (see
  !! COMM_pb_complete)
  subroutine COMM_grp_complete( grp )
    implicit none

    type(group_t), intent(inout) :: grp

    integer :: ierr
    !---------------------------------------------------------------------------

    if ( grp%nreq == 0 ) return

    call MPI_WAITALL( grp%nreq, grp%req(1:grp%nreq), MPI_STATUSES_IGNORE, ierr )

    return
  end subroutine COMM_grp_complete

  !-----------------------------------------------------------------------------
  !> A group in batch at the head of the queue is completed by the limit (COMM_drain): it is no
  !! longer counted. Called with the group of the table, so it must not reach the tables through
  !! ginfo
  subroutine COMM_drain_grp( grp )
    implicit none

    type(group_t), intent(inout) :: grp
    !---------------------------------------------------------------------------

    call COMM_grp_complete( grp )
    COMM_nsend_posted = COMM_nsend_posted - grp%post_nsend
    grp%post_seq   = 0
    grp%post_nsend = 0

    return
  end subroutine COMM_drain_grp

  !-----------------------------------------------------------------------------
  !> Internal check of the nominal sends of an exchange: its requests (sends and receives) are
  !! at most twice its nominal sends
  subroutine COMM_check_nominal( routine_name, nreq, nominal, gid )
    use scale_prc, only: &
       PRC_abort
    implicit none

    character(len=*), intent(in) :: routine_name
    integer,          intent(in) :: nreq
    integer,          intent(in) :: nominal
    integer,          intent(in) :: gid
    !---------------------------------------------------------------------------

    if ( nreq > 2 * nominal ) then
       LOG_ERROR(routine_name,*) 'internal error: requests of the exchange exceed twice its nominal sends: ', &
                                 nreq, nominal, gid
       call PRC_abort
    end if

    return
  end subroutine COMM_check_nominal

  !-----------------------------------------------------------------------------
  !> Number of the requests of the two-sided exchange in progress with the packing buffer pid
  !! (those of the persistent variable that owns it, or those of the buffer)
  function COMM_pb_nreq( gid, pid ) result(nreq)
    implicit none

    integer, intent(in) :: gid
    integer, intent(in) :: pid
    integer :: nreq

    integer :: owner
    !---------------------------------------------------------------------------

    owner = ginfo(gid)%packbuf_owner(pid)
    if ( COMM_id_kind( owner ) == ID_PERS ) then
       nreq = ginfo(gid)%preq_cnt(owner-COMM_vsize_max)
    else
       nreq = ginfo(gid)%req_cnt(pid)
    end if

    return
  end function COMM_pb_nreq

  !-----------------------------------------------------------------------------
  !> Completion (MPI_WAITALL) of the requests of the two-sided exchange in progress with the
  !! packing buffer pid. A completed non-persistent request becomes
  !! MPI_REQUEST_NULL, and a completed persistent one inactive: the wait of the exchange
  !! (COMM_wait) returns at once from its MPI_WAITALL on them
  subroutine COMM_pb_complete( gid, pid )
    implicit none

    integer, intent(in) :: gid
    integer, intent(in) :: pid

    integer :: owner, s, n
    integer :: ierr
    !---------------------------------------------------------------------------

    owner = ginfo(gid)%packbuf_owner(pid)
    if ( COMM_id_kind( owner ) == ID_PERS ) then
       s = owner - COMM_vsize_max
       n = ginfo(gid)%preq_cnt(s)
       call MPI_WAITALL( n, ginfo(gid)%preq_list(1:n,s), MPI_STATUSES_IGNORE, ierr )
    else
       n = ginfo(gid)%req_cnt(pid)
       call MPI_WAITALL( n, ginfo(gid)%req_list(1:n,pid), MPI_STATUSES_IGNORE, ierr )
    end if

    return
  end subroutine COMM_pb_complete

  !-----------------------------------------------------------------------------
  !> The exchange with the packing buffer pid is waited (before its MPI_WAITALL in COMM_wait): it
  !! is no longer counted, unless it was completed by the limit already
  subroutine COMM_waited_pb( gid, pid )
    implicit none

    integer, intent(in) :: gid
    integer, intent(in) :: pid
    !---------------------------------------------------------------------------

    if ( ginfo(gid)%pb_seq(pid) == 0 ) return

    COMM_nsend_posted = COMM_nsend_posted - ginfo(gid)%pb_nsend(pid)
    ginfo(gid)%pb_seq  (pid) = 0
    ginfo(gid)%pb_nsend(pid) = 0
    call COMM_postq_trim

    return
  end subroutine COMM_waited_pb

  !-----------------------------------------------------------------------------
  !> The messages of a group in batch are waited (the first wait of the round): the group is no
  !! longer counted, unless it was completed by the limit already. Its entry is removed from the
  !! queue later (COMM_postq_trim at the next wait or drain, or the compaction)
  subroutine COMM_waited_grp( grp )
    implicit none

    type(group_t), intent(inout) :: grp
    !---------------------------------------------------------------------------

    if ( grp%post_seq == 0 ) return

    COMM_nsend_posted = COMM_nsend_posted - grp%post_nsend
    grp%post_seq   = 0
    grp%post_nsend = 0

    return
  end subroutine COMM_waited_grp

  !-----------------------------------------------------------------------------
  !> Completion of the oldest exchanges by the limit of the sends in progress (after a post, outside
  !! its PROF item COMM_mpi_post): while the nominal sends of the exchanges in progress exceed
  !! COMM_nsend_posted_max, the messages of the oldest exchange in the queue are completed
  !! (MPI_WAITALL, PROF item COMM_mpi_drain), except those of the exchange just posted, and it is no
  !! longer counted. The unpacking (and FILL_BND) stays in COMM_wait.
  !! This blocks until the neighbors have posted the exchange: it is made at the same posts in all
  !! the processes (the nominal sends are the same in all of them), so the exchanges must be posted
  !! in the same order in all the processes. It never waits for the messages of a group in batch
  !! that are not started (they are counted when they are started, at the post of the last member).
  !! The PROF item has no barrier: it is entered at the same posts in all the processes, directly
  !! after the barrier at the end of COMM_mpi_post (PROF_MPI_BARRIER). The bytes of the messages
  !! completed here are counted at their wait (COMM_mpi_wait)
  subroutine COMM_drain
    implicit none

    type(postq_t) :: e
    logical :: started
    !---------------------------------------------------------------------------

    if ( COMM_nsend_posted_max <= 0 ) return

    started = .false.
    do while ( COMM_nsend_posted > COMM_nsend_posted_max )
       call COMM_postq_trim
       if ( COMM_postq_n == 0 ) exit
       e = COMM_postq(COMM_postq_head)
       if ( e%seq == COMM_post_seq ) exit ! the exchange just posted

       if ( .not. started ) then
          call PROF_rapstart('COMM_mpi_drain', 3, disable_barrier=.true.)
          started = .true.
       end if
       select case ( e%kind )
       case ( Q_PB )
          call COMM_pb_complete( e%gid, e%idx )
          COMM_nsend_posted = COMM_nsend_posted - ginfo(e%gid)%pb_nsend(e%idx)
          ginfo(e%gid)%pb_seq  (e%idx) = 0
          ginfo(e%gid)%pb_nsend(e%idx) = 0
       case ( Q_GRP )
          call COMM_drain_grp( ginfo(e%gid)%grp(e%idx) )
       case default ! Q_UGRP
          call COMM_drain_grp( ginfo(e%gid)%ugrp(e%idx) )
       end select
       COMM_ndrain = COMM_ndrain + 1
    end do
    if ( started ) call PROF_rapend('COMM_mpi_drain', 3, disable_barrier=.true.)

    COMM_nsend_posted_peak = max( COMM_nsend_posted_peak, COMM_nsend_posted )

    return
  end subroutine COMM_drain

  !-----------------------------------------------------------------------------
  !> The entry of the queue is live: its exchange is in progress and counted
  function COMM_postq_live( e ) result(live)
    implicit none

    type(postq_t), intent(in) :: e
    logical :: live
    !---------------------------------------------------------------------------

    select case ( e%kind )
    case ( Q_PB )
       live = ginfo(e%gid)%pb_seq(e%idx) == e%seq
    case ( Q_GRP )
       live = ginfo(e%gid)%grp(e%idx)%post_seq == e%seq
    case default ! Q_UGRP
       live = ginfo(e%gid)%ugrp(e%idx)%post_seq == e%seq
    end select

    return
  end function COMM_postq_live

  !-----------------------------------------------------------------------------
  !> Remove the entries no longer live from the head of the queue
  subroutine COMM_postq_trim
    implicit none
    !---------------------------------------------------------------------------

    do while ( COMM_postq_n > 0 )
       if ( COMM_postq_live( COMM_postq(COMM_postq_head) ) ) exit
       COMM_postq_head = mod( COMM_postq_head, size(COMM_postq) ) + 1
       COMM_postq_n = COMM_postq_n - 1
    end do
    if ( COMM_postq_n == 0 ) COMM_postq_head = 1

    return
  end subroutine COMM_postq_trim

  !-----------------------------------------------------------------------------
  !> Add an entry at the tail of the queue (allocated at the first entry; compacted when it is
  !! full, and extended to twice the size if the live entries fill more than half of it)
  subroutine COMM_postq_push( gid, kind, idx, seq )
    implicit none

    integer,        intent(in) :: gid
    integer,        intent(in) :: kind
    integer,        intent(in) :: idx
    integer(int64), intent(in) :: seq

    integer :: pos
    !---------------------------------------------------------------------------

    if ( .not. allocated( COMM_postq ) ) then
       allocate( COMM_postq(COMM_POSTQ_INIT) )
       COMM_postq_head = 1
       COMM_postq_n    = 0
    end if
    if ( COMM_postq_n == size(COMM_postq) ) call COMM_postq_compact

    pos = mod( COMM_postq_head - 1 + COMM_postq_n, size(COMM_postq) ) + 1
    COMM_postq(pos)%gid  = gid
    COMM_postq(pos)%kind = kind
    COMM_postq(pos)%idx  = idx
    COMM_postq(pos)%seq  = seq
    COMM_postq_n = COMM_postq_n + 1

    return
  end subroutine COMM_postq_push

  !-----------------------------------------------------------------------------
  !> Keep only the live entries of the full queue, in their order, from the first position; the
  !! queue is extended to twice the size if they fill more than half of it (so that a compaction
  !! is made at most once every half of the size of the pushes)
  subroutine COMM_postq_compact
    implicit none

    type(postq_t), allocatable :: q(:)
    integer :: cap, nlive, k, pos
    !---------------------------------------------------------------------------

    cap = size(COMM_postq)
    nlive = 0
    do k = 1, COMM_postq_n
       pos = mod( COMM_postq_head - 1 + k - 1, cap ) + 1
       if ( COMM_postq_live( COMM_postq(pos) ) ) nlive = nlive + 1
    end do

    if ( 2 * nlive > cap ) then
       allocate( q(cap*2) )
       LOG_INFO("COMM_postq_compact",*) 'The queue of the exchanges in progress is extended: ', cap*2
    else
       allocate( q(cap) )
    end if

    nlive = 0
    do k = 1, COMM_postq_n
       pos = mod( COMM_postq_head - 1 + k - 1, cap ) + 1
       if ( COMM_postq_live( COMM_postq(pos) ) ) then
          nlive = nlive + 1
          q(nlive) = COMM_postq(pos)
       end if
    end do

    call move_alloc( q, COMM_postq )
    COMM_postq_head = 1
    COMM_postq_n    = nlive

    return
  end subroutine COMM_postq_compact

  !-----------------------------------------------------------------------------
  !> Count the size of the sent data
  !! This tree does not have the data size statistics of PROF (PROF_count_bytes, PROF_rapbytes) of
  !! the upstream SCALE, so this routine does nothing.
  subroutine count_bytes( rapname2, rapname3, nsend )
    implicit none

    character(len=*), intent(in) :: rapname2 !< name of the level-2 item in which the data is transferred
    character(len=*), intent(in) :: rapname3 !< name of the level-3 item in which the data is transferred
    integer,          intent(in) :: nsend    !< # of the sent elements
    !---------------------------------------------------------------------------

    return
  end subroutine count_bytes

  subroutine packWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                        IHALO, &
                        var, gid, vid)
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO
    real(RP), intent(in) :: var(KA,IA,JA)
    integer,  intent(in) :: gid
    integer,  intent(in) :: vid

    integer :: k, i, j, n

#ifdef _OPENACC
    real(RP), pointer :: ptr(:,:,:)
    ptr => ginfo(gid)%sendpack_P2WE
#endif

    !$acc data copyin(var) if(acc_is_present(var))

    call PROF_rapstart('COMM_pack', 3)

    if ( PRC_HAS_W ) then
       !--- packing packets to West
       !$omp parallel do private(i,j,k,n) OMP_SCHEDULE_ collapse(2)
       !$acc parallel if(acc_is_present(var)) async
       !$acc loop collapse(2) gang
       do j = JS, JE
       do i = IS, IS+IHALO-1
       !$acc loop independent vector
       do k = 1, KA
          n = (j-JS) * KA * IHALO &
            + (i-IS) * KA         &
            + k
#ifdef _OPENACC
          ptr(n,1,vid) = var(k,i,j)
#else
          ginfo(gid)%sendpack_P2WE(n,1,vid) = var(k,i,j)
#endif
       enddo
       enddo
       enddo
       !$acc end parallel
    end if

    if ( PRC_HAS_E ) then
       !--- packing packets to East
       !$omp parallel do private(i,j,k,n) OMP_SCHEDULE_ collapse(2)
       !$acc parallel if(acc_is_present(var)) async
       !$acc loop collapse(2) gang
       do j = JS, JE
       do i = IE-IHALO+1, IE
       !$acc loop independent vector
       do k = 1, KA
          n = (j-JS)         * KA * IHALO &
            + (i-IE+IHALO-1) * KA         &
            + k
#ifdef _OPENACC
          ptr(n,2,vid) = var(k,i,j)
#else
          ginfo(gid)%sendpack_P2WE(n,2,vid) = var(k,i,j)
#endif
       enddo
       enddo
       enddo
       !$acc end parallel
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_pack', 3)

    !$acc end data

    return
  end subroutine packWE_3D

  !-----------------------------------------------------------------------------
  !> Pack the halos of the packed 8-direction exchange (the layout 2 and the groups in batch) into
  !! the sections of a buffer, in one kernel for all the directions. off gives the offset of the
  !! section of each direction (G_N etc.: to the neighbor in that direction). The rows in y (N/S)
  !! are packed only with with_NS (the batch; the layout 2 sends them from the variable), the W/E
  !! halos are the rows of L2_range_WE, and the corners are IHALO x JHALO blocks to the diagonal
  !! neighbors. The sections are those of pack8_sections, as in the requests.
  !! The kernel is left in the queue: the caller waits for it before the messages are started (one
  !! wait for all the members of a batch). The buffer is on the device (those of the layout 2 and
  !! of a group) where the kernel runs there; a variable that is not on the device (possible with
  !! an ID of COMM_vars8_unbound_init) is copied for the kernel, which is then waited here.
  !! var_dev_out gives whether the variable is on the device (always .false. without OpenACC)
  subroutine pack8_3D( KA, IA, IS, IE, JA, JS, JE, &
                       IHALO, JHALO, &
                       var, buf, nbuf, gid, with_NS, off, &
                       var_dev_out )
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO, JHALO
    real(RP), intent(in)    :: var(KA,IA,JA)
    integer,  intent(in)    :: nbuf
    real(RP), intent(inout) :: buf(nbuf)
    integer,  intent(in)    :: gid
    logical,  intent(in)    :: with_NS     !< the rows in y are packed
    integer,  intent(in)    :: off(G_NDIR) !< offsets of the sections (to the neighbor)
    logical,  intent(out), optional :: var_dev_out !< the variable is on the device

    integer :: oN, oS, oW, oE, oNW, oNE, oSW, oSE
    integer :: i0, i1, ni, jw0, jw1
    logical :: with_x, has_N, has_S, has_W, has_E, do_N, do_S
    integer :: ngang
    logical :: on_dev, var_dev
    integer :: k, i, j
    !---------------------------------------------------------------------------

    ! on the device: the variable is there, or the buffer is that of a group (with_NS), to which the
    ! requests are bound on the device (a variable that is not there is copied for the kernel)
    on_dev  = .false.
    var_dev = .false.
#ifdef _OPENACC
    var_dev = acc_is_present(var)
    on_dev  = var_dev .or. with_NS
#endif
    if ( present(var_dev_out) ) var_dev_out = var_dev

    ! local copies used in the compute region
    oN  = off(G_N )
    oS  = off(G_S )
    oW  = off(G_W )
    oE  = off(G_E )
    oNW = off(G_NW)
    oNE = off(G_NE)
    oSW = off(G_SW)
    oSE = off(G_SE)

    call pack8_sections( gid, with_x, has_N, has_S, has_W, has_E, i0, i1 )
    ni = i1 - i0 + 1
    do_N = with_NS .and. has_N
    do_S = with_NS .and. has_S
    call L2_range_WE( gid, jw0, jw1 )

    ! the largest loop
    ngang = 1
    if ( with_NS ) ngang = max( ngang, JHALO * ni )
    if ( with_x  ) ngang = max( ngang, ( jw1 - jw0 + 1 ) * IHALO, JHALO * IHALO )

    ! The communication buffer stays on the device. If var is copied from the host, wait before releasing it.
    !$acc data copyin(var) if(on_dev)

    call PROF_rapstart('COMM_pack', 3)

    ! one kernel for all the directions: the blocks write disjoint ranges.
    ! The number of gangs is given explicitly: without it, the compiler takes it from one of the loops
    ! (e.g., a corner block, JHALO*IHALO gangs), and the larger loops run on a few gangs
    !$acc parallel num_gangs(ngang) if(on_dev) async
    if ( do_N ) then
       !--- to N
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE-JHALO+1, JE
       do i = i0, i1
       !$acc loop independent vector
       do k = 1, KA
          buf( oN + ( ( j - JE + JHALO - 1 ) * ni + i - i0 ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( do_S ) then
       !--- to S
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JS, JS+JHALO-1
       do i = i0, i1
       !$acc loop independent vector
       do k = 1, KA
          buf( oS + ( ( j - JS ) * ni + i - i0 ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_W ) then
       !--- to W
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = jw0, jw1
       do i = IS, IS+IHALO-1
       !$acc loop independent vector
       do k = 1, KA
          buf( oW + ( ( j - jw0 ) * IHALO + i - IS ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_E ) then
       !--- to E
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = jw0, jw1
       do i = IE-IHALO+1, IE
       !$acc loop independent vector
       do k = 1, KA
          buf( oE + ( ( j - jw0 ) * IHALO + i - IE + IHALO - 1 ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_N .and. has_W ) then
       !--- to NW
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE-JHALO+1, JE
       do i = IS, IS+IHALO-1
       !$acc loop independent vector
       do k = 1, KA
          buf( oNW + ( ( j - JE + JHALO - 1 ) * IHALO + i - IS ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_N .and. has_E ) then
       !--- to NE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE-JHALO+1, JE
       do i = IE-IHALO+1, IE
       !$acc loop independent vector
       do k = 1, KA
          buf( oNE + ( ( j - JE + JHALO - 1 ) * IHALO + i - IE + IHALO - 1 ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_S .and. has_W ) then
       !--- to SW
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JS, JS+JHALO-1
       do i = IS, IS+IHALO-1
       !$acc loop independent vector
       do k = 1, KA
          buf( oSW + ( ( j - JS ) * IHALO + i - IS ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if

    if ( has_S .and. has_E ) then
       !--- to SE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JS, JS+JHALO-1
       do i = IE-IHALO+1, IE
       !$acc loop independent vector
       do k = 1, KA
          buf( oSE + ( ( j - JS ) * IHALO + i - IE + IHALO - 1 ) * KA + k ) = var(k,i,j)
       enddo
       enddo
       enddo
    end if
    !$acc end parallel

    call PROF_rapend('COMM_pack', 3)

#ifdef _OPENACC
    if ( on_dev .and. .not. var_dev ) then
       ! the copy of the variable is removed at the end of the data region
       call COMM_acc_wait
    end if
#endif

    !$acc end data

    return
  end subroutine pack8_3D

  !-----------------------------------------------------------------------------
  !> Unpack the halos of the packed 8-direction exchange (see pack8_3D) from the sections of a
  !! buffer, after all its messages have arrived, in one kernel for all the directions. off gives
  !! the offset of the section from the neighbor in each direction (G_N etc.). The ranges do not
  !! overlap: the N/S halos (only with with_NS) exclude the halo columns on the sides with a
  !! neighbor in x, the W/E halos the halo rows on the sides with a neighbor in y (L2_range_WE),
  !! and the corners come from the diagonal neighbors, which exist only where the neighbors in x
  !! and in y exist
  subroutine unpack8_3D( KA, IA, IS, IE, JA, JS, JE, &
                         IHALO, JHALO, &
                         var, buf, nbuf, gid, with_NS, off, async )
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO, JHALO
    real(RP), intent(inout) :: var(KA,IA,JA)
    integer,  intent(in)    :: nbuf
    real(RP), intent(in)    :: buf(nbuf)
    integer,  intent(in)    :: gid
    logical,  intent(in)    :: with_NS     !< the rows in y are unpacked
    integer,  intent(in)    :: off(G_NDIR) !< offsets of the sections (from the neighbor)
    logical,  intent(in), optional :: async !< the kernel is left in the queue if the arrays are on the device (default: .false.)

    integer :: oN, oS, oW, oE, oNW, oNE, oSW, oSE
    integer :: i0, i1, ni, iu0, iu1, jw0, jw1
    logical :: with_x, has_N, has_S, has_W, has_E, do_N, do_S
    integer :: ngang
    logical :: on_dev
    logical :: wait_dev ! the kernel is waited for here
    integer :: k, i, j
    !---------------------------------------------------------------------------

    ! on the device: the variable is there, or the buffer is that of a group (with_NS), to which the
    ! requests are bound on the device (a variable that is not there is copied for the kernel)
    on_dev = .false.
#ifdef _OPENACC
    on_dev = acc_is_present(var) .or. with_NS
#endif

    wait_dev = .true.
    if ( present(async) ) wait_dev = .not. async
#ifdef _OPENACC
    ! the copies are removed at the end of the data region
    if ( on_dev ) wait_dev = wait_dev .or. .not. ( acc_is_present(var) .and. acc_is_present(buf) )
#endif

    ! local copies used in the compute region
    oN  = off(G_N )
    oS  = off(G_S )
    oW  = off(G_W )
    oE  = off(G_E )
    oNW = off(G_NW)
    oNE = off(G_NE)
    oSW = off(G_SW)
    oSE = off(G_SE)

    ! columns of the rows in y in the message (i0:i1) and those unpacked (iu0:iu1)
    call pack8_sections( gid, with_x, has_N, has_S, has_W, has_E, i0, i1 )
    ni  = i1 - i0 + 1
    iu0 = i0
    iu1 = i1
    if ( has_W ) iu0 = IS
    if ( has_E ) iu1 = IE
    do_N = with_NS .and. has_N
    do_S = with_NS .and. has_S
    call L2_range_WE( gid, jw0, jw1 )

    ! the largest loop
    ngang = 1
    if ( with_NS ) ngang = max( ngang, JHALO * ( iu1 - iu0 + 1 ) )
    if ( with_x  ) ngang = max( ngang, ( jw1 - jw0 + 1 ) * IHALO, JHALO * IHALO )

    !$acc data copy(var) copyin(buf) if(on_dev)

    call PROF_rapstart('COMM_unpack', 3)

    ! one kernel for all the directions: the blocks write disjoint ranges.
    ! The number of gangs is given explicitly (the largest loop; see pack8_3D)
    !$acc parallel num_gangs(ngang) if(on_dev) async
    if ( do_S ) then
       !--- from S
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = 1, JS-1
       do i = iu0, iu1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oS + ( ( j - 1 ) * ni + i - i0 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( do_N ) then
       !--- from N
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE+1, JA
       do i = iu0, iu1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oN + ( ( j - JE - 1 ) * ni + i - i0 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_W ) then
       !--- from W
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = jw0, jw1
       do i = 1, IS-1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oW + ( ( j - jw0 ) * IHALO + i - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_E ) then
       !--- from E
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = jw0, jw1
       do i = IE+1, IA
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oE + ( ( j - jw0 ) * IHALO + i - IE - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_N .and. has_W ) then
       !--- from NW
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE+1, JA
       do i = 1, IS-1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oNW + ( ( j - JE - 1 ) * IHALO + i - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_N .and. has_E ) then
       !--- from NE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = JE+1, JA
       do i = IE+1, IA
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oNE + ( ( j - JE - 1 ) * IHALO + i - IE - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_S .and. has_W ) then
       !--- from SW
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = 1, JS-1
       do i = 1, IS-1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oSW + ( ( j - 1 ) * IHALO + i - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if

    if ( has_S .and. has_E ) then
       !--- from SE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc loop collapse(2) gang
       do j = 1, JS-1
       do i = IE+1, IA
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf( oSE + ( ( j - 1 ) * IHALO + i - IE - 1 ) * KA + k )
       enddo
       enddo
       enddo
    end if
    !$acc end parallel

    if ( wait_dev ) call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpack8_3D

  subroutine packWE_2D( IA, IS, IE, JA, JS, JE, &
                        IHALO, &
                        var, gid, vid)
    implicit none
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO
    real(RP), intent(in) :: var(IA,JA)
    integer,  intent(in) :: vid
    integer,  intent(in) :: gid

    integer :: i, j, n

#ifdef _OPENACC
    real(RP), pointer :: ptr(:,:,:)
    ptr => ginfo(gid)%sendpack_P2WE
#endif
    !$acc data copyin(var) if(acc_is_present(var))

    call PROF_rapstart('COMM_pack', 3)

    if ( PRC_HAS_W ) then
       !--- To 4-Direction HALO communicate
       !--- packing packets to West
       !$omp parallel do private(i,j,n) OMP_SCHEDULE_
       !$acc kernels if(acc_is_present(var)) async
       !$acc loop independent
       do j = JS, JE
       !$acc loop independent
       do i = IS, IS+IHALO-1
          n = (j-JS) * IHALO &
            + (i-IS) + 1
#ifdef _OPENACC
          ptr(n,1,vid) = var(i,j)
#else
          ginfo(gid)%sendpack_P2WE(n,1,vid) = var(i,j)
#endif
       enddo
       enddo
       !$acc end kernels
    end if

    if ( PRC_HAS_E ) then
       !--- packing packets to East
       !$omp parallel do private(i,j,n) OMP_SCHEDULE_
       !$acc kernels if(acc_is_present(var)) async
       !$acc loop independent
       do j = JS, JE
       !$acc loop independent
       do i = IE-IHALO+1, IE
          n = (j-JS)         * IHALO &
            + (i-IE+IHALO-1) + 1
#ifdef _OPENACC
          ptr(n,2,vid) = var(i,j)
#else
          ginfo(gid)%sendpack_P2WE(n,2,vid) = var(i,j)
#endif
       enddo
       enddo
       !$acc end kernels
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_pack', 3)

    !$acc end data

    return
  end subroutine packWE_2D

  !-----------------------------------------------------------------------------
  !> Pack the column i = IS (j = JS:JE) of the EN exchange (COMM_vars_EN), sent to the neighbor in W
  subroutine packEN_3D( KA, IA, IS, JA, JS, JE, &
                        var, buf )
    implicit none
    integer,  intent(in)    :: KA
    integer,  intent(in)    :: IA, IS
    integer,  intent(in)    :: JA, JS, JE
    real(RP), intent(in)    :: var(KA,IA,JA)
    real(RP), intent(inout) :: buf(KA,JS:JE)

    integer :: j, k
    !---------------------------------------------------------------------------

    !$acc data copyin(var) copy(buf) if(acc_is_present(var))

    call PROF_rapstart('COMM_pack', 3)

    !$omp parallel do private(j,k) OMP_SCHEDULE_
    !$acc parallel if(acc_is_present(var)) async
    !$acc loop gang
    do j = JS, JE
    !$acc loop vector
    do k = 1, KA
       buf(k,j) = var(k,IS,j)
    enddo
    enddo
    !$acc end parallel

    call COMM_acc_wait

    call PROF_rapend('COMM_pack', 3)

    !$acc end data

    return
  end subroutine packEN_3D

  !-----------------------------------------------------------------------------
  !> Unpack the column i = IE+1 (j = JS:JE) of the EN exchange (COMM_vars_EN), received from the neighbor in E
  subroutine unpackEN_3D( KA, IA, IE, JA, JS, JE, &
                          var, buf )
    implicit none
    integer,  intent(in)    :: KA
    integer,  intent(in)    :: IA, IE
    integer,  intent(in)    :: JA, JS, JE
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in)    :: buf(KA,JS:JE)

    integer :: j, k
    !---------------------------------------------------------------------------

    !$acc data copy(var) copyin(buf) if(acc_is_present(var))

    call PROF_rapstart('COMM_unpack', 3)

    !$omp parallel do private(j,k) OMP_SCHEDULE_
    !$acc parallel if(acc_is_present(var)) async
    !$acc loop gang
    do j = JS, JE
    !$acc loop vector
    do k = 1, KA
       var(k,IE+1,j) = buf(k,j)
    enddo
    enddo
    !$acc end parallel

    call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpackEN_3D

  !-----------------------------------------------------------------------------
  subroutine unpackWE_3D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, buf )
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in)    :: buf(KA,IHALO,JS:JE,2)

    integer :: i, j, k
    !---------------------------------------------------------------------------

    !$acc data copy(var) copyin(buf) if(acc_is_present(var))

    call PROF_rapstart('COMM_unpack', 3)

    if ( PRC_HAS_E ) then
       !--- unpacking packets from East
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel if(acc_is_present(var)) async
       !$acc loop collapse(2) gang
       do j = JS, JE
       do i = IE+1, IA
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf(k,i-IE,j,2)
       enddo
       enddo
       enddo
       !$acc end parallel
    end if

    if ( PRC_HAS_W ) then
       !--- unpacking packets from West
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel if(acc_is_present(var)) async
       !$acc loop collapse(2) gang
       do j = JS, JE
       do i = 1, IS-1
       !$acc loop vector
       do k = 1, KA
          var(k,i,j) = buf(k,i,j,1)
       enddo
       enddo
       enddo
       !$acc end parallel
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpackWE_3D

  subroutine unpackWE_2D( KA, IA, IS, IE, JA, JS, JE, &
                          IHALO, &
                          var, buf )
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: IHALO
    real(RP), intent(inout) :: var(IA,JA)
    real(RP), intent(in)    :: buf(IHALO,JS:JE,KA,2)

    integer :: i, j
    !---------------------------------------------------------------------------

    !$acc data copy(var) copyin(buf) if(acc_is_present(var))

    call PROF_rapstart('COMM_unpack', 3)

    if( PRC_HAS_E ) then
        !--- unpacking packets from East
        !$omp parallel do private(i,j) OMP_SCHEDULE_
       !$acc kernels if(acc_is_present(var)) async
        do j = JS, JE
        do i = IE+1, IE+IHALO
           var(i,j) = buf(i-IE,j,1,2)
        enddo
        enddo
       !$acc end kernels
     end if

     if( PRC_HAS_W ) then
        !--- unpacking packets from West
        !$omp parallel do private(i,j) OMP_SCHEDULE_
       !$acc kernels if(acc_is_present(var)) async
        do j = JS, JE
        do i = IS-IHALO, IS-1
           var(i,j) = buf(i,j,1,1)
        enddo
        enddo
       !$acc end kernels
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpackWE_2D

  subroutine unpackNS_3D( KA, IA, IS, IE, JA, JS, JE, &
                          JHALO, put_corner, &
                          var, buf )
    implicit none
    integer, intent(in) :: KA
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: JHALO
    logical, intent(in) :: put_corner !< the corners are in the buffer (not in the 4-direction exchange)
    real(RP), intent(inout) :: var(KA,IA,JA)
    real(RP), intent(in)    :: buf(KA,IA,JHALO,2)

    integer :: i, j, k
    !---------------------------------------------------------------------------

    !$acc data copy(var) copyin(buf)

    call PROF_rapstart('COMM_unpack', 3)

    if ( PRC_HAS_S ) then
       !--- unpacking packets from S, SW, and SE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = 1, JS-1
       do i = 1, IA
       do k = 1, KA
          var(k,i,j) = buf(k,i,j,1)
       enddo
       enddo
       enddo
       !$acc end kernels
    else if ( put_corner ) then
       if ( PRC_HAS_W ) then
          !--- unpacking packets from SW
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = 1, JS-1
          do i = 1, IS-1
          do k = 1, KA
             var(k,i,j) = buf(k,i,j,1)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       if ( PRC_HAS_E ) then
          !--- unpacking packets from SE
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = 1, JS-1
          do i = IE+1, IA
          do k = 1, KA
             var(k,i,j) = buf(k,i,j,1)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    end if

    if ( PRC_HAS_N ) then
       !--- unpacking packets from N, NW, and NE
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc kernels async
       do j = JE+1, JA
       do i = 1, IA
       do k = 1, KA
          var(k,i,j) = buf(k,i,j-JE,2)
       enddo
       enddo
       enddo
       !$acc end kernels
    else if ( put_corner ) then
       if ( PRC_HAS_W ) then
          !--- unpacking packets from NW
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JE+1, JA
          do i = 1, IS-1
          do k = 1, KA
             var(k,i,j) = buf(k,i,j-JE,2)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
       if ( PRC_HAS_E ) then
          !--- unpacking packets from NE
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc kernels async
          do j = JE+1, JA
          do i = IE+1, IA
          do k = 1, KA
             var(k,i,j) = buf(k,i,j-JE,2)
          enddo
          enddo
          enddo
          !$acc end kernels
       end if
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpackNS_3D

  subroutine unpackNS_2D( IA, IS, IE, JA, JS, JE, &
                          JHALO, put_corner, &
                          var, buf )
    implicit none
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: JHALO
    logical, intent(in) :: put_corner !< the corners are in the buffer (not in the 4-direction exchange)
    real(RP), intent(inout) :: var(IA,JA)
    real(RP), intent(in)    :: buf(IA,JHALO,2)

    integer :: i, j
    !---------------------------------------------------------------------------

    !$acc data copy(var) copyin(buf)

    call PROF_rapstart('COMM_unpack', 3)

    if ( PRC_HAS_S ) then
       !--- unpacking packets from S, SW, and SE
       !$omp parallel do private(i,j) OMP_SCHEDULE_
       !$acc kernels async
       do j = 1, JS-1
       do i = 1, IA
          var(i,j) = buf(i,j,1)
       enddo
       enddo
       !$acc end kernels
    else if ( put_corner ) then
       if ( PRC_HAS_W ) then
          !--- unpacking packets from SW
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JS-1
          do i = 1, IS-1
             var(i,j) = buf(i,j,1)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( PRC_HAS_E ) then
          !--- unpacking packets from SE
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          !$acc kernels async
          do j = 1, JS-1
          do i = IE+1, IA
             var(i,j) = buf(i,j,1)
          enddo
          enddo
          !$acc end kernels
       end if
    end if

    if ( PRC_HAS_N ) then
       !--- unpacking packets from N, NW, and NE
       !$omp parallel do private(i,j) OMP_SCHEDULE_
       !$acc kernels async
       do j = JE+1, JA
       do i = 1, IA
          var(i,j) = buf(i,j-JE,2)
       enddo
       enddo
       !$acc end kernels
    else if ( put_corner ) then
       if ( PRC_HAS_W ) then
          !--- unpacking packets from NW
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          !$acc kernels async
          do j = JE+1, JA
          do i = 1, IS-1
             var(i,j) = buf(i,j-JE,2)
          enddo
          enddo
          !$acc end kernels
       end if
       if ( PRC_HAS_E ) then
          !--- unpacking packets from NE
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          !$acc kernels async
          do j = JE+1, JA
          do i = IE+1, IA
             var(i,j) = buf(i,j-JE,2)
          enddo
          enddo
          !$acc end kernels
       end if
    end if

    call COMM_acc_wait

    call PROF_rapend('COMM_unpack', 3)

    !$acc end data

    return
  end subroutine unpackNS_2D

  subroutine copy_boundary_3D(var, gid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid

    integer :: KA
    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO

    integer :: k, i, j
    !---------------------------------------------------------------------------

    !$acc data copy(var)

    KA    = ginfo(gid)%KA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    !$omp parallel

    !--- copy inner data to HALO(North)
    if ( .NOT. PRC_HAS_N ) then
       !$acc kernels async
       do j = JE+1, JE+JHALO
       !$omp do
       do i = IS, IE
       do k = 1, KA
          var(k,i,j) = var(k,i,JE)
       enddo
       enddo
       !$omp end do nowait
       enddo
       !$acc end kernels
    endif

    !--- copy inner data to HALO(South)
    if ( .NOT. PRC_HAS_S ) then
       !$acc kernels async
       !$acc loop independent
       do j = JS-JHALO, JS-1
       !$omp do
       do i = IS, IE
       do k = 1, KA
          var(k,i,j) = var(k,i,JS)
       enddo
       enddo
       !$omp end do nowait
       enddo
       !$acc end kernels
    endif

    if ( .not. PRC_TwoD ) then

       !--- copy inner data to HALO(East)
       if ( .NOT. PRC_HAS_E ) then
          !$acc kernels async
          !$omp do
          do j = JS, JE
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,IE,j)
          enddo
          enddo
          enddo
          !$omp end do nowait
          !$acc end kernels
       end if

       !--- copy inner data to HALO(West)
       if ( .NOT. PRC_HAS_W ) then
          !$acc kernels async
          !$omp do
          do j = JS, JE
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(:,i,j) = var(:,IS,j)
          enddo
          enddo
          !$omp end do nowait
          !$acc end kernels
       end if

       !--- copy inner data to HALO(NorthWest)
       if ( .NOT. PRC_HAS_N .AND. &
            .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          !$acc loop independent
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,IS,JE)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_N ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,i,JE)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          !$acc loop independent
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,IS,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(SouthWest)
       if ( .NOT. PRC_HAS_S .AND. &
            .NOT. PRC_HAS_W ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          !$acc loop independent
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,IS,JS)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_S ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,i,JS)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          !$acc loop independent
          do i = IS-IHALO, IS-1
          do k = 1, KA
             var(k,i,j) = var(k,IS,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(NorthEast)
       if ( .NOT. PRC_HAS_N .AND. &
            .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,IE,JE)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_N ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,i,JE)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,IE,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(SouthEast)
       if ( .NOT. PRC_HAS_S .AND. &
            .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,IE,JS)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_S ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,i,JS)
          enddo
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
          do k = 1, KA
             var(k,i,j) = var(k,IE,j)
          enddo
          enddo
          enddo
          !$acc end kernels
       endif

    end if

    !$omp end parallel

    call COMM_acc_wait

    !$acc end data

    return
  end subroutine copy_boundary_3D

  subroutine copy_boundary_2D(var, gid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid

    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO

    integer :: i, j
    !---------------------------------------------------------------------------

    !$acc data copy(var)

    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    !$omp parallel

    !--- copy inner data to HALO(North)
    if( .NOT. PRC_HAS_N ) then
       !$acc kernels async
       do j = JE+1, JE+JHALO
       !$omp do
       do i = IS, IE
          var(i,j) = var(i,JE)
       enddo
       !$omp end do nowait
       enddo
       !$acc end kernels
    endif

    !--- copy inner data to HALO(South)
    if( .NOT. PRC_HAS_S ) then
       !$acc kernels async
       !$acc loop independent
       do j = JS-JHALO, JS-1
       !$omp do
       do i = IS, IE
          var(i,j) = var(i,JS)
       enddo
       !$omp end do nowait
       enddo
       !$acc end kernels
    endif

    if ( .not. PRC_TwoD ) then

       if( .NOT. PRC_HAS_E ) then
          !$omp do
          !$acc kernels async
          do j = JS, JE
          do i = IE+1, IE+IHALO
             var(i,j) = var(IE,j)
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       endif

       if( .NOT. PRC_HAS_W ) then
          !$omp do
          !$acc kernels async
          do j = JS, JE
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(i,j) = var(IS,j)
          enddo
          enddo
          !$acc end kernels
          !$omp end do nowait
       endif

       !--- copy inner data to HALO(NorthWest)
       if( .NOT. PRC_HAS_N .AND. .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(i,j) = var(IS,JE)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_N ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IS-IHALO, IS-1
             var(i,j) = var(i,JE)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(i,j) = var(IS,j)
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(SouthWest)
       if( .NOT. PRC_HAS_S .AND. .NOT. PRC_HAS_W ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(i,j) = var(IS,JS)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_S ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          do i = IS-IHALO, IS-1
             var(i,j) = var(i,JS)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_W ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          !$acc loop independent
          do i = IS-IHALO, IS-1
             var(i,j) = var(IS,j)
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(NorthEast)
       if( .NOT. PRC_HAS_N .AND. .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
             var(i,j) = var(IE,JE)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_N ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
             var(i,j) = var(i,JE)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JE+1, JE+JHALO
          do i = IE+1, IE+IHALO
             var(i,j) = var(IE,j)
          enddo
          enddo
          !$acc end kernels
       endif

       !--- copy inner data to HALO(SouthEast)
       if( .NOT. PRC_HAS_S .AND. .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
             var(i,j) = var(IE,JS)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_S ) then
          !$acc kernels async
          !$acc loop independent
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
             var(i,j) = var(i,JS)
          enddo
          enddo
          !$acc end kernels
       elseif( .NOT. PRC_HAS_E ) then
          !$acc kernels async
          do j = JS-JHALO, JS-1
          do i = IE+1, IE+IHALO
             var(i,j) = var(IE,j)
          enddo
          enddo
          !$acc end kernels
       endif

    end if

    !$omp end parallel

    call COMM_acc_wait

    !$acc end data

    return
  end subroutine copy_boundary_2D

end module scale_comm_cartesC
