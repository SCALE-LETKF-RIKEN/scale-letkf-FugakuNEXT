!-------------------------------------------------------------------------------
!> module scale_atmos_dyn_tinteg_rkcommon
!!
!! @par Description
!!      A modoule providing utility for some runge-kutta schemes
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tinteg_rkcommon
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
  use scale_const, only:    &
     UNDEF  => CONST_UNDEF, &
     EPS => CONST_EPS

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !
  type, public :: RKInfo
    real(RP), allocatable :: rkcoef_a(:,:)
    real(RP), allocatable :: rkcoef_b(:)
    real(RP), allocatable :: work0(:,:,:,:)
    real(RP), allocatable :: work(:,:,:,:,:)
    real(RP), allocatable :: buf(:,:,:,:)
    integer :: var_num
    integer :: register_num
    integer :: stage_num

    integer, allocatable :: comm_ind(:)
    logical :: flux_flag
  end type


  public :: ATMOS_DYN_Tinteg_RKCommon_setup
  public :: ATMOS_DYN_Tinteg_RKCommon_finalize
  public :: ATMOS_DYN_Tinteg_RKCommon_rkwork_alloc
  public :: ATMOS_DYN_Tinteg_RKCommon_rkwork_dealloc
  public :: ATMOS_DYN_Tinteg_RKCommon_comm
  public :: ATMOS_DYN_Tinteg_RKCommon_comm_wait
  public :: ATMOS_DYN_Tinteg_RKCommon_setvar
  public :: ATMOS_DYN_Tinteg_RKCommon_init_mflx

  public :: ATMOS_DYN_Tinteg_RKCommon_nextstage
  public :: ATMOS_DYN_Tinteg_RKCommon_updateVar
  public :: ATMOS_DYN_Tinteg_RKCommon_updateFlux

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !----------------------------------------------------------------------------

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: RKCommon_fill
  private :: RKCommon_setvar_kernel
  private :: RKCommon_nextstage_kernel
  private :: RKCommon_updateVar_kernel
  private :: RKCommon_add_kernel
  private :: RKCommon_updateFlux_kernel
  private :: RKCommon_init_mflx_kernel

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !

  ! The arrays of RKInfo (work0, work, buf) are on the device in OpenACC builds (enter data in setup and
  ! rkwork_alloc). The kernels are in the private routines RKCommon_*_kernel and RKCommon_fill, which receive
  ! these arrays as explicit-shape dummies and the coefficients and the loop bounds as scalars;
  ! they are launched asynchronously on the default queue.

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------

  subroutine ATMOS_DYN_Tinteg_RKCommon_setup( this,                  &
      rk_stage_num, rk_register_num, rkcoef_a, rkcoef_b,             &
      varname_list, is_type_flux, alloc_rkwork_flag, comm_id_offset )

    use scale_comm_cartesC, only: COMM_vars8_init      
    implicit none
    
    type(RKInfo), intent(inout) :: this
    integer, intent(in) :: rk_stage_num
    integer, intent(in) :: rk_register_num
    real(RP), intent(in) :: rkcoef_a(rk_stage_num,rk_stage_num)
    real(RP), intent(in) :: rkcoef_b(rk_stage_num)
    character(*), intent(in) :: varname_list(:)
    logical, intent(in), optional :: is_type_flux
    logical, intent(in), optional :: alloc_rkwork_flag
    integer, intent(in), optional :: comm_id_offset

    integer :: reg_id
    integer :: var_id
    character(H_MID) :: rktag
    !------------------------------------------

    this%var_num = size(varname_list)
    this%stage_num = rk_stage_num
    this%register_num = rk_register_num
    if (present(is_type_flux)) then
      this%flux_flag = is_type_flux      
    else
      this%flux_flag = .false.
    end if


    if ( allocated(this%rkcoef_a) ) deallocate( this%rkcoef_a )
    if ( allocated(this%rkcoef_b) ) deallocate( this%rkcoef_b )
    allocate( this%rkcoef_a(this%stage_num,this%stage_num) )
    allocate( this%rkcoef_b(this%stage_num) )
    this%rkcoef_a(:,:) = rkcoef_a(:,:)
    this%rkcoef_b(:) = rkcoef_b(:)

    ! If necessary, allocate working arrays to register the tendencies at some RK stagaes. 

    if ( present(alloc_rkwork_flag) ) then
      if (alloc_rkwork_flag) call ATMOS_DYN_Tinteg_RKCommon_rkwork_alloc( this )
    end if

    ! Allocate an array to store variables at next RK stage

    ! In OpenACC builds, the buffer is put on the device before COMM_vars8_init, so that the communication of the
    ! buffer is registered with its device copy
    if ( allocated(this%buf) ) then
      !$acc exit data delete(this%buf)
      deallocate( this%buf )
    end if
    allocate( this%buf(KA,IA,JA,this%var_num) )
    !$acc enter data create(this%buf)

    call RKCommon_fill( this%var_num, this%buf, UNDEF )

    ! Prepair some information for communication with MPI

    if ( .not. this%flux_flag ) then
      if ( allocated(this%comm_ind) ) deallocate( this%comm_ind )
      allocate( this%comm_ind(this%var_num) )
      do var_id = 1, this%var_num
        this%comm_ind(var_id) = var_id
      end do
      if (present(comm_id_offset)) &
        this%comm_ind(:) = comm_id_offset + this%comm_ind(:) 

      do var_id = 1, this%var_num
        write(rktag,'(a,a)') trim(varname_list(var_id)), 'RK'
        call COMM_vars8_init( trim(rktag), this%buf(:,:,:,var_id), this%comm_ind(var_id) )
      end do
    end if

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_setup

  !> Free the arrays allocated in ATMOS_DYN_Tinteg_RKCommon_setup.
  !! The persistent communication variables registered with this%buf must be released
  !! (COMM_vars_finalize) before this call.
  subroutine ATMOS_DYN_Tinteg_RKCommon_finalize( this )
    implicit none

    type(RKInfo), intent(inout) :: this
    !------------------------------------------

    call ATMOS_DYN_Tinteg_RKCommon_rkwork_dealloc( this )

    if ( allocated(this%rkcoef_a) ) deallocate( this%rkcoef_a )
    if ( allocated(this%rkcoef_b) ) deallocate( this%rkcoef_b )
    if ( allocated(this%buf) ) then
      !$acc exit data delete(this%buf)
      deallocate( this%buf )
    end if
    if ( allocated(this%comm_ind) ) deallocate( this%comm_ind )

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_finalize

  !> Allocate the work arrays of a short time step.
  !! The work arrays are not initialized (except in the DEBUG build):
  !! nextstage and updateVar read only the elements written by the short step.
  subroutine ATMOS_DYN_Tinteg_RKCommon_rkwork_alloc( this )
    implicit none

    type(RKInfo), intent(inout) :: this
    !------------------------------------------

    if (this%register_num > 0 .and. (.not. this%flux_flag) ) then

      allocate( this%work0(KA,IA,JA,this%var_num) )
      allocate( this%work(KA,IA,JA,this%var_num,this%register_num) )
      !$acc enter data create(this%work0, this%work)

#ifdef DEBUG
      call RKCommon_fill( this%var_num,                   this%work0, UNDEF )
      call RKCommon_fill( this%var_num*this%register_num, this%work,  UNDEF )
#endif
    end if    

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_rkwork_alloc

  !> Free the work arrays of a short time step.
  !! In OpenACC builds, the kernels using them must be complete (!$acc wait) before this call.
  subroutine ATMOS_DYN_Tinteg_RKCommon_rkwork_dealloc( this )
    implicit none

    type(RKInfo), intent(inout) :: this
    !------------------------------------------

    if ( allocated(this%work) ) then
      !$acc exit data delete(this%work0, this%work)
      deallocate( this%work0 )
      deallocate( this%work )
    end if    

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_rkwork_dealloc

  subroutine ATMOS_DYN_Tinteg_RKCommon_comm( this )
    use scale_comm_cartesC, only: COMM_vars8  
    implicit none

    type(RKInfo), intent(inout) :: this

    integer :: var_id
    !------------------------------------------

    do var_id = 1, this%var_num
      call COMM_vars8( this%buf(:,:,:,var_id), this%comm_ind(var_id) )
    end do 

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_comm

  subroutine ATMOS_DYN_Tinteg_RKCommon_comm_wait( this )
    use scale_comm_cartesC, only: COMM_wait
    implicit none

    type(RKInfo), intent(inout) :: this

    integer :: var_id
    !------------------------------------------

    do var_id = 1, this%var_num
      call COMM_wait( this%buf(:,:,:,var_id), this%comm_ind(var_id), .false. )
    end do 
    
    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_comm_wait

  !> Set this%buf to the input of the next stage.
  !! For each variable iv, the points (KS-ko(iv):KE, IS-io(iv):ie(iv), JS-jo(iv):je(iv)) are updated.
  !! This range must lie within the elements of this%work(:,:,:,iv,stage) written by the short step;
  !! the other points of this%buf are left unchanged.
  subroutine ATMOS_DYN_TInteg_RKCommon_nextstage( this, nowstage, io, jo, ko, ie, je, dt )
    implicit none
    type(RKInfo), intent(inout) :: this
    integer, intent(in) :: nowstage
    integer, intent(in) :: io(this%var_num)
    integer, intent(in) :: jo(this%var_num)
    integer, intent(in) :: ko(this%var_num)   
    integer, intent(in) :: ie(this%var_num)
    integer, intent(in) :: je(this%var_num)
    real(RP), intent(in) :: dt
 
    integer :: iv, rks
 
    real(RP) :: a_(this%stage_num)
    !--------------------------------------

    a_(:) = dt * this%RKCoef_a(nowstage+1,:)

    ! work(:,:,:,iv,nowstage) = work(:,:,:,iv,nowstage) - work0(:,:,:,iv)
    ! buf (:,:,:,iv) = work0(:,:,:,iv) + a_(nowstage) * work(:,:,:,iv,nowstage)
    do iv=1, this%var_num
      call RKCommon_nextstage_kernel( this%var_num, this%register_num, iv, nowstage, &
                                      KS-ko(iv), IS-io(iv), ie(iv), JS-jo(iv), je(iv), &
                                      a_(nowstage),                                    &
                                      this%work0, this%work, this%buf                  )
    end do

    ! buf(:,:,:,iv) = buf(:,:,:,iv) + a_(rks) * work(:,:,:,iv,rks)
    do rks=1, nowstage-1
      if ( abs(this%RKCoef_a(nowstage+1,rks)) < EPS ) cycle
      do iv=1, this%var_num
        call RKCommon_add_kernel( this%var_num, iv, this%buf,                          &
                                  this%var_num, this%register_num, iv, rks, this%work, &
                                  a_(rks),                                             &
                                  KS-ko(iv), IS-io(iv), ie(iv), JS-jo(iv), je(iv)      )
      end do        
    end do

    return
  end subroutine ATMOS_DYN_TInteg_RKCommon_nextstage

  !> Set var to the result of the last stage.
  !! For each variable iv (vs:ve), the points (KS-ko(iv):KE, IS-io(iv):ie(iv), JS-jo(iv):je(iv)) are updated.
  !! This range must lie within the elements of this%work(:,:,:,iv,:) written by the short step;
  !! the other points of var are left unchanged.
  subroutine ATMOS_DYN_Tinteg_RKCommon_updateVar( this, io, jo, ko, ie, je, vs, ve, dt, var ) 
    implicit none
 
    type(RKInfo), intent(inout) :: this
    integer, intent(in) :: io(this%var_num)
    integer, intent(in) :: jo(this%var_num)
    integer, intent(in) :: ko(this%var_num)
    integer, intent(in) :: ie(this%var_num)
    integer, intent(in) :: je(this%var_num)
    real(RP), intent(in) :: dt
    integer, intent(in) :: vs, ve
    real(RP), intent(inout) :: var(KA,IA,JA,vs:ve)
 
    integer :: iv, rks
 
    real(RP) :: b_(this%stage_num)
    !--------------------------------------
 
    b_(:) = dt * this%rkcoef_b(:)

    ! var(:,:,:,iv) = work0(:,:,:,iv) + b_(rks) * ( work(:,:,:,iv,rks) - work0(:,:,:,iv) ) for the last stage rks
    rks = this%stage_num
    do iv=vs, ve
      call RKCommon_updateVar_kernel( this%var_num, this%register_num, iv, rks, ve-vs+1, iv-vs+1, &
                                      KS-ko(iv), IS-io(iv), ie(iv), JS-jo(iv), je(iv),           &
                                      b_(rks),                                                   &
                                      this%work0, this%work, var                                 )
    end do
    ! var(:,:,:,iv) = var(:,:,:,iv) + b_(rks) * work(:,:,:,iv,rks)
    do rks=1, this%stage_num-1
      do iv=vs, ve
        call RKCommon_add_kernel( ve-vs+1, iv-vs+1, var,                               &
                                  this%var_num, this%register_num, iv, rks, this%work, &
                                  b_(rks),                                             &
                                  KS-ko(iv), IS-io(iv), ie(iv), JS-jo(iv), je(iv)      )
      end do
    end do
    
    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_updateVar

  subroutine ATMOS_DYN_Tinteg_RKCommon_updateFlux( this, nowstage, io, jo, ko, va_, flux, &
                                                   iv_skip, face                            )
    implicit none

    type(RKInfo), intent(inout) :: this
    integer, intent(in) :: nowstage
    integer, intent(in) :: va_
    integer, intent(in) :: io(va_), jo(va_), ko(va_)
    real(RP), intent(inout) :: flux(KA,IA,JA,va_)
    integer, intent(in), optional :: iv_skip ! the component not updated (flux(:,:,:,iv_skip) is left as it is); 0: none
    integer, intent(in), optional :: face(3) ! (iv, i, j): only the column flux(:,i,j,iv) is updated (e.g. a held
                                             ! face in the halo, combined by the same arithmetic as the others)

    integer :: iv
    integer :: iv_skip_
    integer :: ivs, ive, iis(va_), iie(va_), jjs(va_), jje(va_)
    !--------------------------------------

    iv_skip_ = 0
    if ( present(iv_skip) ) iv_skip_ = iv_skip

    if ( present(face) ) then
      ivs = face(1)
      ive = face(1)
      iis(:) = face(2)
      iie(:) = face(2)
      jjs(:) = face(3)
      jje(:) = face(3)
    else
      ivs = 1
      ive = va_
      do iv=1, va_
        iis(iv) = IS-io(iv)
        iie(iv) = IE
        jjs(iv) = JS-jo(iv)
        jje(iv) = JE
      end do
    end if

    ! flux(:,:,:,iv) = rkcoef_b(1) * buf(:,:,:,iv) at the first stage, and
    ! flux(:,:,:,iv) = flux(:,:,:,iv) + rkcoef_b(nowstage) * buf(:,:,:,iv) at the others
    do iv=ivs, ive
      if ( iv == iv_skip_ ) cycle
      call RKCommon_updateFlux_kernel( this%var_num, va_, iv, nowstage == 1,                 &
                                       KS-ko(iv), iis(iv), iie(iv), jjs(iv), jje(iv),        &
                                       this%rkcoef_b(nowstage),                              &
                                       this%buf, flux                                        )
    end do

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_updateFlux

  !> Set the state at the beginning of the step (work0) and the input of the first stage (buf) of the variables
  !! vs:ve to var, at all the points.
  subroutine ATMOS_DYN_Tinteg_RKCommon_setvar( this, vs, ve, var )
    implicit none

    type(RKInfo), intent(inout) :: this
    integer,      intent(in)    :: vs, ve
    real(RP),     intent(in)    :: var(KA,IA,JA,vs:ve)

    integer :: iv
    !------------------------------------------

    do iv = vs, ve
      call RKCommon_setvar_kernel( this%var_num, iv, ve-vs+1, iv-vs+1, var, this%work0, this%buf )
    end do

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_setvar

  !> Copy the held faces of the mass flux at the lateral boundaries (and those of the neighbour process in the halo
  !! toward it, up to the row jeb_x in x and the column ieb_y in y) from mflx_hi into the buffer of the mass flux,
  !! which the short step reads. In QUICKDEBUG builds, the vertical halos of the buffer are set to UNDEF.
  subroutine ATMOS_DYN_Tinteg_RKCommon_init_mflx( this, mflx_hi, &
                                                  BND_W, BND_E, BND_S, BND_N, jeb_x, ieb_y )
    implicit none

    type(RKInfo), intent(inout) :: this
    real(RP),     intent(in)    :: mflx_hi(KA,IA,JA,3)
    logical,      intent(in)    :: BND_W
    logical,      intent(in)    :: BND_E
    logical,      intent(in)    :: BND_S
    logical,      intent(in)    :: BND_N
    integer,      intent(in)    :: jeb_x
    integer,      intent(in)    :: ieb_y
    !------------------------------------------

    call RKCommon_init_mflx_kernel( this%buf, mflx_hi, BND_W, BND_E, BND_S, BND_N, jeb_x, ieb_y )

    return
  end subroutine ATMOS_DYN_Tinteg_RKCommon_init_mflx

  !-----------------------------------------------------------------------------
  ! private kernels
  !-----------------------------------------------------------------------------

  !> var(:,:,:,1:nv) = val at all the points
  subroutine RKCommon_fill( nv, var, val )
    implicit none

    integer,  intent(in)  :: nv
    real(RP), intent(out) :: var(KA,IA,JA,nv)
    real(RP), intent(in)  :: val

    integer :: i, j, k, iv
    !------------------------------------------

    !$acc data copyout(var)

    do iv = 1, nv
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = 1, JA
      do i = 1, IA
      do k = 1, KA
         var(k,i,j,iv) = val
      end do
      end do
      end do
      !$acc end kernels
    end do

    !$acc wait
    !$acc end data

    return
  end subroutine RKCommon_fill

  !> work0(:,:,:,iv) = var(:,:,:,ivar) and buf(:,:,:,iv) = var(:,:,:,ivar) at all the points
  subroutine RKCommon_setvar_kernel( nv, iv, nvar, ivar, var, work0, buf )
    implicit none

    integer,  intent(in)    :: nv, iv
    integer,  intent(in)    :: nvar, ivar
    real(RP), intent(in)    :: var  (KA,IA,JA,nvar)
    real(RP), intent(inout) :: work0(KA,IA,JA,nv)
    real(RP), intent(inout) :: buf  (KA,IA,JA,nv)

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyin(var) copy(work0, buf)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
!OCL XFILL
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       work0(k,i,j,iv) = var(k,i,j,ivar)
       buf  (k,i,j,iv) = var(k,i,j,ivar)
    end do
    end do
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine RKCommon_setvar_kernel

  !> work(:,:,:,iv,s) = work(:,:,:,iv,s) - work0(:,:,:,iv) and buf(:,:,:,iv) = work0(:,:,:,iv) + a * work(:,:,:,iv,s)
  !! at (k0:KE, i0:i1, j0:j1)
  subroutine RKCommon_nextstage_kernel( nv, nr, iv, s, k0, i0, i1, j0, j1, a, work0, work, buf )
    implicit none

    integer,  intent(in)    :: nv, nr, iv, s
    integer,  intent(in)    :: k0, i0, i1, j0, j1
    real(RP), intent(in)    :: a
    real(RP), intent(in)    :: work0(KA,IA,JA,nv)
    real(RP), intent(inout) :: work (KA,IA,JA,nv,nr)
    real(RP), intent(inout) :: buf  (KA,IA,JA,nv)

    real(RP) :: var0
    integer  :: i, j, k
    !------------------------------------------

    !$acc data copyin(work0) copy(work, buf)

    !$omp parallel do private(i,j,k,var0) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = j0, j1
    do i = i0, i1
    do k = k0, KE
       var0 = work0(k,i,j,iv)
       work(k,i,j,iv,s) = work(k,i,j,iv,s) - var0
       buf(k,i,j,iv) = var0 + a * work(k,i,j,iv,s)
    end do
    end do
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine RKCommon_nextstage_kernel

  !> var(:,:,:,ivar) = work0(:,:,:,iv) + b * ( work(:,:,:,iv,s) - work0(:,:,:,iv) ) at (k0:KE, i0:i1, j0:j1)
  subroutine RKCommon_updateVar_kernel( nv, nr, iv, s, nvar, ivar, k0, i0, i1, j0, j1, b, work0, work, var )
    implicit none

    integer,  intent(in)    :: nv, nr, iv, s
    integer,  intent(in)    :: nvar, ivar
    integer,  intent(in)    :: k0, i0, i1, j0, j1
    real(RP), intent(in)    :: b
    real(RP), intent(in)    :: work0(KA,IA,JA,nv)
    real(RP), intent(in)    :: work (KA,IA,JA,nv,nr)
    real(RP), intent(inout) :: var  (KA,IA,JA,nvar)

    real(RP) :: var0
    integer  :: i, j, k
    !------------------------------------------

    !$acc data copyin(work0, work) copy(var)

    !$omp parallel do private(i,j,k,var0) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = j0, j1
    do i = i0, i1
    do k = k0, KE
       var0 = work0(k,i,j,iv)
       var(k,i,j,ivar) = var0  + b * ( work(k,i,j,iv,s) - var0 )
    end do
    end do
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine RKCommon_updateVar_kernel

  !> x(:,:,:,ix) = x(:,:,:,ix) + c * work(:,:,:,iv,s) at (k0:KE, i0:i1, j0:j1)
  subroutine RKCommon_add_kernel( nx, ix, x, nv, nr, iv, s, work, c, k0, i0, i1, j0, j1 )
    implicit none

    integer,  intent(in)    :: nx, ix
    real(RP), intent(inout) :: x(KA,IA,JA,nx)
    integer,  intent(in)    :: nv, nr, iv, s
    real(RP), intent(in)    :: work(KA,IA,JA,nv,nr)
    real(RP), intent(in)    :: c
    integer,  intent(in)    :: k0, i0, i1, j0, j1

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyin(work) copy(x)

    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc kernels async
    do j = j0, j1
    do i = i0, i1
    do k = k0, KE
       x(k,i,j,ix) = x(k,i,j,ix) + c * work(k,i,j,iv,s)
    end do
    end do
    end do
    !$acc end kernels

    !$acc end data

    return
  end subroutine RKCommon_add_kernel

  !> flux(:,:,:,iv) = b * buf(:,:,:,iv) (init) or flux(:,:,:,iv) + b * buf(:,:,:,iv) at (k0:KE, i0:i1, j0:j1)
  subroutine RKCommon_updateFlux_kernel( nv, va_, iv, init, k0, i0, i1, j0, j1, b, buf, flux )
    implicit none

    integer,  intent(in)    :: nv, va_, iv
    logical,  intent(in)    :: init
    integer,  intent(in)    :: k0, i0, i1, j0, j1
    real(RP), intent(in)    :: b
    real(RP), intent(in)    :: buf (KA,IA,JA,nv)
    real(RP), intent(inout) :: flux(KA,IA,JA,va_)

    integer :: i, j, k
    !------------------------------------------

    !$acc data copyin(buf) copy(flux)

    if ( init ) then
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = j0, j1
      do i = i0, i1
      do k = k0, KE
         flux(k,i,j,iv) = b * buf(k,i,j,iv)
      end do
      end do
      end do
      !$acc end kernels
    else
      !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
      !$acc kernels async
      do j = j0, j1
      do i = i0, i1
      do k = k0, KE
         flux(k,i,j,iv) = flux(k,i,j,iv) + b * buf(k,i,j,iv)
      end do
      end do
      end do
      !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine RKCommon_updateFlux_kernel

  !> the held faces of the mass flux (see ATMOS_DYN_Tinteg_RKCommon_init_mflx)
  subroutine RKCommon_init_mflx_kernel( buf, mflx_hi, BND_W, BND_E, BND_S, BND_N, jeb_x, ieb_y )
    implicit none

    real(RP), intent(inout) :: buf    (KA,IA,JA,3)
    real(RP), intent(in)    :: mflx_hi(KA,IA,JA,3)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    integer,  intent(in)    :: jeb_x
    integer,  intent(in)    :: ieb_y

    integer :: i, j, k
    !------------------------------------------

    !$acc data copy(buf) copyin(mflx_hi)

#ifdef QUICKDEBUG
    !$acc kernels async
    buf(   1:KS-1,:,:,:) = UNDEF
    buf(KE+1:KA  ,:,:,:) = UNDEF
    !$acc end kernels
#endif

    if ( BND_W ) then
       !$acc kernels async
       do j = JS, jeb_x
       do k = KS, KE
         buf(k,IS-1,j,2) = mflx_hi(k,IS-1,j,2)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_E ) then
       !$acc kernels async
       do j = JS, jeb_x
       do k = KS, KE
         buf(k,IE,j,2) = mflx_hi(k,IE,j,2)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_S ) then
       !$acc kernels async
       do i = IS, ieb_y
       do k = KS, KE
         buf(k,i,JS-1,3) = mflx_hi(k,i,JS-1,3)
       end do
       end do
       !$acc end kernels
    end if
    if ( BND_N ) then
       !$acc kernels async
       do i = IS, ieb_y
       do k = KS, KE
         buf(k,i,JE,3) = mflx_hi(k,i,JE,3)
       end do
       end do
       !$acc end kernels
    end if

    !$acc end data

    return
  end subroutine RKCommon_init_mflx_kernel

end module scale_atmos_dyn_tinteg_rkcommon