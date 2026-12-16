#include "scalelib.h"
module scale_spnudge
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prc

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: SPNUDGE_setup
  public :: SPNUDGE_finalize

  !-----------------------------------------------------------------------------
  !
  !++ Public variables
  !
  logical, public :: SPNUDGE_uv         = .false.
  logical, public :: SPNUDGE_uv_divfree = .false.
  integer, public :: SPNUDGE_uv_lm      = 3
  integer, public :: SPNUDGE_uv_mm      = 3

  logical, public :: SPNUDGE_pt      = .false.
  integer, public :: SPNUDGE_pt_lm   = 3
  integer, public :: SPNUDGE_pt_mm   = 3

  logical, public :: SPNUDGE_qv      = .false.
  integer, public :: SPNUDGE_qv_lm   = 3
  integer, public :: SPNUDGE_qv_mm   = 3

  real(RP), allocatable, public :: SPNUDGE_u_alpha(:,:,:)
  real(RP), allocatable, public :: SPNUDGE_v_alpha(:,:,:)
  real(RP), allocatable, public :: SPNUDGE_pt_alpha(:,:,:)
  real(RP), allocatable, public :: SPNUDGE_qv_alpha(:,:,:)

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: check_param

  !-----------------------------------------------------------------------------
  !
  !++ Private variables
  !

contains

  !> setup of the spectral nudging
  !> DYN_TYPE: the type of the large time step of the dynamics (ATMOS_DYN_TSTEP_LARGE_TYPE);
  !> the spectral nudging is implemented only in FVM-HEVE
  subroutine SPNUDGE_setup(KA, KS, KE, IA, IS, IE, JA, JS, JE, DYN_TYPE)
    use scale_dft, only: &
       DFT_setup
    use scale_prc_cartesC, only: &
       PRC_NUM_X,      &
       PRC_NUM_Y,      &
       PRC_PERIODIC_X, &
       PRC_PERIODIC_Y, &
       PRC_TwoD
    use scale_atmos_grid_cartesC, only: &
       CDXG => ATMOS_GRID_CARTESC_CDXG, &
       CDYG => ATMOS_GRID_CARTESC_CDYG
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ, &
       REAL_CZUY => ATMOS_GRID_CARTESC_REAL_CZUY, &
       REAL_CZXV => ATMOS_GRID_CARTESC_REAL_CZXV
    implicit none
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    character(len=*), intent(in) :: DYN_TYPE

    real(RP) :: SPNUDGE_uv_tau    = 0.0_RP
    real(RP) :: SPNUDGE_pt_tau = 0.0_RP
    real(RP) :: SPNUDGE_qv_tau = 0.0_RP

    real(RP) :: SPNUDGE_level1 = 0.0_RP  !> alpha = 0 for z < SPNUDGE_level1
    real(RP) :: SPNUDGE_level2 = 0.0_RP  !> alpha increases linearly from 0 to alpha for SPNUDGE_level1 <= z < SPNUDGE_level2
    real(RP) :: SPNUDGE_level3 = 1E10_RP !> alpha = alpha for SPNUDGE_level2 <= z < SPNUDGE_level3
    real(RP) :: SPNUDGE_level4 = 1E10_RP !> alpha decreases linearly from alpha to 0 for SPNUDGE_level3 <= z < SPNUDGE_level4, alpha = 0 for z >= SPNUDGE_level4

    namelist /PARAM_SPNUDGE/ &
      SPNUDGE_uv, &
      SPNUDGE_uv_divfree, &
      SPNUDGE_uv_lm, &
      SPNUDGE_uv_mm, &
      SPNUDGE_uv_tau, &
      SPNUDGE_pt, &
      SPNUDGE_pt_lm, &
      SPNUDGE_pt_mm, &
      SPNUDGE_pt_tau, &
      SPNUDGE_qv, &
      SPNUDGE_qv_lm, &
      SPNUDGE_qv_mm, &
      SPNUDGE_qv_tau, &
      SPNUDGE_level1, &
      SPNUDGE_level2, &
      SPNUDGE_level3, &
      SPNUDGE_level4

    real(RP) :: uv_alpha, pt_alpha, qv_alpha

    integer  :: IMAXG, JMAXG ! global numbers of the grid points of the transform
    real(RP) :: LX, LY       ! lengths of the periodic domain for the transform

    integer :: k, i, j
    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("SPNUDGE_setup",*) 'Setup'

    ! reset the namelist items to the default values (given in the declaration, which implies SAVE),
    ! because this routine is called repeatedly in the bulk-job iterations
    SPNUDGE_uv         = .false.
    SPNUDGE_uv_divfree = .false.
    SPNUDGE_uv_lm      = 3
    SPNUDGE_uv_mm      = 3
    SPNUDGE_uv_tau     = 0.0_RP
    SPNUDGE_pt         = .false.
    SPNUDGE_pt_lm      = 3
    SPNUDGE_pt_mm      = 3
    SPNUDGE_pt_tau     = 0.0_RP
    SPNUDGE_qv         = .false.
    SPNUDGE_qv_lm      = 3
    SPNUDGE_qv_mm      = 3
    SPNUDGE_qv_tau     = 0.0_RP
    SPNUDGE_level1     = 0.0_RP
    SPNUDGE_level2     = 0.0_RP
    SPNUDGE_level3     = 1E10_RP
    SPNUDGE_level4     = 1E10_RP

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_SPNUDGE,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("SPNUDGE_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("SPNUDGE_setup",*) 'Not appropriate names in namelist PARAM_SPNUDGE. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_SPNUDGE)

    if ( SPNUDGE_level1 > SPNUDGE_level2 ) then
       LOG_ERROR("SPNUDGE_setup",*) 'SPNUDGE_level1 must be lowere or equal to SPNUDGE_level2'
       call PRC_abort
    end if
    if ( SPNUDGE_level2 > SPNUDGE_level3 ) then
       LOG_ERROR("SPNUDGE_setup",*) 'SPNUDGE_level2 must be lowere or equal to SPNUDGE_level3'
       call PRC_abort
    end if
    if ( SPNUDGE_level3 > SPNUDGE_level4 ) then
       LOG_ERROR("SPNUDGE_setup",*) 'SPNUDGE_level3 must be lowere or equal to SPNUDGE_level4'
       call PRC_abort
    end if

    IMAXG = PRC_NUM_X * ( IE - IS + 1 )
    JMAXG = PRC_NUM_Y * ( JE - JS + 1 )

    if ( SPNUDGE_uv .or. SPNUDGE_pt .or. SPNUDGE_qv ) then
       LOG_WARN("SPNUDGE_setup",*) 'Spectral nudging is still experimental'
       if ( .not. ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) ) then
          LOG_WARN_CONT(*) 'The transform assumes a periodic domain: the lateral boundaries are not periodic, ', &
                           'so the difference from the reference does not match at the opposite edges, ', &
                           'and its truncated Fourier series contains a spurious oscillating part. ', &
                           'It is small (a few percent of the nudging tendency of the wind and the potential temperature ', &
                           'in the interior, in a real-data test) only if the nudged variables are also relaxed ', &
                           'toward the boundary data in the buffer region; without that relaxation it can be large. ', &
                           'Relax each spectrally nudged variable in the buffer region ', &
                           '(e.g. ATMOS_BOUNDARY_USE_VELX, VELY, PT, QV with ATMOS_BOUNDARY_TYPE = INIT or CONST)'
       end if

       ! the nudging term is calculated only in the large time step of FVM-HEVE
       if ( DYN_TYPE /= 'FVM-HEVE' ) then
          LOG_ERROR("SPNUDGE_setup",*) 'Spectral nudging (PARAM_SPNUDGE) is available only with ATMOS_DYN_TSTEP_LARGE_TYPE = FVM-HEVE: ', &
                                       trim(DYN_TYPE)
          call PRC_abort
       end if
       ! and not in the 2-D runs
       if ( PRC_TwoD ) then
          LOG_ERROR("SPNUDGE_setup",*) 'Spectral nudging (PARAM_SPNUDGE) is not available in 2-D runs'
          call PRC_abort
       end if
    end if

    if ( SPNUDGE_uv ) call check_param( 'SPNUDGE_UV', SPNUDGE_uv_tau, SPNUDGE_uv_lm, SPNUDGE_uv_mm, IMAXG, JMAXG )
    if ( SPNUDGE_pt ) call check_param( 'SPNUDGE_PT', SPNUDGE_pt_tau, SPNUDGE_pt_lm, SPNUDGE_pt_mm, IMAXG, JMAXG )
    if ( SPNUDGE_qv ) call check_param( 'SPNUDGE_QV', SPNUDGE_qv_tau, SPNUDGE_qv_lm, SPNUDGE_qv_mm, IMAXG, JMAXG )

    ! lengths of the periodic domain: the global numbers of the grid points times the grid spacing
    ! at the center of the domain (only their ratio is used, in DFT_g2g_divfree)
    if ( SPNUDGE_uv .and. SPNUDGE_uv_divfree ) then
       LX = IMAXG * CDXG( ( size(CDXG) + 1 ) / 2 )
       LY = JMAXG * CDYG( ( size(CDYG) + 1 ) / 2 )
       LOG_INFO("SPNUDGE_setup",*) 'Lengths of the domain for SPNUDGE_UV_DIVFREE (Lx, Ly, Lx/Ly): ', LX, LY, LX / LY
    else
       LX = 1.0_RP
       LY = 1.0_RP
    end if

    allocate( SPNUDGE_u_alpha(KA,IA,JA) )
    allocate( SPNUDGE_v_alpha(KA,IA,JA) )
    allocate( SPNUDGE_pt_alpha(KA,IA,JA) )
    allocate( SPNUDGE_qv_alpha(KA,IA,JA) )

    if ( SPNUDGE_uv .and. SPNUDGE_uv_tau > 0.0_RP ) then
       uv_alpha = 1.0_RP / SPNUDGE_uv_tau

       !$omp parallel do
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( REAL_CZUY(k,i,j) < SPNUDGE_level1 ) then
             SPNUDGE_u_alpha(k,i,j) = 0.0_RP
          elseif ( REAL_CZUY(k,i,j) < SPNUDGE_level2 ) then
             SPNUDGE_u_alpha(k,i,j) = ( REAL_CZUY(k,i,j) - SPNUDGE_level1 ) / ( SPNUDGE_level2 - SPNUDGE_level1 ) * uv_alpha
          elseif ( REAL_CZUY(k,i,j) < SPNUDGE_level3 ) then
             SPNUDGE_u_alpha(k,i,j) = uv_alpha
          elseif ( REAL_CZUY(k,i,j) < SPNUDGE_level4 ) then
             SPNUDGE_u_alpha(k,i,j) = ( SPNUDGE_level4 - REAL_CZUY(k,i,j) ) / ( SPNUDGE_level4 - SPNUDGE_level3 ) * uv_alpha
          else
             SPNUDGE_u_alpha(k,i,j) = 0.0_RP
          endif
       enddo
       enddo
       enddo

       !$omp parallel do
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( REAL_CZXV(k,i,j) < SPNUDGE_level1 ) then
             SPNUDGE_v_alpha(k,i,j) = 0.0_RP
          elseif ( REAL_CZXV(k,i,j) < SPNUDGE_level2 ) then
             SPNUDGE_v_alpha(k,i,j) = ( REAL_CZXV(k,i,j) - SPNUDGE_level1 ) / ( SPNUDGE_level2 - SPNUDGE_level1 ) * uv_alpha
          elseif ( REAL_CZXV(k,i,j) < SPNUDGE_level3 ) then
             SPNUDGE_v_alpha(k,i,j) = uv_alpha
          elseif ( REAL_CZXV(k,i,j) < SPNUDGE_level4 ) then
             SPNUDGE_v_alpha(k,i,j) = ( SPNUDGE_level4 - REAL_CZXV(k,i,j) ) / ( SPNUDGE_level4 - SPNUDGE_level3 ) * uv_alpha
          else
             SPNUDGE_v_alpha(k,i,j) = 0.0_RP
          endif
       enddo
       enddo
       enddo

    else

       !$omp parallel do
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          SPNUDGE_u_alpha(k,i,j) = 0.0_RP
          SPNUDGE_v_alpha(k,i,j) = 0.0_RP
       end do
       end do
       end do

    endif

    if ( SPNUDGE_pt .and. SPNUDGE_pt_tau > 0.0_RP ) then
        pt_alpha = 1.0_RP / SPNUDGE_pt_tau

        !$omp parallel do
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
           if ( REAL_CZ(k,i,j) < SPNUDGE_level1 ) then
              SPNUDGE_pt_alpha(k,i,j) = 0.0_RP
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level2 ) then
              SPNUDGE_pt_alpha(k,i,j) = ( REAL_CZ(k,i,j) - SPNUDGE_level1 ) / ( SPNUDGE_level2 - SPNUDGE_level1 ) * pt_alpha
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level3 ) then
              SPNUDGE_pt_alpha(k,i,j) = pt_alpha
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level4 ) then
              SPNUDGE_pt_alpha(k,i,j) = ( SPNUDGE_level4 - REAL_CZ(k,i,j) ) / ( SPNUDGE_level4 - SPNUDGE_level3 ) * pt_alpha
           else
              SPNUDGE_pt_alpha(k,i,j) = 0.0_RP
           endif
        enddo
        enddo
        enddo

     else

        !$omp parallel do
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
           SPNUDGE_pt_alpha(k,i,j) = 0.0_RP
        end do
        end do
        end do

    endif

    if ( SPNUDGE_qv .and. SPNUDGE_qv_tau > 0.0_RP ) then
        qv_alpha = 1.0_RP / SPNUDGE_qv_tau

        !$omp parallel do
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
           if ( REAL_CZ(k,i,j) < SPNUDGE_level1 ) then
              SPNUDGE_qv_alpha(k,i,j) = 0.0_RP
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level2 ) then
              SPNUDGE_qv_alpha(k,i,j) = ( REAL_CZ(k,i,j) - SPNUDGE_level1 ) / ( SPNUDGE_level2 - SPNUDGE_level1 ) * qv_alpha
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level3 ) then
              SPNUDGE_qv_alpha(k,i,j) = qv_alpha
           elseif ( REAL_CZ(k,i,j) < SPNUDGE_level4 ) then
              SPNUDGE_qv_alpha(k,i,j) = ( SPNUDGE_level4 - REAL_CZ(k,i,j) ) / ( SPNUDGE_level4 - SPNUDGE_level3 ) * qv_alpha
           else
              SPNUDGE_qv_alpha(k,i,j) = 0.0_RP
           endif
        enddo
        enddo
        enddo

     else

        !$omp parallel do
        do j = JS, JE
        do i = IS, IE
        do k = KS, KE
           SPNUDGE_qv_alpha(k,i,j) = 0.0_RP
        end do
        end do
        end do

     end if

     !$acc enter data copyin(SPNUDGE_u_alpha, SPNUDGE_v_alpha, SPNUDGE_pt_alpha, SPNUDGE_qv_alpha)

     call DFT_setup( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                     max( SPNUDGE_uv_lm, SPNUDGE_pt_lm, SPNUDGE_qv_lm ), &
                     max( SPNUDGE_uv_mm, SPNUDGE_pt_mm, SPNUDGE_qv_mm ), &
                     LX, LY )

     return
   end subroutine SPNUDGE_setup

   subroutine SPNUDGE_finalize
     use scale_dft, only: &
        DFT_finalize

     call DFT_finalize

    !$acc exit data delete(SPNUDGE_u_alpha, SPNUDGE_v_alpha, SPNUDGE_pt_alpha, SPNUDGE_qv_alpha)
     deallocate( SPNUDGE_u_alpha )
     deallocate( SPNUDGE_v_alpha )
     deallocate( SPNUDGE_pt_alpha )
     deallocate( SPNUDGE_qv_alpha )

     return
   end subroutine SPNUDGE_finalize

   !-----------------------------------------------------------------------------
   !> check of the parameters of a nudged variable
   subroutine check_param( name, tau, lm, mm, IMAXG, JMAXG )
     implicit none
     character(len=*), intent(in) :: name
     real(RP),         intent(in) :: tau
     integer,          intent(in) :: lm, mm
     integer,          intent(in) :: IMAXG, JMAXG

     ! the nudging would be disabled while the transform is calculated at every step
     if ( tau <= 0.0_RP ) then
        LOG_ERROR("SPNUDGE_setup",*) trim(name), '_TAU must be positive with ', trim(name), ' = .true.: ', tau
        call PRC_abort
     end if

     ! the wavenumbers larger than a half of the number of the grid points alias into
     ! the lower ones (the coefficients are doubled in the inverse transform)
     if ( lm < 0 .or. 2 * lm >= IMAXG ) then
        LOG_ERROR("SPNUDGE_setup",*) trim(name), '_LM must be 0 or more and less than a half of the number of the grid points in x: ', &
                                     lm, IMAXG
        LOG_ERROR_CONT(*) '(0 <= ', trim(name), '_LM and 2*', trim(name), '_LM < IMAXG)'
        call PRC_abort
     end if
     if ( mm < 0 .or. 2 * mm >= JMAXG ) then
        LOG_ERROR("SPNUDGE_setup",*) trim(name), '_MM must be 0 or more and less than a half of the number of the grid points in y: ', &
                                     mm, JMAXG
        LOG_ERROR_CONT(*) '(0 <= ', trim(name), '_MM and 2*', trim(name), '_MM < JMAXG; use ', trim(name), '_MM = 0 ', &
                          'for a domain with few grid points in y)'
        call PRC_abort
     end if

     return
   end subroutine check_param

end module scale_spnudge
