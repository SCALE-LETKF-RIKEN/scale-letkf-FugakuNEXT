
!-------------------------------------------------------------------------------
!> module scale_atmos_dyn_fvm_flux
!!
!! @par Description
!!          FVM flux scheme
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_fvm_flux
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
  use scale_prc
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
  public :: ATMOS_DYN_FVM_flux_setup

  abstract interface
     subroutine valueW( &
          valW, &
          mflx, val, GSQRT, &
          CDZ )
       use scale_precision
       use scale_atmos_grid_cartesC_index
       implicit none
       real(RP), intent(out) :: valW (KA)
       real(RP), intent(in)  :: mflx (KA)
       real(RP), intent(in)  :: val  (KA)
       real(RP), intent(in)  :: GSQRT(KA)
       real(RP), intent(in)  :: CDZ(KA)
     end subroutine valueW
     subroutine flux_mf( &
          flux, &
          mflx, val, &
          num_diff, &
          CDZ, TwoD, &
          IIS, IIE, JJS, JJE )
       use scale_precision
       use scale_atmos_grid_cartesC_index
       implicit none
       real(RP), intent(inout) :: flux    (KA,IA,JA)
       real(RP), intent(in)  :: mflx    (KA,IA,JA) !< mass flux [kg/s]: X (at UYZ), Y (at XVZ) or Z (at XYW; total, 0 at KS-1 and KE)
       real(RP), intent(in)  :: val     (KA,IA,JA) !< velocity at the point of the momentum [m/s]
       real(RP), intent(in)  :: num_diff(KA,IA,JA) !< flux of the numerical diffusion integrated over the face, at the index of the loop
       real(RP), intent(in)  :: CDZ(KA)            !< used only by ATMOS_DYN_FVM_fluxMFZ_XYW (face values at KS and KE)
       logical,  intent(in)  :: TwoD
       integer,  intent(in)  :: IIS, IIE, JJS, JJE
     end subroutine flux_mf
     subroutine flux_phi_mf( &
          flux, &
          mflx, val, &
          num_diff, &
          CDZ, &
          IIS, IIE, JJS, JJE, &
          FLAG_NUM_DIFF )
       use scale_precision
       use scale_atmos_grid_cartesC_index
       implicit none
       real(RP), intent(inout) :: flux    (KA,IA,JA)
       real(RP), intent(in)  :: mflx    (KA,IA,JA) !< mass flux integrated over the face [kg/s]
       real(RP), intent(in)  :: val     (KA,IA,JA)
       real(RP), intent(in)  :: num_diff(KA,IA,JA) !< flux of the numerical diffusion integrated over the face
       real(RP), intent(in)  :: CDZ(KA)
       integer,  intent(in)  :: IIS, IIE, JJS, JJE
       logical,  intent(in)  :: FLAG_NUM_DIFF !< add num_diff (.false.: num_diff is not read)
     end subroutine flux_phi_mf
  end interface

#ifndef _OPENACC
  procedure(valueW), pointer :: ATMOS_DYN_FVM_flux_valueW_Z => NULL()
#endif
  public :: ATMOS_DYN_FVM_flux_valueW_Z

  ! The fluxes of the momenta in the mass-flux form (issue #3869): ATMOS_DYN_FVM_fluxMF<d>_<p>
  ! is the flux in the direction <d> of the momentum at <p> (MOMZ at XYW, MOMX at UYZ, MOMY at XVZ),
  ! integrated over the face, computed from the mass fluxes through the faces of the cells at XYZ
  ! and the velocity (see scale_atmos_dyn_fvm_flux_udcd.F90.erb). The fluxMFX_* are not called in 2-D.

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFZ_XYW => NULL()
  public :: ATMOS_DYN_FVM_fluxMFZ_XYW

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFX_XYW => NULL()
  public :: ATMOS_DYN_FVM_fluxMFX_XYW

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFY_XYW => NULL()
  public :: ATMOS_DYN_FVM_fluxMFY_XYW

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFZ_UYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFZ_UYZ

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFX_UYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFX_UYZ

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFY_UYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFY_UYZ

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFZ_XVZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFZ_XVZ

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFX_XVZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFX_XVZ

  procedure(flux_mf),   pointer :: ATMOS_DYN_FVM_fluxMFY_XVZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFY_XVZ

  ! The fluxes of a scalar at XYZ (e.g. rho*theta) with the mass flux integrated over the face [kg/s] and num_diff
  ! integrated over the face (added as is): the flux integrated over the face (issue #3869)

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFZ_XYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFZ_XYZ

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFX_XYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFX_XYZ

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFY_XYZ => NULL()
  public :: ATMOS_DYN_FVM_fluxMFY_XYZ

  ! the same fluxes with the scheme of the tracers (ATMOS_DYN_FVM_FLUX_TRACER_TYPE)

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => NULL()
  public :: ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => NULL()
  public :: ATMOS_DYN_FVM_fluxMFX_XYZ_tracer

  procedure(flux_phi_mf), pointer :: ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => NULL()
  public :: ATMOS_DYN_FVM_fluxMFY_XYZ_tracer


  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public :: ATMOS_DYN_FVM_flux_nhalo = 0 !< halo width required by the scheme of the momenta (set in ATMOS_DYN_FVM_flux_setup)

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
#ifdef _OPENACC

  integer, parameter :: I_UD1 = 1

  integer, parameter :: I_CD2 = 2

  integer, parameter :: I_UD3 = 3

  integer, parameter :: I_UD3KOREN1993 = 4

  integer, parameter :: I_CD4 = 5

  integer, parameter :: I_UD5 = 6

  integer, parameter :: I_CD6 = 7

  integer, parameter :: I_UD7 = 8

  integer, parameter :: I_CD8 = 9

  integer :: i_scheme
  !$acc declare create(i_scheme)
#endif
  !-----------------------------------------------------------------------------
contains
  
  !-----------------------------------------------------------------------------
  !> setup
  subroutine ATMOS_DYN_FVM_flux_setup( &
       scheme, scheme_tracer )
    use scale_prc, only: &
         PRC_abort
    use scale_prc_cartesC, only: &
         PRC_TwoD


   use scale_atmos_dyn_fvm_flux_ud1, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud1, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_ud1, &
      ATMOS_DYN_FVM_fluxMFX_XYW_ud1, &
      ATMOS_DYN_FVM_fluxMFY_XYW_ud1, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_ud1, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_ud1, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_ud1, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_ud1, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_ud1, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_ud1

   use scale_atmos_dyn_fvm_flux_cd2, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd2, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_cd2, &
      ATMOS_DYN_FVM_fluxMFX_XYW_cd2, &
      ATMOS_DYN_FVM_fluxMFY_XYW_cd2, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_cd2, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_cd2, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_cd2, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_cd2, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_cd2, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_cd2, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_cd2, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_cd2, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_cd2

   use scale_atmos_dyn_fvm_flux_ud3, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud3, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_ud3, &
      ATMOS_DYN_FVM_fluxMFX_XYW_ud3, &
      ATMOS_DYN_FVM_fluxMFY_XYW_ud3, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_ud3, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_ud3, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_ud3, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_ud3, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_ud3, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_ud3

   use scale_atmos_dyn_fvm_flux_ud3Koren1993, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFX_XYW_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFY_XYW_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_ud3Koren1993, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_ud3Koren1993

   use scale_atmos_dyn_fvm_flux_cd4, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd4, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_cd4, &
      ATMOS_DYN_FVM_fluxMFX_XYW_cd4, &
      ATMOS_DYN_FVM_fluxMFY_XYW_cd4, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_cd4, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_cd4, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_cd4, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_cd4, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_cd4, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_cd4, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_cd4, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_cd4, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_cd4

   use scale_atmos_dyn_fvm_flux_ud5, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud5, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_ud5, &
      ATMOS_DYN_FVM_fluxMFX_XYW_ud5, &
      ATMOS_DYN_FVM_fluxMFY_XYW_ud5, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_ud5, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_ud5, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_ud5, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_ud5, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_ud5, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_ud5, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_ud5, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_ud5, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_ud5

   use scale_atmos_dyn_fvm_flux_cd6, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd6, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_cd6, &
      ATMOS_DYN_FVM_fluxMFX_XYW_cd6, &
      ATMOS_DYN_FVM_fluxMFY_XYW_cd6, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_cd6, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_cd6, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_cd6, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_cd6, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_cd6, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_cd6, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_cd6, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_cd6, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_cd6

   use scale_atmos_dyn_fvm_flux_ud7, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud7, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_ud7, &
      ATMOS_DYN_FVM_fluxMFX_XYW_ud7, &
      ATMOS_DYN_FVM_fluxMFY_XYW_ud7, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_ud7, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_ud7, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_ud7, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_ud7, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_ud7, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_ud7, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_ud7, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_ud7, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_ud7

   use scale_atmos_dyn_fvm_flux_cd8, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd8, &
      ATMOS_DYN_FVM_fluxMFZ_XYW_cd8, &
      ATMOS_DYN_FVM_fluxMFX_XYW_cd8, &
      ATMOS_DYN_FVM_fluxMFY_XYW_cd8, &
      ATMOS_DYN_FVM_fluxMFZ_UYZ_cd8, &
      ATMOS_DYN_FVM_fluxMFX_UYZ_cd8, &
      ATMOS_DYN_FVM_fluxMFY_UYZ_cd8, &
      ATMOS_DYN_FVM_fluxMFZ_XVZ_cd8, &
      ATMOS_DYN_FVM_fluxMFX_XVZ_cd8, &
      ATMOS_DYN_FVM_fluxMFY_XVZ_cd8, &
      ATMOS_DYN_FVM_fluxMFZ_XYZ_cd8, &
      ATMOS_DYN_FVM_fluxMFX_XYZ_cd8, &
      ATMOS_DYN_FVM_fluxMFY_XYZ_cd8

    implicit none
    character(len=*), intent(in) :: scheme
    character(len=*), intent(in) :: scheme_tracer
    !---------------------------------------------------------------------------

    nullify( ATMOS_DYN_FVM_fluxMFZ_XYW, &
             ATMOS_DYN_FVM_fluxMFX_XYW, &
             ATMOS_DYN_FVM_fluxMFY_XYW, &
             ATMOS_DYN_FVM_fluxMFZ_UYZ, &
             ATMOS_DYN_FVM_fluxMFX_UYZ, &
             ATMOS_DYN_FVM_fluxMFY_UYZ, &
             ATMOS_DYN_FVM_fluxMFZ_XVZ, &
             ATMOS_DYN_FVM_fluxMFX_XVZ, &
             ATMOS_DYN_FVM_fluxMFY_XVZ, &
             ATMOS_DYN_FVM_fluxMFZ_XYZ, &
             ATMOS_DYN_FVM_fluxMFX_XYZ, &
             ATMOS_DYN_FVM_fluxMFY_XYZ )

    select case( scheme )

    case( "UD1" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud1 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 1
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_ud1
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_ud1
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_ud1
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_ud1
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_ud1
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_ud1
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_ud1
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_ud1
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_ud1
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_ud1
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_ud1
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_ud1
      ATMOS_DYN_FVM_flux_nhalo = 1

      if ( ( .not. PRC_TwoD ) .and. IHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 1
         call PRC_abort
      end if
      if ( JHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 1
         call PRC_abort
      end if


    case( "CD2" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd2 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 2
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_cd2
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_cd2
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_cd2
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_cd2
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_cd2
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_cd2
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_cd2
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_cd2
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_cd2
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_cd2
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd2
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_cd2
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_cd2
      ATMOS_DYN_FVM_flux_nhalo = 1

      if ( ( .not. PRC_TwoD ) .and. IHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 1
         call PRC_abort
      end if
      if ( JHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 1
         call PRC_abort
      end if


    case( "UD3" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud3 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 3
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_ud3
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_ud3
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_ud3
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_ud3
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_ud3
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_ud3
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_ud3
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_ud3
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_ud3
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_ud3
      ATMOS_DYN_FVM_flux_nhalo = 2

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "UD3KOREN1993" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud3Koren1993 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 4
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_ud3Koren1993
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_ud3Koren1993
      ATMOS_DYN_FVM_flux_nhalo = 2

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "CD4" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd4 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 5
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_cd4
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_cd4
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_cd4
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_cd4
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_cd4
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_cd4
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_cd4
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_cd4
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_cd4
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_cd4
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd4
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_cd4
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_cd4
      ATMOS_DYN_FVM_flux_nhalo = 2

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "UD5" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud5 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 6
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_ud5
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_ud5
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_ud5
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_ud5
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_ud5
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_ud5
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_ud5
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_ud5
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_ud5
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_ud5
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud5
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_ud5
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_ud5
      ATMOS_DYN_FVM_flux_nhalo = 3

      if ( ( .not. PRC_TwoD ) .and. IHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 3
         call PRC_abort
      end if
      if ( JHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 3
         call PRC_abort
      end if


    case( "CD6" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd6 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 7
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_cd6
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_cd6
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_cd6
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_cd6
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_cd6
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_cd6
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_cd6
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_cd6
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_cd6
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_cd6
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd6
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_cd6
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_cd6
      ATMOS_DYN_FVM_flux_nhalo = 3

      if ( ( .not. PRC_TwoD ) .and. IHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 3
         call PRC_abort
      end if
      if ( JHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 3
         call PRC_abort
      end if


    case( "UD7" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud7 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 8
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_ud7
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_ud7
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_ud7
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_ud7
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_ud7
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_ud7
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_ud7
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_ud7
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_ud7
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_ud7
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud7
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_ud7
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_ud7
      ATMOS_DYN_FVM_flux_nhalo = 4

      if ( ( .not. PRC_TwoD ) .and. IHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 4
         call PRC_abort
      end if
      if ( JHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 4
         call PRC_abort
      end if


    case( "CD8" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd8 scheme is used for flux calculation'

#ifdef _OPENACC
      i_scheme = 9
#else
      ATMOS_DYN_FVM_flux_valueW_Z => ATMOS_DYN_FVM_flux_valueW_Z_cd8
#endif

      ATMOS_DYN_FVM_fluxMFZ_XYW => ATMOS_DYN_FVM_fluxMFZ_XYW_cd8
      ATMOS_DYN_FVM_fluxMFX_XYW => ATMOS_DYN_FVM_fluxMFX_XYW_cd8
      ATMOS_DYN_FVM_fluxMFY_XYW => ATMOS_DYN_FVM_fluxMFY_XYW_cd8
      ATMOS_DYN_FVM_fluxMFZ_UYZ => ATMOS_DYN_FVM_fluxMFZ_UYZ_cd8
      ATMOS_DYN_FVM_fluxMFX_UYZ => ATMOS_DYN_FVM_fluxMFX_UYZ_cd8
      ATMOS_DYN_FVM_fluxMFY_UYZ => ATMOS_DYN_FVM_fluxMFY_UYZ_cd8
      ATMOS_DYN_FVM_fluxMFZ_XVZ => ATMOS_DYN_FVM_fluxMFZ_XVZ_cd8
      ATMOS_DYN_FVM_fluxMFX_XVZ => ATMOS_DYN_FVM_fluxMFX_XVZ_cd8
      ATMOS_DYN_FVM_fluxMFY_XVZ => ATMOS_DYN_FVM_fluxMFY_XVZ_cd8
      ATMOS_DYN_FVM_fluxMFZ_XYZ => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd8
      ATMOS_DYN_FVM_fluxMFX_XYZ => ATMOS_DYN_FVM_fluxMFX_XYZ_cd8
      ATMOS_DYN_FVM_fluxMFY_XYZ => ATMOS_DYN_FVM_fluxMFY_XYZ_cd8
      ATMOS_DYN_FVM_flux_nhalo = 4

      if ( ( .not. PRC_TwoD ) .and. IHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 4
         call PRC_abort
      end if
      if ( JHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 4
         call PRC_abort
      end if


    case default
       LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'scheme is invalid: ', scheme
       call PRC_abort
    end select

    !$acc update device(i_scheme)

    if ( .not. ( associated( ATMOS_DYN_FVM_fluxMFZ_XYW ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFX_XYW ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFY_XYW ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFZ_UYZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFX_UYZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFY_UYZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFZ_XVZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFX_XVZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFY_XVZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFZ_XYZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFX_XYZ ) .and. &
                 associated( ATMOS_DYN_FVM_fluxMFY_XYZ ) ) ) then
       LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'the momentum fluxes in the mass-flux form are not set for ', trim(scheme)
       call PRC_abort
    end if

    select case( scheme_tracer )

    case( "UD1" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud1 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_ud1
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_ud1

      if ( ( .not. PRC_TwoD ) .and. IHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 1
         call PRC_abort
      end if
      if ( JHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 1
         call PRC_abort
      end if


    case( "CD2" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd2 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd2
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_cd2
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_cd2

      if ( ( .not. PRC_TwoD ) .and. IHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 1
         call PRC_abort
      end if
      if ( JHALO < 1 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 1
         call PRC_abort
      end if


    case( "UD3" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud3 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_ud3
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_ud3

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "UD3KOREN1993" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud3Koren1993 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_ud3Koren1993
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_ud3Koren1993

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "CD4" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd4 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd4
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_cd4
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_cd4

      if ( ( .not. PRC_TwoD ) .and. IHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 2
         call PRC_abort
      end if
      if ( JHALO < 2 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 2
         call PRC_abort
      end if


    case( "UD5" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud5 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud5
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_ud5
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_ud5

      if ( ( .not. PRC_TwoD ) .and. IHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 3
         call PRC_abort
      end if
      if ( JHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 3
         call PRC_abort
      end if


    case( "CD6" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd6 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd6
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_cd6
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_cd6

      if ( ( .not. PRC_TwoD ) .and. IHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 3
         call PRC_abort
      end if
      if ( JHALO < 3 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 3
         call PRC_abort
      end if


    case( "UD7" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the ud7 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_ud7
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_ud7
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_ud7

      if ( ( .not. PRC_TwoD ) .and. IHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 4
         call PRC_abort
      end if
      if ( JHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 4
         call PRC_abort
      end if


    case( "CD8" )
      LOG_INFO("ATMOS_DYN_FVM_flux_setup",*) 'the cd8 scheme is used for flux calculation of tracer'
      ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer => ATMOS_DYN_FVM_fluxMFZ_XYZ_cd8
      ATMOS_DYN_FVM_fluxMFX_XYZ_tracer => ATMOS_DYN_FVM_fluxMFX_XYZ_cd8
      ATMOS_DYN_FVM_fluxMFY_XYZ_tracer => ATMOS_DYN_FVM_fluxMFY_XYZ_cd8

      if ( ( .not. PRC_TwoD ) .and. IHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'IHALO must be >= ', 4
         call PRC_abort
      end if
      if ( JHALO < 4 ) then
         LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'JHALO must be >= ', 4
         call PRC_abort
      end if


    case default
       LOG_ERROR("ATMOS_DYN_FVM_flux_setup",*) 'scheme is invalid: ', scheme_tracer
       call PRC_abort
    end select

  end subroutine ATMOS_DYN_FVM_flux_setup

#ifdef _OPENACC

  subroutine ATMOS_DYN_FVM_flux_valueW_Z( valW, mflx, val, GSQRT, CDZ )
    !$acc routine vector

   use scale_atmos_dyn_fvm_flux_ud1, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud1

   use scale_atmos_dyn_fvm_flux_cd2, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd2

   use scale_atmos_dyn_fvm_flux_ud3, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud3

   use scale_atmos_dyn_fvm_flux_ud3Koren1993, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud3Koren1993

   use scale_atmos_dyn_fvm_flux_cd4, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd4

   use scale_atmos_dyn_fvm_flux_ud5, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud5

   use scale_atmos_dyn_fvm_flux_cd6, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd6

   use scale_atmos_dyn_fvm_flux_ud7, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_ud7

   use scale_atmos_dyn_fvm_flux_cd8, only: &
      ATMOS_DYN_FVM_flux_valueW_Z_cd8

    implicit none

    real(RP), intent(out) :: valW (KA)

    real(RP), intent(in)  :: mflx (KA)

    real(RP), intent(in)  :: val  (KA)

    real(RP), intent(in)  :: GSQRT(KA)

    real(RP), intent(in)  :: CDZ  (KA)


    select case ( i_scheme )

    case( 1 )
      call ATMOS_DYN_FVM_flux_valueW_Z_ud1( valW, mflx, val, GSQRT, CDZ )

    case( 2 )
      call ATMOS_DYN_FVM_flux_valueW_Z_cd2( valW, mflx, val, GSQRT, CDZ )

    case( 3 )
      call ATMOS_DYN_FVM_flux_valueW_Z_ud3( valW, mflx, val, GSQRT, CDZ )

    case( 4 )
      call ATMOS_DYN_FVM_flux_valueW_Z_ud3Koren1993( valW, mflx, val, GSQRT, CDZ )

    case( 5 )
      call ATMOS_DYN_FVM_flux_valueW_Z_cd4( valW, mflx, val, GSQRT, CDZ )

    case( 6 )
      call ATMOS_DYN_FVM_flux_valueW_Z_ud5( valW, mflx, val, GSQRT, CDZ )

    case( 7 )
      call ATMOS_DYN_FVM_flux_valueW_Z_cd6( valW, mflx, val, GSQRT, CDZ )

    case( 8 )
      call ATMOS_DYN_FVM_flux_valueW_Z_ud7( valW, mflx, val, GSQRT, CDZ )

    case( 9 )
      call ATMOS_DYN_FVM_flux_valueW_Z_cd8( valW, mflx, val, GSQRT, CDZ )

    end select

    return
  end subroutine ATMOS_DYN_FVM_flux_valueW_Z

#endif

end module scale_atmos_dyn_fvm_flux

!--
! vi:set readonly sw=4 ts=8
!
!Local Variables:
!mode: f90
!buffer-read-only: t
!End:
!
!++
