module test_atmos_dyn
  use mpi

  !-----------------------------------------------------------------------------
  use scale_precision
  use scale_atmos_grid_cartesC_index
  use scale_index
  use scale_tracer
  use scale_atmos_dyn, only: &
     ATMOS_DYN
  use dc_test, only: &
     AssertEqual, &
     AssertGreaterThan, &
     AssertLessThan
  use scale_io, only: &
     H_SHORT
  use scale_comm_cartesC, only: &
     COMM_vars8, &
     COMM_wait
  use scale_atmos_grid_cartesC, only: &
     DOMAIN_CENTER_Y => ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y, &
     CY              => ATMOS_GRID_CARTESC_CY,              &
     CZ              => ATMOS_GRID_CARTESC_CZ,              &
     FZ              => ATMOS_GRID_CARTESC_FZ,              &
     CDZ             => ATMOS_GRID_CARTESC_CDZ,             &
     CDX             => ATMOS_GRID_CARTESC_CDX,             &
     CDY             => ATMOS_GRID_CARTESC_CDY,             &
     FDZ             => ATMOS_GRID_CARTESC_FDZ,             &
     FDX             => ATMOS_GRID_CARTESC_FDX,             &
     FDY             => ATMOS_GRID_CARTESC_FDY,             &
     RCDZ            => ATMOS_GRID_CARTESC_RCDZ,            &
     RCDX            => ATMOS_GRID_CARTESC_RCDX,            &
     RCDY            => ATMOS_GRID_CARTESC_RCDY,            &
     RFDZ            => ATMOS_GRID_CARTESC_RFDZ,            &
     RFDX            => ATMOS_GRID_CARTESC_RFDX,            &
     RFDY            => ATMOS_GRID_CARTESC_RFDY
  use scale_atmos_hydrometeor, only: &
     I_QV
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  public :: test_atmos_dyn_run

  !-----------------------------------------------------------------------------
  ! registered for the persistent communication (ATMOS_DYN_setup), which is bound to their
  ! addresses: TARGET is preventive, so that an assignment to the whole array never gives it new storage
  real(RP), allocatable, target :: DENS(:,:,:)
  real(RP), allocatable, target :: MOMZ(:,:,:)
  real(RP), allocatable, target :: MOMX(:,:,:)
  real(RP), allocatable, target :: MOMY(:,:,:)
  real(RP), allocatable, target :: RHOT(:,:,:)
  real(RP), allocatable, target :: QTRC(:,:,:,:)
  real(RP), allocatable, target :: PROG(:,:,:,:)

  real(RP), allocatable :: DENS_av(:,:,:)
  real(RP), allocatable :: MOMZ_av(:,:,:)
  real(RP), allocatable :: MOMX_av(:,:,:)
  real(RP), allocatable :: MOMY_av(:,:,:)
  real(RP), allocatable :: RHOT_av(:,:,:)
  real(RP), allocatable :: QTRC_av(:,:,:,:)

  real(RP), allocatable :: DENS_tp(:,:,:)
  real(RP), allocatable :: MOMZ_tp(:,:,:)
  real(RP), allocatable :: MOMX_tp(:,:,:)
  real(RP), allocatable :: MOMY_tp(:,:,:)
  real(RP), allocatable :: RHOT_tp(:,:,:)
  real(RP), allocatable :: QTRC_tp(:,:,:,:)

  real(RP), allocatable :: DENS_o(:,:,:)
  real(RP), allocatable :: MOMZ_o(:,:,:)
  real(RP), allocatable :: MOMX_o(:,:,:)
  real(RP), allocatable :: MOMY_o(:,:,:)
  real(RP), allocatable :: RHOT_o(:,:,:)
  real(RP), allocatable :: QTRC_o(:,:,:,:)

  real(RP), allocatable :: CORIOLIS(:,:)

  real(RP), allocatable :: REF_dens(:,:,:)
  real(RP), allocatable :: REF_pott(:,:,:)
  real(RP), allocatable :: REF_qv  (:,:,:)
  real(RP), allocatable :: REF_pres(:,:,:)

  real(RP), allocatable :: DAMP_var(:,:,:,:)
  real(RP), allocatable :: DAMP_alpha(:,:,:,:)
  real(RP), allocatable :: MFLUX_OFFSET_X(:,:,:)
  real(RP), allocatable :: MFLUX_OFFSET_Y(:,:,:)

  real(RP), allocatable :: PHI(:,:,:)
  real(RP), allocatable :: GSQRT(:,:,:,:)
  real(RP), allocatable :: J13G(:,:,:,:)
  real(RP), allocatable :: J23G(:,:,:,:)
  real(RP) :: J33G
  real(RP), allocatable :: MAPF(:,:,:,:)

  real(RP), allocatable :: AQ_R(:)
  real(RP), allocatable :: AQ_CV(:)
  real(RP), allocatable :: AQ_CP(:)
  real(RP), allocatable :: AQ_MASS(:)

  integer  :: BND_QA
  integer, allocatable  :: BND_IQ(:)
  real(RP) :: BND_SMOOTHER_FACT

  integer  :: nd_order
  real(RP) :: nd_coef
  real(RP) :: nd_sfc_fact
  logical  :: nd_use_rs

  real(RP) :: divdmp_coef

  logical  :: flag_tracer_split_tend = .false.

  logical  :: flag_fct_momentum = .true.
  logical  :: flag_fct_t        = .true.
  logical  :: flag_fct_tracer   = .true.
  logical  :: flag_fct_along_stream = .true.

  real(RP), allocatable :: ZERO(:,:,:)

  ! the e-folding time [s] of the Rayleigh damping of W at the top in the order checks with the damping (issue #4112):
  ! dt / tau = 0.25, 0.125 and 0.0625 with their time steps
  real(RP), parameter :: TAU_SPONGE = 1.0_RP

  ! saved F2H_UYZ and F2H_XVZ of scale_atmos_dyn_fvm_metric (hivi_metric_set, hivi_metric_restore)
  real(RP), allocatable :: F2H_UYZ_save(:,:,:)
  real(RP), allocatable :: F2H_XVZ_save(:,:,:)

  ! checksum of the grid of the checks of FVM-HIVI set up by the last hivi_grid_apply (hivi_grid_hash; none: -1)
  integer :: hivi_grid_sum(2) = (/ -1, -1 /)

  ! the time level of the implicit terms of FVM-HIVI (PARAM_ATMOS_DYN_TSTEP_FVM_HIVI, issue #3904), given to the
  ! scheme by dyn_setup (hivi_mode_set): IMPLICIT_OFFCENTER = hivi_beta. hivi_ratio is dti / dtrk of the steps of
  ! hivi_call (dt = hivi_ratio * dtrk / gamma). hivi_nml_default: hivi_beta given by the defaults (no namelist
  ! group; HIVI_BETA_DEFAULT).
  real(RP), parameter :: HIVI_BETA_DEFAULT = 0.02_RP ! the default of IMPLICIT_OFFCENTER of the scheme
  real(RP) :: hivi_beta        = HIVI_BETA_DEFAULT
  real(RP) :: hivi_ratio       = 1.0_RP
  logical  :: hivi_nml_default = .true.
  ! EPSILON of the linear solver of FVM-HIVI given by dyn_setup if positive (the default of the scheme otherwise)
  real(RP) :: hivi_eps         = 0.0_RP

  ! the time level of the vertically implicit terms of FVM-HEVI (PARAM_ATMOS_DYN_TSTEP_FVM_HEVI, issue #4088), given
  ! to the scheme by dyn_setup unless hevi_scheme is empty (no namelist group: the defaults of the scheme):
  ! IMPLICIT_SCHEME = hevi_scheme, IMPLICIT_STAGE_WEIGHT = hevi_theta (if >= 0; by the integrator otherwise),
  ! IMPLICIT_OFFCENTER = hevi_beta
  character(len=H_SHORT) :: hevi_scheme = ''
  real(RP) :: hevi_theta = -1.0_RP
  real(RP) :: hevi_beta  = 0.0_RP
  ! with hevi_nml_default the group is given without items (its defaults, which hevi_scheme, hevi_theta and hevi_beta
  ! must then be; issue #4111)
  logical  :: hevi_nml_default = .false.

  integer :: KME ! end of main region

  ! probe of the number of the persistent variables registered on grid 1 (dyn_pc_count), and the number
  ! at the last setup of the dynamics or the last check (-1 without persistent communication; issue #3863)
  real(RP), allocatable, target :: pc_probe(:,:,:)
  integer :: pc_nreg = -1

  character(len=H_SHORT) :: DYN_TYPE

  character(len=H_SHORT) :: DYN_Tinteg_Short_TYPE
  character(len=H_SHORT) :: DYN_Tinteg_Tracer_TYPE
  character(len=H_SHORT) :: DYN_Tinteg_Large_TYPE
  character(len=H_SHORT) :: DYN_Tstep_Tracer_TYPE
  character(len=H_SHORT) :: DYN_Tstep_Large_TYPE
  character(len=H_SHORT) :: DYN_FVM_FLUX_TYPE
  character(len=H_SHORT) :: DYN_FVM_FLUX_TYPE_TRACER
  real(RP)               :: wdamp_tau
  real(RP)               :: wdamp_height
  real(RP)               :: DTSEC
  real(RP)               :: DTSEC_DYN

  integer :: k, i, j, iq
  character(len=11) :: message
  !-----------------------------------------------------------------------------
contains

  subroutine test_atmos_dyn_run
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_io
  use scale_atmos_dyn, only: &
     ATMOS_DYN_setup
  use scale_atmos_dyn_Tstep_short, only: &
     ATMOS_DYN_Tstep_short_regist
  use scale_atmos_grid_cartesC, only: &
     CBFZ => ATMOS_GRID_CARTESC_CBFZ
  use scale_const, only: &
     GRAV => CONST_GRAV
  !-----------------------------------------------------------------------------
  implicit none
  !-----------------------------------------------------------------------------
  !
  !++ parameters & variables
  !
  !-----------------------------------------------------------------------------
  real(RP) :: lat(IA,JA)
  character(len=H_SHORT) :: CSDUMMY(1)
  character(len=H_MID)   :: CMDUMMY(1)
  character(len=H_SHORT) :: CUDUMMY(1)
  integer :: j
  !=============================================================================

  !########## Initial setup ##########

  ! allocate
  allocate( DENS(KA,IA,JA) )
  allocate( MOMZ(KA,IA,JA) )
  allocate( MOMX(KA,IA,JA) )
  allocate( MOMY(KA,IA,JA) )
  allocate( RHOT(KA,IA,JA) )
  allocate( QTRC(KA,IA,JA,QA) )

  allocate( DENS_av(KA,IA,JA) )
  allocate( MOMZ_av(KA,IA,JA) )
  allocate( MOMX_av(KA,IA,JA) )
  allocate( MOMY_av(KA,IA,JA) )
  allocate( RHOT_av(KA,IA,JA) )
  allocate( QTRC_av(KA,IA,JA,QA) )

  allocate( DENS_tp(KA,IA,JA) )
  allocate( MOMZ_tp(KA,IA,JA) )
  allocate( MOMX_tp(KA,IA,JA) )
  allocate( MOMY_tp(KA,IA,JA) )
  allocate( RHOT_tp(KA,IA,JA) )
  allocate( QTRC_tp(KA,IA,JA,QA) )

  allocate( DENS_o(KA,IA,JA) )
  allocate( MOMZ_o(KA,IA,JA) )
  allocate( MOMX_o(KA,IA,JA) )
  allocate( MOMY_o(KA,IA,JA) )
  allocate( RHOT_o(KA,IA,JA) )
  allocate( QTRC_o(KA,IA,JA,QA) )

  allocate( CORIOLIS(IA,JA) )

  allocate( REF_dens(KA,IA,JA) )
  allocate( REF_pott(KA,IA,JA) )
  allocate( REF_qv  (KA,IA,JA) )
  allocate( REF_pres(KA,IA,JA) )

  allocate( DAMP_var(KA,IA,JA,5+QA) )
  allocate( DAMP_alpha(KA,IA,JA,5+QA) )
  allocate( MFLUX_OFFSET_X(KA,JA,2) )
  allocate( MFLUX_OFFSET_Y(KA,IA,2) )

  allocate( PHI(KA,IA,JA) )
  allocate( GSQRT(KA,IA,JA,7) )
  allocate( J13G(KA,IA,JA,7) )
  allocate( J23G(KA,IA,JA,7) )

  allocate( MAPF(IA,JA,2,4) )

  allocate( AQ_R(QA) )
  allocate( AQ_CV(QA) )
  allocate( AQ_CP(QA) )
  allocate( AQ_MASS(QA) )

  allocate( ZERO(KA,IA,JA) )

  allocate( PROG(KA,IA,JA,1) )

  allocate( BND_IQ(QA) )
  BND_QA            = 0
  BND_IQ(:)         = -1 ! dummy
  BND_SMOOTHER_FACT = 0.2_RP

  ZERO(:,:,:) = 0.0_RP

  CORIOLIS(:,:) = 0.0_RP
  MAPF(:,:,:,:) = 1.0_RP
  GSQRT(:,:,:,:) = 1.0_RP

  nd_order = 2
  nd_coef = 0.01_RP
  nd_sfc_fact = 1.0_RP
  nd_use_rs = .true.
  do j = 1, JA
     lat(:,j) = real(j, RP)
  end do

  DYN_TYPE = "FVM-HEVE"
  call ATMOS_DYN_Tstep_short_regist( DYN_TYPE, & !(in)
                                     VA, CSDUMMY, CMDUMMY, CUDUMMY ) ! (out)

  DYN_Tinteg_Short_TYPE = "RK4"
  DYN_Tinteg_Tracer_TYPE = "RK3WS2002"
  DYN_Tinteg_Large_TYPE = "EULER"
  DYN_Tstep_Tracer_TYPE = "FVM-HEVE"
  DYN_Tstep_Large_TYPE = "FVM-HEVE"
  DYN_FVM_FLUX_TYPE = "CD4"
  DYN_FVM_FLUX_TYPE_TRACER = "UD3KOREN1993"
  wdamp_tau = 10.0_RP
  wdamp_height = 0.0_RP
  DTSEC     = 1.0_RP
  DTSEC_DYN = 1.0_RP

  do j = 1, JA
  do i = 1, IA
     PHI(:,i,j) = CZ(:) * GRAV
  end do
  end do
  J13G(:,:,:,:) = 0.0_RP
  J23G(:,:,:,:) = 0.0_RP
  J33G          = 1.0_RP

  call dyn_setup( DYN_Tinteg_Short_TYPE, DYN_TYPE )

  do k = KS+1, KE
     if ( CBFZ(k) > 0.0_RP ) then
        KME = k - 1
        exit
     end if
  end do

  MOMZ(KE,:,:) = 0.0_RP

  AQ_R(:) = 1.0_RP
  AQ_CV(:) = 1.0_RP
  AQ_CP(:) = 1.0_RP
  AQ_MASS(:) = 1.0_RP

  divdmp_coef = 0.0_RP

  DENS_tp(:,:,:) = 0.0_RP
  MOMZ_tp(:,:,:) = 0.0_RP
  MOMX_tp(:,:,:) = 0.0_RP
  MOMY_tp(:,:,:) = 0.0_RP
  RHOT_tp(:,:,:) = 0.0_RP
  QTRC_tp(:,:,:,:) = 0.0_RP

  !########## test ##########

  call test_nstep

  call test_numfilter_disabled

  call test_undef

  call test_const

  call test_conserve

  call test_cwc

  call test_fctminmax

  call test_heve_newvars

  call test_short_euler

  call test_tracer_euler

  call check_twod_mapf

  call check_divergence_nv

  call check_tracer_kgs_oracle

  call check_massflux_scale_halo

  call check_flux_to_output

  call check_pres_composition

  call test_hevi_implicit

end subroutine test_atmos_dyn_run
!=============================================================================

!> The number of the short time steps in a large time step must be n for the short step dtl / n,
!> whose ratio to dtl can exceed n by round-off, and the ceiling of the ratio otherwise (issue #3585)
subroutine test_nstep
  use scale_atmos_dyn_common, only: &
     ATMOS_DYN_nstep

  real(RP) :: dtl, dts
  !---------------------------------------------------------------------------

  dtl = 600.0_RP
  dts = dtl / 7.0_RP ! 600 / ( 600 / 7 ) = 7.000000000000001 in double precision
  call AssertEqual("nstep 600/7", 7, ATMOS_DYN_nstep( dtl, dts ))
  dts = dtl / 14.0_RP
  call AssertEqual("nstep 600/14", 14, ATMOS_DYN_nstep( dtl, dts ))
  dts = dtl / 27.0_RP ! exceeds 27 by round-off in single precision
  call AssertEqual("nstep 600/27", 27, ATMOS_DYN_nstep( dtl, dts ))
  dts = real( 600.0_DP / 27.0_DP, kind=RP ) ! as TIME_DTSEC_ATMOS_DYN passed to the dynamics
  call AssertEqual("nstep 600/27 (DP)", 27, ATMOS_DYN_nstep( dtl, dts ))

  dtl = 3600.0_RP
  dts = dtl / 13.0_RP
  call AssertEqual("nstep 3600/13", 13, ATMOS_DYN_nstep( dtl, dts ))

  dtl = 10.0_RP
  dts = dtl / 61.0_RP
  call AssertEqual("nstep 10/61", 61, ATMOS_DYN_nstep( dtl, dts ))

  dtl = 1.2_RP
  dts = dtl / 3.0_RP
  call AssertEqual("nstep 1.2/(1.2/3)", 3, ATMOS_DYN_nstep( dtl, dts ))
  dts = 0.4_RP
  call AssertEqual("nstep 1.2/0.4", 3, ATMOS_DYN_nstep( dtl, dts ))

  ! not a divisor: the ceiling
  dtl = 7.0_RP
  dts = 3.0_RP
  call AssertEqual("nstep 7/3", 3, ATMOS_DYN_nstep( dtl, dts ))
  dtl = 200.0_RP ! the first stage of RK3 for 600 with 600/7
  dts = 600.0_RP / 7.0_RP
  call AssertEqual("nstep 200/(600/7)", 3, ATMOS_DYN_nstep( dtl, dts ))

  dtl = 300.0_RP
  dts = dtl
  call AssertEqual("nstep 300/300", 1, ATMOS_DYN_nstep( dtl, dts ))

end subroutine test_nstep


!> Disabling numerical diffusion must give the same result as a clean call with zero
!> coefficients, regardless of the fluxes left by earlier calls (issue #3614).
subroutine test_numfilter_disabled
  real(RP), parameter :: coef(2,8) = reshape( &
       (/ 0.0_RP, 0.0_RP, 0.1_RP, 0.0_RP, 0.0_RP, 0.0_RP, 0.0_RP, 0.1_RP, &
          0.0_RP, 0.0_RP, 0.1_RP, 0.1_RP, 0.0_RP, 0.0_RP, 0.0_RP, 0.0_RP /), (/ 2, 8 /) )
  integer :: itest, iq

  write(*,*) "Test disabled numerical diffusion"

  do itest = 1, size(coef,2)
     ! Restore the same nonuniform state, including halos, before every call.
     call set_random_seed( 22 )
     call random_number(DENS)
     DENS(:,:,:) = 1.0_RP + 0.1_RP * DENS(:,:,:)
     call random_number(MOMZ)
     call random_number(MOMX)
     call random_number(MOMY)
     call random_number(RHOT)
     RHOT(:,:,:) = ( 300.0_RP + RHOT(:,:,:) ) * DENS(:,:,:)
     call random_number(QTRC)
     QTRC(:,:,:,:) = 0.01_RP + 0.001_RP * QTRC(:,:,:,:)

     REF_dens(:,:,:) = 1.0_RP
     REF_pott(:,:,:) = 300.0_RP
     REF_qv(:,:,:)   = 0.01_RP
     REF_pres(:,:,:) = 1000.0_RP
     DAMP_var(:,:,:,:)   = -9.999E30_RP
     DAMP_alpha(:,:,:,:) = 0.0_RP
     MFLUX_OFFSET_X(:,:,:) = 0.0_RP
     MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

     call COMM_vars8( DENS, 1 )
     call COMM_vars8( MOMZ, 2 )
     call COMM_vars8( MOMX, 3 )
     call COMM_vars8( MOMY, 4 )
     call COMM_vars8( RHOT, 5 )
     call COMM_wait ( DENS, 1 )
     call COMM_wait ( MOMZ, 2 )
     call COMM_wait ( MOMX, 3 )
     call COMM_wait ( MOMY, 4 )
     call COMM_wait ( RHOT, 5 )
     do iq = 1, QA
        call COMM_vars8( QTRC(:,:,:,iq), iq )
     enddo
     do iq = 1, QA
        call COMM_wait ( QTRC(:,:,:,iq), iq )
     enddo

     call ATMOS_DYN( &
          DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (inout)
          PROG,                                        & ! (inout)
          DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (out)
          DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
          CORIOLIS,                                    & ! (in)
          CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
          PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
          AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
          REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
          coef(1,itest), coef(2,itest), nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
          BND_QA, BND_IQ, BND_SMOOTHER_FACT,                & ! (in)
          DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
          DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
          DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
          MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
          divdmp_coef,                                 & ! (in)
          flag_tracer_split_tend,                      & ! (in)
          flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
          flag_fct_along_stream,                       & ! (in)
          .false.,                                     & ! (in)
          I_QV,                                        & ! (in)
          1.0_DP, 1.0_DP                               ) ! (in)

     if ( itest == 1 ) then
        DENS_o(:,:,:)   = DENS(:,:,:)
        MOMZ_o(:,:,:)   = MOMZ(:,:,:)
        MOMX_o(:,:,:)   = MOMX(:,:,:)
        MOMY_o(:,:,:)   = MOMY(:,:,:)
        RHOT_o(:,:,:)   = RHOT(:,:,:)
        QTRC_o(:,:,:,:) = QTRC(:,:,:,:)
     else if ( all(coef(:,itest) == 0.0_RP) ) then
        call AssertEqual("Disabled ND DENS", DENS_o(KS:KE,IS:IE,JS:JE), DENS(KS:KE,IS:IE,JS:JE))
        call AssertEqual("Disabled ND MOMZ", MOMZ_o(KS:KE,IS:IE,JS:JE), MOMZ(KS:KE,IS:IE,JS:JE))
        call AssertEqual("Disabled ND MOMX", MOMX_o(KS:KE,IS:IE,JS:JE), MOMX(KS:KE,IS:IE,JS:JE))
        call AssertEqual("Disabled ND MOMY", MOMY_o(KS:KE,IS:IE,JS:JE), MOMY(KS:KE,IS:IE,JS:JE))
        call AssertEqual("Disabled ND RHOT", RHOT_o(KS:KE,IS:IE,JS:JE), RHOT(KS:KE,IS:IE,JS:JE))
        do iq = 1, QA
           if ( .not. TRACER_ADVC(iq) ) cycle
           call AssertEqual("Disabled ND QTRC", QTRC_o(KS:KE,IS:IE,JS:JE,iq), QTRC(KS:KE,IS:IE,JS:JE,iq))
        enddo
     endif
  enddo

end subroutine test_numfilter_disabled


subroutine test_undef

  real(RP) :: BIG(KA,IA,JA)

  BIG(:,:,:) = 9.99E9_RP

  write(*,*) "Test undef"

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     MOMZ(k,i,j) = k + i + j
     MOMX(k,i,j) = k + i - j
     MOMY(k,i,j) = k - i + j
     RHOT(k,i,j) = k - i - j + KA + IA + JA
     DENS(k,i,j) = k + i + j + 1.0_RP
     do iq = 1, QA
        QTRC(k,i,j,iq) = 1.0_RP*(k + i + j + iq) / (KA + IA + JA + QA) / QA
     end do
  end do
  end do
  end do

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     REF_dens(k,i,j) = KA - k + 1
     REF_pott(k,i,j) = k
     REF_qv  (k,i,j) = KA - k + 1
     REF_pres(k,i,j) = KA - k + 1
  end do
  end do
  end do

  DAMP_var  (:,:,:,:) = -9.999E30_RP
  DAMP_alpha(:,:,:,:) = 0.0_RP

  MFLUX_OFFSET_X(:,:,:) = 0.0_RP
  MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

  do i = 1, 2
     call ATMOS_DYN( &
          DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (inout)
          PROG,                                        & ! (inout)
          DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (out)
          DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
          CORIOLIS,                                    & ! (in)
          CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
          PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
          AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
          REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
          nd_coef, nd_coef, nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
          BND_QA, BND_IQ, BND_SMOOTHER_FACT,                  & ! (in)
          DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
          DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
          DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
          MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
          divdmp_coef,                                 & ! (in)
          flag_tracer_split_tend,                      & ! (in)
          flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
          flag_fct_along_stream,                       & ! (in)
          .false.,                                     & ! (in)
          I_QV,                                        & ! (in)
          1.0_DP, 1.0_DP                               ) ! (in)

  end do

  call AssertLessThan("MOMZ", BIG(KS:KE,IS:IE,JS:JE), MOMZ(KS:KE,IS:IE,JS:JE))
  call AssertLessThan("MOMX", BIG(KS:KE,IS:IE,JS:JE), MOMX(KS:KE,IS:IE,JS:JE))
  call AssertLessThan("MOMY", BIG(KS:KE,IS:IE,JS:JE), MOMY(KS:KE,IS:IE,JS:JE))
  call AssertLessThan("RHOT", BIG(KS:KE,IS:IE,JS:JE), RHOT(KS:KE,IS:IE,JS:JE))
  message = "iq = ??"
  do iq = 1, QA
     write(message(6:7), "(i2)") iq
     call AssertLessThan(message, BIG(KS:KE,IS:IE,JS:JE), QTRC(KS:KE,IS:IE,JS:JE,iq))
  end do

end subroutine test_undef

subroutine test_const
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, PRC_PERIODIC_Y
  real(RP) :: answer(KA,IA,JA)

  write(*,*) "Test constant"

  DENS(:,:,:) = 1.0_RP
  MOMZ(:,:,:) = 2.0_RP
  MOMX(:,:,:) = 3.0_RP
  MOMY(:,:,:) = 4.0_RP
  RHOT(:,:,:) = 300.0_RP
  QTRC(:,:,:,:) = 0.1_RP

  ! A vertical transient changes the inner density while the physical lateral
  ! density stays fixed, so horizontal uniformity requires a stationary state.
  if ( .not. ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) ) MOMZ(:,:,:) = 0.0_RP

  REF_dens(:,:,:) = 1.0_RP
  REF_pott(:,:,:) = 300.0_RP
  REF_qv(:,:,:)   = 0.001_RP
  REF_pres(:,:,:) = 1000._RP

  DAMP_var  (:,:,:,:) = -9.999E30_RP
  DAMP_alpha(:,:,:,:) = 0.0_RP

  MFLUX_OFFSET_X(:,:,:) = 0.0_RP
  MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

  call ATMOS_DYN( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (inout)
       PROG,                                        & ! (inout)
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (out)
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
       CORIOLIS,                                    & ! (in)
       CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
       REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
       nd_coef, nd_coef, nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                  & ! (in)
       DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
       DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
       DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
       MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
       divdmp_coef,                                 & ! (in)
       flag_tracer_split_tend,                      & ! (in)
       flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
       flag_fct_along_stream,                       & ! (in)
       .false.,                                     & ! (in)
       I_QV,                                        & ! (in)
       1.0_DP, 1.0_DP                               ) ! (in)

  do k = KS, KE
     answer(k,:,:) = MOMZ(k,IS,JS)
  end do
  call AssertEqual("MOMZ", answer(KS:KE,IS:IE,JS:JE), MOMZ(KS:KE,IS:IE,JS:JE))
  do k = KS, KE
     answer(k,:,:) = MOMX(k,IS,JS)
  end do
  call AssertEqual("MOMX", answer(KS:KE,IS:IE,JS:JE), MOMX(KS:KE,IS:IE,JS:JE))
  do k = KS, KE
     answer(k,:,:) = MOMY(k,IS,JS)
  end do
  call AssertEqual("MOMY", answer(KS:KE,IS:IE,JS:JE), MOMY(KS:KE,IS:IE,JS:JE))
  do k = KS, KE
     answer(k,:,:) = DENS(k,IS,JS)
  end do
  call AssertEqual("DENS", answer(KS:KE,IS:IE,JS:JE), DENS(KS:KE,IS:IE,JS:JE))
  do k = KS, KE
     answer(k,:,:) = RHOT(k,IS,JS)
  end do
  call AssertEqual("RHOT", answer(KS:KE,IS:IE,JS:JE), RHOT(KS:KE,IS:IE,JS:JE))
  message = "iq = ??"
  do iq = 1, QA
     do k = KS, KE
        answer(k,:,:) = QTRC(k,IS,JS,iq)
     end do
     write(message(6:7), "(i2)") iq
     call AssertEqual(message, answer(KS:KE,IS:IE,JS:JE), QTRC(KS:KE,IS:IE,JS:JE,iq))
  end do

end subroutine test_const

subroutine test_conserve
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, PRC_PERIODIC_Y, PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N

  real(RP) :: total_o, total
  real(RP) :: diffusion
  logical :: closed

  write(*,*) "Test conserve"

  closed = .not. ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y )
  diffusion = nd_coef
  if ( closed ) diffusion = 0.0_RP

  do j = 1, JA
  do i = 1, IA
  do k = KS, KE
     MOMZ(k,i,j) = (k + i + j) * 1.0_RP
     MOMX(k,i,j) = (k*2 + i + j) * 1.0_RP
     MOMY(k,i,j) = (k + i*2 + j) * 1.0_RP
     RHOT(k,i,j) = (k + i + j*2) * 1.0_RP
     DENS(k,i,j) = (k*2 + i*2 + j) * 1.0_RP + 1.0_RP
     do iq = 1, QA
        QTRC(k,i,j,iq) = (k + i + j + iq) * 0.1_RP / (KE + IE + JE + QA)
     end do
  end do
  end do
  end do

  REF_dens(:,:,:) = 1.0_RP
  REF_pott(:,:,:) = 1.0_RP
  REF_qv(:,:,:)   = 1.0_RP
  REF_pres(:,:,:) = 1.0_RP

  DAMP_var  (:,:,:,:) = -9.999E30_RP
  DAMP_alpha(:,:,:,:) = 0.0_RP

  MFLUX_OFFSET_X(:,:,:) = 0.0_RP
  MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

  call COMM_vars8( DENS(:,:,:), 1 )
  call COMM_vars8( MOMZ(:,:,:), 2 )
  call COMM_vars8( MOMX(:,:,:), 3 )
  call COMM_vars8( MOMY(:,:,:), 4 )
  call COMM_vars8( RHOT(:,:,:), 5 )
  call COMM_wait ( DENS(:,:,:), 1 )
  call COMM_wait ( MOMZ(:,:,:), 2 )
  call COMM_wait ( MOMX(:,:,:), 3 )
  call COMM_wait ( MOMY(:,:,:), 4 )
  call COMM_wait ( RHOT(:,:,:), 5 )

  do iq = 1, QA
     call COMM_vars8( QTRC(:,:,:,iq), iq )
  enddo
  do iq = 1, QA
     call COMM_wait ( QTRC(:,:,:,iq), iq )
  enddo

  ! With fixed lateral boundaries the original flow has a nonzero mass flux
  ! through the domain. Close those faces and test the global scalar budgets;
  ! pressure forces at the walls need not conserve horizontal momentum.
  if ( closed ) then
     if ( .not. PRC_HAS_W ) MOMX(:,1:IS-1,:) = 0.0_RP
     if ( .not. PRC_HAS_E ) MOMX(:,IE:IA,:) = 0.0_RP
     if ( .not. PRC_HAS_S ) MOMY(:,:,1:JS-1) = 0.0_RP
     if ( .not. PRC_HAS_N ) MOMY(:,:,JE:JA) = 0.0_RP
  endif

  call copy

  call ATMOS_DYN( &
         DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (out)
         PROG,                                        & ! (inout)
         DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (inout)
         DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
         CORIOLIS,                                    & ! (in)
         CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
         RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
         PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
         AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
         REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
         diffusion, diffusion, nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
         BND_QA, BND_IQ, BND_SMOOTHER_FACT,                  & ! (in)
         DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
         DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
         DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
         MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
         divdmp_coef,                                 & ! (in)
         flag_tracer_split_tend,                      & ! (in)
         flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
         flag_fct_along_stream,                       & ! (in)
         .true.,                                      & ! (in)
         I_QV,                                        & ! (in)
         1.0_DP, 1.0_DP                               ) ! (in)

  if ( closed ) then
     call check_global_conservation( "DENS", DENS_o, DENS )
     call check_global_conservation( "RHOT", RHOT_o, RHOT )
     do iq = 1, QA
        if ( .not. TRACER_ADVC(iq) ) cycle
        write(message,"(A,I2)") "RHOQ ", iq
        call check_global_conservation( message, DENS_o * QTRC_o(:,:,:,iq), DENS * QTRC(:,:,:,iq) )
     enddo
     if ( .not. PRC_HAS_W ) &
        call AssertEqual("fixed west MOMX", MOMX_o(KS:KE,IS-1,JS:JE), MOMX(KS:KE,IS-1,JS:JE))
     if ( .not. PRC_HAS_E ) &
        call AssertEqual("fixed east MOMX", MOMX_o(KS:KE,IE,JS:JE), MOMX(KS:KE,IE,JS:JE))
     if ( .not. PRC_HAS_S ) &
        call AssertEqual("fixed south MOMY", MOMY_o(KS:KE,IS:IE,JS-1), MOMY(KS:KE,IS:IE,JS-1))
     if ( .not. PRC_HAS_N ) &
        call AssertEqual("fixed north MOMY", MOMY_o(KS:KE,IS:IE,JE), MOMY(KS:KE,IS:IE,JE))
     return
  endif

  total_o = 0.0_RP
  total = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     total_o = total_o + DENS_o(k,i,j) * CDZ(k) * CDX(i) * CDY(j)
     total   = total   + DENS  (k,i,j) * CDZ(k) * CDX(i) * CDY(j)
  end do
  end do
  end do
  call AssertEqual("DENS", total_o, total, (storage_size(0.0_RP)/8)*2-2, -10)

  total_o = 0.0_RP
  total = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     total_o = total_o + MOMX_o(k,i,j) * CDZ(k) * CDX(i) * CDY(j)
     total   = total   + MOMX  (k,i,j) * CDZ(k) * CDX(i) * CDY(j)
  end do
  end do
  end do
  call AssertEqual("MOMX", total_o, total, (storage_size(0.0_RP)/8)*2-2, -10)

  total_o = 0.0_RP
  total = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     total_o = total_o + MOMY_o(k,i,j) * CDZ(k) * CDX(i) * CDY(j)
     total   = total   + MOMY  (k,i,j) * CDZ(k) * CDX(i) * CDY(j)
  end do
  end do
  end do
  call AssertEqual("MOMY", total_o, total, (storage_size(0.0_RP)/8)*2-2, -10)

  total_o = 0.0_RP
  total = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     total_o = total_o + RHOT_o(k,i,j) * CDZ(k) * CDX(i) * CDY(j)
     total   = total   + RHOT  (k,i,j) * CDZ(k) * CDX(i) * CDY(j)
  end do
  end do
  end do
  call AssertEqual("RHOT", total_o, total, (storage_size(0.0_RP)/8)*2-2, -10)

  message = "iq = ??"
  do iq = 1, QA
     write(message(6:7), "(i2)") iq
     total_o = 0.0_RP
     total = 0.0_RP
     do j = JS, JE
     do i = IS, IE
     do k = KS, KE
        total_o = total_o + RHOT_o(k,i,j) * CDZ(k) * CDX(i) * CDY(j)
        total   = total   + RHOT  (k,i,j) * CDZ(k) * CDX(i) * CDY(j)
     end do
     end do
     end do
     call AssertEqual(message, total_o, total, (storage_size(0.0_RP)/8)*2-2, -10)
  end do

end subroutine test_conserve

!> Closed-domain scalar budgets include transport across all MPI partitions.
!> weight: factor of the volume of the cells (e.g. GSQRT / ( MAPF(1) * MAPF(2) )), 1 if not present
subroutine check_global_conservation( label, before, after, weight )
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD
  character(len=*), intent(in) :: label
  real(RP), intent(in) :: before(KA,IA,JA), after(KA,IA,JA)
  real(RP), intent(in), optional :: weight(KA,IA,JA)
  real(DP) :: local_total(2), global_total(2), volume
  integer :: k, i, j, ierr

  local_total(:) = 0.0_DP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     volume = real(CDZ(k),DP) * real(CDX(i),DP) * real(CDY(j),DP)
     if ( present(weight) ) volume = volume * real(weight(k,i,j),DP)
     local_total(1) = local_total(1) + real(before(k,i,j),DP) * volume
     local_total(2) = local_total(2) + real(after (k,i,j),DP) * volume
  enddo
  enddo
  enddo
  call MPI_Allreduce( local_total, global_total, 2, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
  call AssertEqual(label, global_total(1), global_total(2), (storage_size(0.0_RP)/8)*2-2, -10)
end subroutine check_global_conservation

subroutine test_cwc
  real(RP), parameter :: POTT = 300._RP
  real(RP), parameter :: Q = 0.01_RP
  real(RP) :: answer(KA,IA,JA)

  write(*,*) "Test CWC"

  call set_random_seed( 1 )
  call random_number(DENS)
  DENS(:,:,:) = DENS(:,:,:)*0.1 + 1.0_RP
  call random_number(MOMZ)
  call random_number(MOMX)
  call random_number(MOMY)

  RHOT(:,:,:) = POTT * DENS(:,:,:)
  QTRC(:,:,:,:) = Q

  REF_dens(:,:,:) = 1.0_RP
  REF_pott(:,:,:) = POTT
  REF_qv(:,:,:)   = Q
  REF_pres(:,:,:) = 1000._RP

  DAMP_var  (:,:,:,:) = -9.999E30_RP
  DAMP_alpha(:,:,:,:) = 0.0_RP

  MFLUX_OFFSET_X(:,:,:) = 0.0_RP
  MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

  call COMM_vars8( DENS(:,:,:), 1 )
  call COMM_vars8( MOMZ(:,:,:), 2 )
  call COMM_vars8( MOMX(:,:,:), 3 )
  call COMM_vars8( MOMY(:,:,:), 4 )
  call COMM_vars8( RHOT(:,:,:), 5 )
  call COMM_wait ( DENS(:,:,:), 1 )
  call COMM_wait ( MOMZ(:,:,:), 2 )
  call COMM_wait ( MOMX(:,:,:), 3 )
  call COMM_wait ( MOMY(:,:,:), 4 )
  call COMM_wait ( RHOT(:,:,:), 5 )

  do iq = 1, QA
     call COMM_vars8( QTRC(:,:,:,iq), iq )
  enddo
  do iq = 1, QA
     call COMM_wait ( QTRC(:,:,:,iq), iq )
  enddo

  call ATMOS_DYN( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (inout)
       PROG,                                        & ! (inout)
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (out)
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
       CORIOLIS,                                    & ! (in)
       CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
       REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
       nd_coef, nd_coef, nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                  & ! (in)
       DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
       DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
       DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
       MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
       divdmp_coef,                                 & ! (in)
       flag_tracer_split_tend,                      & ! (in)
       flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
       flag_fct_along_stream,                       & ! (in)
       .false.,                                     & ! (in)
       I_QV,                                        & ! (in)
       1.0_DP, 1.0_DP                               ) ! (in)

  answer(:,:,:) = POTT
  call AssertEqual("POTT", answer(KS:KE,IS:IE,JS:JE), RHOT(KS:KE,IS:IE,JS:JE)/DENS(KS:KE,IS:IE,JS:JE), (storage_size(0.0_RP)/8)*2-2, -10)

  answer(:,:,:) = Q
  message = "iq = ??"
  do iq = 1, QA
     if ( .not. TRACER_ADVC(iq) ) cycle
     write(message(6:7), "(i2)") iq
     call AssertEqual(message, answer(KS:KE,IS:IE,JS:JE), QTRC(KS:KE,IS:IE,JS:JE,iq), (storage_size(0.0_RP)/8)*2-2, -10)
  end do

end subroutine test_cwc

!> The flux-corrected tracers and potential temperature must stay within their initial ranges, also next to
!> the lateral boundary, where the range was widened by the halo (issue #3599). The inputs are random:
!> the potential temperature checks each boundary already with the first input, but the tracers only with some
!> inputs, so that several inputs are tested.
!> nviol: the control of the bounds of the potential temperature (flag_fct_t .false.): the number of the inputs
!> with which it leaves its range on some process, counted instead of asserted
subroutine test_fctminmax( nviol )
  integer, intent(out), optional :: nviol
  integer, parameter :: NSEED = 20
  integer :: iseed
  logical :: viol

  write(*,*) "Test FCT"

  if ( present(nviol) ) nviol = 0
  do iseed = 1, NSEED
     call set_random_seed( 1 + iseed ) ! 1 is used in test_cwc
     if ( present(nviol) ) then
        call test_fctminmax_random( viol )
        if ( viol ) nviol = nviol + 1
     else
        call test_fctminmax_random
     end if
  end do

end subroutine test_fctminmax

!> viol: if present, whether the potential temperature leaves its range on some process (not asserted)
subroutine test_fctminmax_random( viol )
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD
  logical, intent(out), optional :: viol
  real(RP), parameter :: POTT_MAX = 350_RP
  real(RP), parameter :: POTT_MIN = 300_RP
  real(RP), parameter :: Q_MAX = 0.1_RP
  real(RP), parameter :: Q_MIN = 0_RP
  real(RP) :: MINMAX(KA,IA,JA)
  real(RP) :: POTT(KA,IA,JA)
  real(RP) :: epsilon
  real(RP) :: epsilon_t
  integer :: k, i, j
  integer :: nout(1), nout_g(1), ierr

  epsilon = 0.1_RP**merge(14,6,RP==DP)
  epsilon_t = 0.1_RP**merge(14,5,RP==DP)

  call random_number(DENS)
  DENS(:,:,:) = DENS(:,:,:)*0.1 + 1.0_RP
  call random_number(MOMZ)
  call random_number(MOMX)
  call random_number(MOMY)

  ! each cell takes the minimum or the maximum at random: a jump at every boundary
  RHOT(:,:,:) = POTT_MIN * DENS(:,:,:)
  QTRC(:,:,:,:) = Q_MIN
  call random_number(MINMAX)
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     if ( MINMAX(k,i,j) > 0.5_RP ) then
        RHOT(k,i,j) = POTT_MAX * DENS(k,i,j)
        QTRC(k,i,j,:) = Q_MAX
     end if
  end do
  end do
  end do

  REF_dens(:,:,:) = 1.0_RP
  REF_pott(:,:,:) = POTT_MIN
  REF_qv(:,:,:)   = Q_MIN
  REF_pres(:,:,:) = 1000._RP

  DAMP_var  (:,:,:,:) = -9.999E30_RP
  DAMP_alpha(:,:,:,:) = 0.0_RP

  MFLUX_OFFSET_X(:,:,:) = 0.0_RP
  MFLUX_OFFSET_Y(:,:,:) = 0.0_RP

  call COMM_vars8( DENS(:,:,:), 1 )
  call COMM_vars8( MOMZ(:,:,:), 2 )
  call COMM_vars8( MOMX(:,:,:), 3 )
  call COMM_vars8( MOMY(:,:,:), 4 )
  call COMM_vars8( RHOT(:,:,:), 5 )
  call COMM_wait ( DENS(:,:,:), 1 )
  call COMM_wait ( MOMZ(:,:,:), 2 )
  call COMM_wait ( MOMX(:,:,:), 3 )
  call COMM_wait ( MOMY(:,:,:), 4 )
  call COMM_wait ( RHOT(:,:,:), 5 )

  do iq = 1, QA
     call COMM_vars8( QTRC(:,:,:,iq), iq )
  enddo
  do iq = 1, QA
     call COMM_wait ( QTRC(:,:,:,iq), iq )
  enddo

  call ATMOS_DYN( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC,          & ! (inout)
       PROG,                                        & ! (inout)
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! (out)
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, QTRC_tp, & ! (in)
       CORIOLIS,                                    & ! (in)
       CDZ, CDX, CDY, FDZ, FDX, FDY,                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,          & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,          & ! (in)
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                 & ! (in)
       REF_dens, REF_pott, REF_qv, REF_pres,        & ! (in)
       0.0_RP, 0.0_RP, nd_order, nd_sfc_fact, nd_use_rs, & ! (in)
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                & ! (in)
       DAMP_var(:,:,:,1), DAMP_var(:,:,:,2), DAMP_var(:,:,:,3), DAMP_var(:,:,:,4), DAMP_var(:,:,:,5), DAMP_var(:,:,:,6:6+QA-1), & ! (in)
       DAMP_alpha(:,:,:,1), DAMP_alpha(:,:,:,2), DAMP_alpha(:,:,:,3), DAMP_alpha(:,:,:,4), DAMP_alpha(:,:,:,5), & ! (in)
       DAMP_alpha(:,:,:,6:6+QA-1),                  & ! (in)
       MFLUX_OFFSET_X(:,:,:), MFLUX_OFFSET_Y(:,:,:), & ! (in)
       divdmp_coef,                                 & ! (in)
       flag_tracer_split_tend,                      & ! (in)
       flag_fct_momentum, flag_fct_t, flag_fct_tracer, & ! (in)
       flag_fct_along_stream,                       & ! (in)
       .false.,                                     & ! (in)
       I_QV,                                        & ! (in)
       1.0_DP, 1.0_DP                               ) ! (in)

  message = "iq = ??"
  do iq = 1, QA
     if ( .not. TRACER_ADVC(iq) ) cycle
     write(message(6:7), "(i2)") iq
     write(message(9:11),"(a3)") "MAX"
     MINMAX(:,:,:) = Q_MAX * ( 1_RP + epsilon )
     call AssertLessThan(message, MINMAX(KS:KE,IS:IE,JS:JE), QTRC(KS:KE,IS:IE,JS:JE,iq))
     write(message(9:11),"(a3)") "MIN"
     MINMAX(:,:,:) = Q_MIN - epsilon
     ! negative_support=.false.: the plain comparison, which is inverted for two negative values by default
     call AssertGreaterThan(message, MINMAX(KS:KE,IS:IE,JS:JE), QTRC(KS:KE,IS:IE,JS:JE,iq), negative_support=.false.)
  end do

  ! the potential temperature is also flux-corrected (flag_fct_t)
  POTT(KS:KE,IS:IE,JS:JE) = RHOT(KS:KE,IS:IE,JS:JE) / DENS(KS:KE,IS:IE,JS:JE)
  if ( present(viol) ) then
     nout(1) = count( POTT(KS:KE,IS:IE,JS:JE) > POTT_MAX * ( 1_RP + epsilon_t ) ) &
             + count( POTT(KS:KE,IS:IE,JS:JE) < POTT_MIN * ( 1_RP - epsilon_t ) )
     call MPI_Allreduce( nout, nout_g, 1, MPI_INTEGER, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
     viol = nout_g(1) > 0
     return
  end if
  MINMAX(:,:,:) = POTT_MAX * ( 1_RP + epsilon_t )
  call AssertLessThan("POTT MAX", MINMAX(KS:KE,IS:IE,JS:JE), POTT(KS:KE,IS:IE,JS:JE))
  MINMAX(:,:,:) = POTT_MIN * ( 1_RP - epsilon_t )
  call AssertGreaterThan("POTT MIN", MINMAX(KS:KE,IS:IE,JS:JE), POTT(KS:KE,IS:IE,JS:JE), negative_support=.false.)

end subroutine test_fctminmax_random

!> Set the seed of random_number, so that the random inputs are the same in every run
!> (gfortran seeds it randomly at each run, and differently in each process)
subroutine set_random_seed( base )
  use scale_prc, only: &
     PRC_myrank
  integer, intent(in) :: base
  integer, allocatable :: seed(:)
  integer :: n, m

  call random_seed( size=n )
  allocate( seed(n) )
  do m = 1, n
     seed(m) = 104729 * base + 7919 * m + 1000003 * PRC_myrank
  end do
  call random_seed( put=seed )

end subroutine set_random_seed


!> The Euler short time integrator must give the same result as a single short step
!> whose inputs are not overwritten during the step (issue #3382), with the FVM-HIVI short step, and the checks of
!> FVM-HIVI. The Euler short time integrator, the linearization point of the pressure (issue #3514) and the 2-D metric
!> terms (issue #3805) of FVM-HEVI, FVM-HEVE and FVM-HEVI-SplitExplicit, which integrate the new variables (issue
!> #3869), are checked in test_atmos_dyn_hevi_massflux.f90 (T14, T15, T27, T28, T38).
subroutine test_short_euler
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, PRC_PERIODIC_Y
  ! the time levels of the implicit terms of FVM-HIVI (hivi_mode_set): IMPLICIT_OFFCENTER = 0 with dti / dtrk =
  ! 0.5, 1, 1.5; 0.02 by the defaults (no namelist group) with 1 and given with 0.5, 1.5; 0.3 with 1.5
  integer,  parameter :: HIVI_NMODE = 7
  real(RP), parameter :: MODE_BETA(HIVI_NMODE) = (/ 0.0_RP, 0.0_RP, 0.0_RP, 0.02_RP, 0.02_RP, 0.02_RP, 0.3_RP /)
  real(RP), parameter :: MODE_RATIO(HIVI_NMODE) = (/ 0.5_RP, 1.0_RP, 1.5_RP, 1.0_RP, 0.5_RP, 1.5_RP, 1.5_RP /)
  logical,  parameter :: MODE_DEFAULT(HIVI_NMODE) = (/ .false., .false., .false., .true., .false., .false., .false. /)
  character(len=64) :: tag
  integer :: mode

  write(*,*) "Test short Euler"

  ! FVM-HIVI
  ! in double and single precision (see TOL in check_hivi_identity for what single precision can detect),
  ! also with OpenACC.
  ! Most tests need a periodic domain; with non-periodic lateral boundaries (run_nonperiodic.conf, in which each
  ! process is a corner process) the tests check_hivi_bnd_* are run. The variants with the four lateral boundaries
  ! prescribed in every process (each process a closed box) are run in both cases.
  ! FVM-HIVI integrates the new variables (issue #3869): the dynamics is set up with it, and the checks call the
  ! scheme through hivi_call and hivi_tinteg_call, which convert from and to the present form, with the grid of
  ! hivi_grid_apply.
  ! The checks are run with each time level of the implicit terms (issue #3904): IMPLICIT_OFFCENTER = 0, 0.02 (also
  ! the default, given by no namelist group) and 0.3, with dti / dtrk = 0.5, 1 and 1.5 in the steps of hivi_call
  ! (hivi_mode_set); the oracles are written for any of them.
  do mode = 1, HIVI_NMODE
     call hivi_mode_set( MODE_BETA(mode), MODE_RATIO(mode), nml_default=MODE_DEFAULT(mode) )
     tag = hivi_mode_tag()
     if ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) then
        call check_short_euler( "HIVI "//trim(tag) )
        call check_hivi_stats
        call check_hivi_rest
        call check_hivi_heating
        call check_hivi_identity( "HIVI identity "//trim(tag) )
        call check_hivi_identity( "HIVI identity stretched x,y "//trim(tag), stretch_xy=.true. )
        call check_hivi_identity( "HIVI identity theta(y) "//trim(tag), theta_y=.true. )
        call check_hivi_identity( "HIVI identity theta(z) "//trim(tag), theta_z=.true. )
        call check_hivi_identity( "HIVI identity theta(x) "//trim(tag), theta_x=.true. )
        call check_hivi_identity( "HIVI identity theta(x,y,z) "//trim(tag), theta_xyz=.true. )
        call check_hivi_identity( "HIVI identity GSQRT(k) "//trim(tag), gsqrt_level=.true. )
        call check_hivi_identity( "HIVI identity GSQRT position "//trim(tag), gsqrt_pos=.true. )
        call check_hivi_identity( "HIVI identity RT2P(k) "//trim(tag), rt2p_level=.true. )
        call check_hivi_identity( "HIVI identity checkerboard DPRES0 "//trim(tag), checker=.true. )
        call check_hivi_identity( "HIVI identity stretched z "//trim(tag), stretch_z=.true. )
        call check_hivi_identity( "HIVI identity J13G,J23G "//trim(tag), metric=.true. )
        call check_hivi_identity( "HIVI identity J13G,J23G zero at the top "//trim(tag), &
                                  metric=.true., topzero=.true. )
        call check_hivi_identity( "HIVI identity two modes "//trim(tag), twomode=.true. )
        call check_hivi_flux( "HIVI flux UD1 "//trim(tag), "UD1" )
        call check_hivi_flux( "HIVI flux CD2 "//trim(tag), "CD2" )
        call check_hivi_flux( "HIVI flux UD3 "//trim(tag), "UD3" )
        call check_hivi_flux( "HIVI flux UD3KOREN1993 "//trim(tag), "UD3KOREN1993" )
        call check_hivi_flux( "HIVI flux CD4 "//trim(tag), "CD4" )
        call check_hivi_flux( "HIVI flux UD1 J13G,J23G "//trim(tag), "UD1", metric=.true. )
        call check_hivi_flux( "HIVI flux CD2 J13G,J23G "//trim(tag), "CD2", metric=.true. )
        call check_hivi_flux( "HIVI flux UD3 J13G,J23G "//trim(tag), "UD3", metric=.true. )
        call check_hivi_flux( "HIVI flux CD4 J13G,J23G "//trim(tag), "CD4", metric=.true. )
        call check_hivi_wequation( "HIVI W equation "//trim(tag) )
        call check_hivi_wequation( "HIVI W equation J13G,J23G "//trim(tag), metric=.true. )
        call check_hivi_wequation( "HIVI W equation J13G,J23G zero at the top "//trim(tag), &
                                   metric=.true., topzero=.true. )
        call check_hivi_response( "HIVI response "//trim(tag) )
        call check_hivi_response( "HIVI response J13G,J23G "//trim(tag), metric=.true. )
        if ( RP == DP ) call check_hivi_column
        ! map factors
        call check_hivi_rk4( mapf_on=.true. )
        call check_hivi_identity( "HIVI identity MAPF "//trim(tag), mapf_on=.true. )
        call check_hivi_identity( "HIVI identity MAPF stretched x,y theta(x,y,z) "//trim(tag), &
                                  stretch_xy=.true., theta_xyz=.true., mapf_on=.true. )
        call check_hivi_identity( "HIVI identity MAPF J13G,J23G "//trim(tag), metric=.true., mapf_on=.true. )
        call check_hivi_flux( "HIVI flux UD1 MAPF "//trim(tag), "UD1", mapf_on=.true. )
        call check_hivi_flux( "HIVI flux CD2 MAPF num_diff "//trim(tag), "CD2", mapf_on=.true., nd=.true. )
        call check_hivi_flux( "HIVI flux UD3 MAPF J13G,J23G "//trim(tag), "UD3", metric=.true., mapf_on=.true. )
        call check_hivi_flux( "HIVI flux CD4 MAPF J13G,J23G num_diff "//trim(tag), "CD4", &
                              metric=.true., mapf_on=.true., nd=.true. )
        call check_hivi_wequation( "HIVI W equation MAPF "//trim(tag), mapf_on=.true. )
        call check_hivi_wequation( "HIVI W equation MAPF J13G,J23G "//trim(tag), metric=.true., mapf_on=.true. )
        call check_hivi_response( "HIVI response MAPF "//trim(tag), mapf_on=.true. )
        call check_hivi_response( "HIVI response MAPF J13G,J23G "//trim(tag), metric=.true., mapf_on=.true. )
        call check_hivi_mapf_equiv( "HIVI MAPF (2,1) equivalent grid "//trim(tag), 2.0_RP, 1.0_RP )
        call check_hivi_mapf_equiv( "HIVI MAPF (2,2) equivalent grid "//trim(tag), 2.0_RP, 2.0_RP )
        call check_hivi_mapf_equiv( "HIVI MAPF (2,1) equivalent grid J13G,J23G "//trim(tag), 2.0_RP, 1.0_RP, metric=.true. )
        call check_hivi_mapf_equiv( "HIVI MAPF (1,2) equivalent grid J13G,J23G "//trim(tag), 1.0_RP, 2.0_RP, metric=.true. )
        if ( RP == DP ) call check_hivi_heve
     else
        ! smoke test (the boundary mass flux is zero; DEBUG checks, solver convergence)
        call check_short_euler( "HIVI "//trim(tag) )
        call check_hivi_bnd_uniform( "HIVI bnd uniform "//trim(tag), .false. )
        call check_hivi_bnd_fixed( "HIVI bnd fixed "//trim(tag), .false. )
        call check_hivi_bnd_budget( "HIVI bnd budget "//trim(tag), .false., .false. )
        call check_hivi_bnd_budget( "HIVI bnd budget J13G,J23G "//trim(tag), .false., .true. )
        if ( RP == DP ) then
           call check_hivi_bnd_heve( "HIVI bnd HEVE "//trim(tag), .false., .false., "CD4" )
           call check_hivi_bnd_heve( "HIVI bnd HEVE J13G,J23G "//trim(tag), .true., .false., "CD4" )
           call check_hivi_bnd_heve( "HIVI bnd HEVE MAPF Coriolis "//trim(tag), .false., .true., "CD4" )
           call check_hivi_bnd_heve( "HIVI bnd HEVE UD3 "//trim(tag), .false., .false., "UD3" )
        end if
        call check_hivi_bnd_rk( "HIVI bnd RK4 "//trim(tag), "RK4" )
        call check_hivi_bnd_rk( "HIVI bnd RK3 "//trim(tag), "RK3" )
     end if
     ! the four lateral boundaries prescribed in every process
     call check_hivi_bnd_uniform( "HIVI bnd uniform all "//trim(tag), .true. )
     call check_hivi_bnd_fixed( "HIVI bnd fixed all "//trim(tag), .true. )
     call check_hivi_bnd_budget( "HIVI bnd budget all "//trim(tag), .true., .false. )
     call check_hivi_bnd_budget( "HIVI bnd budget all J13G,J23G "//trim(tag), .true., .true. )
  end do
  ! the temporal order (double precision, periodic)
  if ( RP == DP .and. PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) then
     call check_hivi_order( "RK4" )
     call check_hivi_order( "RK3" )
     call check_hivi_order( "RK3WS2002" )
     ! with the Rayleigh damping of W (issue #4112)
     if ( KMAX >= 10 ) then
        call check_hivi_order( "RK4", tau_s=TAU_SPONGE )
        call check_hivi_order( "RK3", tau_s=TAU_SPONGE )
        call check_hivi_order( "RK3WS2002", tau_s=TAU_SPONGE )
     end if
     ! the advection of the entropy and the gravity modes, independent of IMPLICIT_OFFCENTER
     call check_hivi_entropy_wave( "RK4" )
     call check_hivi_entropy_wave( "RK3WS2002" )
     if ( KMAX >= 10 ) then
        call check_hivi_beta_gravity( "RK4" )
        call check_hivi_beta_gravity( "RK3WS2002" )
     end if
  end if
  ! back to the defaults (the setups below of FVM-HIVI)
  call hivi_mode_set( HIVI_BETA_DEFAULT, 1.0_RP, nml_default=.true. )

  ! restore FVM-HEVE (the dynamics as set up in test_atmos_dyn_run)
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, DYN_TYPE )

  ! RK7s6o and RK11s8o short time integrators of FVM-HEVE (issue #3860)
  if ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) then
     ! no prescribed boundary: finite, bounded and cell-wise continuity only
     call check_hivi_bnd_rk( "HEVE periodic RK7s6o", "RK7s6o", stype="FVM-HEVE" )
     call check_hivi_bnd_rk( "HEVE periodic RK11s8o", "RK11s8o", stype="FVM-HEVE" )
  else
     call check_hivi_bnd_rk( "HEVE bnd RK7s6o", "RK7s6o", stype="FVM-HEVE" )
     call check_hivi_bnd_rk( "HEVE bnd RK11s8o", "RK11s8o", stype="FVM-HEVE" )
  end if

  call check_dyn_pc_count

end subroutine test_short_euler

subroutine check_short_euler( label )
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  use scale_prc_cartesC, only: &
     PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N
  use scale_const, only: &
     PI => CONST_PI, &
     UNDEF => CONST_UNDEF

  character(len=*), intent(in) :: label

  real(RP), parameter :: POTT = 300.0_RP
  real(RP), parameter :: dt   = 1.0_RP

  ! initial state
  real(RP) :: DENS_i(KA,IA,JA)
  real(RP) :: MOMZ_i(KA,IA,JA)
  real(RP) :: MOMX_i(KA,IA,JA)
  real(RP) :: MOMY_i(KA,IA,JA)
  real(RP) :: RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)

  ! reference: outputs
  real(RP) :: DENS_r(KA,IA,JA)
  real(RP) :: MOMZ_r(KA,IA,JA)
  real(RP) :: MOMX_r(KA,IA,JA)
  real(RP) :: MOMY_r(KA,IA,JA)
  real(RP) :: RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r  (KA,IA,JA,3)
  real(RP) :: tflx_r  (KA,IA,JA,3)
  real(RP) :: momflx_r(KA,IA,JA,3,3)

  ! Euler integrator
  real(RP) :: DENS_e(KA,IA,JA)
  real(RP) :: MOMZ_e(KA,IA,JA)
  real(RP) :: MOMX_e(KA,IA,JA)
  real(RP) :: MOMY_e(KA,IA,JA)
  real(RP) :: RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e  (KA,IA,JA,3)
  real(RP) :: tflx_e  (KA,IA,JA,3)
  real(RP) :: momflx_e(KA,IA,JA,3,3)

  real(RP) :: REF_dens_l(KA,IA,JA)
  real(RP) :: REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0  (KA,IA,JA)
  real(RP) :: RT2P    (KA,IA,JA)
  real(RP) :: DDIV    (KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3)
  real(RP) :: wdamp_coef(KA)

  real(RP) :: fx, fy, fz
  logical :: momentum
  integer  :: k, i, j

  momentum = flag_fct_momentum

  ! non-uniform state: the mass-flux divergence changes the density during the step,
  ! and the density differs from the reference density (buoyancy)
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(i,RP) / real(IA,RP) )
     fy = cos( 2.0_RP * PI * real(j,RP) / real(JA,RP) )
     fz = sin( PI * real(k,RP) / real(KA,RP) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * POTT
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * POTT * ( 1.0_RP + 0.001_RP * fy * fz )
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 2.0_RP + 1.0_RP * fx )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( -1.0_RP + 1.0_RP * fy )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * 0.1_RP * fx * fy
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP

  call COMM_vars8( DENS_i(:,:,:), 1 )
  call COMM_vars8( MOMZ_i(:,:,:), 2 )
  call COMM_vars8( MOMX_i(:,:,:), 3 )
  call COMM_vars8( MOMY_i(:,:,:), 4 )
  call COMM_vars8( RHOT_i(:,:,:), 5 )
  call COMM_wait ( DENS_i(:,:,:), 1 )
  call COMM_wait ( MOMZ_i(:,:,:), 2 )
  call COMM_wait ( MOMX_i(:,:,:), 3 )
  call COMM_wait ( MOMY_i(:,:,:), 4 )
  call COMM_wait ( RHOT_i(:,:,:), 5 )

  ! A prescribed physical boundary need not equal the nearest interior value.
  ! Use the same boundary density on all ranks so mixed MPI/physical corners
  ! remain consistent. In particular, the east/north averages read both layers.
  do j = 1, JA
  do i = 1, IA
     if ( ( .not. PRC_HAS_W .and. i < IS ) .or. ( .not. PRC_HAS_E .and. i > IE ) .or. &
          ( .not. PRC_HAS_S .and. j < JS ) .or. ( .not. PRC_HAS_N .and. j > JE ) ) then
        do k = 1, KA
           DENS_i(k,i,j) = 1.5_RP + 0.01_RP * real(k,RP)
           RHOT_i(k,i,j) = POTT * DENS_i(k,i,j)
        enddo
     endif
  enddo
  enddo

  DPRES0  (:,:,:)     = 0.0_RP
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP

  ! reference: one short step with inputs separate from the outputs
  ! (the initial state is both the value at the previous dynamical step and at the previous RK step)
  mflx_r(:,:,:,:) = 0.0_RP
  tflx_r(:,:,:,:) = 0.0_RP
  DENS_r(:,:,:) = UNDEF
  MOMZ_r(:,:,:) = UNDEF

  ! FVM-HIVI integrates the new variables: through the adapter
  call hivi_call( label, &
          DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
          PROG_r,                                            & ! (out)
          mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
          DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
          DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
          DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp,       & ! (in)
          PROG_i, PROG_i,                                    & ! (in)
          DPRES0, RT2P, CORIOLIS,                            & ! (in)
          num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
          momentum, flag_fct_t,                              & ! (in)
          flag_fct_along_stream,                             & ! (in)
          CDZ, FDZ, FDX, FDY,                                & ! (in)
          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
          PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
          REF_dens_l, REF_rhot_l,                            & ! (in)
          .not. PRC_HAS_W, .not. PRC_HAS_E, .not. PRC_HAS_S, .not. PRC_HAS_N, .false., & ! (in)
          dt, .true., .false.,                               & ! (in)
          dt_ = dt                                           ) ! (in) the short time step of the Euler integrator

  call AssertEqual(label//" finite density", .true., all(ieee_is_finite(DENS_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMZ", .true., all(ieee_is_finite(MOMZ_r(KS:KE-1,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMX", .true., all(ieee_is_finite(MOMX_r(KS:KE,IS:IEH,JS:JE))))
  call AssertEqual(label//" finite MOMY", .true., all(ieee_is_finite(MOMY_r(KS:KE,IS:IE,JS:JEH))))
  call AssertEqual(label//" finite RHOT", .true., all(ieee_is_finite(RHOT_r(KS:KE,IS:IE,JS:JE))))
  ! the vertical momentum at the bottom and top boundaries must be set (zero), as they are read in the next stage
  call AssertEqual(label//" MOMZ(KS-1)", ZERO(KS-1,IS:IE,JS:JE), MOMZ_r(KS-1,IS:IE,JS:JE))
  call AssertEqual(label//" MOMZ(KE)",   ZERO(KE  ,IS:IE,JS:JE), MOMZ_r(KE  ,IS:IE,JS:JE))

  ! Euler integrator: the prognostic variables are both its input and output
  DENS_e(:,:,:) = DENS_i(:,:,:)
  MOMZ_e(:,:,:) = MOMZ_i(:,:,:)
  MOMX_e(:,:,:) = MOMX_i(:,:,:)
  MOMY_e(:,:,:) = MOMY_i(:,:,:)
  RHOT_e(:,:,:) = RHOT_i(:,:,:)
  PROG_e(:,:,:,:) = PROG_i(:,:,:,:)
  mflx_e(:,:,:,:) = 0.0_RP
  tflx_e(:,:,:,:) = 0.0_RP

  ! FVM-HIVI integrates the new variables: through the adapter
  call hivi_tinteg_call( label, &
          DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
          mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
          DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp,       & ! (in)
          DPRES0, RT2P, CORIOLIS,                            & ! (in)
          num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
          momentum, flag_fct_t,                              & ! (in)
          flag_fct_along_stream,                             & ! (in)
          CDZ, FDZ, FDX, FDY,                                & ! (in)
          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
          PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
          REF_dens_l, REF_rhot_l,                            & ! (in)
          .not. PRC_HAS_W, .not. PRC_HAS_E, .not. PRC_HAS_S, .not. PRC_HAS_N, .false., & ! (in)
          dt, .false., euler=.true.                          ) ! (in)

  call AssertEqual(label//" DENS", DENS_r(KS:KE  ,IS:IE,JS:JE), DENS_e(KS:KE  ,IS:IE,JS:JE))
  call AssertEqual(label//" MOMZ", MOMZ_r(KS:KE-1,IS:IE,JS:JE), MOMZ_e(KS:KE-1,IS:IE,JS:JE))
  ! The short step does not update the prescribed east/north momentum faces.
  call AssertEqual(label//" MOMX", MOMX_r(KS:KE  ,IS:IEH,JS:JE), MOMX_e(KS:KE  ,IS:IEH,JS:JE))
  call AssertEqual(label//" MOMY", MOMY_r(KS:KE  ,IS:IE,JS:JEH), MOMY_e(KS:KE  ,IS:IE,JS:JEH))
  call AssertEqual(label//" RHOT", RHOT_r(KS:KE  ,IS:IE,JS:JE), RHOT_e(KS:KE  ,IS:IE,JS:JE))
  call AssertEqual(label//" MFLX_Z", mflx_r(KS:KE,IS:IE,JS:JE,ZDIR), mflx_e(KS:KE,IS:IE,JS:JE,ZDIR))
  call AssertEqual(label//" MFLX_X", mflx_r(KS:KE,IS:IE,JS:JE,XDIR), mflx_e(KS:KE,IS:IE,JS:JE,XDIR))
  call AssertEqual(label//" MFLX_Y", mflx_r(KS:KE,IS:IE,JS:JE,YDIR), mflx_e(KS:KE,IS:IE,JS:JE,YDIR))
  ! the rho*theta flux is set for KS:KE (and KS-1 for z) at the inner faces by the flux schemes in both steps
  call AssertEqual(label//" TFLX_Z", tflx_r(KS:KE,IS:IE,JS:JE,ZDIR), tflx_e(KS:KE,IS:IE,JS:JE,ZDIR))
  call AssertEqual(label//" TFLX_X", tflx_r(KS:KE,IS:IE,JS:JE,XDIR), tflx_e(KS:KE,IS:IE,JS:JE,XDIR))
  call AssertEqual(label//" TFLX_Y", tflx_r(KS:KE,IS:IE,JS:JE,YDIR), tflx_e(KS:KE,IS:IE,JS:JE,YDIR))

end subroutine check_short_euler


!> The Euler tracer time integrator must give the same result as a single tracer step
!> with an input array separate from its output (issue #3382).
!> The FVM-HEVE tracer step reads its input only before it writes the output, so the
!> comparison with it cannot detect an output passed also as the input;
!> mock_tstep_tracer, which writes the output first, does.
subroutine test_tracer_euler
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_tinteg_tracer_euler, only: &
     ATMOS_DYN_Tinteg_tracer_euler_setup,    &
     ATMOS_DYN_Tinteg_tracer_euler_finalize, &
     ATMOS_DYN_tinteg_tracer_euler
  use scale_atmos_dyn_tstep_tracer, only: &
     ATMOS_DYN_tstep_tracer
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     VOL_XYZ

  real(RP), parameter :: dtl = 1.0_RP

  procedure(mock_tstep_tracer), pointer :: tstep_tracer_saved => NULL()
  real(RP) :: answer(KA,IA,JA)

  real(RP) :: QTRC_i (KA,IA,JA) ! initial tracer
  real(RP) :: QTRC0_i(KA,IA,JA) ! tracer at the beginning of the large step
  real(RP) :: QTRC_r (KA,IA,JA)
  real(RP) :: QTRC_e (KA,IA,JA)
  real(RP) :: qflx_r (KA,IA,JA,3)
  real(RP) :: qflx_e (KA,IA,JA,3)
  real(RP) :: DENS0_t(KA,IA,JA)
  real(RP) :: DENS_t (KA,IA,JA)
  real(RP) :: D0_t   (KA,IA,JA) ! the masses of the cells [kg]
  real(RP) :: D_t    (KA,IA,JA)
  real(RP) :: mflx   (KA,IA,JA,3) ! [kg/s] (the values are free)
  real(RP) :: num_diff_q(KA,IA,JA,3)

  real(RP) :: fx, fy, fz
  integer  :: k, i, j

  write(*,*) "Test tracer Euler"

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(i,RP) / real(IA,RP) )
     fy = cos( 2.0_RP * PI * real(j,RP) / real(JA,RP) )
     fz = sin( PI * real(k,RP) / real(KA,RP) )
     DENS0_t(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP) + 0.01_RP * fx * fz
     DENS_t (k,i,j) = DENS0_t(k,i,j) * ( 1.0_RP + 0.001_RP * fy )
     D0_t   (k,i,j) = VOL_XYZ(k,i,j) * DENS0_t(k,i,j)
     D_t    (k,i,j) = VOL_XYZ(k,i,j) * DENS_t (k,i,j)
     QTRC_i (k,i,j) = 0.01_RP * ( 1.0_RP + 0.5_RP * fx * fy + 0.2_RP * fz )
     QTRC0_i(k,i,j) = QTRC_i(k,i,j) * ( 1.0_RP - 0.1_RP * fx )
     mflx(k,i,j,ZDIR) = 0.1_RP * fx * fy
     mflx(k,i,j,XDIR) = 2.0_RP + 1.0_RP * fx
     mflx(k,i,j,YDIR) = -1.0_RP + 1.0_RP * fy
  end do
  end do
  end do
  mflx(   1:KS-1,:,:,ZDIR) = 0.0_RP
  mflx(KE  :KA  ,:,:,ZDIR) = 0.0_RP

  call COMM_vars8( QTRC_i (:,:,:), 1 )
  call COMM_vars8( QTRC0_i(:,:,:), 2 )
  call COMM_wait ( QTRC_i (:,:,:), 1 )
  call COMM_wait ( QTRC0_i(:,:,:), 2 )

  num_diff_q(:,:,:,:) = 0.0_RP

  ! reference: the input array is separate from the output
  QTRC_r(:,:,:) = QTRC_i(:,:,:)
  call ATMOS_DYN_tstep_tracer( &
       QTRC_r,                         & ! (inout)
       qflx_r,                         & ! (out)
       QTRC_i, QTRC0_i, ZERO,         & ! (in)
       D0_t, D_t,                      & ! (in)
       DENS0_t, DENS_t,                & ! (in)
       mflx, num_diff_q,               & ! (in)
       CDZ,                            & ! (in)
       .false.,                        & ! (in)
       dtl,                            & ! (in)
       flag_fct_tracer, flag_fct_along_stream, & ! (in)
       .true.                          ) ! (in)

  ! Euler integrator: the tracer is both its input and output
  call ATMOS_DYN_Tinteg_tracer_euler_setup( 'EULER' )
  QTRC_e(:,:,:) = QTRC_i(:,:,:)
  call ATMOS_DYN_tinteg_tracer_euler( &
       QTRC_e,                         & ! (inout)
       qflx_e,                         & ! (out)
       QTRC0_i, ZERO,                 & ! (in)
       D0_t, D_t,                      & ! (in)
       DENS0_t, DENS_t,                & ! (in)
       mflx, num_diff_q,               & ! (in)
       CDZ,                            & ! (in)
       .false., .false., .false., .false., & ! (in)
       .false.,                        & ! (in)
       dtl,                            & ! (in)
       flag_fct_tracer, flag_fct_along_stream, & ! (in)
       .true.                          ) ! (in)

  call AssertEqual("QTRC", QTRC_r(KS:KE,IS:IE,JS:JE), QTRC_e(KS:KE,IS:IE,JS:JE))

  ! mock tracer step that writes the output before it reads the input
  tstep_tracer_saved => ATMOS_DYN_tstep_tracer
  ATMOS_DYN_tstep_tracer => mock_tstep_tracer

  QTRC_e(:,:,:) = QTRC_i(:,:,:)
  call ATMOS_DYN_tinteg_tracer_euler( &
       QTRC_e,                         & ! (inout)
       qflx_e,                         & ! (out)
       QTRC0_i, ZERO,                  & ! (in)
       D0_t, D_t,                      & ! (in)
       DENS0_t, DENS_t,                & ! (in)
       mflx, num_diff_q,               & ! (in)
       CDZ,                            & ! (in)
       .false., .false., .false., .false., & ! (in)
       .false.,                        & ! (in)
       dtl,                            & ! (in)
       flag_fct_tracer, flag_fct_along_stream, & ! (in)
       .true.                          ) ! (in)

  ATMOS_DYN_tstep_tracer => tstep_tracer_saved
  call ATMOS_DYN_Tinteg_tracer_euler_finalize

  answer(:,:,:) = QTRC_i(:,:,:) + QTRC0_i(:,:,:)
  call AssertEqual("QTRC mock", answer(KS:KE,IS:IE,JS:JE), QTRC_e(KS:KE,IS:IE,JS:JE))

end subroutine test_tracer_euler

!> mock of the tracer step for test_tracer_euler:
!> writes the output before it reads the input (QTRCo = QTRC + QTRC0)
subroutine mock_tstep_tracer( &
     QTRCo, qflx,                &
     QTRC, QTRC0, RHOQ_t,        &
     D0, D,                      &
     DENS0, DENS,                &
     mflx_hi, num_diff,          &
     CDZ,                        &
     TwoD, dtl,                  &
     FLAG_FCT_TRACER, FLAG_FCT_ALONG_STREAM, &
     FLAG_NUM_DIFF )
  real(RP), intent(inout) :: QTRCo   (KA,IA,JA)
  real(RP), intent(out)   :: qflx    (KA,IA,JA,3)
  real(RP), intent(in)    :: QTRC    (KA,IA,JA)
  real(RP), intent(in)    :: QTRC0   (KA,IA,JA)
  real(RP), intent(in)    :: RHOQ_t  (KA,IA,JA)
  real(RP), intent(in)    :: D0      (KA,IA,JA)
  real(RP), intent(in)    :: D       (KA,IA,JA)
  real(RP), intent(in)    :: DENS0   (KA,IA,JA)
  real(RP), intent(in)    :: DENS    (KA,IA,JA)
  real(RP), intent(in)    :: mflx_hi (KA,IA,JA,3)
  real(RP), intent(in)    :: num_diff(KA,IA,JA,3)
  real(RP), intent(in)    :: CDZ(KA)
  logical,  intent(in)    :: TwoD
  real(RP), intent(in)    :: dtl
  logical,  intent(in)    :: FLAG_FCT_TRACER
  logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
  logical,  intent(in)    :: FLAG_NUM_DIFF

  integer :: k, i, j

  ! on the device in OpenACC builds, where the integrator keeps the arrays
  !$acc kernels
  QTRCo(:,:,:) = 0.0_RP
  qflx(:,:,:,:) = 0.0_RP
  !$acc end kernels

  !$acc kernels
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     QTRCo(k,i,j) = QTRC(k,i,j) + QTRC0(k,i,j)
  end do
  end do
  end do
  !$acc end kernels

  return
end subroutine mock_tstep_tracer


!> FVM-HEVE in the new variables without the FCT of the momenta (issue #3869): the generic tests of ATMOS_DYN
!> (uniform metric and map factors; the full metric is in the tests of test_atmos_dyn_hevi_massflux); the tests before
!> run them with the FCT of the momenta
subroutine test_heve_newvars
  logical :: fct_save, fct_t_save
  integer :: nviol

  write(*,*) "Test FVM-HEVE in the new variables without the FCT of the momenta"

  fct_save = flag_fct_momentum
  flag_fct_momentum  = .false.

  call test_undef

  call test_const

  call test_conserve

  call test_cwc

  call test_fctminmax

  ! the control of test_fctminmax: without the FCT of RHOT (flag_fct_t), the potential temperature leaves its
  ! range with most of the same inputs (with all 20 in double and in single precision), so that the bounds kept
  ! above are those of the FCT of FVM-HEVE in the new variables
  fct_t_save = flag_fct_t
  flag_fct_t = .false.
  call test_fctminmax( nviol )
  flag_fct_t = fct_t_save
  write(*,*) "FVM-HEVE without the FCT of RHOT: inputs with the potential temperature out of its range: ", nviol
  call AssertEqual("FVM-HEVE without the FCT of RHOT leaves the range (control)", .true., nviol >= 10)

  flag_fct_momentum  = fct_save

  return
end subroutine test_heve_newvars

!> ATMOS_DYN_setup with the settings of test_atmos_dyn_run and the short time integrator and short step given.
!> tstep_short_type selects the short step that the short time integrator accepts; the short step itself is the one
!> registered by ATMOS_DYN_Tstep_short_regist. To return to the settings of test_atmos_dyn_run, pass DYN_TYPE
!> (FVM-HEVE)
subroutine dyn_setup( tinteg_short_type, tstep_short_type )
  use scale_atmos_dyn, only: &
     ATMOS_DYN_setup
  use scale_atmos_dyn_tstep_short_fvm_hevi, only: &
     HEVI_CENTERED => ATMOS_DYN_Tstep_short_fvm_hevi_centered
  character(len=*), intent(in) :: tinteg_short_type
  character(len=*), intent(in) :: tstep_short_type
  integer :: fid, saved
  logical :: conf

  ! FVM-HIVI: the time level of its implicit terms (hivi_mode_set); FVM-HEVI: that of its vertically implicit terms
  ! (hevi_scheme)
  conf = ( tstep_short_type == "FVM-HIVI" .and. &
           ( hivi_eps > 0.0_RP .or. .not. hivi_nml_default ) ) &
    .or. ( tstep_short_type == "FVM-HEVI" .and. hevi_scheme /= "" )
  if ( conf ) call hivi_conf_open( fid, saved, tstep_short_type )

  call ATMOS_DYN_setup( &
       tinteg_short_type,                  & ! (in)
       DYN_Tinteg_Tracer_TYPE,             & ! (in)
       DYN_Tinteg_Large_TYPE,              & ! (in)
       DYN_Tstep_Tracer_TYPE,              & ! (in)
       DYN_Tstep_Large_TYPE,               & ! (in)
       tstep_short_type,                   & ! (in)
       DYN_FVM_FLUX_TYPE,                  & ! (in)
       DYN_FVM_FLUX_TYPE_TRACER,           & ! (in)
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, & ! (in)
       PROG,                               & ! (in)
       CDZ, CDX, CDY, FDZ, FDX, FDY,       & ! (in)
       RCDX, RCDY, RFDX, RFDY,             & ! (in)
       CORIOLIS, MAPF, GSQRT,              & ! (in)
       wdamp_tau, wdamp_height, CZ, FZ,    & ! (in)
       DTSEC, DTSEC_DYN,                   & ! (in)
       J33G = J33G, J13G = J13G, J23G = J23G  ) ! (in)

  if ( conf ) call hivi_conf_close( fid, saved )

  if ( tstep_short_type == "FVM-HEVI" ) then
     call AssertEqual( "IMPLICIT_SCHEME of FVM-HEVI is CENTERED", hevi_scheme == "CENTERED", HEVI_CENTERED )
  end if

  pc_nreg = dyn_pc_count()

  return
end subroutine dyn_setup

!> Open a copy of the configuration file with the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HIVI of the time level of the
!> implicit terms (hivi_beta, unless hivi_nml_default) and the solver tolerance (hivi_eps, if positive) written before
!> the configuration file, so that it takes the place of a group of that name in the configuration file (the setup
!> reads the first group of a name), and read it in place of the configuration file (one copy per process, removed by
!> hivi_conf_close); for stype FVM-HEVI the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI of hevi_scheme, hevi_theta and
!> hevi_beta instead (without items with hevi_nml_default)
subroutine hivi_conf_open( fid, saved, stype )
  use scale_io, only: &
     IO_FID_CONF, &
     H_LONG
  use scale_prc, only: &
     PRC_myrank
  integer, intent(out) :: fid, saved
  character(len=*), intent(in) :: stype
  character(len=H_LONG) :: line, fname
  integer :: ios

  write(fname,'(A,I0,A)') 'test_hivi_implicit_', PRC_myrank, '.conf'
  open( newunit=fid, file=trim(fname), status='replace', form='formatted', action='readwrite' )
  ! the group of the test first: the setup reads the first group of the name
  if ( stype == "FVM-HEVI" ) then
     write(fid,'(A)') '&PARAM_ATMOS_DYN_TSTEP_FVM_HEVI'
     if ( .not. hevi_nml_default ) then
        write(fid,'(A,A,A)') ' IMPLICIT_SCHEME = "', trim(hevi_scheme), '",'
        write(fid,'(A,ES24.16,A)') ' IMPLICIT_STAGE_WEIGHT = ', hevi_theta, ','
        write(fid,'(A,ES24.16,A)') ' IMPLICIT_OFFCENTER = ', hevi_beta, ','
     end if
     write(fid,'(A)') '/'
  else
     write(fid,'(A)') '&PARAM_ATMOS_DYN_TSTEP_FVM_HIVI'
     if ( .not. hivi_nml_default ) write(fid,'(A,ES24.16,A)') ' IMPLICIT_OFFCENTER = ', hivi_beta, ','
     if ( hivi_eps > 0.0_RP ) write(fid,'(A,ES24.16E3,A)') ' EPSILON = ', hivi_eps, ','
     write(fid,'(A)') '/'
  end if
  rewind( IO_FID_CONF )
  do
     read(IO_FID_CONF,'(A)',iostat=ios) line
     if ( ios /= 0 ) exit
     write(fid,'(A)') trim(line)
  end do
  rewind( IO_FID_CONF )
  saved = IO_FID_CONF
  IO_FID_CONF = fid

  return
end subroutine hivi_conf_open

!> Return to the configuration file (hivi_conf_open)
subroutine hivi_conf_close( fid, saved )
  use scale_io, only: &
     IO_FID_CONF
  integer, intent(in) :: fid, saved

  IO_FID_CONF = saved
  close( fid, status='delete' )

  return
end subroutine hivi_conf_close

!> Select the time level of the implicit terms of FVM-HIVI for the following checks and set FVM-HIVI up again with
!> it (with the default grid): IMPLICIT_OFFCENTER = beta, and the steps of hivi_call with dti / dtrk = ratio;
!> nml_default: no namelist group, so that the defaults of the scheme are used (beta must be the default then)
subroutine hivi_mode_set( beta, ratio, nml_default )
  real(RP), intent(in) :: beta, ratio
  logical,  intent(in), optional :: nml_default

  hivi_beta     = beta
  hivi_ratio    = ratio
  hivi_nml_default = .false.
  if ( present(nml_default) ) hivi_nml_default = nml_default
  write(*,*) "FVM-HIVI implicit time level: ", trim(hivi_mode_tag())
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call hivi_grid_apply_default( "HIVI default grid "//trim(hivi_mode_tag()) )

  return
end subroutine hivi_mode_set

!> The time level of the implicit terms of FVM-HIVI (hivi_mode_set), for the labels
function hivi_mode_tag() result(tag)
  character(len=64) :: tag

  write(tag,'(A,F4.2,A,F4.2,A)') "[beta=", hivi_beta, " dti/dtrk=", hivi_ratio, "]"
  if ( hivi_nml_default ) tag = trim(tag)//"[default]"

end function hivi_mode_tag

!> The short time step given by hivi_call to the short step of the RK stage of time step dtrk: the one with
!> gamma dt = hivi_ratio * dtrk (hivi_mode_set)
real(RP) function hivi_dt( dtrk )
  real(RP), intent(in) :: dtrk

  hivi_dt = hivi_ratio * dtrk / hivi_gamma()

end function hivi_dt

!> gamma = ( 1 + IMPLICIT_OFFCENTER ) / 2
real(RP) function hivi_gamma()

  hivi_gamma = 0.5_RP * ( 1.0_RP + hivi_beta )

end function hivi_gamma

!> The increment of the implicit time level dti of a step of hivi_call of the RK stage of time step dtrk, as the
!> scheme computes it: gamma * dt
real(RP) function hivi_dti( dtrk )
  real(RP), intent(in) :: dtrk

  hivi_dti = hivi_gamma() * hivi_dt( dtrk )

end function hivi_dti

!> The base state of the implicit terms of FVM-HIVI: the time n (y0); ys, the stage, is not used
subroutine hivi_base( b, y0, ys )
  real(RP), intent(out) :: b(KA,IA,JA)
  real(RP), intent(in)  :: y0(KA,IA,JA), ys(KA,IA,JA)

  b(:,:,:) = y0(:,:,:)

end subroutine hivi_base

!> Set the dynamics up again; the RK stage arrays of the short time integrator are reset to UNDEF.
!> ATMOS_DYN_finalize releases the persistent exchanges of grid 1 (COMM_vars_finalize), those of the short time
!> integrator included, before their arrays are freed; COMM has no release of single variables, and setting up
!> the short time integrator alone would leave its persistent exchanges bound to freed arrays (issue #3863)
subroutine dyn_setup_again( tinteg_short_type, tstep_short_type )
  use scale_atmos_dyn, only: &
     ATMOS_DYN_finalize
  character(len=*), intent(in) :: tinteg_short_type
  character(len=*), intent(in) :: tstep_short_type

  call check_dyn_pc_count
  call ATMOS_DYN_finalize
  call dyn_setup( tinteg_short_type, tstep_short_type )

  return
end subroutine dyn_setup_again

!> Number of the persistent variables registered on grid 1, the probe registered here included,
!> from the ID of the probe (-1 without persistent communication)
integer function dyn_pc_count()
  use scale_comm_cartesC, only: &
     COMM_vars8_init,    &
     COMM_get_vsize_max, &
     COMM_get_pc_capacity
  integer :: vid

  if ( .not. allocated(pc_probe) ) then
     allocate( pc_probe(KA,IA,JA) )
     pc_probe(:,:,:) = 0.0_RP
     !$acc enter data copyin(pc_probe)
  end if
  vid = 1
  call COMM_vars8_init( 'probe', pc_probe, vid )

  ! with persistent communication (the grid has persistent variables), the probe must be one of them
  if ( COMM_get_pc_capacity(1) > 0 ) then
     call AssertGreaterThan("probe registered as a persistent variable", COMM_get_vsize_max(), vid)
  end if

  dyn_pc_count = -1
  if ( vid > COMM_get_vsize_max() ) dyn_pc_count = vid - COMM_get_vsize_max()

end function dyn_pc_count

!> No persistent variable must have been registered since the last setup of the dynamics (or the last check),
!> except the probe of this check (issue #3863)
subroutine check_dyn_pc_count
  integer :: n

  n = dyn_pc_count()
  write(*,*) "persistent variables of grid 1 (at the setup of the dynamics, now): ", pc_nreg, n
  if ( pc_nreg >= 0 ) then
     call AssertEqual("no persistent variable registered since the setup of the dynamics", pc_nreg + 1, n)
  else
     write(*,*) "persistent variables of grid 1: not checked (no persistent communication)"
  end if
  pc_nreg = n

  return
end subroutine check_dyn_pc_count

!> Global index of the local x index i, wrapped into 1..IMAXG in a domain periodic in x,
!> so that the halo across the periodic boundary equals the interior of the neighbour
integer function hivi_igw( i )
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X
  integer, intent(in) :: i

  hivi_igw = hivi_ig( i )
  if ( PRC_PERIODIC_X ) hivi_igw = modulo( hivi_igw - 1, IMAXG ) + 1

end function hivi_igw

!> Global index of the local y index j, wrapped into 1..JMAXG in a domain periodic in y,
!> so that the halo across the periodic boundary equals the interior of the neighbour
integer function hivi_jgw( j )
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_Y
  integer, intent(in) :: j

  hivi_jgw = hivi_jg( j )
  if ( PRC_PERIODIC_Y ) hivi_jgw = modulo( hivi_jgw - 1, JMAXG ) + 1

end function hivi_jgw

!> Exchange the halo of the input of the checks with prescribed boundaries in a domain periodic in x or y.
!> The input is a function of the global indices, which do not wrap: without the exchange, the halo across
!> the periodic boundary differs from the interior of the neighbour, and the two processes compute different
!> fluxes at the shared face. The halo outside a prescribed boundary is not filled (COMM_wait without FILL_BND)
subroutine hivi_bnd_exchange_input( DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, REF_dens_l, RHOT_t, num_diff )
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, &
     PRC_PERIODIC_Y
  real(RP), intent(inout) :: DENS_i    (KA,IA,JA)
  real(RP), intent(inout) :: MOMZ_i    (KA,IA,JA)
  real(RP), intent(inout) :: MOMX_i    (KA,IA,JA)
  real(RP), intent(inout) :: MOMY_i    (KA,IA,JA)
  real(RP), intent(inout) :: RHOT_i    (KA,IA,JA)
  real(RP), intent(inout) :: REF_dens_l(KA,IA,JA)
  real(RP), intent(inout) :: RHOT_t    (KA,IA,JA)
  real(RP), intent(inout) :: num_diff  (KA,IA,JA,5,3)
  integer :: n, d

  if ( .not. ( PRC_PERIODIC_X .or. PRC_PERIODIC_Y ) ) return

  call exchange( DENS_i )
  call exchange( MOMZ_i )
  call exchange( MOMX_i )
  call exchange( MOMY_i )
  call exchange( RHOT_i )
  call exchange( REF_dens_l )
  call exchange( RHOT_t )
  do d = 1, 3
  do n = 1, 5
     call exchange( num_diff(:,:,:,n,d) )
  end do
  end do

  return
contains

  subroutine exchange( var )
    real(RP), intent(inout) :: var(KA,IA,JA)
    call COMM_vars8( var(:,:,:), 1 )
    call COMM_wait ( var(:,:,:), 1, .false. )
  end subroutine exchange

end subroutine hivi_bnd_exchange_input

!> global (periodic) index of the local x index i
integer function hivi_ig( i )
  use scale_prc, only: &
     PRC_myrank
  use scale_prc_cartesC, only: &
     PRC_2Drank
  integer, intent(in) :: i
  hivi_ig = PRC_2Drank(PRC_myrank,1) * IMAX + i - IS + 1
end function hivi_ig

!> global (periodic) index of the local y index j
integer function hivi_jg( j )
  use scale_prc, only: &
     PRC_myrank
  use scale_prc_cartesC, only: &
     PRC_2Drank
  integer, intent(in) :: j
  hivi_jg = PRC_2Drank(PRC_myrank,2) * JMAX + j - JS + 1
end function hivi_jg

!> global maximum
real(RP) function hivi_gmax( val )
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD
  real(RP), intent(in) :: val
  real(DP) :: lv, gv
  integer :: ierr
  lv = real(val,DP)
  call MPI_Allreduce( lv, gv, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )
  hivi_gmax = real(gv,RP)
end function hivi_gmax

!> Phase in z of the vertical structure of the inputs of the tests of FVM-HIVI at the full level k: PI times the
!> height of the cell centre in units of the column, PI * ( k - KS + 1/2 ) / KMAX. With KMAX = 2 the sine of it is
!> equal at both levels, so that the inputs would have no vertical structure; there it is shifted by + PI / 8
!> (issue #3972). The same for KMAX >= 3
real(RP) function hivi_zphase( k )
  use scale_const, only: &
     PI => CONST_PI
  integer, intent(in) :: k
  if ( KMAX == 2 ) then
     hivi_zphase = PI * ( real(k-KS,RP) + 0.75_RP ) / real(KMAX,RP)
  else
     hivi_zphase = PI * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP)
  end if
end function hivi_zphase

!> Metric of the tests of FVM-HIVI: J13G and J23G varying in k, i and j and different at each staggered position
!> (zero at the top face with topzero), and F2H_UYZ, F2H_XVZ of scale_atmos_dyn_fvm_metric set to values other
!> than 0.5 varying in k, i and j (restored by hivi_metric_restore). They are functions of the global indices
!> wrapped in a periodic direction (hivi_igw, hivi_jgw), so that the halo across the periodic boundary equals
!> the interior of the neighbour
subroutine hivi_metric_set( J13G_l, J23G_l, topzero )
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ, &
     F2H_XVZ
  real(RP), intent(out) :: J13G_l(KA,IA,JA,7)
  real(RP), intent(out) :: J23G_l(KA,IA,JA,7)
  logical,  intent(in)  :: topzero

  real(RP) :: ax, ay
  integer  :: k, i, j, n

  do n = 1, 7
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     J13G_l(k,i,j,n) =  0.15_RP * ( 1.0_RP + 0.4_RP * sin( 0.7_RP * real(k,RP) + ax + 0.5_RP * real(n,RP) ) )
     J23G_l(k,i,j,n) = -0.08_RP * ( 1.0_RP + 0.4_RP * cos( 0.5_RP * real(k,RP) + ay + 0.3_RP * real(n,RP) ) )
  end do
  end do
  end do
  end do
  if ( topzero ) then
     J13G_l(KE,:,:,:) = 0.0_RP
     J23G_l(KE,:,:,:) = 0.0_RP
  end if

  if ( .not. allocated(F2H_UYZ_save) ) then
     allocate( F2H_UYZ_save(KA,IA,JA) )
     allocate( F2H_XVZ_save(KA,IA,JA) )
  end if
  F2H_UYZ_save(:,:,:) = F2H_UYZ(:,:,:)
  F2H_XVZ_save(:,:,:) = F2H_XVZ(:,:,:)
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA-1
     F2H_UYZ(k,i,j) = 0.5_RP + 0.2_RP * sin( 0.9_RP * real(k,RP) + 0.6_RP * real(hivi_igw(i),RP) + 0.4_RP * real(hivi_jgw(j),RP) )
     F2H_XVZ(k,i,j) = 0.5_RP + 0.2_RP * cos( 0.8_RP * real(k,RP) + 0.3_RP * real(hivi_igw(i),RP) + 0.7_RP * real(hivi_jgw(j),RP) )
  end do
  end do
  end do
  ! the arrays are on the device in OpenACC builds
  !$acc update device(F2H_UYZ,F2H_XVZ)

end subroutine hivi_metric_set

!> restore F2H_UYZ and F2H_XVZ changed by hivi_metric_set
subroutine hivi_metric_restore
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ, &
     F2H_XVZ
  F2H_UYZ(:,:,:) = F2H_UYZ_save(:,:,:)
  F2H_XVZ(:,:,:) = F2H_XVZ_save(:,:,:)
  ! the arrays are on the device in OpenACC builds
  !$acc update device(F2H_UYZ,F2H_XVZ)
end subroutine hivi_metric_restore

!> Map factors of the tests of FVM-HIVI, with which scale_atmos_dyn_fvm_metric is set up again
!> (restored by hivi_mapf_restore): smooth, periodic in the global indices (the same values in the halo as in the
!> neighbouring process) and different at each staggered position and in each direction, between 0.7 and 1.8;
!> or uniform, m1u (x) and m2u (y). Call before hivi_metric_set, which overrides F2H_UYZ and F2H_XVZ.
!> CORIOLI_l: Coriolis parameter of the metric coefficients (CORIOLIS if not present).
subroutine hivi_mapf_set( MAPF_l, m1u, m2u, CORIOLI_l )
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_fvm_metric, only: &
     ATMOS_DYN_FVM_metric_setup, &
     ATMOS_DYN_FVM_metric_finalize
  real(RP), intent(out) :: MAPF_l(IA,JA,2,4)
  real(RP), intent(in), optional :: m1u, m2u
  real(RP), intent(in), optional :: CORIOLI_l(IA,JA)

  ! offsets of the staggered positions I_XY, I_UY, I_XV, I_UV
  real(RP), parameter :: OX(4) = (/ 0.0_RP, 0.5_RP, 0.0_RP, 0.5_RP /)
  real(RP), parameter :: OY(4) = (/ 0.0_RP, 0.0_RP, 0.5_RP, 0.5_RP /)
  real(RP) :: ax, ay
  integer  :: i, j, n

  if ( present(m1u) ) then
     MAPF_l(:,:,1,:) = m1u
     MAPF_l(:,:,2,:) = m2u
  else
     do n = 1, 4
     do j = 1, JA
     do i = 1, IA
        ax = 2.0_RP * PI * ( real(modulo(hivi_ig(i)-1,IMAXG),RP) + OX(n) ) / real(IMAXG,RP)
        ay = 2.0_RP * PI * ( real(modulo(hivi_jg(j)-1,JMAXG),RP) + OY(n) ) / real(JMAXG,RP)
        MAPF_l(i,j,1,n) = 1.3_RP + 0.35_RP * sin( ax + 0.3_RP ) + 0.15_RP * cos( ay + 0.2_RP * real(n,RP) )
        MAPF_l(i,j,2,n) = 1.2_RP + 0.30_RP * cos( ay - 0.4_RP ) + 0.20_RP * sin( ax + 0.1_RP * real(n,RP) )
     end do
     end do
     end do
  end if

  call ATMOS_DYN_FVM_metric_finalize
  if ( present(CORIOLI_l) ) then
     call ATMOS_DYN_FVM_metric_setup( CORIOLI_l, MAPF_l, GSQRT, CDZ, RCDX, RCDY, RFDX, RFDY )
  else
     call ATMOS_DYN_FVM_metric_setup( CORIOLIS, MAPF_l, GSQRT, CDZ, RCDX, RCDY, RFDX, RFDY )
  end if

end subroutine hivi_mapf_set

!> restore scale_atmos_dyn_fvm_metric changed by hivi_mapf_set (as set up in test_atmos_dyn_run)
subroutine hivi_mapf_restore
  use scale_atmos_dyn_fvm_metric, only: &
     ATMOS_DYN_FVM_metric_setup, &
     ATMOS_DYN_FVM_metric_finalize
  call ATMOS_DYN_FVM_metric_finalize
  call ATMOS_DYN_FVM_metric_setup( CORIOLIS, MAPF, GSQRT, CDZ, RCDX, RCDY, RFDX, RFDY )
end subroutine hivi_mapf_restore

!-------------------------------------------------------------------------------
! Adapters of the checks of FVM-HIVI (issue #3869): the checks call the short step through hivi_call and the short
! time integrator through hivi_tinteg_call, and set the grid that they pass to the scheme up with hivi_grid_apply
! (hivi_grid_apply_default for the grid of the module, after the grid of a check is restored). FVM-HIVI integrates the
! new variables of the large step: the adapters convert the inputs of the checks in the
! present form with the coefficients of scale_atmos_dyn_fvm_metric_massflux set up for that grid, and the outputs back.
!-------------------------------------------------------------------------------

!> Checksum of a grid of the checks of FVM-HIVI: the bits of the metric, the map factors, the widths of the cells and
!> their reciprocals as passed to the short step, and F2H_UYZ, F2H_XVZ of scale_atmos_dyn_fvm_metric, mixed into
!> 62 bits returned as two non-negative integers (dc_test has no 64-bit integers)
function hivi_grid_hash( GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                         RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l ) result( hs )
  use, intrinsic :: iso_fortran_env, only: &
     int32, &
     int64
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ, &
     F2H_XVZ
  real(RP), intent(in) :: GSQRT_l(KA,IA,JA,7)
  real(RP), intent(in) :: MAPF_l (IA,JA,2,4)
  real(RP), intent(in) :: J13G_l (KA,IA,JA,7)
  real(RP), intent(in) :: J23G_l (KA,IA,JA,7)
  real(RP), intent(in) :: J33G_l
  real(RP), intent(in) :: CDZ_l(KA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(in) :: RCDZ_l(KA), RCDX_l(IA), RCDY_l(JA), RFDZ_l(KA-1), RFDX_l(IA-1), RFDY_l(JA-1)
  integer :: hs(2)

  integer(int64) :: h

  h = 88172645463325252_int64
  call mix( size(GSQRT_l), GSQRT_l )
  call mix( size(MAPF_l),  MAPF_l  )
  call mix( size(J13G_l),  J13G_l  )
  call mix( size(J23G_l),  J23G_l  )
  call mix( 1, (/ J33G_l /) )
  call mix( size(CDZ_l),  CDZ_l  )
  call mix( size(FDZ_l),  FDZ_l  )
  call mix( size(FDX_l),  FDX_l  )
  call mix( size(FDY_l),  FDY_l  )
  call mix( size(RCDZ_l), RCDZ_l )
  call mix( size(RCDX_l), RCDX_l )
  call mix( size(RCDY_l), RCDY_l )
  call mix( size(RFDZ_l), RFDZ_l )
  call mix( size(RFDX_l), RFDX_l )
  call mix( size(RFDY_l), RFDY_l )
  call mix( size(F2H_UYZ), F2H_UYZ )
  call mix( size(F2H_XVZ), F2H_XVZ )
  hs(1) = int( iand( ishft( h, -31 ), 2147483647_int64 ) )
  hs(2) = int( iand( h, 2147483647_int64 ) )

contains

  !> mix the bits of a(1:n) into h (xorshift; bit operations only, no integer overflow)
  subroutine mix( n, a )
    integer,  intent(in) :: n
    real(RP), intent(in) :: a(n)
    integer, parameter :: NW = storage_size(1.0_RP) / 32
    integer(int32) :: w(NW)
    integer :: m, l
    do m = 1, n
       w(:) = transfer( a(m), w )
       do l = 1, NW
          h = ieor( h, iand( int( w(l), int64 ), 4294967295_int64 ) )
          h = ieor( h, ishft( h, 13 ) )
          h = ieor( h, ishft( h, -7 ) )
          h = ieor( h, ishft( h, 17 ) )
       end do
    end do
  end subroutine mix

end function hivi_grid_hash

!> Set the grid of the checks of FVM-HIVI up: exactly the arrays that the check then passes to the short step (the
!> widths of the cells CDX_l and CDY_l, which the short step takes as their reciprocals, must be consistent with them).
!> The metric of the mass-flux form (ATMOS_DYN_FVM_metric_massflux_setup, with F2H of
!> scale_atmos_dyn_fvm_metric as set up when this is called) is set up again with them and stays set up: the adapters
!> convert with its coefficients, and the scheme reads them. Its exchange of the coefficients stops the job in the
!> DEBUG and QUICKDEBUG builds if a halo differs from the value of the neighbour process, so that every grid of the
!> checks is checked for it. The setup of the dynamics (hivi_dyn_setup) sets it up with the grid of the module, which
!> hivi_grid_apply_default sets again (bitwise the same). The checksum of the grid (hivi_grid_hash) is recorded for
!> hivi_grid_check.
subroutine hivi_grid_apply( label, GSQRT_l, MAPF_l, J13G_l, J23G_l, CDZ_l, CDX_l, CDY_l, FDZ_l, FDX_l, FDY_l, &
                            RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )
  use scale_prc_cartesC, only: &
     PRC_TwoD
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_metric_massflux_setup
  character(len=*), intent(in) :: label
  real(RP), intent(in) :: GSQRT_l(KA,IA,JA,7)
  real(RP), intent(in) :: MAPF_l (IA,JA,2,4)
  real(RP), intent(in) :: J13G_l (KA,IA,JA,7)
  real(RP), intent(in) :: J23G_l (KA,IA,JA,7)
  real(RP), intent(in) :: CDZ_l(KA), CDX_l(IA), CDY_l(JA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(in) :: RCDZ_l(KA), RCDX_l(IA), RCDY_l(JA), RFDZ_l(KA-1), RFDX_l(IA-1), RFDY_l(JA-1)

  write(*,*) "HIVI adapter: hivi_grid_apply ", trim(label)

  ! the widths of the cells given to the metric of the mass-flux form are those of the reciprocals of the short step
  call AssertLessThan("HIVI adapter: "//trim(label)//" CDX_l RCDX_l", 4.0_RP * epsilon(1.0_RP), &
                      maxval( abs( CDX_l(:) * RCDX_l(:) - 1.0_RP ) ))
  call AssertLessThan("HIVI adapter: "//trim(label)//" CDY_l RCDY_l", 4.0_RP * epsilon(1.0_RP), &
                      maxval( abs( CDY_l(:) * RCDY_l(:) - 1.0_RP ) ))

  call ATMOS_DYN_FVM_metric_massflux_setup( GSQRT_l, MAPF_l,              & ! (in)
                                            CDZ_l, CDX_l, CDY_l,          & ! (in)
                                            FDZ_l, FDX_l, FDY_l,          & ! (in)
                                            PRC_TwoD,                     & ! (in)
                                            J33G, J13G_l, J23G_l          ) ! (in)

  hivi_grid_sum(:) = hivi_grid_hash( GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                                     RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )

end subroutine hivi_grid_apply

!> hivi_grid_apply with the grid of the module (as set up in test_atmos_dyn_run)
subroutine hivi_grid_apply_default( label )
  character(len=*), intent(in) :: label

  call hivi_grid_apply( label, GSQRT, MAPF, J13G, J23G, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )

end subroutine hivi_grid_apply_default

!> The grid passed to the scheme must be that of the last hivi_grid_apply (the checksum hivi_grid_hash), and the
!> scheme integrates the new variables, to which the adapters convert
subroutine hivi_grid_check( label, GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                            RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )
  character(len=*), intent(in) :: label
  real(RP), intent(in) :: GSQRT_l(KA,IA,JA,7)
  real(RP), intent(in) :: MAPF_l (IA,JA,2,4)
  real(RP), intent(in) :: J13G_l (KA,IA,JA,7)
  real(RP), intent(in) :: J23G_l (KA,IA,JA,7)
  real(RP), intent(in) :: J33G_l
  real(RP), intent(in) :: CDZ_l(KA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(in) :: RCDZ_l(KA), RCDX_l(IA), RCDY_l(JA), RFDZ_l(KA-1), RFDX_l(IA-1), RFDY_l(JA-1)

  call AssertEqual("HIVI adapter: "//trim(label)//" grid of the last hivi_grid_apply", hivi_grid_sum, &
                   hivi_grid_hash( GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                                   RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l ))

end subroutine hivi_grid_check

!> The inputs of the short step in the present form to the new variables, on all the points, with the coefficients of
!> the last hivi_grid_apply (as short_step of test_atmos_dyn_hevi_massflux.f90): RT2P RVOL_XYZ, VOL_XYZ REF_dens,
!> VOL_XYZ REF_rhot; num_diff integrated over the faces (as ATMOS_DYN_fvm_numfilter_flux with GSQRT: the values
!> times the coefficients in this order, 0 at the levels where the flux is not computed, at i = IA for MOMX in z and
!> y and at j = JA for MOMY in z and x; numdiff_to_area of that file); the mass flux in [kg/s], with the held mass
!> fluxes of the neighbour process in the halo toward it (hivi_held_halo)
subroutine hivi_to_nv( RT2P, REF_dens_l, REF_rhot_l, num_diff, mflx_hi, GSQRT_l, MAPF_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                       BND_W, BND_E, BND_S, BND_N, TwoD, &
                       rt2pn, refdn, refrn, nd, mflxn )
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_flux_to_kgs, &
     VOL_XYZ, RVOL_XYZ, AREAX_UYZ, AREAY_XVZ, AREAZ_XY, &
     CAREAX_ZY, CAREAY_ZX, CAREAZ_XY,                   &
     CDX_m => MF_CDX, CDY_m => MF_CDY
  real(RP), intent(in)  :: RT2P(KA,IA,JA), REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP), intent(in)  :: num_diff(KA,IA,JA,5,3), mflx_hi(KA,IA,JA,3)
  real(RP), intent(in)  :: GSQRT_l(KA,IA,JA,7), MAPF_l(IA,JA,2,4)
  real(RP), intent(in)  :: CDZ_l(KA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  logical,  intent(in)  :: BND_W, BND_E, BND_S, BND_N, TwoD
  real(RP), intent(out) :: rt2pn(KA,IA,JA), refdn(KA,IA,JA), refrn(KA,IA,JA)
  real(RP), intent(out) :: nd(KA,IA,JA,5,3), mflxn(KA,IA,JA,3)

  real(RP) :: dx, r12(4)
  integer  :: k, i, j, d

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     rt2pn(k,i,j) = RT2P(k,i,j) * RVOL_XYZ(k,i,j)
     refdn(k,i,j) = VOL_XYZ(k,i,j) * REF_dens_l(k,i,j)
     refrn(k,i,j) = VOL_XYZ(k,i,j) * REF_rhot_l(k,i,j)
  end do
  end do
  end do

  nd(:,:,:,:,:) = num_diff(:,:,:,:,:)
  do j = 1, JA
  do i = 1, IA
     ! MAPF_R12 of scale_atmos_dyn_fvm_metric, of the map factors passed
     r12(:) = 1.0_RP / ( MAPF_l(i,j,1,:) * MAPF_l(i,j,2,:) )
     ! FDX is CDX in 2-D
     if ( TwoD ) then
        dx = CDX_m(i)
     else if ( i < IA ) then
        dx = FDX_l(i)
     else
        dx = 0.0_RP
     end if
  do k = 1, KA
     if ( KS <= k .and. k <= KE-1 ) then
        nd(k,i,j,I_DENS,ZDIR) = nd(k,i,j,I_DENS,ZDIR) * GSQRT_l(k,i,j,I_XYW) * AREAZ_XY(i,j)
        nd(k,i,j,I_RHOT,ZDIR) = nd(k,i,j,I_RHOT,ZDIR) * GSQRT_l(k,i,j,I_XYW) * CAREAZ_XY(i,j)
        nd(k,i,j,I_MOMZ,ZDIR) = nd(k,i,j,I_MOMZ,ZDIR) * GSQRT_l(k,i,j,I_XYZ) * CDX_m(i) * CDY_m(j) * r12(I_XY)
        nd(k,i,j,I_MOMZ,XDIR) = nd(k,i,j,I_MOMZ,XDIR) * GSQRT_l(k,i,j,I_UYW) * FDZ_l(k) * CDY_m(j)
        nd(k,i,j,I_MOMZ,YDIR) = nd(k,i,j,I_MOMZ,YDIR) * GSQRT_l(k,i,j,I_XVW) * FDZ_l(k) * CDX_m(i)
        nd(k,i,j,I_MOMX,ZDIR) = nd(k,i,j,I_MOMX,ZDIR) * GSQRT_l(k,i,j,I_UYW) * dx * CDY_m(j) * r12(I_UY)
        if ( j < JA ) then
           nd(k,i,j,I_MOMY,ZDIR) = nd(k,i,j,I_MOMY,ZDIR) * GSQRT_l(k,i,j,I_XVW) * CDX_m(i) * FDY_l(j) * r12(I_XV)
        else
           nd(k,i,j,I_MOMY,ZDIR) = 0.0_RP
        end if
     else
        nd(k,i,j,:,ZDIR) = 0.0_RP
        nd(k,i,j,I_MOMZ,:) = 0.0_RP
     end if
     if ( KS <= k .and. k <= KE ) then
        nd(k,i,j,I_DENS,XDIR) = nd(k,i,j,I_DENS,XDIR) * AREAX_UYZ(k,i,j)
        nd(k,i,j,I_DENS,YDIR) = nd(k,i,j,I_DENS,YDIR) * AREAY_XVZ(k,i,j)
        nd(k,i,j,I_RHOT,XDIR) = nd(k,i,j,I_RHOT,XDIR) * GSQRT_l(k,i,j,I_UYZ) * CAREAX_ZY(k,j)
        nd(k,i,j,I_RHOT,YDIR) = nd(k,i,j,I_RHOT,YDIR) * GSQRT_l(k,i,j,I_XVZ) * CAREAY_ZX(k,i)
        nd(k,i,j,I_MOMX,XDIR) = nd(k,i,j,I_MOMX,XDIR) * GSQRT_l(k,i,j,I_XYZ) * CDZ_l(k) * CDY_m(j)
        nd(k,i,j,I_MOMX,YDIR) = nd(k,i,j,I_MOMX,YDIR) * GSQRT_l(k,i,j,I_UVZ) * CDZ_l(k) * dx
        if ( j < JA ) then
           nd(k,i,j,I_MOMY,XDIR) = nd(k,i,j,I_MOMY,XDIR) * GSQRT_l(k,i,j,I_UVZ) * CDZ_l(k) * FDY_l(j)
        else
           nd(k,i,j,I_MOMY,XDIR) = 0.0_RP
        end if
        nd(k,i,j,I_MOMY,YDIR) = nd(k,i,j,I_MOMY,YDIR) * GSQRT_l(k,i,j,I_XYZ) * CDZ_l(k) * CDX_m(i)
     else
        nd(k,i,j,I_DENS,XDIR:YDIR) = 0.0_RP
        nd(k,i,j,I_RHOT,XDIR:YDIR) = 0.0_RP
        nd(k,i,j,I_MOMX:I_MOMY,XDIR:YDIR) = 0.0_RP
     end if
  end do
  end do
  end do

  mflxn(:,:,:,:) = mflx_hi(:,:,:,:)
  do d = 1, 3
     call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflxn(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
  end do
  call hivi_held_halo( mflxn, BND_W, BND_E, BND_S, BND_N, TwoD )

end subroutine hivi_to_nv

!> The held mass fluxes of the neighbour process in the halo toward it, which the short step and the short time
!> integrator of the FVM dynamical cores read (3-D): the row JE+1 of the faces IS-1 and IE held in
!> x from the northern neighbour, the column IE+1 of the faces JS-1 and JE held in y from the eastern one, by the
!> exchange of set_lateral_mass_flux of scale_atmos_dyn_tstep_large_fvm_heve (in a direction that is not periodic)
subroutine hivi_held_halo( mflxn, BND_W, BND_E, BND_S, BND_N, TwoD )
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, &
     PRC_PERIODIC_Y
  real(RP), intent(inout) :: mflxn(KA,IA,JA,3)
  logical,  intent(in)    :: BND_W, BND_E, BND_S, BND_N, TwoD

  real(RP), allocatable :: bndX(:,:,:,:), bndY(:,:,:,:)
  logical :: halo_x, halo_y
  integer :: n

  halo_x = ( .not. TwoD ) .and. ( .not. PRC_PERIODIC_X )
  halo_y = ( .not. TwoD ) .and. ( .not. PRC_PERIODIC_Y )
  if ( .not. ( halo_x .or. halo_y ) ) return

  allocate( bndX(KA,IA,JA,2), bndY(KA,IA,JA,2) )
  bndX(:,:,:,:) = 0.0_RP
  bndY(:,:,:,:) = 0.0_RP
  if ( BND_W ) bndX(KS:KE,IS,JS:JE,1) = mflxn(KS:KE,IS-1,JS:JE,XDIR)
  if ( BND_E ) bndX(KS:KE,IE,JS:JE,2) = mflxn(KS:KE,IE  ,JS:JE,XDIR)
  if ( BND_S ) bndY(KS:KE,IS:IE,JS,1) = mflxn(KS:KE,IS:IE,JS-1,YDIR)
  if ( BND_N ) bndY(KS:KE,IS:IE,JE,2) = mflxn(KS:KE,IS:IE,JE  ,YDIR)
  do n = 1, 2
     if ( halo_x ) call COMM_vars8( bndX(:,:,:,n), n )
     if ( halo_y ) call COMM_vars8( bndY(:,:,:,n), 2+n )
  end do
  do n = 1, 2
     if ( halo_x ) call COMM_wait ( bndX(:,:,:,n), n, .false. )
     if ( halo_y ) call COMM_wait ( bndY(:,:,:,n), 2+n, .false. )
  end do
  if ( halo_x .and. ( .not. BND_N ) ) then
     if ( BND_W ) mflxn(KS:KE,IS-1,JE+1,XDIR) = bndX(KS:KE,IS,JE+1,1)
     if ( BND_E ) mflxn(KS:KE,IE  ,JE+1,XDIR) = bndX(KS:KE,IE,JE+1,2)
  end if
  if ( halo_y .and. ( .not. BND_E ) ) then
     if ( BND_S ) mflxn(KS:KE,IE+1,JS-1,YDIR) = bndY(KS:KE,IE+1,JS,1)
     if ( BND_N ) mflxn(KS:KE,IE+1,JE  ,YDIR) = bndY(KS:KE,IE+1,JE,2)
  end if
  deallocate( bndX, bndY )

end subroutine hivi_held_halo

!> The outputs of the scheme in the new variables back to the present form, on all the points: a division by the
!> coefficient of the forward conversion (as ATMOS_DYN_FVM_massflux_to_views); the fluxes by
!> ATMOS_DYN_FVM_massflux_flux_to_present. The points that the scheme does not write have no meaning.
subroutine hivi_from_nv( DENS_o, MOMZ_o, MOMX_o, MOMY_o, RHOT_o, mflx_o, tflx_o, rkn, mflxn, tflxn )
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_flux_to_present, &
     VOL_XYZ, AREAX_UYZ, AREAY_XVZ, AREAZJ_XY
  real(RP), intent(out) :: DENS_o(KA,IA,JA), MOMZ_o(KA,IA,JA), MOMX_o(KA,IA,JA), MOMY_o(KA,IA,JA), RHOT_o(KA,IA,JA)
  real(RP), intent(out) :: mflx_o(KA,IA,JA,3), tflx_o(KA,IA,JA,3)
  real(RP), intent(in)  :: rkn(KA,IA,JA,5), mflxn(KA,IA,JA,3), tflxn(KA,IA,JA,3)
  integer :: k, i, j, d

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     DENS_o(k,i,j) = rkn(k,i,j,1) / VOL_XYZ  (k,i,j)
     MOMZ_o(k,i,j) = rkn(k,i,j,2) / AREAZJ_XY(  i,j)
     MOMX_o(k,i,j) = rkn(k,i,j,3) / AREAX_UYZ(k,i,j)
     MOMY_o(k,i,j) = rkn(k,i,j,4) / AREAY_XVZ(k,i,j)
     RHOT_o(k,i,j) = rkn(k,i,j,5) / VOL_XYZ  (k,i,j)
  end do
  end do
  end do
  mflx_o(:,:,:,:) = mflxn(:,:,:,:)
  tflx_o(:,:,:,:) = tflxn(:,:,:,:)
  do d = 1, 3
     call ATMOS_DYN_FVM_massflux_flux_to_present( mflx_o(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
     call ATMOS_DYN_FVM_massflux_flux_to_present( tflx_o(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
  end do

end subroutine hivi_from_nv

!> One short step for the checks of FVM-HIVI (also of the reference FVM-HEVE in the new variables): the arguments of
!> ATMOS_DYN_Tstep_short in the present form after the label. The grid must be that of the last hivi_grid_apply; the
!> inputs are converted to the new variables (hivi_to_nv, ATMOS_DYN_FVM_massflux_to_nv), and the outputs back
!> (hivi_from_nv). DENS_u to tflx_u (optional) are the outputs of the scheme in the new variables (mflx_u and tflx_u in
!> [kg/s] and [K kg/s]), for the assertions that must be exact. The short time step given with dtrk is dt_ if given,
!> hivi_dt(dtrk) otherwise (the time level of the implicit terms of FVM-HIVI, hivi_mode_set).
subroutine hivi_call( label, &
     DENS_new, MOMZ_new, MOMX_new, MOMY_new, RHOT_new, PROG_new,  &
     mflx_hi, tflx_hi, momflx_hi,                                 &
     DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,                           &
     DENS_s, MOMZ_s, MOMX_s, MOMY_s, RHOT_s,                      &
     DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,                      &
     PROG0, PROG_s,                                               &
     DPRES0, RT2P, CORIOLI,                                       &
     num_diff, wdamp_coef, divdmp_coef_l, DDIV,                   &
     fct_momentum, fct_t, fct_along_stream,                       &
     CDZ_l, FDZ_l, FDX_l, FDY_l,                                  &
     RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,              &
     PHI_l, GSQRT_l, J13G_l, J23G_l, J33G_l, MAPF_l,              &
     REF_dens_l, REF_rhot_l,                                      &
     BND_W, BND_E, BND_S, BND_N, TwoD,                            &
     dtrk, last, hist_momflx,                                     &
     DENS_u, MOMZ_u, MOMX_u, MOMY_u, RHOT_u, mflx_u, tflx_u, dt_  )
  use scale_atmos_dyn_tstep_short, only: &
     ATMOS_DYN_Tstep_short
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_to_nv
  character(len=*), intent(in) :: label
  real(RP), intent(out)   :: DENS_new(KA,IA,JA), MOMZ_new(KA,IA,JA), MOMX_new(KA,IA,JA), MOMY_new(KA,IA,JA)
  real(RP), intent(out)   :: RHOT_new(KA,IA,JA), PROG_new(KA,IA,JA,VA)
  real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
  real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3), momflx_hi(KA,IA,JA,3,3)
  real(RP), intent(in)    :: DENS0(KA,IA,JA), MOMZ0(KA,IA,JA), MOMX0(KA,IA,JA), MOMY0(KA,IA,JA), RHOT0(KA,IA,JA)
  real(RP), intent(in)    :: DENS_s(KA,IA,JA), MOMZ_s(KA,IA,JA), MOMX_s(KA,IA,JA), MOMY_s(KA,IA,JA), RHOT_s(KA,IA,JA)
  real(RP), intent(in)    :: DENS_t(KA,IA,JA), MOMZ_t(KA,IA,JA), MOMX_t(KA,IA,JA), MOMY_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP), intent(in)    :: PROG0(KA,IA,JA,VA), PROG_s(KA,IA,JA,VA)
  real(RP), intent(in)    :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), CORIOLI(IA,JA)
  real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA), divdmp_coef_l, DDIV(KA,IA,JA)
  logical,  intent(in)    :: fct_momentum, fct_t, fct_along_stream
  real(RP), intent(in)    :: CDZ_l(KA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(in)    :: RCDZ_l(KA), RCDX_l(IA), RCDY_l(JA), RFDZ_l(KA-1), RFDX_l(IA-1), RFDY_l(JA-1)
  real(RP), intent(in)    :: PHI_l(KA,IA,JA), GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7), J33G_l
  real(RP), intent(in)    :: MAPF_l(IA,JA,2,4)
  real(RP), intent(in)    :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  logical,  intent(in)    :: BND_W, BND_E, BND_S, BND_N, TwoD
  real(RP), intent(in)    :: dtrk
  logical,  intent(in)    :: last, hist_momflx
  real(RP), intent(out), optional :: DENS_u(KA,IA,JA), MOMZ_u(KA,IA,JA), MOMX_u(KA,IA,JA), MOMY_u(KA,IA,JA)
  real(RP), intent(out), optional :: RHOT_u(KA,IA,JA), mflx_u(KA,IA,JA,3), tflx_u(KA,IA,JA,3)
  real(RP), intent(in),  optional :: dt_
  real(RP) :: dt_l

  real(RP), allocatable :: s0n(:,:,:,:), sn(:,:,:,:), tn(:,:,:,:), rkn(:,:,:,:)
  real(RP), allocatable :: rt2pn(:,:,:), refdn(:,:,:), refrn(:,:,:), nd(:,:,:,:,:), mflxn(:,:,:,:), tflxn(:,:,:,:)

  call hivi_grid_check( label, GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                        RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )

  allocate( s0n(KA,IA,JA,5), sn(KA,IA,JA,5), tn(KA,IA,JA,5), rkn(KA,IA,JA,5) )
  allocate( rt2pn(KA,IA,JA), refdn(KA,IA,JA), refrn(KA,IA,JA), nd(KA,IA,JA,5,3), mflxn(KA,IA,JA,3), tflxn(KA,IA,JA,3) )
  call ATMOS_DYN_FVM_massflux_to_nv( s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), &
                                     DENS0, MOMZ0, MOMX0, MOMY0, RHOT0 )
  call ATMOS_DYN_FVM_massflux_to_nv( sn(:,:,:,1), sn(:,:,:,2), sn(:,:,:,3), sn(:,:,:,4), sn(:,:,:,5), &
                                     DENS_s, MOMZ_s, MOMX_s, MOMY_s, RHOT_s )
  call ATMOS_DYN_FVM_massflux_to_nv( tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
                                     DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t )
  call hivi_to_nv( RT2P, REF_dens_l, REF_rhot_l, num_diff, mflx_hi, GSQRT_l, MAPF_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                   BND_W, BND_E, BND_S, BND_N, TwoD, &
                   rt2pn, refdn, refrn, nd, mflxn )
  rkn(:,:,:,:) = 0.0_RP
  tflxn(:,:,:,:) = 0.0_RP
  dt_l = hivi_dt( dtrk )
  if ( present(dt_) ) dt_l = dt_

  call ATMOS_DYN_Tstep_short( &
       rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), & ! (out)
       PROG_new,                                          & ! (out)
       mflxn, tflxn, momflx_hi,                           & ! (inout,out,out)
       s0n(:,:,:,1), s0n(:,:,:,2), s0n(:,:,:,3), s0n(:,:,:,4), s0n(:,:,:,5), & ! (in)
       sn (:,:,:,1), sn (:,:,:,2), sn (:,:,:,3), sn (:,:,:,4), sn (:,:,:,5), & ! (in)
       tn (:,:,:,1), tn (:,:,:,2), tn (:,:,:,3), tn (:,:,:,4), tn (:,:,:,5), & ! (in)
       PROG0, PROG_s,                                     & ! (in)
       DPRES0, rt2pn, CORIOLI,                            & ! (in)
       nd, wdamp_coef, divdmp_coef_l, DDIV,               & ! (in)
       fct_momentum, fct_t,                               & ! (in)
       fct_along_stream,                                  & ! (in)
       CDZ_l, FDZ_l, FDX_l, FDY_l,                        & ! (in)
       RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,    & ! (in)
       PHI_l, GSQRT_l, J13G_l, J23G_l, J33G_l, MAPF_l,    & ! (in)
       refdn, refrn,                                      & ! (in)
       BND_W, BND_E, BND_S, BND_N, TwoD,                  & ! (in)
       dtrk, dt_l, last, hist_momflx                      ) ! (in)

  if ( present(DENS_u) ) DENS_u(:,:,:) = rkn(:,:,:,1)
  if ( present(MOMZ_u) ) MOMZ_u(:,:,:) = rkn(:,:,:,2)
  if ( present(MOMX_u) ) MOMX_u(:,:,:) = rkn(:,:,:,3)
  if ( present(MOMY_u) ) MOMY_u(:,:,:) = rkn(:,:,:,4)
  if ( present(RHOT_u) ) RHOT_u(:,:,:) = rkn(:,:,:,5)
  if ( present(mflx_u) ) mflx_u(:,:,:,:) = mflxn(:,:,:,:)
  if ( present(tflx_u) ) tflx_u(:,:,:,:) = tflxn(:,:,:,:)

  call hivi_from_nv( DENS_new, MOMZ_new, MOMX_new, MOMY_new, RHOT_new, mflx_hi, tflx_hi, rkn, mflxn, tflxn )

  deallocate( s0n, sn, tn, rkn, rt2pn, refdn, refrn, nd, mflxn, tflxn )

end subroutine hivi_call

!> The short time integrator for the checks of FVM-HIVI: the arguments of ATMOS_DYN_Tinteg_short in the present form
!> after the label (euler: ATMOS_DYN_Tinteg_short_euler instead). The grid must be that of the last hivi_grid_apply;
!> the conversions are those of hivi_call, the variables are both the inputs and the outputs, and the held mass fluxes
!> of the neighbour process are put in the halo toward it (hivi_held_halo), as the large step does. DENS_u to tflx_u
!> (optional) are the outputs of the integrator in the new variables, for the assertions that must be exact.
subroutine hivi_tinteg_call( label, &
     DENS_io, MOMZ_io, MOMX_io, MOMY_io, RHOT_io, PROG_io,        &
     mflx_hi, tflx_hi, momflx_hi,                                 &
     DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,                      &
     DPRES0, RT2P, CORIOLI,                                       &
     num_diff, wdamp_coef, divdmp_coef_l, DDIV,                   &
     fct_momentum, fct_t, fct_along_stream,                       &
     CDZ_l, FDZ_l, FDX_l, FDY_l,                                  &
     RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,              &
     PHI_l, GSQRT_l, J13G_l, J23G_l, J33G_l, MAPF_l,              &
     REF_dens_l, REF_rhot_l,                                      &
     BND_W, BND_E, BND_S, BND_N, TwoD,                            &
     dt, hist_momflx,                                             &
     DENS_u, MOMZ_u, MOMX_u, MOMY_u, RHOT_u, mflx_u, tflx_u,      &
     euler                                                        )
  use scale_atmos_dyn_tinteg_short, only: &
     ATMOS_DYN_Tinteg_short
  use scale_atmos_dyn_tinteg_short_euler, only: &
     ATMOS_DYN_Tinteg_short_euler
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_to_nv
  character(len=*), intent(in) :: label
  real(RP), intent(inout) :: DENS_io(KA,IA,JA), MOMZ_io(KA,IA,JA), MOMX_io(KA,IA,JA), MOMY_io(KA,IA,JA)
  real(RP), intent(inout) :: RHOT_io(KA,IA,JA), PROG_io(KA,IA,JA,VA)
  real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
  real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3), momflx_hi(KA,IA,JA,3,3)
  real(RP), intent(in)    :: DENS_t(KA,IA,JA), MOMZ_t(KA,IA,JA), MOMX_t(KA,IA,JA), MOMY_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP), intent(in)    :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), CORIOLI(IA,JA)
  real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA), divdmp_coef_l, DDIV(KA,IA,JA)
  logical,  intent(in)    :: fct_momentum, fct_t, fct_along_stream
  real(RP), intent(in)    :: CDZ_l(KA), FDZ_l(KA-1), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(in)    :: RCDZ_l(KA), RCDX_l(IA), RCDY_l(JA), RFDZ_l(KA-1), RFDX_l(IA-1), RFDY_l(JA-1)
  real(RP), intent(in)    :: PHI_l(KA,IA,JA), GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7), J33G_l
  real(RP), intent(in)    :: MAPF_l(IA,JA,2,4)
  real(RP), intent(in)    :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  logical,  intent(in)    :: BND_W, BND_E, BND_S, BND_N, TwoD
  real(RP), intent(in)    :: dt
  logical,  intent(in)    :: hist_momflx
  real(RP), intent(out), optional :: DENS_u(KA,IA,JA), MOMZ_u(KA,IA,JA), MOMX_u(KA,IA,JA), MOMY_u(KA,IA,JA)
  real(RP), intent(out), optional :: RHOT_u(KA,IA,JA), mflx_u(KA,IA,JA,3), tflx_u(KA,IA,JA,3)
  logical,  intent(in),  optional :: euler

  real(RP), allocatable :: rkn(:,:,:,:), tn(:,:,:,:)
  real(RP), allocatable :: rt2pn(:,:,:), refdn(:,:,:), refrn(:,:,:), nd(:,:,:,:,:), mflxn(:,:,:,:), tflxn(:,:,:,:)
  logical :: l_euler

  l_euler = .false.; if ( present(euler) ) l_euler = euler

  call hivi_grid_check( label, GSQRT_l, MAPF_l, J13G_l, J23G_l, J33G_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                        RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )

  allocate( tn(KA,IA,JA,5), rkn(KA,IA,JA,5) )
  allocate( rt2pn(KA,IA,JA), refdn(KA,IA,JA), refrn(KA,IA,JA), nd(KA,IA,JA,5,3), mflxn(KA,IA,JA,3), tflxn(KA,IA,JA,3) )
  call ATMOS_DYN_FVM_massflux_to_nv( rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), &
                                     DENS_io, MOMZ_io, MOMX_io, MOMY_io, RHOT_io )
  call ATMOS_DYN_FVM_massflux_to_nv( tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), &
                                     DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t )
  call hivi_to_nv( RT2P, REF_dens_l, REF_rhot_l, num_diff, mflx_hi, GSQRT_l, MAPF_l, CDZ_l, FDZ_l, FDX_l, FDY_l, &
                   BND_W, BND_E, BND_S, BND_N, TwoD, &
                   rt2pn, refdn, refrn, nd, mflxn )
  tflxn(:,:,:,:) = 0.0_RP

  if ( l_euler ) then
     call ATMOS_DYN_Tinteg_short_euler( &
          rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), PROG_io, & ! (inout)
          mflxn, tflxn, momflx_hi,                           & ! (inout,out,out)
          tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), & ! (in)
          DPRES0, rt2pn, CORIOLI,                            & ! (in)
          nd, wdamp_coef, divdmp_coef_l, DDIV,               & ! (in)
          fct_momentum, fct_t,                               & ! (in)
          fct_along_stream,                                  & ! (in)
          CDZ_l, FDZ_l, FDX_l, FDY_l,                        & ! (in)
          RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,    & ! (in)
          PHI_l, GSQRT_l, J13G_l, J23G_l, J33G_l, MAPF_l,    & ! (in)
          refdn, refrn,                                      & ! (in)
          BND_W, BND_E, BND_S, BND_N, TwoD,                  & ! (in)
          dt, hist_momflx                                    ) ! (in)
  else
     call ATMOS_DYN_Tinteg_short( &
          rkn(:,:,:,1), rkn(:,:,:,2), rkn(:,:,:,3), rkn(:,:,:,4), rkn(:,:,:,5), PROG_io, & ! (inout)
          mflxn, tflxn, momflx_hi,                           & ! (inout,out,out)
          tn(:,:,:,1), tn(:,:,:,2), tn(:,:,:,3), tn(:,:,:,4), tn(:,:,:,5), & ! (in)
          DPRES0, rt2pn, CORIOLI,                            & ! (in)
          nd, wdamp_coef, divdmp_coef_l, DDIV,               & ! (in)
          fct_momentum, fct_t,                               & ! (in)
          fct_along_stream,                                  & ! (in)
          CDZ_l, FDZ_l, FDX_l, FDY_l,                        & ! (in)
          RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,    & ! (in)
          PHI_l, GSQRT_l, J13G_l, J23G_l, J33G_l, MAPF_l,    & ! (in)
          refdn, refrn,                                      & ! (in)
          BND_W, BND_E, BND_S, BND_N, TwoD,                  & ! (in)
          dt, hist_momflx                                    ) ! (in)
  end if

  if ( present(DENS_u) ) DENS_u(:,:,:) = rkn(:,:,:,1)
  if ( present(MOMZ_u) ) MOMZ_u(:,:,:) = rkn(:,:,:,2)
  if ( present(MOMX_u) ) MOMX_u(:,:,:) = rkn(:,:,:,3)
  if ( present(MOMY_u) ) MOMY_u(:,:,:) = rkn(:,:,:,4)
  if ( present(RHOT_u) ) RHOT_u(:,:,:) = rkn(:,:,:,5)
  if ( present(mflx_u) ) mflx_u(:,:,:,:) = mflxn(:,:,:,:)
  if ( present(tflx_u) ) tflx_u(:,:,:,:) = tflxn(:,:,:,:)

  call hivi_from_nv( DENS_io, MOMZ_io, MOMX_io, MOMY_io, RHOT_io, mflx_hi, tflx_hi, rkn, mflxn, tflxn )

  deallocate( tn, rkn, rt2pn, refdn, refrn, nd, mflxn, tflxn )

end subroutine hivi_tinteg_call

!> Register the short step stype and set the dynamics up again (dyn_setup_again) with the short time integrator
!> tinteg, in the new variables: the checks of FVM-HIVI and their reference FVM-HEVE switch the scheme with it. The
!> metric of the mass-flux form is then that of the grid of the module (hivi_grid_apply_default sets its checksum
!> again)
subroutine hivi_dyn_setup( tinteg, stype )
  use scale_io, only: &
     H_MID
  use scale_atmos_dyn_tstep_short, only: &
     ATMOS_DYN_Tstep_short_regist
  character(len=*), intent(in) :: tinteg
  character(len=*), intent(in) :: stype
  integer                :: VA_l
  character(len=H_SHORT) :: vname(1), vunit(1)
  character(len=H_MID)   :: vdesc(1)

  call ATMOS_DYN_Tstep_short_regist( stype, & ! (in)
                                     VA_l, vname, vdesc, vunit ) ! (out)
  call AssertEqual("HIVI adapter: VA of "//trim(stype), VA, VA_l)
  call dyn_setup_again( tinteg, stype )

  return
end subroutine hivi_dyn_setup

!> pressure gradient force of FVM-HIVI at (u,y,z) (k, i, j), including the metric term,
!> for the pressure P given at KS-1..KE+1
real(RP) function hivi_pgfx( P, k, i, j, GSQRT_l, J13G_l, RFDX_l, RCDZ_l )
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ
  real(RP), intent(in) :: P(KA,IA,JA)
  integer,  intent(in) :: k, i, j
  real(RP), intent(in) :: GSQRT_l(KA,IA,JA,7)
  real(RP), intent(in) :: J13G_l(KA,IA,JA,7)
  real(RP), intent(in) :: RFDX_l(IA-1)
  real(RP), intent(in) :: RCDZ_l(KA)
  real(RP) :: pw1, pw0
  pw1 = F2H_UYZ(k  ,i,j) * ( P(k+1,i+1,j) + P(k+1,i,j) ) + ( 1.0_RP - F2H_UYZ(k  ,i,j) ) * ( P(k  ,i+1,j) + P(k  ,i,j) )
  pw0 = F2H_UYZ(k-1,i,j) * ( P(k  ,i+1,j) + P(k  ,i,j) ) + ( 1.0_RP - F2H_UYZ(k-1,i,j) ) * ( P(k-1,i+1,j) + P(k-1,i,j) )
  hivi_pgfx = - ( ( GSQRT_l(k,i+1,j,I_XYZ) * P(k,i+1,j) - GSQRT_l(k,i,j,I_XYZ) * P(k,i,j) ) * RFDX_l(i) &
                + ( J13G_l(k,i,j,I_UYW) * pw1 - J13G_l(k-1,i,j,I_UYW) * pw0 ) * 0.5_RP * RCDZ_l(k) &
                ) / GSQRT_l(k,i,j,I_UYZ)
end function hivi_pgfx

!> pressure gradient force of FVM-HIVI at (x,v,z) (k, i, j), including the metric term,
!> for the pressure P given at KS-1..KE+1
real(RP) function hivi_pgfy( P, k, i, j, GSQRT_l, J23G_l, RFDY_l, RCDZ_l )
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_XVZ
  real(RP), intent(in) :: P(KA,IA,JA)
  integer,  intent(in) :: k, i, j
  real(RP), intent(in) :: GSQRT_l(KA,IA,JA,7)
  real(RP), intent(in) :: J23G_l(KA,IA,JA,7)
  real(RP), intent(in) :: RFDY_l(JA-1)
  real(RP), intent(in) :: RCDZ_l(KA)
  real(RP) :: pw1, pw0
  pw1 = F2H_XVZ(k  ,i,j) * ( P(k+1,i,j+1) + P(k+1,i,j) ) + ( 1.0_RP - F2H_XVZ(k  ,i,j) ) * ( P(k  ,i,j+1) + P(k  ,i,j) )
  pw0 = F2H_XVZ(k-1,i,j) * ( P(k  ,i,j+1) + P(k  ,i,j) ) + ( 1.0_RP - F2H_XVZ(k-1,i,j) ) * ( P(k-1,i,j+1) + P(k-1,i,j) )
  hivi_pgfy = - ( ( GSQRT_l(k,i,j+1,I_XYZ) * P(k,i,j+1) - GSQRT_l(k,i,j,I_XYZ) * P(k,i,j) ) * RFDY_l(j) &
                + ( J23G_l(k,i,j,I_XVW) * pw1 - J23G_l(k-1,i,j,I_XVW) * pw0 ) * 0.5_RP * RCDZ_l(k) &
                ) / GSQRT_l(k,i,j,I_XVZ)
end function hivi_pgfy

!> metric part of the contravariant vertical mass flux of ( FU, FV ) at the w face (k, i, j) (k = KS..KE-1),
!> with the map factors MAPF_t: J13G * FU / MAPF(2) + J23G * FV / MAPF(1) at (x,y)
real(RP) function hivi_test_fm( FU, FV, k, i, j, J13G_l, J23G_l, MAPF_t )
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ, &
     F2H_XVZ
  real(RP), intent(in) :: FU(KA,IA,JA)
  real(RP), intent(in) :: FV(KA,IA,JA)
  integer,  intent(in) :: k, i, j
  real(RP), intent(in) :: J13G_l(KA,IA,JA,7)
  real(RP), intent(in) :: J23G_l(KA,IA,JA,7)
  real(RP), intent(in) :: MAPF_t(IA,JA,2,4)
  hivi_test_fm = 0.5_RP * ( J13G_l(k,i  ,j,I_UYW) * ( F2H_UYZ(k,i  ,j) * FU(k+1,i  ,j) + ( 1.0_RP - F2H_UYZ(k,i  ,j) ) * FU(k,i  ,j) ) &
                          + J13G_l(k,i-1,j,I_UYW) * ( F2H_UYZ(k,i-1,j) * FU(k+1,i-1,j) + ( 1.0_RP - F2H_UYZ(k,i-1,j) ) * FU(k,i-1,j) ) ) &
                          / MAPF_t(i,j,2,I_XY) &
               + 0.5_RP * ( J23G_l(k,i,j  ,I_XVW) * ( F2H_XVZ(k,i,j  ) * FV(k+1,i,j  ) + ( 1.0_RP - F2H_XVZ(k,i,j  ) ) * FV(k,i,j  ) ) &
                          + J23G_l(k,i,j-1,I_XVW) * ( F2H_XVZ(k,i,j-1) * FV(k+1,i,j-1) + ( 1.0_RP - F2H_XVZ(k,i,j-1) ) * FV(k,i,j-1) ) ) &
                          / MAPF_t(i,j,1,I_XY)
end function hivi_test_fm

!> The state of the time n for the checks of FVM-HIVI with the time n other than the stage (issue #3904): the stage
!> times 1 + amp times a wave different for each variable (that of check_hivi_heve), plus, for the momenta, du times
!> amp times the density of the stage times other waves (du = 0 if not given; for a stage at rest; amp = 1E-3 if not
!> given). MOMZ is zero at KS-1 and from KE. The waves are those of the global indices, the same in the halo as in
!> the neighbour.
subroutine hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, du, amp )
  use scale_const, only: &
     PI => CONST_PI
  real(RP), intent(out) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP), intent(in)  :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP), intent(in), optional :: du
  real(RP), intent(in), optional :: amp
  real(RP) :: pw, a, e
  integer  :: k, i, j

  e = 1.E-3_RP
  if ( present(amp) ) e = amp
  a = 0.0_RP
  if ( present(du) ) a = e * du
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     pw = 2.0_RP * PI * ( real(hivi_ig(i),RP) / real(IMAXG,RP) + 2.0_RP * real(hivi_jg(j),RP) / real(JMAXG,RP) ) &
        + 0.7_RP * real(k,RP)
     DENS_0(k,i,j) = DENS_i(k,i,j) * ( 1.0_RP + e * sin( pw ) )
     MOMZ_0(k,i,j) = MOMZ_i(k,i,j) * ( 1.0_RP + e * sin( pw + 1.0_RP ) ) + a * DENS_i(k,i,j) * cos( pw + 0.5_RP )
     MOMX_0(k,i,j) = MOMX_i(k,i,j) * ( 1.0_RP + e * sin( pw + 2.0_RP ) ) + a * DENS_i(k,i,j) * cos( pw + 1.5_RP )
     MOMY_0(k,i,j) = MOMY_i(k,i,j) * ( 1.0_RP + e * sin( pw + 3.0_RP ) ) + a * DENS_i(k,i,j) * cos( pw + 2.5_RP )
     RHOT_0(k,i,j) = RHOT_i(k,i,j) * ( 1.0_RP + e * sin( pw + 4.0_RP ) )
  end do
  end do
  end do
  MOMZ_0(   1:KS-1,:,:) = 0.0_RP
  MOMZ_0(KE  :KA  ,:,:) = 0.0_RP

end subroutine hivi_time_n

!> Rate of change of the density at constant rho*theta by the mass flux of the momentum F (interior), Ath of FVM-HIVI:
!>   Ath[F] = ( Dth[F] - POTT * D1[F] ) * MAPF(1) * MAPF(2) / ( GSQRT * POTT ),
!> where Dth[F] and D1[F] are the divergences of the mass flux of F (with the metric part of the vertical mass flux)
!> with and without the potential temperature at the faces. The values at the faces are those of the flux routines,
!> which do not depend on the direction of the flux for a centred scheme (CD4 here).
!> The mass fluxes are G FU / MAPF(2), G FV / MAPF(1) and J33G FW / ( MAPF(1) MAPF(2) ) + Fm (map factors MAPF_t).
!> FU is used at i = IS-1..IE, FV at j = JS-1..JE and FW at k = KS..KE-1.
!> FUm and FVm (optional; FU and FV if not given) are the horizontal momenta of the metric part Fm, which differ from
!> FU and FV at a prescribed lateral boundary face of FVM-HIVI (the base state there in Fm, the prescribed mass flux in
!> the horizontal flux; issue #3904)
subroutine hivi_test_ath( A, FU, FV, FW, POTT, J13G_l, J23G_l, MAPF_t, FUm, FVm )
  use scale_atmos_dyn_fvm_flux, only: &
     ATMOS_DYN_FVM_flux_valueW_Z, &
     ATMOS_DYN_FVM_fluxMFX_XYZ,   &
     ATMOS_DYN_FVM_fluxMFY_XYZ
  real(RP), intent(out) :: A(KA,IA,JA)
  real(RP), intent(in)  :: FU(KA,IA,JA)
  real(RP), intent(in)  :: FV(KA,IA,JA)
  real(RP), intent(in)  :: FW(KA,IA,JA)
  real(RP), intent(in)  :: POTT(KA,IA,JA)
  real(RP), intent(in)  :: J13G_l(KA,IA,JA,7)
  real(RP), intent(in)  :: J23G_l(KA,IA,JA,7)
  real(RP), intent(in)  :: MAPF_t(IA,JA,2,4)
  real(RP), intent(in), optional :: FUm(KA,IA,JA)
  real(RP), intent(in), optional :: FVm(KA,IA,JA)

  real(RP) :: mx(KA,IA,JA), my(KA,IA,JA), tx(KA,IA,JA), ty(KA,IA,JA)
  real(RP) :: fum_l(KA,IA,JA), fvm_l(KA,IA,JA)
  real(RP) :: mz(KA), valW(KA), fz(KA)
  integer  :: k, i, j

  mx(:,:,:) = 0.0_RP
  my(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS-1, IE
  do k = KS, KE
     mx(k,i,j) = GSQRT(k,i,j,I_UYZ) * FU(k,i,j) / MAPF_t(i,j,2,I_UY)
  end do
  end do
  end do
  do j = JS-1, JE
  do i = IS, IE
  do k = KS, KE
     my(k,i,j) = GSQRT(k,i,j,I_XVZ) * FV(k,i,j) / MAPF_t(i,j,1,I_XV)
  end do
  end do
  end do
  call ATMOS_DYN_FVM_fluxMFX_XYZ( tx, mx, POTT, ZERO, CDZ, IS, IE, JS, JE, .true. )
  call ATMOS_DYN_FVM_fluxMFY_XYZ( ty, my, POTT, ZERO, CDZ, IS, IE, JS, JE, .true. )
  ! The horizontal flux routines return asynchronously, including their copyout.
  !$acc wait

  fum_l(:,:,:) = FU(:,:,:)
  fvm_l(:,:,:) = FV(:,:,:)
  if ( present(FUm) ) fum_l(:,:,:) = FUm(:,:,:)
  if ( present(FVm) ) fvm_l(:,:,:) = FVm(:,:,:)
  do j = JS, JE
  do i = IS, IE
     mz(:) = 0.0_RP
     do k = KS, KE-1
        mz(k) = J33G * FW(k,i,j) / ( MAPF_t(i,j,1,I_XY) * MAPF_t(i,j,2,I_XY) ) &
              + hivi_test_fm( fum_l, fvm_l, k, i, j, J13G_l, J23G_l, MAPF_t )
     end do
     call ATMOS_DYN_FVM_flux_valueW_Z( valW(:), mz(:), POTT(:,i,j), GSQRT(:,i,j,I_XYZ), CDZ )
     ! ( theta at the face - theta at the cell ) times the mass flux, at the lower and upper faces of the cell k
     do k = KS, KE
        fz(k) = 0.0_RP
        if ( k < KE ) fz(k) = fz(k) + ( valW(k  ) - POTT(k,i,j) ) * mz(k  )
        if ( k > KS ) fz(k) = fz(k) - ( valW(k-1) - POTT(k,i,j) ) * mz(k-1)
        A(k,i,j) = ( fz(k) * RCDZ(k) &
                   + ( ( tx(k,i,j) - POTT(k,i,j) * mx(k,i,j) ) - ( tx(k,i-1,j) - POTT(k,i,j) * mx(k,i-1,j) ) ) * RCDX(i) &
                   + ( ( ty(k,i,j) - POTT(k,i,j) * my(k,i,j) ) - ( ty(k,i,j-1) - POTT(k,i,j) * my(k,i,j-1) ) ) * RCDY(j) &
                   ) * MAPF_t(i,j,1,I_XY) * MAPF_t(i,j,2,I_XY) / ( GSQRT(k,i,j,I_XYZ) * POTT(k,i,j) )
     end do
  end do
  end do

end subroutine hivi_test_ath

!> The shift of the predictor of the density in the buoyancy of FVM-HIVI from the stage, dtb = dt / 2 - gamma dt,
!> of a step of hivi_call of the RK stage of time step dtrk (issue #3904)
real(RP) function hivi_dtb( dtrk )
  real(RP), intent(in) :: dtrk

  hivi_dtb = ( 0.5_RP - hivi_gamma() ) * hivi_dt( dtrk )

end function hivi_dtb

!> The rate of change of the density at constant rho*theta at the stage, KK = k_D - k_Theta / theta
!> = - ( rho / theta ) d theta / dt, of the explicit tendencies k at the stage (issue #3904), without a call of the
!> scheme: the mass flux of the momentum of the stage (FU, FV, FW; FUm, FVm as in hivi_test_ath), DENS_t, RHOT_t and
!> the numerical diffusion of the density (nd_dens, the explicit mass flux; GSQRT * nd / MAPF and
!> GSQRT * nd_z / ( MAPF(1) MAPF(2) ), as in FVM-HEVE) and of rho*theta (nd_rhot, added to its flux as GSQRT * nd,
!> without the map factors, as in FVM-HEVE):
!>   KK = DENS_t - RHOT_t / theta + Ath[ F ] + Ath[ nd_dens ] + Div[ nd_rhot ] / theta,
!> with Ath of hivi_test_ath (the potential temperature at the faces of the flux scheme; a centred scheme where
!> nd_dens /= 0) and Div the divergence of the fluxes times MAPF(1) MAPF(2) / GSQRT.
!> zf (optional; W, E, S, N): no numerical diffusion of the density through these prescribed boundary faces.
subroutine hivi_test_kk( KK, POTT, FU, FV, FW, DENS_t, RHOT_t, J13G_l, J23G_l, MAPF_t, nd_dens, nd_rhot, FUm, FVm, zf )
  real(RP), intent(out) :: KK(KA,IA,JA)
  real(RP), intent(in)  :: POTT(KA,IA,JA)
  real(RP), intent(in)  :: FU(KA,IA,JA), FV(KA,IA,JA), FW(KA,IA,JA)
  real(RP), intent(in)  :: DENS_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP), intent(in)  :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP), intent(in)  :: MAPF_t(IA,JA,2,4)
  real(RP), intent(in), optional :: nd_dens(KA,IA,JA,3)
  real(RP), intent(in), optional :: nd_rhot(KA,IA,JA,3)
  real(RP), intent(in), optional :: FUm(KA,IA,JA), FVm(KA,IA,JA)
  logical,  intent(in), optional :: zf(4)

  real(RP) :: A(KA,IA,JA), ndx(KA,IA,JA), ndy(KA,IA,JA), ndz(KA,IA,JA)
  real(RP) :: m12
  integer  :: k, i, j

  if ( present(FUm) ) then
     call hivi_test_ath( A, FU, FV, FW, POTT, J13G_l, J23G_l, MAPF_t, FUm=FUm, FVm=FVm )
  else
     call hivi_test_ath( A, FU, FV, FW, POTT, J13G_l, J23G_l, MAPF_t )
  end if
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     KK(k,i,j) = DENS_t(k,i,j) - RHOT_t(k,i,j) / POTT(k,i,j) + A(k,i,j)
  end do
  end do
  end do

  if ( present(nd_dens) ) then
     ndx(:,:,:) = nd_dens(:,:,:,XDIR)
     ndy(:,:,:) = nd_dens(:,:,:,YDIR)
     ndz(:,:,:) = 0.0_RP
     do j = 1, JA
     do i = 1, IA
     do k = KS, KE-1
        ndz(k,i,j) = GSQRT(k,i,j,I_XYW) * nd_dens(k,i,j,ZDIR) / J33G
     end do
     end do
     end do
     if ( present(zf) ) then
        if ( zf(1) ) ndx(:,IS-1,:) = 0.0_RP
        if ( zf(2) ) ndx(:,IE  ,:) = 0.0_RP
        if ( zf(3) ) ndy(:,:,JS-1) = 0.0_RP
        if ( zf(4) ) ndy(:,:,JE  ) = 0.0_RP
     end if
     call hivi_test_ath( A, ndx, ndy, ndz, POTT, J13G_l, J23G_l, MAPF_t, FUm=ZERO, FVm=ZERO )
     KK(KS:KE,IS:IE,JS:JE) = KK(KS:KE,IS:IE,JS:JE) + A(KS:KE,IS:IE,JS:JE)
  end if

  if ( present(nd_rhot) ) then
     do j = JS, JE
     do i = IS, IE
        m12 = MAPF_t(i,j,1,I_XY) * MAPF_t(i,j,2,I_XY)
        do k = KS, KE
           KK(k,i,j) = KK(k,i,j) + ( &
                ( merge( GSQRT(k  ,i,j,I_XYW) * nd_rhot(k  ,i,j,ZDIR), 0.0_RP, k < KE ) &
                - merge( GSQRT(k-1,i,j,I_XYW) * nd_rhot(k-1,i,j,ZDIR), 0.0_RP, k > KS ) ) * RCDZ(k) &
              + ( GSQRT(k,i  ,j,I_UYZ) * nd_rhot(k,i  ,j,XDIR) &
                - GSQRT(k,i-1,j,I_UYZ) * nd_rhot(k,i-1,j,XDIR) ) * RCDX(i) &
              + ( GSQRT(k,i,j  ,I_XVZ) * nd_rhot(k,i,j  ,YDIR) &
                - GSQRT(k,i,j-1,I_XVZ) * nd_rhot(k,i,j-1,YDIR) ) * RCDY(j) &
              ) * m12 / ( GSQRT(k,i,j,I_XYZ) * POTT(k,i,j) )
        end do
     end do
     end do
  end if

end subroutine hivi_test_kk

!> The relative change of the potential temperature from the stage to the implicit level of FVM-HIVI (issue #3904),
!>   Q = theta_N / theta - 1,  theta_N = RHOT0 / DENS0 - dti * theta * KK / DENS
!> (time n RHOT0, DENS0; stage DENS and theta = RHOT / DENS; KK = k_D - k_Theta / theta of the stage, hivi_test_kk or
!> from an FVM-HEVE step), in the interior, with the halo exchanged.
subroutine hivi_test_q( Q, KK, DENS_0, RHOT_0, DENS_s, POTT, dti )
  real(RP), intent(out) :: Q(KA,IA,JA)
  real(RP), intent(in)  :: KK(KA,IA,JA)
  real(RP), intent(in)  :: DENS_0(KA,IA,JA), RHOT_0(KA,IA,JA), DENS_s(KA,IA,JA), POTT(KA,IA,JA)
  real(RP), intent(in)  :: dti
  integer :: k, i, j

  Q(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     Q(k,i,j) = RHOT_0(k,i,j) / ( DENS_0(k,i,j) * POTT(k,i,j) ) - 1.0_RP - dti * KK(k,i,j) / DENS_s(k,i,j)
  end do
  end do
  end do
  call COMM_vars8( Q, 1 )
  call COMM_wait ( Q, 1 )

end subroutine hivi_test_q

!> The entropy correction of the mass fluxes of FVM-HIVI (issue #3904): the mass flux of the momentum of the stage
!> times the face average of Q (hivi_test_q), [kg/m2/s] as the returned mass flux:
!>   EX = GSQRT MOMX Q_u / MAPF(2) at (u,y,z), EY = GSQRT MOMY Q_v / MAPF(1) at (x,v,z),
!>   EZ = ( J33G MOMZ / ( MAPF(1) MAPF(2) ) + Fm[ MOMX, MOMY ] ) Q_w at (x,y,w) (k = KS..KE-1),
!> and zero at the prescribed lateral boundary faces zf (W, E, S, N; optional).
subroutine hivi_test_e( EX, EY, EZ, Q, MOMX_s, MOMY_s, MOMZ_s, J13G_l, J23G_l, MAPF_t, zf )
  real(RP), intent(out) :: EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  real(RP), intent(in)  :: Q(KA,IA,JA)
  real(RP), intent(in)  :: MOMX_s(KA,IA,JA), MOMY_s(KA,IA,JA), MOMZ_s(KA,IA,JA)
  real(RP), intent(in)  :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP), intent(in)  :: MAPF_t(IA,JA,2,4)
  logical,  intent(in), optional :: zf(4)
  integer :: k, i, j

  EX(:,:,:) = 0.0_RP
  EY(:,:,:) = 0.0_RP
  EZ(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS-1, IE
  do k = KS, KE
     EX(k,i,j) = GSQRT(k,i,j,I_UYZ) * MOMX_s(k,i,j) / MAPF_t(i,j,2,I_UY) * 0.5_RP * ( Q(k,i,j) + Q(k,i+1,j) )
  end do
  end do
  end do
  do j = JS-1, JE
  do i = IS, IE
  do k = KS, KE
     EY(k,i,j) = GSQRT(k,i,j,I_XVZ) * MOMY_s(k,i,j) / MAPF_t(i,j,1,I_XV) * 0.5_RP * ( Q(k,i,j) + Q(k,i,j+1) )
  end do
  end do
  end do
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE-1
     EZ(k,i,j) = ( J33G * MOMZ_s(k,i,j) / ( MAPF_t(i,j,1,I_XY) * MAPF_t(i,j,2,I_XY) ) &
                 + hivi_test_fm( MOMX_s, MOMY_s, k, i, j, J13G_l, J23G_l, MAPF_t ) ) &
               * 0.5_RP * ( Q(k,i,j) + Q(k+1,i,j) )
  end do
  end do
  end do
  if ( present(zf) ) then
     if ( zf(1) ) EX(:,IS-1,:) = 0.0_RP
     if ( zf(2) ) EX(:,IE  ,:) = 0.0_RP
     if ( zf(3) ) EY(:,:,JS-1) = 0.0_RP
     if ( zf(4) ) EY(:,:,JE  ) = 0.0_RP
  end if

end subroutine hivi_test_e

!> Temporal order of FVM-HIVI with the short time integrator ttype (issue #3904): a smooth moving state (periodic,
!> flat, wave number 1 in x and y, one half wave in z) is integrated to TEND with the time steps DTS (cs dt / dz at
!> most 0.18 on the grid of the module), with the solver tolerance EPSILON = 1E-13, and the order is estimated from
!> the ratio of the differences of the results of successive time steps, ( y(dt1) - y(dt2) ) / ( y(dt2) - y(dt3) )
!> (the maximum norm of each variable; 2**p for order p). With IMPLICIT_OFFCENTER = 0 the scheme is of the second
!> order (ratio about 4); with IMPLICIT_OFFCENTER = 0.5 (the control) of the first (ratio about 2).
!> Double precision only (the differences of the results are down to about 1E-6 of the fields, with KMAX = 2 to 10).
!> With tau_s (issue #4112; KMAX >= 10): the same with the Rayleigh damping of W (wdamp_coef the cosine profile of
!> ATMOS_DYN_wdamp_setup above the middle of the column, 1 / tau_s at the top) and IMPLICIT_OFFCENTER = 0: the ratio is
!> 3.6 to 4.4 for every variable; the control is the damping of develop, - wdamp_coef MOMZ of the step start in every
!> stage, emulated as the tendency MOMZ_t of the step with wdamp_coef = 0 (first order): its ratio of MOMZ (KS to
!> KE-1) is below RMAX_SPONGE_CONTROL.
subroutine check_hivi_order( ttype, tau_s )
  use scale_const, only: &
     PI => CONST_PI
  character(len=*), intent(in) :: ttype
  real(RP), intent(in), optional :: tau_s

  real(RP), parameter :: TEND = 2.0_RP
  integer,  parameter :: NDT  = 3
  real(RP), parameter :: DTS(NDT) = (/ 0.25_RP, 0.125_RP, 0.0625_RP /)
  ! the order with IMPLICIT_OFFCENTER = 0 (pass: 2 within 0.1 in the ratio 3.6 to 4.4); the control with
  ! IMPLICIT_OFFCENTER = BETA_CONTROL (first order) must be below RMAX_CONTROL
  real(RP), parameter :: RMIN = 3.6_RP, RMAX = 4.4_RP, RMAX_CONTROL = 3.0_RP
  real(RP), parameter :: BETA_CONTROL = 0.5_RP
  ! the control of the Rayleigh damping (tau_s): the damping of develop (issue #4112)
  real(RP), parameter :: RMAX_SPONGE_CONTROL = 3.0_RP
  integer,  parameter :: NV = 5
  character(len=4), parameter :: VNAME(NV) = (/ "DENS", "MOMZ", "MOMX", "MOMY", "RHOT" /)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: res(KA,IA,JA,NV,NDT)
  real(RP) :: coef_s(KA), MOMZ_t(KA,IA,JA)
  real(RP) :: fx, fy, fz, fw, pott, d1, d2, ratio(NV)
  integer  :: k, i, j, m, n, v, step, nstep
  logical  :: sponge, old_damp
  character(len=64) :: label

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( PI * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP) )
     fw = sin( PI * real(k-KS+1,RP) / real(KMAX,RP) )
     pott = 300.0_RP + 3.0_RP * real(k-KS,RP)
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * pott
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 1.E-3_RP * fx * fz )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * pott * ( 1.0_RP + 1.E-3_RP * fy * fz )
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 5.0_RP + 2.0_RP * fy )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 3.0_RP + 1.0_RP * fx )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * 0.05_RP * fx * fy * fw
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  DPRES0(:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  sponge = present(tau_s)
  if ( sponge ) call order_sponge_coef( tau_s, coef_s )
  MOMZ_t(:,:,:) = 0.0_RP

  do m = 1, 2
     ! 1: IMPLICIT_OFFCENTER = 0, 2: BETA_CONTROL (the control); with the damping (tau_s) both with
     ! IMPLICIT_OFFCENTER = 0, 2 with the damping of develop (the control)
     hivi_beta = merge( 0.0_RP, BETA_CONTROL, m == 1 .or. sponge )
     hivi_ratio = 1.0_RP
     hivi_nml_default = .false.
     hivi_eps = 1.E-13_RP
     label = "HIVI order "//trim(ttype)//" "//trim(hivi_mode_tag())
     old_damp = sponge .and. m == 2
     if ( sponge ) then
        wdamp_coef(:) = merge( 0.0_RP * coef_s(:), coef_s(:), old_damp )
        label = trim(label)//merge(" sponge develop", " sponge        ", old_damp)
     end if
     write(*,*) "Test ", trim(label)
     call hivi_dyn_setup( ttype, "FVM-HIVI" )
     call hivi_grid_apply_default( label )
     do n = 1, NDT
        DENS_e(:,:,:) = DENS_i(:,:,:)
        MOMZ_e(:,:,:) = MOMZ_i(:,:,:)
        MOMX_e(:,:,:) = MOMX_i(:,:,:)
        MOMY_e(:,:,:) = MOMY_i(:,:,:)
        RHOT_e(:,:,:) = RHOT_i(:,:,:)
        PROG_e(:,:,:,:) = 0.0_RP
        mflx_e(:,:,:,:) = 0.0_RP
        nstep = nint( TEND / DTS(n) )
        do step = 1, nstep
           ! the control: the damping of develop, - wdamp_coef MOMZ of the step start in every stage
           if ( old_damp ) then
              do j = 1, JA
              do i = 1, IA
              do k = KS, KE-1
                 MOMZ_t(k,i,j) = - coef_s(k) * MOMZ_e(k,i,j)
              end do
              end do
              end do
           end if
           call hivi_tinteg_call( label, &
                DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
                mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
                ZERO, MOMZ_t, ZERO, ZERO, ZERO,                    & ! (in)
                DPRES0, RT2P, CORIOLIS,                            & ! (in)
                num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
                .false., .false.,                                  & ! (in)
                flag_fct_along_stream,                             & ! (in)
                CDZ, FDZ, FDX, FDY,                                & ! (in)
                RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
                PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
                REF_dens_l, REF_rhot_l,                            & ! (in)
                .false., .false., .false., .false., .false.,       & ! (in)
                DTS(n), .false.                                    ) ! (in)
           ! the halos of the state, as the large step exchanges them after each short step
           call COMM_vars8( DENS_e, 1 )
           call COMM_vars8( MOMZ_e, 2 )
           call COMM_vars8( MOMX_e, 3 )
           call COMM_vars8( MOMY_e, 4 )
           call COMM_vars8( RHOT_e, 5 )
           call COMM_wait ( DENS_e, 1 )
           call COMM_wait ( MOMZ_e, 2 )
           call COMM_wait ( MOMX_e, 3 )
           call COMM_wait ( MOMY_e, 4 )
           call COMM_wait ( RHOT_e, 5 )
        end do
        res(:,:,:,1,n) = DENS_e(:,:,:)
        res(:,:,:,2,n) = MOMZ_e(:,:,:)
        res(:,:,:,3,n) = MOMX_e(:,:,:)
        res(:,:,:,4,n) = MOMY_e(:,:,:)
        res(:,:,:,5,n) = RHOT_e(:,:,:)
     end do
     do v = 1, NV
        if ( v == 2 ) then
           d1 = hivi_gmax( maxval( abs( res(KS:KE-1,IS:IE,JS:JE,v,1) - res(KS:KE-1,IS:IE,JS:JE,v,2) ) ) )
           d2 = hivi_gmax( maxval( abs( res(KS:KE-1,IS:IE,JS:JE,v,2) - res(KS:KE-1,IS:IE,JS:JE,v,3) ) ) )
        else
           d1 = hivi_gmax( maxval( abs( res(KS:KE,IS:IE,JS:JE,v,1) - res(KS:KE,IS:IE,JS:JE,v,2) ) ) )
           d2 = hivi_gmax( maxval( abs( res(KS:KE,IS:IE,JS:JE,v,2) - res(KS:KE,IS:IE,JS:JE,v,3) ) ) )
        end if
        ratio(v) = d1 / d2
        write(*,*) trim(label), " ", VNAME(v), " differences of the time steps, ratio: ", d1, d2, ratio(v)
     end do
     if ( m == 1 ) then
        do v = 1, NV
           call AssertGreaterThan(trim(label)//" "//VNAME(v)//" order (ratio)", RMIN, ratio(v))
           call AssertLessThan(trim(label)//" "//VNAME(v)//" order (ratio)", RMAX, ratio(v))
        end do
     else if ( sponge ) then
        ! the control: the damping of develop (first order) fails the criterion in MOMZ
        call AssertLessThan(trim(label)//" control: order of MOMZ (ratio)", RMAX_SPONGE_CONTROL, ratio(2))
     else
        ! the control: the first order with the off-centring fails the criterion
        call AssertLessThan(trim(label)//" control: order (largest ratio)", RMAX_CONTROL, maxval( ratio(:) ))
     end if
  end do

  hivi_eps = 0.0_RP
  hivi_beta = HIVI_BETA_DEFAULT
  hivi_ratio = 1.0_RP
  hivi_nml_default = .true.
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call hivi_grid_apply_default( "HIVI order restored" )

end subroutine check_hivi_order

!> The Rayleigh damping of W of the order checks with tau_s (issue #4112): the profile of ATMOS_DYN_wdamp_setup,
!> 1 / tau_s times 0.5 ( 1 - cos( pi ( FZ(k) - h ) / ( FZ(KE) - h ) ) ) above h, the face in the middle of the column
!> (FZ(KS-1+KMAX/2)); zero below
subroutine order_sponge_coef( tau_s, coef )
  use scale_const, only: &
     PI => CONST_PI
  real(RP), intent(in)  :: tau_s
  real(RP), intent(out) :: coef(KA)
  real(RP) :: h
  integer  :: k
  h = FZ(KS-1+KMAX/2)
  coef(:) = 0.0_RP
  do k = KS, KE
     if ( FZ(k) > h ) coef(k) = 0.5_RP * ( 1.0_RP - cos( PI * ( FZ(k) - h ) / ( FZ(KE) - h ) ) ) / tau_s
  end do
end subroutine order_sponge_coef

!> The base state of the wave tests of FVM-HIVI (check_hivi_entropy_wave, check_hivi_beta_gravity): potential
!> temperature theta0 = 300 K exp( Nbv**2 z / g ) (uniform for Nbv = 0), the Exner function integrated
!> hydrostatically from 1 at z = 0, the density, and RT2P = ( cp / cv ) Rd Exner, the linearised pressure of
!> rho*theta; the reference state is this base state, so that the state at rest is balanced. c2 is the square of the
!> sound speed, RT2P theta0
subroutine hivi_wave_base( Nbv, pott0, REF_dens_l, REF_rhot_l, RT2P, c2 )
  use scale_const, only: &
     GRAV  => CONST_GRAV,  &
     Rdry  => CONST_Rdry,  &
     CPdry => CONST_CPdry, &
     CVdry => CONST_CVdry, &
     PRE00 => CONST_PRE00
  real(RP), intent(in)  :: Nbv
  real(RP), intent(out) :: pott0(KA), REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA), RT2P(KA,IA,JA), c2(KA)
  real(RP) :: exner(KA), dens(KA)
  integer  :: k

  do k = 1, KA
     pott0(k) = 300.0_RP * exp( Nbv**2 * CZ(k) / GRAV )
  end do
  exner(1) = 1.0_RP - GRAV * CZ(1) / ( CPdry * pott0(1) )
  do k = 2, KA
     exner(k) = exner(k-1) - GRAV * ( CZ(k) - CZ(k-1) ) / ( CPdry * 0.5_RP * ( pott0(k) + pott0(k-1) ) )
  end do
  do k = 1, KA
     dens(k) = PRE00 * exner(k)**( CPdry / Rdry ) / ( Rdry * exner(k) * pott0(k) )
     c2(k) = CPdry / CVdry * Rdry * exner(k) * pott0(k)
     REF_dens_l(k,:,:) = dens(k)
     REF_rhot_l(k,:,:) = dens(k) * pott0(k)
     RT2P(k,:,:) = CPdry / CVdry * Rdry * exner(k)
  end do

  return
end subroutine hivi_wave_base

!> Advection of an entropy wave by FVM-HIVI (issue #3904; double precision, periodic): neutral (uniform theta0),
!> uniform flow U along x at the advective Courant number 0.6, uniform rho*theta (no pressure perturbation), theta'
!> sinusoidal in x with a wavelength of 5 cells (IMAXG/5 waves; skipped unless IMAXG is a multiple of 5) and uniform
!> in y and z, rho' = - rho theta' / theta.
!> theta' is advected at the stage by the face theta of the stage (the explicit Theta flux, issue #3904), so its phase
!> speed and amplitude are those of the RK integrator applied to CD4 advection, P(z) per step with z = -i k_eff U dt
!> (k_eff of CD4), and do not depend on IMPLICIT_OFFCENTER; the mass flux and its entropy correction enter rho and
!> Theta alike and cancel in theta' (linearly). theta' at the end (NSTEP steps) is projected on the wave of the global
!> grid: the phase-speed error relative to the semi-discrete CD4 speed, err = - arg( c1 / c0 exp( i k_eff U T ) ) /
!> ( k_eff U T ), and the amplitude A = |c1 / c0|. Pass: |err - err_RK| <= BAND |err_TR - err_RK| (the trapezoid
!> prediction err_TR, that of theta faces at the implicit level, is thereby 1 / BAND = 5 bands away),
!> |A - A_RK| <= BAND |1 - A_RK|, and A with IMPLICIT_OFFCENTER = 0.02 equal to A with 0 within
!> BAND |1 - A_RK|. Measured: the scheme within 1E-8 of the distance and 1E-5 of 1 - A_RK; the control (a mutation of
!> the scheme, doc/run-dyn-hivi-massflux.md), the face theta at the implicit level (no entropy correction),
!> at 1.03 to 1.11 of
!> the distance (5.2 to 5.5 bands), as the linear model of the scheme gives. The entropy correction of the mass flux
!> cancels in theta' and is not seen here (the oracles of check_hivi_heve and check_hivi_identity guard it). rho' is
!> not judged: it carries the acoustic transient of the start
subroutine check_hivi_entropy_wave( ttype )
  use scale_const, only: &
     PI => CONST_PI
  character(len=*), intent(in) :: ttype

  real(RP), parameter :: U0    = 20.0_RP  ! flow [m/s]
  real(RP), parameter :: CFL   = 0.6_RP   ! advective Courant number
  integer,  parameter :: NL    = 5        ! wavelength [cells]
  integer,  parameter :: NSTEP = 17       ! about two wavelengths of travel
  real(RP), parameter :: AMP   = 1.E-3_RP ! amplitude of theta' [K] (the nonlinear terms are below 1E-4 of the phase)
  real(RP), parameter :: BAND  = 0.2_RP
  integer,  parameter :: NMODE = 2
  real(RP), parameter :: MODE_BETA(NMODE) = (/ 0.0_RP, 0.02_RP /)

  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA), RT2P(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), DDIV(KA,IA,JA), num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: pott0(KA), c2(KA)
  real(RP) :: dx, dt, kw, keff, kudt, cr(2), ci(2)
  real(RP) :: err, err_rk, err_tr, amp_rk, amp_m(NMODE)
  complex(RP) :: z, p_rk, p_tr, r
  integer  :: k, i, j, m, step, nwave
  character(len=64) :: label

  if ( mod( IMAXG, NL ) /= 0 ) then
     write(*,*) "HIVI entropy wave "//trim(ttype)//": skipped (IMAXG is not a multiple of the wavelength in cells)"
     return
  end if

  dx    = CDX(IS)
  dt    = CFL * dx / U0
  nwave = IMAXG / NL
  kw    = 2.0_RP * PI / ( NL * dx )
  keff  = ( 8.0_RP * sin( kw * dx ) - sin( 2.0_RP * kw * dx ) ) / ( 6.0_RP * dx )
  kudt  = keff * U0 * dt

  ! the predictions: one step of the RK integrator and of the trapezoid rule applied to dq/dt = z q / dt
  z = cmplx( 0.0_RP, - kudt, kind=RP )
  select case ( ttype )
  case ( "RK4" )
     p_rk = 1.0_RP + z + z**2 / 2.0_RP + z**3 / 6.0_RP + z**4 / 24.0_RP
  case ( "RK3", "RK3WS2002" )
     p_rk = 1.0_RP + z + z**2 / 2.0_RP + z**3 / 6.0_RP
  case default
     error stop 'check_hivi_entropy_wave: no prediction for this integrator'
  end select
  p_tr = ( 1.0_RP + 0.5_RP * z ) / ( 1.0_RP - 0.5_RP * z )
  err_rk = - atan2( aimag(p_rk), real(p_rk,RP) ) / kudt - 1.0_RP
  err_tr = - atan2( aimag(p_tr), real(p_tr,RP) ) / kudt - 1.0_RP
  amp_rk = abs( p_rk )**NSTEP

  call hivi_wave_base( 0.0_RP, pott0, REF_dens_l, REF_rhot_l, RT2P, c2 )
  DPRES0(:,:,:) = 0.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  do m = 1, NMODE
     hivi_beta = MODE_BETA(m)
     hivi_ratio = 1.0_RP
     hivi_nml_default = .false.
     hivi_eps = 1.E-13_RP
     label = "HIVI entropy wave "//trim(ttype)//" "//trim(hivi_mode_tag())
     write(*,*) "Test ", trim(label)
     call hivi_dyn_setup( ttype, "FVM-HIVI" )
     call hivi_grid_apply_default( label )

     do j = 1, JA
     do i = 1, IA
     do k = 1, KA
        DENS_e(k,i,j) = REF_rhot_l(k,i,j) / ( pott0(k) + wave( hivi_ig(i) ) )
        RHOT_e(k,i,j) = REF_rhot_l(k,i,j)
        MOMX_e(k,i,j) = U0 * 0.5_RP * REF_rhot_l(k,i,j) &
                      * ( 1.0_RP / ( pott0(k) + wave( hivi_ig(i) ) ) + 1.0_RP / ( pott0(k) + wave( hivi_ig(i)+1 ) ) )
     end do
     end do
     end do
     MOMY_e(:,:,:) = 0.0_RP
     MOMZ_e(:,:,:) = 0.0_RP
     PROG_e(:,:,:,:) = 0.0_RP
     mflx_e(:,:,:,:) = 0.0_RP
     call project( cr(1), ci(1) )

     do step = 1, NSTEP
        call hivi_tinteg_call( label, &
             DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
             mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
             ZERO, ZERO, ZERO, ZERO, ZERO,                      & ! (in)
             DPRES0, RT2P, CORIOLIS,                            & ! (in)
             num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
             .false., .false.,                                  & ! (in)
             flag_fct_along_stream,                             & ! (in)
             CDZ, FDZ, FDX, FDY,                                & ! (in)
             RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
             PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
             REF_dens_l, REF_rhot_l,                            & ! (in)
             .false., .false., .false., .false., .false.,       & ! (in)
             dt, .false.                                        ) ! (in)
        call COMM_vars8( DENS_e, 1 )
        call COMM_vars8( MOMZ_e, 2 )
        call COMM_vars8( MOMX_e, 3 )
        call COMM_vars8( MOMY_e, 4 )
        call COMM_vars8( RHOT_e, 5 )
        call COMM_wait ( DENS_e, 1 )
        call COMM_wait ( MOMZ_e, 2 )
        call COMM_wait ( MOMX_e, 3 )
        call COMM_wait ( MOMY_e, 4 )
        call COMM_wait ( RHOT_e, 5 )
     end do
     call project( cr(2), ci(2) )

     ! c1 / c0, then the phase relative to the semi-discrete advection over the time NSTEP dt
     r = cmplx( cr(2), ci(2), kind=RP ) / cmplx( cr(1), ci(1), kind=RP ) &
       * exp( cmplx( 0.0_RP, kudt * NSTEP, kind=RP ) )
     err = - atan2( aimag(r), real(r,RP) ) / ( kudt * NSTEP )
     amp_m(m) = abs( r )
     write(*,*) trim(label), " theta' phase-speed error, RK, trapezoid: ", err, err_rk, err_tr, &
                " (", abs( err - err_rk ) / abs( err_tr - err_rk ), " of the distance)"
     write(*,*) trim(label), " theta' amplitude, RK: ", amp_m(m), amp_rk, &
                " (", abs( amp_m(m) - amp_rk ) / abs( 1.0_RP - amp_rk ), " of 1 - A_RK)"
     call AssertLessThan(trim(label)//" theta' phase speed (RK prediction)", &
                         BAND * abs( err_tr - err_rk ), abs( err - err_rk ))
     call AssertLessThan(trim(label)//" theta' amplitude (RK prediction)", &
                         BAND * abs( 1.0_RP - amp_rk ), abs( amp_m(m) - amp_rk ))
  end do
  write(*,*) "HIVI entropy wave ", trim(ttype), " theta' amplitude, beta 0.02 / 0: ", amp_m(2) / amp_m(1), &
             " (", abs( amp_m(2) - amp_m(1) ) / abs( 1.0_RP - amp_rk ), " of 1 - A_RK)"
  call AssertLessThan("HIVI entropy wave "//trim(ttype)//" theta' amplitude independent of IMPLICIT_OFFCENTER", &
                      BAND * abs( 1.0_RP - amp_rk ), abs( amp_m(2) - amp_m(1) ))

  hivi_eps = 0.0_RP
  hivi_beta = HIVI_BETA_DEFAULT
  hivi_ratio = 1.0_RP
  hivi_nml_default = .true.
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call hivi_grid_apply_default( "HIVI entropy wave restored" )

contains

  !> theta' of the global x index ig (cell centre), periodic
  real(RP) function wave( ig )
    integer, intent(in) :: ig
    wave = AMP * sin( 2.0_RP * PI * real( nwave * ( ig - 1 ), RP ) / real( IMAXG, RP ) + 0.3_RP )
  end function wave

  !> projection of theta' of the interior on exp( - i kw x ) (sum over the processes)
  subroutine project( pr, pi_ )
    real(RP), intent(out) :: pr, pi_
    real(DP) :: sr, si
    real(RP) :: ph, th
    sr = 0.0_DP; si = 0.0_DP
    do j = JS, JE
    do i = IS, IE
       ph = 2.0_RP * PI * real( nwave * ( hivi_ig(i) - 1 ), RP ) / real( IMAXG, RP )
       do k = KS, KE
          th = RHOT_e(k,i,j) / DENS_e(k,i,j) - pott0(k)
          sr = sr + th * cos( ph )
          si = si - th * sin( ph )
       end do
    end do
    end do
    pr = hivi_gsum( sr )
    pi_ = hivi_gsum( si )
  end subroutine project

end subroutine check_hivi_entropy_wave

!> Independence of the gravity modes of IMPLICIT_OFFCENTER in FVM-HIVI (issue #3904; double precision, periodic,
!> KMAX >= 10): stratified (Brunt-Vaisala frequency NBV), uniform flow U along x (advective Courant number 0.4), the
!> base state as reference, and theta' = AMP cos( 2 pi x / Lx ) sin( pi z / H ) (the wavelength the domain, the
!> lowest vertical mode), p' = 0 and no velocity perturbation. The buoyancy of the scheme (the stage with the shift
!> dtb = ( 1/2 - gamma ) dt of its predictor) makes the gravity modes independent of IMPLICIT_OFFCENTER to first
!> order, which acts on the acoustic modes only; the buoyancy predictor at the implicit level (gamma dt), without
!> the shift or with the shift of the opposite sign damps or amplifies them in proportion to IMPLICIT_OFFCENTER.
!> Measured: the perturbation energy E = sum rho0 ( u'**2 + w'**2 + ( g / N )**2 ( theta' / theta0 )**2 ) / 2 +
!> p'**2 / ( 2 rho0 c**2 ) averaged over the last NW steps (about one period of the gravity mode, which removes the
!> oscillation of its partition), with IMPLICIT_OFFCENTER = 0.3 and 0. Pass: S_E = | ln( E(0.3) / E(0) ) | <= SE_MAX;
!> and the in-job control S_p = | p'(0.3) - p'(0) | / | p'(0) | >= 10 S_E at the end (the test sees the
!> off-centring). Calibration (a linear model of the scheme, then the scheme and its mutations,
!> doc/run-dyn-hivi-massflux.md): S_E of the scheme 1.0E-3 to 1.2E-3 (2x2 processes, IMAXG = 20), 1.7E-3 to 2.1E-3
!> (one process, IMAXG = 10); of the buoyancy predictor at gamma dt, dtb = 0, dtb of the opposite sign and
!> dtb = gamma dt 3.6E-2 to 1.3E-1 (2x2) and 3.5E-2 to 5.7E-1 (one process), at least 17 times the scheme. Without the oscillation
!> of the partition of the energy removed by the average, or with theta' in place of the energy, the scheme and the
!> controls are not separated (the initial state excites acoustic modes, which the off-centring damps)
subroutine check_hivi_beta_gravity( ttype )
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV
  character(len=*), intent(in) :: ttype

  real(RP), parameter :: NBV    = 0.01_RP  ! Brunt-Vaisala frequency [1/s]
  real(RP), parameter :: U0     = 20.0_RP  ! flow [m/s]
  real(RP), parameter :: CFL    = 0.4_RP   ! advective Courant number
  integer,  parameter :: NSTEP  = 180      ! 1800 s with dt = 10 s (about two periods of the gravity mode)
  integer,  parameter :: NW     = 90       ! steps of the average of the energy (about one period)
  real(RP), parameter :: AMP    = 1.E-2_RP ! amplitude of theta' [K]
  real(RP), parameter :: SE_MAX = 1.E-2_RP
  integer,  parameter :: NMODE  = 2
  real(RP), parameter :: MODE_BETA(NMODE) = (/ 0.0_RP, 0.3_RP /)

  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA), RT2P(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), DDIV(KA,IA,JA), num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: pott0(KA), c2(KA)
  real(RP) :: pend(KA,IA,JA,NMODE)
  real(RP) :: dx, dt, h, th, emean(NMODE), se, sp, d1, d2
  real(RP) :: e
  integer  :: k, i, j, m, step
  character(len=64) :: label

  dx = CDX(IS)
  dt = CFL * dx / U0
  h  = FZ(KE) - FZ(KS-1)

  call hivi_wave_base( NBV, pott0, REF_dens_l, REF_rhot_l, RT2P, c2 )
  DPRES0(:,:,:) = 0.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  do m = 1, NMODE
     hivi_beta = MODE_BETA(m)
     hivi_ratio = 1.0_RP
     hivi_nml_default = .false.
     hivi_eps = 1.E-13_RP
     label = "HIVI beta gravity "//trim(ttype)//" "//trim(hivi_mode_tag())
     write(*,*) "Test ", trim(label)
     call hivi_dyn_setup( ttype, "FVM-HIVI" )
     call hivi_grid_apply_default( label )

     do j = 1, JA
     do i = 1, IA
     do k = 1, KA
        th = AMP * cos( 2.0_RP * PI * ( real(hivi_ig(i),RP) - 0.5_RP ) / real(IMAXG,RP) ) &
           * sin( PI * ( CZ(k) - FZ(KS-1) ) / h )
        if ( k < KS .or. k > KE ) th = 0.0_RP
        DENS_e(k,i,j) = REF_rhot_l(k,i,j) / ( pott0(k) + th )
        RHOT_e(k,i,j) = REF_rhot_l(k,i,j)
     end do
     end do
     end do
     do j = 1, JA
     do i = 1, IA-1
     do k = 1, KA
        MOMX_e(k,i,j) = U0 * 0.5_RP * ( DENS_e(k,i,j) + DENS_e(k,i+1,j) )
     end do
     end do
     end do
     MOMX_e(:,IA,:) = U0 * DENS_e(:,IA,:)
     MOMY_e(:,:,:) = 0.0_RP
     MOMZ_e(:,:,:) = 0.0_RP
     PROG_e(:,:,:,:) = 0.0_RP
     mflx_e(:,:,:,:) = 0.0_RP
     call COMM_vars8( MOMX_e, 3 )
     call COMM_wait ( MOMX_e, 3 )

     emean(m) = 0.0_RP
     do step = 1, NSTEP
        call hivi_tinteg_call( label, &
             DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
             mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
             ZERO, ZERO, ZERO, ZERO, ZERO,                      & ! (in)
             DPRES0, RT2P, CORIOLIS,                            & ! (in)
             num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
             .false., .false.,                                  & ! (in)
             flag_fct_along_stream,                             & ! (in)
             CDZ, FDZ, FDX, FDY,                                & ! (in)
             RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
             PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
             REF_dens_l, REF_rhot_l,                            & ! (in)
             .false., .false., .false., .false., .false.,       & ! (in)
             dt, .false.                                        ) ! (in)
        call COMM_vars8( DENS_e, 1 )
        call COMM_vars8( MOMZ_e, 2 )
        call COMM_vars8( MOMX_e, 3 )
        call COMM_vars8( MOMY_e, 4 )
        call COMM_vars8( RHOT_e, 5 )
        call COMM_wait ( DENS_e, 1 )
        call COMM_wait ( MOMZ_e, 2 )
        call COMM_wait ( MOMX_e, 3 )
        call COMM_wait ( MOMY_e, 4 )
        call COMM_wait ( RHOT_e, 5 )
        if ( step > NSTEP - NW ) then
           call energy( e )
           emean(m) = emean(m) + e / NW
        end if
     end do
     pend(:,:,:,m) = RT2P(:,:,:) * ( RHOT_e(:,:,:) - REF_rhot_l(:,:,:) )
     write(*,*) trim(label), " mean perturbation energy of the last steps: ", emean(m)
  end do

  se = abs( log( emean(2) / emean(1) ) )
  d1 = hivi_gsum( real( sum( ( pend(KS:KE,IS:IE,JS:JE,2) - pend(KS:KE,IS:IE,JS:JE,1) )**2 ), DP ) )
  d2 = hivi_gsum( real( sum( pend(KS:KE,IS:IE,JS:JE,1)**2 ), DP ) )
  sp = sqrt( d1 / d2 )
  label = "HIVI beta gravity "//trim(ttype)
  write(*,*) trim(label), " S_E (energy, IMPLICIT_OFFCENTER 0.3 vs 0), S_p (pressure): ", se, sp
  call AssertLessThan(trim(label)//" S_E (gravity modes independent of IMPLICIT_OFFCENTER)", SE_MAX, se)
  call AssertGreaterThan(trim(label)//" control: S_p >= 10 S_E (the off-centring is seen)", 10.0_RP * se, sp)

  hivi_eps = 0.0_RP
  hivi_beta = HIVI_BETA_DEFAULT
  hivi_ratio = 1.0_RP
  hivi_nml_default = .true.
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call hivi_grid_apply_default( "HIVI beta gravity restored" )

contains

  !> the perturbation energy of the interior (sum over the processes)
  subroutine energy( etot )
    real(RP), intent(out) :: etot
    real(DP) :: s
    real(RP) :: u, w, t, p
    s = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       u = MOMX_e(k,i,j) / ( 0.5_RP * ( DENS_e(k,i,j) + DENS_e(k,i+1,j) ) ) - U0
       t = RHOT_e(k,i,j) / DENS_e(k,i,j) - pott0(k)
       p = RT2P(k,i,j) * ( RHOT_e(k,i,j) - REF_rhot_l(k,i,j) )
       s = s + 0.5_RP * REF_dens_l(k,i,j) * ( u**2 + ( MOMY_e(k,i,j) / DENS_e(k,i,j) )**2 &
                                            + ( GRAV / NBV * t / pott0(k) )**2 ) &
             + 0.5_RP * p**2 / ( REF_dens_l(k,i,j) * c2(k) )
       if ( k < KE ) then
          w = MOMZ_e(k,i,j) / ( 0.5_RP * ( DENS_e(k,i,j) + DENS_e(k+1,i,j) ) )
          s = s + 0.5_RP * REF_dens_l(k,i,j) * w**2
       end if
    end do
    end do
    end do
    etot = hivi_gsum( s )
  end subroutine energy

end subroutine check_hivi_beta_gravity

!> One RK4 short step of FVM-HIVI from a non-uniform state: the result must be finite and bounded,
!> and the totals of density and rho*theta must be conserved (periodic domain).
!> With mapf (map factors of hivi_mapf_set), the totals are those over the volume of the cells, GSQRT / ( MAPF(1) MAPF(2) ).
!> The RK stage arrays are reset to UNDEF, so that a boundary value not set by the short step
!> (e.g. MOMZ_RK at KE) is read in the next stage.
subroutine check_hivi_rk4( mapf_on, ncall, niter_total, niter_max, nwarn, tres_max, niter_last, tres_last, rho_last )
  use, intrinsic :: iso_fortran_env, only: &
     int64
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_tstep_short_fvm_hivi, only: &
     ATMOS_DYN_Tstep_short_fvm_hivi_get_stats

  real(RP), parameter :: POTT = 300.0_RP
  real(RP), parameter :: dt   = 1.0_RP

  real(RP) :: DENS_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: fx, fy, fz, vmax
  logical, intent(in), optional :: mapf_on ! map factors (hivi_mapf_set)
  ! statistics of the linear solver in the step (ATMOS_DYN_Tstep_short_fvm_hivi_get_stats; reset by the setup)
  integer(int64), intent(out), optional :: ncall, niter_total
  integer,        intent(out), optional :: niter_max, nwarn
  real(DP),       intent(out), optional :: tres_max
  integer,        intent(out), optional :: niter_last           ! of the last call (the last stage)
  real(DP),       intent(out), optional :: tres_last, rho_last  !
  integer(int64) :: ncall_l, niter_total_l
  integer        :: niter_max_l, nwarn_l, niter_last_l
  real(DP)       :: tres_max_l, tres_last_l, rho_last_l
  real(RP) :: MAPF_l(IA,JA,2,4), VOL(KA,IA,JA)
  character(len=16) :: lab
  logical  :: l_mapf
  integer  :: k, i, j

  l_mapf = .false.; if ( present(mapf_on) ) l_mapf = mapf_on
  lab = "HIVI RK4"
  if ( l_mapf ) lab = "HIVI RK4 MAPF"
  write(*,*) "Test ", trim(lab)
  MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  ! the RK stage arrays are reset to UNDEF; before hivi_mapf_set, as the setup sets the metric up with MAPF
  call hivi_dyn_setup( "RK4", "FVM-HIVI" )
  if ( l_mapf ) call hivi_mapf_set( MAPF_l )
  call hivi_grid_apply( trim(lab), GSQRT, MAPF_l, J13G, J23G, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     VOL(k,i,j) = GSQRT(k,i,j,I_XYZ) / ( MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY) )
  end do
  end do
  end do

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( PI * real(k,RP) / real(KA,RP) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * POTT
     DENS_e(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_e(k,i,j) = DENS_e(k,i,j) * POTT * ( 1.0_RP + 0.001_RP * fy * fz )
     MOMX_e(k,i,j) = DENS_e(k,i,j) * ( 2.0_RP + 1.0_RP * fx )
     MOMY_e(k,i,j) = DENS_e(k,i,j) * ( -1.0_RP + 1.0_RP * fy )
     MOMZ_e(k,i,j) = DENS_e(k,i,j) * 0.1_RP * fx * fy
  end do
  end do
  end do
  MOMZ_e(   1:KS-1,:,:) = 0.0_RP
  MOMZ_e(KE  :KA  ,:,:) = 0.0_RP
  PROG_e(:,:,:,:) = 0.0_RP
  DENS_i(:,:,:) = DENS_e(:,:,:)
  RHOT_i(:,:,:) = RHOT_e(:,:,:)

  DPRES0  (:,:,:)     = 0.0_RP
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP
  mflx_e(:,:,:,:) = 0.0_RP

  call hivi_tinteg_call( trim(lab), &
       DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
       mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp,       & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF_l,              & ! (in)
       REF_dens_l, REF_rhot_l,                            & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .false.                                        ) ! (in)

  ! before the setup below, which resets them
  call ATMOS_DYN_Tstep_short_fvm_hivi_get_stats( ncall_l, niter_total_l, niter_max_l, nwarn_l, tres_max_l, &
                                                 niter_last_l, tres_last_l, rho_last_l )
  if ( present(ncall) )       ncall       = ncall_l
  if ( present(niter_total) ) niter_total = niter_total_l
  if ( present(niter_max) )   niter_max   = niter_max_l
  if ( present(nwarn) )       nwarn       = nwarn_l
  if ( present(tres_max) )    tres_max    = tres_max_l
  if ( present(niter_last) )  niter_last  = niter_last_l
  if ( present(tres_last) )   tres_last   = tres_last_l
  if ( present(rho_last) )    rho_last    = rho_last_l

  ! the metric is set up again with MAPF (no hivi_mapf_restore needed)
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call hivi_grid_apply_default( trim(lab)//" restored" )

  call AssertEqual(trim(lab)//" finite density", .true., all(ieee_is_finite(DENS_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(lab)//" finite MOMZ", .true., all(ieee_is_finite(MOMZ_e(KS:KE-1,IS:IE,JS:JE))))
  call AssertEqual(trim(lab)//" finite MOMX", .true., all(ieee_is_finite(MOMX_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(lab)//" finite MOMY", .true., all(ieee_is_finite(MOMY_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(lab)//" finite RHOT", .true., all(ieee_is_finite(RHOT_e(KS:KE,IS:IE,JS:JE))))

  ! bounded: the initial momentum is at most 3.6 kg/m2/s and the density deviation 1.5 %
  vmax = hivi_gmax( max( maxval(abs(MOMZ_e(KS:KE-1,IS:IE,JS:JE))), &
                         maxval(abs(MOMX_e(KS:KE,IS:IE,JS:JE))),   &
                         maxval(abs(MOMY_e(KS:KE,IS:IE,JS:JE)))    ) )
  write(*,*) trim(lab), " max |momentum|: ", vmax
  call AssertLessThan(trim(lab)//" bounded momentum", 10.0_RP, vmax)
  vmax = hivi_gmax( maxval(abs(DENS_e(KS:KE,IS:IE,JS:JE)/DENS_i(KS:KE,IS:IE,JS:JE)-1.0_RP)) )
  write(*,*) trim(lab), " max relative density change: ", vmax
  call AssertLessThan(trim(lab)//" bounded density", 0.1_RP, vmax)

  call check_global_conservation( trim(lab)//" DENS", DENS_i, DENS_e, VOL )
  call check_global_conservation( trim(lab)//" RHOT", RHOT_i, RHOT_e, VOL )

end subroutine check_hivi_rk4

!> Statistics of the linear solver of FVM-HIVI (ATMOS_DYN_Tstep_short_fvm_hivi_get_stats) in one RK4 step
!> of check_hivi_rk4: four calls (one per stage), at least one iteration in each, no warning, a true residual within
!> the bound of the silent acceptance, the values of the last call (the last stage) within the statistics,
!> and the same statistics in a second identical run.
subroutine check_hivi_stats
  use, intrinsic :: iso_fortran_env, only: &
     int64
  integer(int64) :: ncall(2), niter_total(2)
  integer        :: niter_max(2), nwarn(2)
  real(DP)       :: tres_max(2)
  integer        :: niter_last(2)
  real(DP)       :: tres_last(2), rho_last(2)
  integer        :: n

  do n = 1, 2
     call check_hivi_rk4( ncall=ncall(n), niter_total=niter_total(n), niter_max=niter_max(n), nwarn=nwarn(n), &
                          tres_max=tres_max(n), niter_last=niter_last(n), tres_last=tres_last(n), rho_last=rho_last(n) )
     write(*,*) "HIVI solver statistics (calls, iterations total and max, warnings, residual): ", &
                ncall(n), niter_total(n), niter_max(n), nwarn(n), tres_max(n)
     write(*,*) "HIVI solver last call (iterations, residual, floor): ", niter_last(n), tres_last(n), rho_last(n)
  end do

  ! (dc_test has no 64-bit integers; the counts of one step are small)
  call AssertEqual("HIVI solver calls", 4, int(ncall(1)))
  call AssertGreaterThan("HIVI solver iterations >= calls", int(ncall(1))-1, int(niter_total(1)))
  call AssertGreaterThan("HIVI solver max iterations", 0, niter_max(1))
  call AssertGreaterThan("HIVI solver total >= max iterations", niter_max(1)-1, int(niter_total(1)))
  call AssertEqual("HIVI solver warnings", 0, nwarn(1))
  ! the silent bound is at least SOLVER_ACCEPT (10) times epsilon (1E-10 in DP, 1E-6 in SP)
  call AssertLessThan("HIVI solver residual", merge( 1.0E-8_DP, 1.0E-4_DP, RP == DP ), tres_max(1))
  ! the last call: within the statistics, a positive floor (the state is not at rest)
  call AssertGreaterThan("HIVI solver last iterations", 0, niter_last(1))
  call AssertLessThan("HIVI solver last iterations <= max", niter_max(1)+1, niter_last(1))
  call AssertEqual("HIVI solver last residual <= max", .true., tres_last(1) <= tres_max(1))
  call AssertGreaterThan("HIVI solver last floor", 0.0_DP, rho_last(1))

  call AssertEqual("HIVI solver calls reproducible", int(ncall(1)), int(ncall(2)))
  call AssertEqual("HIVI solver iterations reproducible", int(niter_total(1)), int(niter_total(2)))
  call AssertEqual("HIVI solver max iterations reproducible", niter_max(1), niter_max(2))
  call AssertEqual("HIVI solver warnings reproducible", nwarn(1), nwarn(2))
  call AssertEqual("HIVI solver last iterations reproducible", niter_last(1), niter_last(2))

end subroutine check_hivi_stats

!> A state at rest that equals the reference state must stay unchanged (B = 0, zero residual).
subroutine check_hivi_rest
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     VOL_XYZ

  real(RP), parameter :: POTT = 300.0_RP
  real(RP), parameter :: dt   = 1.0_RP

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  ! DENS and RHOT of the scheme in the new variables (hivi_call), and the inputs converted as the adapter does
  real(RP) :: DENS_u(KA,IA,JA), RHOT_u(KA,IA,JA), DENS_n(KA,IA,JA), RHOT_n(KA,IA,JA)
  integer  :: k

  write(*,*) "Test HIVI rest"

  do k = 1, KA
     DENS_i(k,:,:) = 1.2_RP - 0.01_RP * real(k,RP)
  end do
  RHOT_i(:,:,:) = DENS_i(:,:,:) * POTT
  MOMZ_i(:,:,:) = 0.0_RP
  MOMX_i(:,:,:) = 0.0_RP
  MOMY_i(:,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP

  DPRES0  (:,:,:)     = 0.0_RP
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP
  mflx_r(:,:,:,:) = 0.0_RP

  call hivi_call( "HIVI rest", &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, ZERO,                      & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
       DENS_i, RHOT_i,                                    & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .true., .false.,                               & ! (in)
       DENS_u = DENS_u, RHOT_u = RHOT_u                   ) ! (out)

  ! exactly unchanged in the variables of the scheme (the round trip of the conversion is not exact)
  DENS_n(:,:,:) = VOL_XYZ(:,:,:) * DENS_i(:,:,:)
  RHOT_n(:,:,:) = VOL_XYZ(:,:,:) * RHOT_i(:,:,:)
  call AssertEqual("HIVI rest DENS", DENS_n(KS:KE,IS:IE,JS:JE), DENS_u(KS:KE,IS:IE,JS:JE))
  call AssertEqual("HIVI rest RHOT", RHOT_n(KS:KE,IS:IE,JS:JE), RHOT_u(KS:KE,IS:IE,JS:JE))
  call AssertEqual("HIVI rest MOMZ", ZERO(KS:KE-1,IS:IE,JS:JE), MOMZ_r(KS:KE-1,IS:IE,JS:JE))
  call AssertEqual("HIVI rest MOMX", ZERO(KS:KE,IS:IE,JS:JE), MOMX_r(KS:KE,IS:IE,JS:JE))
  call AssertEqual("HIVI rest MOMY", ZERO(KS:KE,IS:IE,JS:JE), MOMY_r(KS:KE,IS:IE,JS:JE))

end subroutine check_hivi_rest

!> Heating of one cell of a state at rest increases its pressure:
!> the horizontal momentum must point outward at the faces of the heated cell.
subroutine check_hivi_heating

  real(RP), parameter :: POTT = 300.0_RP
  real(RP), parameter :: dt   = 1.0_RP
  real(RP), parameter :: Q    = 1.0_RP   ! heating rate [K kg/m3/s]
  ! 10 % of the measured response, 0.213 kg/m2/s (round-off is below 1e-12)
  real(RP), parameter :: MARGIN = 0.0213_RP

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  integer  :: k, k0, i0, j0

  write(*,*) "Test HIVI heating"

  do k = 1, KA
     DENS_i(k,:,:) = 1.2_RP - 0.01_RP * real(k,RP)
  end do
  RHOT_i(:,:,:) = DENS_i(:,:,:) * POTT
  MOMZ_i(:,:,:) = 0.0_RP
  MOMX_i(:,:,:) = 0.0_RP
  MOMY_i(:,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP

  ! one heated cell, strictly inside each rank in x
  k0 = ( KS + KE ) / 2
  i0 = ( IS + IE ) / 2
  j0 = JS
  RHOT_t(:,:,:) = 0.0_RP
  RHOT_t(k0,i0,j0) = Q

  DPRES0  (:,:,:)     = 0.0_RP
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP
  mflx_r(:,:,:,:) = 0.0_RP

  call hivi_call( "HIVI heating", &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
       DENS_i, RHOT_i,                                    & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .true., .false.                                ) ! (in)

  write(*,*) "HIVI heating MOMX east, west: ", MOMX_r(k0,i0,j0), MOMX_r(k0,i0-1,j0)
  call AssertLessThan("HIVI heating MOMX east face", MOMX_r(k0,i0,j0), MARGIN)
  call AssertLessThan("HIVI heating MOMX west face", -MOMX_r(k0,i0-1,j0), MARGIN)

end subroutine check_hivi_heating

!> Implicit identity of FVM-HIVI: for a stage at rest equal to the reference state (DDENS = 0) with heating, and
!> a time n (MOM0, DENS0, RHOT0) that differs from it by about 1E-3 (hivi_time_n, with momentum), the pressure at the
!> implicit level (issue #3904; base state b and increment dti of hivi_mode_set, dtrk = dt) is
!>   P = DPRES_b + RT2P * ( dti / dtrk ) * ( RHOT_new - RHOT0 ),  DPRES_b = DPRES0 + RT2P * ( RHOTb - RHOT ),
!> and the new momentum must follow from P by the update formulas of the scheme, MOM_new = MOM0 + dtrk * ( ... ).
!> The buoyancy is that of the density at the implicit level of the scheme, as the face average:
!> rho' = DENS - REF_dens + ( P - DPRES ) / ( RT2P * POTT ) - dtb * RHOT_t / POTT,  dtb = dt / 2 - gamma dt
!> (the density of the stage, DENS = REF_dens here, with the response to the pressure and the entropy part moved by
!> the tendency of the stage, KK = - RHOT_t / POTT here (hivi_test_kk), by dtb (hivi_dtb); DPRES = DPRES0 the
!> pressure and POTT the potential temperature of the stage). The mass flux of the stage is zero, so that the
!> entropy correction of the mass flux is zero.
!> The variants change one ingredient of the Helmholtz operator at a time.
!> With map factors (mapf), the horizontal pressure gradient force is multiplied by MAPF(1) (x) or MAPF(2) (y).
subroutine check_hivi_identity( label, &
     stretch_xy, theta_y, theta_z, theta_x, theta_xyz, &
     gsqrt_level, gsqrt_pos, rt2p_level, checker, stretch_z, metric, topzero, twomode, mapf_on )
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV

  character(len=*), intent(in) :: label
  logical, intent(in), optional :: stretch_xy  ! non-uniform x and y spacing
  logical, intent(in), optional :: theta_y     ! potential temperature varying in y
  logical, intent(in), optional :: theta_z     ! potential temperature increasing with height
  logical, intent(in), optional :: theta_x     ! potential temperature varying in x
  logical, intent(in), optional :: theta_xyz   ! potential temperature varying in x, y and z
  logical, intent(in), optional :: gsqrt_level ! GSQRT varying with height
  logical, intent(in), optional :: gsqrt_pos   ! GSQRT different at each staggered position and horizontally
  logical, intent(in), optional :: rt2p_level  ! RT2P varying with height
  logical, intent(in), optional :: checker     ! checkerboard DPRES0
  logical, intent(in), optional :: stretch_z   ! non-uniform z spacing
  logical, intent(in), optional :: metric      ! J13G, J23G and F2H varying (hivi_metric_set), DPRES0 linear in z
  logical, intent(in), optional :: topzero     ! J13G and J23G zero at the top face (with metric)
  logical, intent(in), optional :: twomode     ! heating of two Fourier modes only (no localized part)
  logical, intent(in), optional :: mapf_on     ! map factors (hivi_mapf_set)

  real(RP), parameter :: dt    = 1.0_RP
  real(RP), parameter :: Q0    = 0.1_RP   ! heating rate [K kg/m3/s]
  real(RP), parameter :: DPDZ  = -10.0_RP ! vertical gradient of DPRES0 for metric [Pa/m]
  ! relative tolerance, from the accuracy of the linear solver at its default tolerance epsilon:
  ! 3 * amp * max( ACCEPT * epsilon, C * rho ) + 3 * E_round, where ACCEPT = 10 and C = 50 (the solver accepts
  ! a true relative residual up to max( ACCEPT * epsilon, C * rho ), with the precision floor rho),
  ! amp = 18 (the largest measured ratio of the relative error here to the true relative residual of the solver,
  ! at epsilon = 1E-4 and 1E-6), and E_round the largest error measured at a tight epsilon.
  ! - DP (epsilon = 1E-10, C * rho < 1E-13, E_round = 3.3E-12): 540 * epsilon + 1E-11 = 5.4E-8.
  !   A wrong implicit term of the operator gave errors of 3E-5 or larger.
  ! - SP (epsilon = 1E-6, rho <= 4.7E-7, E_round = 1.9E-3, from the storage of RHOT): 1.3E-3 + 5.7E-3 = 7.0E-3.
  !   The measured errors are <= 1.4E-3. SP detects the wrong grid spacing of the operator in z (error 4.8E-2)
  !   and in x and y (0.27-0.79), the wrong level of GSQRT in M(3) (7.6E-2-0.21) and of the MOMZ update (5.6E-2-0.20),
  !   and (by check_pres in check_hivi_heating) the wrong sign of the rho*theta source; it does not detect
  !   the errors below 1E-2: a wrong theta stencil in y (6E-3), one level of RCs2T in the boundary rows (2.6E-4),
  !   and 1/(FDZ(k)+FDZ(k-1)) instead of 1/(2 CDZ(k)) in the buoyancy (3.3E-5). They need DP.
  real(RP), parameter :: TOL_DP = 540.0_RP * 1.E-10_RP + 1.E-11_RP
  real(RP), parameter :: TOL_SP = 7.0E-3_RP
  real(RP), parameter :: TOL = merge( TOL_DP, TOL_SP, RP == DP )

  real(RP) :: CDZ_l(KA), FDZ_l(KA-1), RCDZ_l(KA), RFDZ_l(KA-1), CZ_l(KA)
  real(RP) :: CDX_l(IA), FDX_l(IA-1), RCDX_l(IA), RFDX_l(IA-1)
  real(RP) :: CDY_l(JA), FDY_l(JA-1), RCDY_l(JA), RFDY_l(JA-1)
  real(RP) :: GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7), PHI_l(KA,IA,JA)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: POTT(KA,IA,JA), RHOT_t(KA,IA,JA), P_rec(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  ! the time n, the base state of the implicit terms and its pressure
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: DENS_b(KA,IA,JA), RHOT_b(KA,IA,JA), DPRES_b(KA,IA,JA), rho(KA)

  real(RP) :: sx, sy, sz, cz, dti, rr, dtb
  real(RP) :: err(3), scl(3), expect
  logical  :: l_stretch_xy, l_theta_y, l_theta_z, l_theta_x, l_theta_xyz, l_gsqrt_level, l_gsqrt_pos, l_rt2p_level, l_checker, l_stretch_z, l_metric
  logical  :: l_twomode, l_topzero, l_mapf
  real(RP) :: MAPF_l(IA,JA,2,4)
  integer  :: k, i, j, n

  l_mapf        = .false.; if ( present(mapf_on)     ) l_mapf        = mapf_on
  l_stretch_xy  = .false.; if ( present(stretch_xy)  ) l_stretch_xy  = stretch_xy
  l_theta_y     = .false.; if ( present(theta_y)     ) l_theta_y     = theta_y
  l_theta_z     = .false.; if ( present(theta_z)     ) l_theta_z     = theta_z
  l_theta_x     = .false.; if ( present(theta_x)     ) l_theta_x     = theta_x
  l_theta_xyz   = .false.; if ( present(theta_xyz)   ) l_theta_xyz   = theta_xyz
  l_gsqrt_level = .false.; if ( present(gsqrt_level) ) l_gsqrt_level = gsqrt_level
  l_gsqrt_pos   = .false.; if ( present(gsqrt_pos)   ) l_gsqrt_pos   = gsqrt_pos
  l_rt2p_level  = .false.; if ( present(rt2p_level)  ) l_rt2p_level  = rt2p_level
  l_checker     = .false.; if ( present(checker)     ) l_checker     = checker
  l_stretch_z   = .false.; if ( present(stretch_z)   ) l_stretch_z   = stretch_z
  l_metric      = .false.; if ( present(metric)      ) l_metric      = metric
  l_topzero     = .false.; if ( present(topzero)     ) l_topzero     = topzero
  l_twomode     = .false.; if ( present(twomode)     ) l_twomode     = twomode

  write(*,*) "Test ", trim(label)

  ! grid
  ! The z spacing is stretched geometrically for stretch_z, for which FDZ(k)+FDZ(k-1) /= 2*CDZ(k):
  ! the implicit buoyancy of the Helmholtz equation must be that of the momentum update
  ! (the average of rho' at the faces, divided by CDZ), which a form with 1/(FDZ(k)+FDZ(k-1)) is not.
  ! It is stretched linearly for metric.
  do k = 1, KA
     CDZ_l(k) = CDZ(k)
     if ( l_stretch_z ) CDZ_l(k) = CDZ(k) * 1.15_RP**(k-KS)
     if ( l_metric    ) CDZ_l(k) = CDZ(k) * ( 1.0_RP + 0.5_RP * real(k-KS,RP) / real(KMAX,RP) )
  end do
  CZ_l(1) = CDZ_l(1) * 0.5_RP
  do k = 1, KA-1
     FDZ_l(k) = 0.5_RP * ( CDZ_l(k) + CDZ_l(k+1) )
     CZ_l(k+1) = CZ_l(k) + FDZ_l(k)
  end do
  do i = 1, IA
     CDX_l(i) = CDX(i)
     if ( l_stretch_xy ) CDX_l(i) = CDX(i) * ( 1.0_RP + 0.3_RP * sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) ) )
  end do
  do i = 1, IA-1
     FDX_l(i) = 0.5_RP * ( CDX_l(i) + CDX_l(i+1) )
  end do
  do j = 1, JA
     CDY_l(j) = CDY(j)
     if ( l_stretch_xy ) CDY_l(j) = CDY(j) * ( 1.0_RP + 0.3_RP * sin( 2.0_RP * PI * ( real(hivi_jg(j),RP) - 0.5_RP ) / real(JMAXG,RP) ) )
  end do
  do j = 1, JA-1
     FDY_l(j) = 0.5_RP * ( CDY_l(j) + CDY_l(j+1) )
  end do
  RCDZ_l(:) = 1.0_RP / CDZ_l(:)
  RFDZ_l(:) = 1.0_RP / FDZ_l(:)
  RCDX_l(:) = 1.0_RP / CDX_l(:)
  RFDX_l(:) = 1.0_RP / FDX_l(:)
  RCDY_l(:) = 1.0_RP / CDY_l(:)
  RFDY_l(:) = 1.0_RP / FDY_l(:)

  ! metrics
  GSQRT_l(:,:,:,:) = 1.0_RP
  J13G_l (:,:,:,:) = 0.0_RP
  J23G_l (:,:,:,:) = 0.0_RP
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     PHI_l(k,i,j) = GRAV * CZ_l(k)
     if ( l_gsqrt_level ) GSQRT_l(k,i,j,:) = 1.0_RP + 0.2_RP * sin( 0.7_RP * real(k,RP) )
     if ( l_gsqrt_pos ) then
        do n = 1, 7
           GSQRT_l(k,i,j,n) = 1.0_RP + 0.03_RP * real(n,RP) &
                * ( sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) + real(n,RP) ) &
                  + cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) + 0.5_RP * real(n,RP) ) )
        end do
     end if
  end do
  end do
  end do
  MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  if ( l_mapf ) call hivi_mapf_set( MAPF_l )
  if ( l_metric ) call hivi_metric_set( J13G_l, J23G_l, l_topzero )
  call hivi_grid_apply( label, GSQRT_l, MAPF_l, J13G_l, J23G_l, CDZ_l, CDX_l, CDY_l, FDZ_l, FDX_l, FDY_l, &
                        RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l )

  ! state at rest equal to the reference state
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     sx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     sy = sin( 2.0_RP * PI * ( real(hivi_jg(j),RP) - 0.5_RP ) / real(JMAXG,RP) )
     sz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     DENS_i(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     POTT(k,i,j) = 300.0_RP
     if ( l_theta_y ) POTT(k,i,j) = 300.0_RP * ( 1.0_RP + 0.02_RP * sy )
     if ( l_theta_z ) POTT(k,i,j) = 300.0_RP + 2.0_RP * real(k-KS,RP)
     if ( l_theta_x ) POTT(k,i,j) = 300.0_RP * ( 1.0_RP + 0.02_RP * sx )
     if ( l_theta_xyz ) POTT(k,i,j) = ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                                    * ( 1.0_RP + 0.02_RP * sx * cz + 0.01_RP * sy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * POTT(k,i,j)
     RHOT_t(k,i,j) = Q0 * ( sx * sz + 0.5_RP * sy * cz )
     ! a localized part, so that the right-hand side is not composed of a few eigenvectors of the operator.
     ! Without it (twomode), BiCGSTAB nearly terminates and its residual increases early; the solver must
     ! continue to the tolerance nevertheless.
     ! (at KE with KMAX = 2, where KS+2 is the ghost KE+1, issue #3972)
     if ( k == min( KS + 2, KE ) .and. i == IS + 3 .and. j == JS .and. .not. l_twomode ) &
          RHOT_t(k,i,j) = RHOT_t(k,i,j) + Q0
     DPRES0(k,i,j) = 0.0_RP
     if ( l_checker ) DPRES0(k,i,j) = 100.0_RP * real( 1 - 2 * mod( hivi_ig(i) + hivi_jg(j) + k + 1000, 2 ), RP )
     if ( l_metric ) DPRES0(k,i,j) = DPDZ * CZ_l(k)
     RT2P(k,i,j) = 470.0_RP
     if ( l_rt2p_level ) RT2P(k,i,j) = 400.0_RP + 10.0_RP * real(k,RP)
  end do
  end do
  end do
  MOMZ_i(:,:,:) = 0.0_RP
  MOMX_i(:,:,:) = 0.0_RP
  MOMY_i(:,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  ! the time n (with momentum), the base state and the increment of the implicit terms
  call hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, du=1.0_RP )
  call hivi_base( DENS_b, DENS_0, DENS_i )
  call hivi_base( RHOT_b, RHOT_0, RHOT_i )
  dti = hivi_dti( dt )
  rr  = dti / dt
  dtb = hivi_dtb( dt )

  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP
  mflx_r(:,:,:,:) = 0.0_RP

  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ_l, FDZ_l, FDX_l, FDY_l,                        & ! (in)
       RCDZ_l, RCDX_l, RCDY_l, RFDZ_l, RFDX_l, RFDY_l,    & ! (in)
       PHI_l, GSQRT_l, J13G_l, J23G_l, J33G, MAPF_l,      & ! (in)
       DENS_i, RHOT_i,                                    & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .true., .false.                                ) ! (in)

  ! pressure at the implicit level from the new rho*theta
  P_rec(:,:,:) = 0.0_RP
  DPRES_b(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     DPRES_b(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT_b(k,i,j) - RHOT_i(k,i,j) )
     P_rec(k,i,j) = DPRES_b(k,i,j) + RT2P(k,i,j) * rr * ( RHOT_r(k,i,j) - RHOT_0(k,i,j) )
  end do
  end do
  end do
  call COMM_vars8( P_rec, 1 )
  call COMM_wait ( P_rec, 1 )
  ! the pressure below/above the domain at the implicit level: that of the level KS+1/KE-1 plus the offset of the
  ! stage DPRES(KS-1) - DPRES0(KS+1) with DPRES(KS-1) = DPRES0(KS-1) - DENS(KS) * ( PHI(KS-1) - PHI(KS+1) )
  ! (the pressure of the stage DPRES = DPRES0 here)
  do j = 1, JA
  do i = 1, IA
     P_rec(KS-1,i,j) = P_rec(KS+1,i,j) &
                     + DPRES0(KS-1,i,j) - DENS_i(KS,i,j) * ( PHI_l(KS-1,i,j) - PHI_l(KS+1,i,j) ) - DPRES0(KS+1,i,j)
     P_rec(KE+1,i,j) = P_rec(KE-1,i,j) &
                     + DPRES0(KE+1,i,j) - DENS_i(KE,i,j) * ( PHI_l(KE+1,i,j) - PHI_l(KE-1,i,j) ) - DPRES0(KE-1,i,j)
  end do
  end do

  ! the pressure gradient force includes the metric term (with metric) at all levels
  err(:) = 0.0_RP
  scl(:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
     do k = KS, KE
        expect = MOMX_0(k,i,j) + dt * hivi_pgfx( P_rec, k, i, j, GSQRT_l, J13G_l, RFDX_l, RCDZ_l ) * MAPF_l(i,j,1,I_UY)
        err(1) = max( err(1), abs( MOMX_r(k,i,j) - expect ) )
        scl(1) = max( scl(1), abs( expect - MOMX_0(k,i,j) ) )
        expect = MOMY_0(k,i,j) + dt * hivi_pgfy( P_rec, k, i, j, GSQRT_l, J23G_l, RFDY_l, RCDZ_l ) * MAPF_l(i,j,2,I_XV)
        err(2) = max( err(2), abs( MOMY_r(k,i,j) - expect ) )
        scl(2) = max( scl(2), abs( expect - MOMY_0(k,i,j) ) )
        ! the density deviation at the implicit level (DENS = REF_dens, the pressure of the stage DPRES0)
        rho(k) = ( P_rec(k,i,j) - DPRES0(k,i,j) ) / ( POTT(k,i,j) * RT2P(k,i,j) ) - dtb * RHOT_t(k,i,j) / POTT(k,i,j)
     end do
     do k = KS, KE-1
        expect = MOMZ_0(k,i,j) + dt * ( &
             - J33G * ( P_rec(k+1,i,j) - P_rec(k,i,j) ) * RFDZ_l(k) / GSQRT_l(k,i,j,I_XYW) &
             - 0.5_RP * GRAV * ( rho(k+1) + rho(k) ) )
        err(3) = max( err(3), abs( MOMZ_r(k,i,j) - expect ) )
        scl(3) = max( scl(3), abs( expect - MOMZ_0(k,i,j) ) )
     end do
  end do
  end do
  do n = 1, 3
     err(n) = hivi_gmax( err(n) )
     scl(n) = hivi_gmax( scl(n) )
  end do
  write(*,*) trim(label), " relative error MOMX, MOMY, MOMZ: ", err(:) / scl(:)

  call AssertLessThan(trim(label)//" MOMX", TOL * scl(1), err(1))
  call AssertLessThan(trim(label)//" MOMY", TOL * scl(2), err(2))
  call AssertLessThan(trim(label)//" MOMZ", TOL * scl(3), err(3))

  if ( l_metric ) call hivi_metric_restore
  if ( l_mapf ) call hivi_mapf_restore
  call hivi_grid_apply_default( label//" restored" )

end subroutine check_hivi_identity


!> Fluxes of FVM-HIVI from a moving state (one step from a time n that differs from the stage by about 1E-3,
!> hivi_time_n; num_diff = 0):
!> - the mass fluxes are those of the momentum at the implicit level (issue #3904; base state b and increment dti of
!>   hivi_mode_set, dtrk = dt), F_N = MOMb + ( dti / dtrk ) * ( MOM_new - MOM0 ), with the map factors (mapf):
!>   GSQRT * F_N,X / MAPF(2) at (u,y), GSQRT * F_N,Y / MAPF(1) at (x,v),
!>   J33G * F_N,Z / ( MAPF(1) * MAPF(2) ) + Fm[ F_N,X, F_N,Y ] at (x,y,w) (Fm: metric part, hivi_test_fm),
!>   plus the entropy correction E (hivi_test_e) with the relative change of the potential temperature Q
!>   (hivi_test_q) from the tendencies of the stage (hivi_test_kk, with DENS_t, RHOT_t and num_diff(I_DENS));
!> - the rho*theta flux is the mass flux times the potential temperature at the faces given by the flux scheme
!>   (ATMOS_DYN_FVM_FLUX_TYPE) with the upwind direction of the mass flux at the stage;
!> - the density and rho*theta of the time n are updated with these fluxes (budgets), with the factor
!>   MAPF(1) * MAPF(2) / GSQRT.
!> With nd (central schemes only, for which the value at the faces does not depend on the direction of the flux),
!> num_diff(I_DENS) is not zero; it is added to F_N in the mass fluxes (also the rho*theta flux; mflx_hi2 of the scheme).
!> The pressure deviation is zero in the domain, and below and above the domain it is that which
!> ATMOS_DYN_prep_pres_linearization gives with a hydrostatic reference pressure (issue #3978).
!> Control (double precision): the sum of |E| is more than 1E3 times the tolerance times the sum of the change of the
!> mass flux from the stage, so that a mass flux without E fails.
subroutine check_hivi_flux( label, flux_type, metric, mapf_on, nd )
  use scale_const, only: &
     PI   => CONST_PI
  use scale_atmos_dyn_fvm_flux, only: &
     ATMOS_DYN_FVM_flux_setup,    &
     ATMOS_DYN_FVM_flux_valueW_Z, &
     ATMOS_DYN_FVM_fluxMFX_XYZ,   &
     ATMOS_DYN_FVM_fluxMFY_XYZ
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD

  character(len=*), intent(in) :: label
  character(len=*), intent(in) :: flux_type ! UD1 and CD2 are checked with their closed forms at all faces,
                                            ! the others with the flux routines at the faces at which the
                                            ! new mass flux has the sign of that at the stage
  logical, intent(in), optional :: metric   ! J13G, J23G and F2H varying (hivi_metric_set)
  logical, intent(in), optional :: mapf_on  ! map factors (hivi_mapf_set)
  logical, intent(in), optional :: nd       ! num_diff(I_DENS) /= 0

  real(RP), parameter :: dt = 1.0_RP
  ! round-off bound of the comparisons, relative to the scale of the compared quantity
  real(RP), parameter :: TOL = 1.E3_RP * epsilon(1.0_RP)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DENS_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: POTT(KA,IA,JA)
  real(RP) :: tf(KA,IA,JA,2), valW(KA), fzs(KA,IA,JA)

  real(RP) :: fx, fy, fz, expect, div
  real(RP) :: err(8), scl(8)
  real(RP) :: mflx_s, mflx_n, tflx
  integer  :: ncmp(3), nall(3), npos(3), nneg(3), apos(3), aneg(3)
  integer  :: buf(18), gbuf(18)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: MAPF_l(IA,JA,2,4), m12
  ! the time n, the base state of the implicit terms and the momentum at the implicit level
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: FZn(KA,IA,JA), FXn(KA,IA,JA), FYn(KA,IA,JA)
  ! the entropy correction of the mass flux
  real(RP) :: KK(KA,IA,JA), QTH(KA,IA,JA), EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  real(RP) :: dti, rr, esum, isum
  integer  :: nsgn, gnsgn
  integer  :: k, i, j, n, d, ierr
  logical  :: closed, l_metric, l_mapf, l_nd

  write(*,*) "Test ", trim(label)

  l_metric = .false.; if ( present(metric)  ) l_metric = metric
  l_mapf   = .false.; if ( present(mapf_on) ) l_mapf   = mapf_on
  l_nd     = .false.; if ( present(nd)      ) l_nd     = nd
  J13G_l(:,:,:,:) = J13G(:,:,:,:)
  J23G_l(:,:,:,:) = J23G(:,:,:,:)
  MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  if ( l_mapf ) call hivi_mapf_set( MAPF_l )
  if ( l_metric ) call hivi_metric_set( J13G_l, J23G_l, .false. )
  call hivi_grid_apply( label, GSQRT, MAPF_l, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )

  call ATMOS_DYN_FVM_flux_setup( flux_type, DYN_FVM_FLUX_TYPE_TRACER )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz )
     POTT(k,i,j) = ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) * ( 1.0_RP + 0.01_RP * fx + 0.005_RP * fy * fz )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * POTT(k,i,j)
     REF_rhot_l(k,i,j) = RHOT_i(k,i,j)
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 2.0_RP * fx + 0.5_RP * fz )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 1.0_RP * fy + 0.3_RP * fx )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * ( 0.2_RP * fx * fy + 0.05_RP * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP ) )
     DENS_t(k,i,j) = 1.E-5_RP * fx * fz
     RHOT_t(k,i,j) = 1.E-3_RP * fy
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  ! the potential temperature as computed by the scheme
  POTT(:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
  ! the time n and the increment of the implicit terms. The difference of the time n from the stage is 1E-4: with
  ! 1E-3, the pressure of the base state (the time n) reversed the vertical mass flux at half of the w faces of
  ! negative flux with metric and KMAX = 3 (dti / dtrk = 1.5), below the faces required to be compared
  call hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, amp=1.E-4_RP )
  dti = hivi_dti( dt )
  rr  = dti / dt

  DPRES0  (:,:,:)     = 0.0_RP
  ! below and above the domain, the pressure as ATMOS_DYN_prep_pres_linearization gives it with the reference
  ! pressure hydrostatic with REF_dens (ATMOS_REFSTATE): DPRES0(KS-1) = DPRES0(KS+1) + REF_pres(KS+1) - REF_pres(KS-1).
  ! With DPRES0 = 0 there, while DPRES = 0 and DENS /= REF_dens in the domain, the pressure below (above) the domain
  ! would deviate by the whole hydrostatic difference, which with J13G and J23G drives MOMX and MOMY at KS and KE
  ! and reverses the mass flux at most of the faces of one sign there (issue #3978)
  do j = 1, JA
  do i = 1, IA
     DPRES0(KS-1,i,j) = DPRES0(KS+1,i,j) + REF_dens_l(KS,i,j) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
     DPRES0(KE+1,i,j) = DPRES0(KE-1,i,j) + REF_dens_l(KE,i,j) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
  end do
  end do
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP
  mflx_r(:,:,:,:) = 0.0_RP
  if ( l_nd ) then
     do j = 1, JA
     do i = 1, IA
     do k = 1, KA
        fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) + 0.4_RP )
        fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) + 0.7_RP )
        fz = cos( hivi_zphase(k) )
        do d = 1, 3
           num_diff(k,i,j,I_DENS,d) = 1.E-2_RP * real(d,RP) * ( fx * fz + 0.5_RP * fy )
        end do
     end do
     end do
     end do
  end if

  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_t, ZERO, ZERO, ZERO, RHOT_t,                  & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF_l,          & ! (in)
       REF_dens_l, REF_rhot_l,                            & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .true., .false.                                ) ! (in)

  ! the rho*theta flux of the new mass flux by the flux scheme (in the upwind direction of the new mass flux)
  call ATMOS_DYN_FVM_fluxMFX_XYZ( tf(:,:,:,1), mflx_r(:,:,:,XDIR), POTT, ZERO, CDZ, IS, IE, JS, JE, .true. )
  call ATMOS_DYN_FVM_fluxMFY_XYZ( tf(:,:,:,2), mflx_r(:,:,:,YDIR), POTT, ZERO, CDZ, IS, IE, JS, JE, .true. )
  ! Read the completed fluxes on the host below.
  !$acc wait
  ! the contravariant vertical mass flux at the stage, whose sign is the upwind direction of the implicit flux
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE-1
     fzs(k,i,j) = J33G * MOMZ_i(k,i,j) / ( MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY) ) &
                + hivi_test_fm( MOMX_i, MOMY_i, k, i, j, J13G_l, J23G_l, MAPF_l )
  end do
  end do
  end do

  closed = ( flux_type == "UD1" .or. flux_type == "CD2" )

  err(:) = 0.0_RP
  scl(:) = 0.0_RP
  ncmp(:) = 0
  nall(:) = 0
  nsgn = 0
  npos(:) = 0
  nneg(:) = 0
  apos(:) = 0
  aneg(:) = 0

  ! rho*theta flux: the new mass flux times the potential temperature at the faces
  do j = JS, JE
  do i = IS, IE
     call ATMOS_DYN_FVM_flux_valueW_Z( valW(:), mflx_r(:,i,j,ZDIR), POTT(:,i,j), GSQRT(:,i,j,I_XYZ), CDZ )
     do d = 1, 3
     do k = KS, KE
        select case ( d )
        case ( 1 ) ! x
           mflx_s = MOMX_i(k,i,j)
           mflx_n = mflx_r(k,i,j,XDIR)
           tflx   = tflx_r(k,i,j,XDIR)
           select case ( flux_type )
           case ( "UD1" )
              expect = mflx_n * merge( POTT(k,i,j), POTT(k,i+1,j), mflx_s >= 0.0_RP )
           case ( "CD2" )
              expect = mflx_n * 0.5_RP * ( POTT(k,i,j) + POTT(k,i+1,j) )
           case default
              expect = tf(k,i,j,1)
           end select
        case ( 2 ) ! y
           mflx_s = MOMY_i(k,i,j)
           mflx_n = mflx_r(k,i,j,YDIR)
           tflx   = tflx_r(k,i,j,YDIR)
           select case ( flux_type )
           case ( "UD1" )
              expect = mflx_n * merge( POTT(k,i,j), POTT(k,i,j+1), mflx_s >= 0.0_RP )
           case ( "CD2" )
              expect = mflx_n * 0.5_RP * ( POTT(k,i,j) + POTT(k,i,j+1) )
           case default
              expect = tf(k,i,j,2)
           end select
        case ( 3 ) ! z
           if ( k == KE ) cycle
           mflx_s = fzs(k,i,j)
           mflx_n = mflx_r(k,i,j,ZDIR)
           tflx   = tflx_r(k,i,j,ZDIR)
           select case ( flux_type )
           case ( "UD1" )
              expect = mflx_n * merge( POTT(k,i,j), POTT(k+1,i,j), mflx_s >= 0.0_RP )
           case ( "CD2" )
              expect = mflx_n * 0.5_RP * ( POTT(k,i,j) + POTT(k+1,i,j) )
           case default
              expect = mflx_n * valW(k)
           end select
        end select
        nall(d) = nall(d) + 1
        if ( mflx_s >= 0.0_RP ) then
           apos(d) = apos(d) + 1
        else
           aneg(d) = aneg(d) + 1
        end if
        scl(3+d) = max( scl(3+d), abs( tflx ) )
        if ( closed .or. ( ( mflx_n >= 0.0_RP ) .eqv. ( mflx_s >= 0.0_RP ) ) ) then
           ncmp(d) = ncmp(d) + 1
           if ( mflx_s >= 0.0_RP ) then
              npos(d) = npos(d) + 1
           else
              nneg(d) = nneg(d) + 1
           end if
           ! the sign of the contravariant mass flux differs from that of MOMZ
           if ( d == 3 .and. ( ( MOMZ_i(k,i,j) >= 0.0_RP ) .neqv. ( mflx_s >= 0.0_RP ) ) ) nsgn = nsgn + 1
           err(3+d) = max( err(3+d), abs( tflx - expect ) )
        end if
     end do
     end do
  end do
  end do

  ! restore the flux scheme
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, DYN_FVM_FLUX_TYPE_TRACER )

  ! mass fluxes: those of the momentum at the implicit level (plus num_diff(I_DENS)), including the metric part at the
  ! w faces
  call hivi_base( FZn, MOMZ_0, MOMZ_i )
  call hivi_base( FXn, MOMX_0, MOMX_i )
  call hivi_base( FYn, MOMY_0, MOMY_i )
  FZn(:,:,:) = FZn(:,:,:) + rr * ( MOMZ_r(:,:,:) - MOMZ_0(:,:,:) )
  FXn(:,:,:) = FXn(:,:,:) + rr * ( MOMX_r(:,:,:) - MOMX_0(:,:,:) )
  FYn(:,:,:) = FYn(:,:,:) + rr * ( MOMY_r(:,:,:) - MOMY_0(:,:,:) )
  ! the entropy correction (the flux scheme of the check for the potential temperature at the faces in Ath)
  call ATMOS_DYN_FVM_flux_setup( flux_type, DYN_FVM_FLUX_TYPE_TRACER )
  if ( l_nd ) then
     call hivi_test_kk( KK, POTT, MOMX_i, MOMY_i, MOMZ_i, DENS_t, RHOT_t, J13G_l, J23G_l, MAPF_l, &
                        nd_dens=num_diff(:,:,:,I_DENS,:) )
  else
     call hivi_test_kk( KK, POTT, MOMX_i, MOMY_i, MOMZ_i, DENS_t, RHOT_t, J13G_l, J23G_l, MAPF_l )
  end if
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, DYN_FVM_FLUX_TYPE_TRACER )
  call hivi_test_q( QTH, KK, DENS_0, RHOT_0, DENS_i, POTT, dti )
  call hivi_test_e( EX, EY, EZ, QTH, MOMX_i, MOMY_i, MOMZ_i, J13G_l, J23G_l, MAPF_l )
  esum = 0.0_RP
  isum = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE-1
     m12 = MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY)
     expect = J33G * FZn(k,i,j) / m12 + hivi_test_fm( FXn, FYn, k, i, j, J13G_l, J23G_l, MAPF_l ) &
            + GSQRT(k,i,j,I_XYW) * num_diff(k,i,j,I_DENS,ZDIR) / m12 + EZ(k,i,j)
     err(1) = max( err(1), abs( mflx_r(k,i,j,ZDIR) - expect ) )
     scl(1) = max( scl(1), abs( expect ) )
     esum = esum + abs( EZ(k,i,j) )
     isum = isum + abs( J33G * ( FZn(k,i,j) - MOMZ_i(k,i,j) ) / m12 )
  end do
  end do
  end do
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     expect = GSQRT(k,i,j,I_UYZ) * ( FXn(k,i,j) + num_diff(k,i,j,I_DENS,XDIR) ) / MAPF_l(i,j,2,I_UY) + EX(k,i,j)
     err(7) = max( err(7), abs( mflx_r(k,i,j,XDIR) - expect ) )
     scl(7) = max( scl(7), abs( expect ) )
     expect = GSQRT(k,i,j,I_XVZ) * ( FYn(k,i,j) + num_diff(k,i,j,I_DENS,YDIR) ) / MAPF_l(i,j,1,I_XV) + EY(k,i,j)
     err(8) = max( err(8), abs( mflx_r(k,i,j,YDIR) - expect ) )
     scl(8) = max( scl(8), abs( expect ) )
     esum = esum + abs( EX(k,i,j) ) + abs( EY(k,i,j) )
     isum = isum + abs( GSQRT(k,i,j,I_UYZ) * ( FXn(k,i,j) - MOMX_i(k,i,j) ) / MAPF_l(i,j,2,I_UY) ) &
                 + abs( GSQRT(k,i,j,I_XVZ) * ( FYn(k,i,j) - MOMY_i(k,i,j) ) / MAPF_l(i,j,1,I_XV) )
  end do
  end do
  end do
  esum = hivi_gsum( real( esum, DP ) )
  isum = hivi_gsum( real( isum, DP ) )

  ! budgets of the density and rho*theta
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     m12 = MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY)
     div = ( ( mflx_r(k,i,j,ZDIR) - mflx_r(k-1,i,j,ZDIR) ) * RCDZ(k) &
           + ( mflx_r(k,i,j,XDIR) - mflx_r(k,i-1,j,XDIR) ) * RCDX(i) &
           + ( mflx_r(k,i,j,YDIR) - mflx_r(k,i,j-1,YDIR) ) * RCDY(j) ) * m12 / GSQRT(k,i,j,I_XYZ)
     expect = DENS_0(k,i,j) + dt * ( - div + DENS_t(k,i,j) )
     err(2) = max( err(2), abs( DENS_r(k,i,j) - expect ) )
     scl(2) = max( scl(2), abs( DENS_i(k,i,j) ) )
     div = ( ( tflx_r(k,i,j,ZDIR) - tflx_r(k-1,i,j,ZDIR) ) * RCDZ(k) &
           + ( tflx_r(k,i,j,XDIR) - tflx_r(k,i-1,j,XDIR) ) * RCDX(i) &
           + ( tflx_r(k,i,j,YDIR) - tflx_r(k,i,j-1,YDIR) ) * RCDY(j) ) * m12 / GSQRT(k,i,j,I_XYZ)
     expect = RHOT_0(k,i,j) + dt * ( - div + RHOT_t(k,i,j) )
     err(3) = max( err(3), abs( RHOT_r(k,i,j) - expect ) )
     scl(3) = max( scl(3), abs( RHOT_i(k,i,j) ) )
  end do
  end do
  end do

  do n = 1, 8
     err(n) = hivi_gmax( err(n) )
     scl(n) = hivi_gmax( scl(n) )
  end do
  buf(1:3) = ncmp(:)
  buf(4:6) = nall(:)
  buf(7:9) = npos(:)
  buf(10:12) = nneg(:)
  buf(13:15) = apos(:)
  buf(16:18) = aneg(:)
  call MPI_Allreduce( buf, gbuf, 18, MPI_INTEGER, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
  call MPI_Allreduce( nsgn, gnsgn, 1, MPI_INTEGER, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
  write(*,*) trim(label), " relative error MFLX_Z, DENS, RHOT budget: ", err(1:3) / scl(1:3)
  write(*,*) trim(label), " relative error TFLX_X, TFLX_Y, TFLX_Z: ", err(4:6) / scl(4:6)
  write(*,*) trim(label), " relative error MFLX_X, MFLX_Y: ", err(7:8) / scl(7:8)
  write(*,*) trim(label), " faces compared, all, compared with positive and negative mass flux (x,y,z): ", gbuf(1:12)
  write(*,*) trim(label), " faces with positive and negative mass flux (x,y,z): ", gbuf(13:18)
  write(*,*) trim(label), " compared w faces with the sign of the contravariant mass flux other than that of MOMZ: ", gnsgn
  write(*,*) trim(label), " control: entropy correction / ( tolerance * the change of the mass flux from the stage ): ", &
             esum / ( TOL * isum )
  call AssertLessThan(trim(label)//" MFLX_Z", TOL * scl(1), err(1))
  call AssertLessThan(trim(label)//" DENS budget", TOL * scl(2), err(2))
  call AssertLessThan(trim(label)//" RHOT budget", TOL * scl(3), err(3))
  call AssertLessThan(trim(label)//" TFLX_X", TOL * scl(4), err(4))
  call AssertLessThan(trim(label)//" TFLX_Y", TOL * scl(5), err(5))
  call AssertLessThan(trim(label)//" TFLX_Z", TOL * scl(6), err(6))
  call AssertLessThan(trim(label)//" MFLX_X", TOL * scl(7), err(7))
  call AssertLessThan(trim(label)//" MFLX_Y", TOL * scl(8), err(8))
  ! the control in double precision only: in single precision the tolerance (1E3 epsilon) is about the size of E
  ! (measured: E / (TOL * the change) 8.6 in SP, 1.1E9 in DP)
  if ( RP == DP ) call AssertGreaterThan(trim(label)//" control entropy correction", 1.E3_RP * TOL * isum, esum)
  do d = 1, 3
     call AssertEqual(trim(label)//" more than half of the faces compared", .true., 2 * gbuf(d) > gbuf(3+d))
     call AssertEqual(trim(label)//" faces with both signs compared", .true., gbuf(6+d) > 0 .and. gbuf(9+d) > 0)
     ! the mass flux must not be reversed at most of the faces of one sign (issue #3978)
     call AssertEqual(trim(label)//" more than half of the faces of each sign compared", .true., &
                      2 * gbuf(6+d) > gbuf(12+d) .and. 2 * gbuf(9+d) > gbuf(15+d))
  end do
  if ( l_metric ) then
     call AssertEqual(trim(label)//" w faces with the sign of the mass flux other than that of MOMZ", .true., gnsgn > 0)
     call hivi_metric_restore
  end if
  if ( l_mapf ) call hivi_mapf_restore
  call hivi_grid_apply_default( label//" restored" )

end subroutine check_hivi_flux


!> W equation of FVM-HIVI (full fields). With MOMZ = 0 at the stage, the explicit tendency of MOMZ is exactly zero:
!> all its fluxes are proportional to MOMZ, and num_diff(I_MOMZ), MOMZ_t, DDIV and wdamp_coef are zero
!> (this test requires them to be zero). The time n differs from the stage by about 1E-3 (hivi_time_n, MOMZ0 /= 0).
!> The new MOMZ must then be the solution with the pressure and the density at the implicit level of the scheme
!> (issue #3904; base state b and increment dti of hivi_mode_set, dtrk = dt, r = dti / dtrk, dtb of hivi_dtb):
!>   MOMZ_new = MOMZ0 + dtrk * ( - J33G * dP/dz / GSQRT - 0.5 GRAV ( rho'(k+1) + rho'(k) ) ),
!>   P = DPRES0 + RT2P * ( RHOTb - REF_rhot ) + RT2P * r * ( RHOT_new - RHOT0 ),
!>   rho' = DENS - REF_dens + ( P - DPRES ) / ( RT2P * POTT ) + dtb * KK,
!> i.e. the density of the stage with the response to the pressure at the implicit level (DPRES the pressure of the
!> stage) and the entropy part moved by dtb with the tendency of the stage, KK = k_D - k_Theta / POTT
!> (hivi_test_kk: Ath of the momentum of the stage, DENS_t, RHOT_t and the numerical diffusion),
!> for a state with horizontal momentum of both signs, theta(x,y,z), REF_dens /= DENS, DENS_t, RHOT_t and
!> the numerical diffusion of the density and rho*theta. The controls: the density of the continuity equation (the
!> form of v2 of the branch), and (beta >= 0.1) without the term of dtb.
subroutine check_hivi_wequation( label, metric, topzero, mapf_on )
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV

  character(len=*), intent(in) :: label
  logical, intent(in), optional :: metric  ! J13G, J23G and F2H varying (hivi_metric_set)
  logical, intent(in), optional :: topzero ! J13G and J23G zero at the top face (with metric)
  logical, intent(in), optional :: mapf_on ! map factors (hivi_mapf_set)

  real(RP), parameter :: dt = 1.0_RP
  ! tolerance from the accuracy of the linear solver, as in check_hivi_identity
  real(RP), parameter :: TOL_DP = 540.0_RP * 1.E-10_RP + 1.E-11_RP
  real(RP), parameter :: TOL_SP = 7.0E-3_RP
  real(RP), parameter :: TOL = merge( TOL_DP, TOL_SP, RP == DP )

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DENS_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: P_rec(KA,IA,JA)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: POTT(KA,IA,JA), dMOMX(KA,IA,JA), dMOMY(KA,IA,JA), dMOMZ(KA,IA,JA), ATH(KA,IA,JA)
  real(RP) :: MAPF_l(IA,JA,2,4)
  logical  :: l_metric, l_topzero, l_mapf
  ! the time n and the base state of the implicit terms
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: DENS_b(KA,IA,JA), MOMZ_b(KA,IA,JA), MOMX_b(KA,IA,JA), MOMY_b(KA,IA,JA), RHOT_b(KA,IA,JA)
  real(RP) :: rho(KA), rho_alt(KA), rho_alt2(KA), dti, rr, dtb
  real(RP) :: KK(KA,IA,JA)

  real(RP) :: fx, fy, fz, cz, pg, expect, alt, alt2
  real(RP) :: err, scl, err_alt, err_alt2
  integer  :: k, i, j, d

  write(*,*) "Test ", trim(label)

  l_metric  = .false.; if ( present(metric)  ) l_metric  = metric
  l_topzero = .false.; if ( present(topzero) ) l_topzero = topzero
  l_mapf    = .false.; if ( present(mapf_on) ) l_mapf    = mapf_on
  J13G_l(:,:,:,:) = J13G(:,:,:,:)
  J23G_l(:,:,:,:) = J23G(:,:,:,:)
  MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  if ( l_mapf ) call hivi_mapf_set( MAPF_l )
  if ( l_metric ) call hivi_metric_set( J13G_l, J23G_l, l_topzero )
  call hivi_grid_apply( label, GSQRT, MAPF_l, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                   * ( 1.0_RP + 0.01_RP * fx * cz + 0.005_RP * fy )
     REF_rhot_l(k,i,j) = RHOT_i(k,i,j)
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 2.0_RP * fx + 0.5_RP * fz )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 1.0_RP * fy + 0.3_RP * fx * cz )
     DENS_t(k,i,j) = 1.E-5_RP * fx * cz
     RHOT_t(k,i,j) = 1.E-2_RP * ( fy * fz + 0.5_RP * fx )
     DPRES0(k,i,j) = 20.0_RP * fx * fz
     do d = 1, 3
        num_diff(k,i,j,I_DENS,d) = 1.E-3_RP * real(d,RP) * fx * cz
        num_diff(k,i,j,I_RHOT,d) = 0.3_RP * real(d,RP) * fy * fz
     end do
  end do
  end do
  end do
  ! required for an exactly zero explicit tendency of MOMZ
  MOMZ_i(:,:,:) = 0.0_RP
  num_diff(:,:,:,I_MOMZ,:) = 0.0_RP
  DDIV    (:,:,:) = 0.0_RP
  wdamp_coef(:)   = 0.0_RP
  ! others
  num_diff(:,:,:,I_MOMX,:) = 0.0_RP
  num_diff(:,:,:,I_MOMY,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  mflx_r(:,:,:,:) = 0.0_RP
  ! the time n (MOMZ0 /= 0), the base state and the increment of the implicit terms
  call hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, du=1.0_RP )
  call hivi_base( DENS_b, DENS_0, DENS_i )
  call hivi_base( MOMZ_b, MOMZ_0, MOMZ_i )
  call hivi_base( MOMX_b, MOMX_0, MOMX_i )
  call hivi_base( MOMY_b, MOMY_0, MOMY_i )
  call hivi_base( RHOT_b, RHOT_0, RHOT_i )
  dti = hivi_dti( dt )
  rr  = dti / dt
  dtb = hivi_dtb( dt )

  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_t, ZERO, ZERO, ZERO, RHOT_t,                  & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       flag_fct_momentum, flag_fct_t,                     & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF_l,          & ! (in)
       REF_dens_l, REF_rhot_l,                            & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dt, .true., .false.                                ) ! (in)

  ! pressure at the implicit level from the new rho*theta (REF_rhot = RHOT_i)
  P_rec(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     P_rec(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT_b(k,i,j) - RHOT_i(k,i,j) ) &
                  + RT2P(k,i,j) * rr * ( RHOT_r(k,i,j) - RHOT_0(k,i,j) )
  end do
  end do
  end do

  ! Ath of the momentum at the implicit level minus that of the stage (the potential temperature as computed by the
  ! scheme)
  POTT (:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
  ! (in the ranges set by the scheme)
  dMOMX(:,:,:) = 0.0_RP
  dMOMY(:,:,:) = 0.0_RP
  dMOMZ(:,:,:) = 0.0_RP
  dMOMX(KS:KE  ,IS-1:IE,JS:JE  ) = MOMX_b(KS:KE  ,IS-1:IE,JS:JE  ) - MOMX_i(KS:KE  ,IS-1:IE,JS:JE  ) &
                                 + rr * ( MOMX_r(KS:KE  ,IS-1:IE,JS:JE  ) - MOMX_0(KS:KE  ,IS-1:IE,JS:JE  ) )
  dMOMY(KS:KE  ,IS:IE  ,JS-1:JE) = MOMY_b(KS:KE  ,IS:IE  ,JS-1:JE) - MOMY_i(KS:KE  ,IS:IE  ,JS-1:JE) &
                                 + rr * ( MOMY_r(KS:KE  ,IS:IE  ,JS-1:JE) - MOMY_0(KS:KE  ,IS:IE  ,JS-1:JE) )
  dMOMZ(KS:KE-1,IS:IE  ,JS:JE  ) = MOMZ_b(KS:KE-1,IS:IE  ,JS:JE  ) - MOMZ_i(KS:KE-1,IS:IE  ,JS:JE  ) &
                                 + rr * ( MOMZ_r(KS:KE-1,IS:IE  ,JS:JE  ) - MOMZ_0(KS:KE-1,IS:IE  ,JS:JE  ) )
  call hivi_test_ath( ATH, dMOMX, dMOMY, dMOMZ, POTT, J13G_l, J23G_l, MAPF_l )
  ! the rate of change of the density at constant rho*theta at the stage
  call hivi_test_kk( KK, POTT, MOMX_i, MOMY_i, MOMZ_i, DENS_t, RHOT_t, J13G_l, J23G_l, MAPF_l, &
                     nd_dens=num_diff(:,:,:,I_DENS,:), nd_rhot=num_diff(:,:,:,I_RHOT,:) )

  err = 0.0_RP
  scl = 0.0_RP
  err_alt = 0.0_RP
  err_alt2 = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     ! the density deviation at the implicit level (the pressure of the stage DPRES0, REF_rhot = RHOT)
     rho(k) = DENS_i(k,i,j) - REF_dens_l(k,i,j) + ( P_rec(k,i,j) - DPRES0(k,i,j) ) / ( RT2P(k,i,j) * POTT(k,i,j) ) &
            + dtb * KK(k,i,j)
     ! control: the density of the continuity equation with Ath of the change of the momentum (v2)
     rho_alt(k) = DENS_b(k,i,j) - REF_dens_l(k,i,j) + rr * ( DENS_r(k,i,j) - DENS_0(k,i,j) ) - dti * ATH(k,i,j)
     ! control: without the term of dtb
     rho_alt2(k) = rho(k) - dtb * KK(k,i,j)
  end do
  do k = KS, KE-1
     pg = - J33G * ( P_rec(k+1,i,j) - P_rec(k,i,j) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW)
     expect = MOMZ_0(k,i,j) + dt * ( pg - 0.5_RP * GRAV * ( rho     (k+1) + rho     (k) ) )
     alt    = MOMZ_0(k,i,j) + dt * ( pg - 0.5_RP * GRAV * ( rho_alt (k+1) + rho_alt (k) ) )
     alt2   = MOMZ_0(k,i,j) + dt * ( pg - 0.5_RP * GRAV * ( rho_alt2(k+1) + rho_alt2(k) ) )
     err = max( err, abs( MOMZ_r(k,i,j) - expect ) )
     err_alt = max( err_alt, abs( MOMZ_r(k,i,j) - alt ) )
     err_alt2 = max( err_alt2, abs( MOMZ_r(k,i,j) - alt2 ) )
     scl = max( scl, abs( expect - MOMZ_0(k,i,j) ) )
  end do
  end do
  end do
  err = hivi_gmax( err )
  err_alt = hivi_gmax( err_alt )
  err_alt2 = hivi_gmax( err_alt2 )
  scl = hivi_gmax( scl )
  write(*,*) trim(label), " relative error MOMZ, with the density of the continuity equation, without dtb: ", &
             err / scl, err_alt / scl, err_alt2 / scl

  call AssertLessThan(trim(label)//" MOMZ", TOL * scl, err)
  if ( RP == DP ) then
     call AssertGreaterThan(trim(label)//" power (density of the continuity equation)", 100.0_RP * TOL * scl, err_alt)
     if ( hivi_beta >= 0.1_RP ) &
     call AssertGreaterThan(trim(label)//" power (dtb)", 100.0_RP * TOL * scl, err_alt2)
  end if

  if ( l_metric ) call hivi_metric_restore
  if ( l_mapf ) call hivi_mapf_restore
  call hivi_grid_apply_default( label//" restored" )

end subroutine check_hivi_wequation

!> Response of FVM-HIVI to changes of the forcing (differences of two steps from the same moving state, the time n
!> equal to the stage): the difference of the new momentum must follow from the difference of the pressure at the
!> implicit level (issue #3904; increment dti of hivi_mode_set, dtrk = dt, r = dti / dtrk),
!>   dP = RT2P * r * d(RHOT_new),
!> by the update formulas, with the density difference of the scheme in the buoyancy:
!>   dMOMX = dt * ( - MAPF(1) d(GSQRT dP)/dx / GSQRT + dMOMX_t ), dMOMY likewise (MAPF(2)),
!>   dMOMZ = dt * ( - J33G d(dP)/dz / GSQRT - 0.5 GRAV ( drho'(k+1) + drho'(k) ) + dMOMZ_t ),
!>   drho' = dP / ( RT2P * POTT ) - d(REF_dens) + dtb * d(KK),  d(KK) = d(DENS_t) - d(RHOT_t) / POTT + Ath[ d(nd) ]
!> (the difference of the density of the buoyancy of the scheme, see check_hivi_wequation; dtb of hivi_dtb, KK of
!> hivi_test_kk with the differences of the forcing; the momentum of the stage is the same in the two steps).
!> Pairs: RHOT_t, MOMX_t and MOMY_t, DENS_t, REF_dens, num_diff(I_DENS), MOMZ_t.
!> FVM-HIVI advects the momenta by the mass fluxes of the continuity equation, which include num_diff(I_DENS)
!> (issue #3869): its change changes the explicit tendency of the momenta as well, which these formulas do not contain
!> (the relative error of dMOMX was 1.0E-3 in DP). The pair of num_diff(I_DENS) is therefore made from the state with
!> the momenta at rest (its own base run), where the advection, the Coriolis force and the metric terms are zero.
subroutine check_hivi_response( label, metric, mapf_on )
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV

  character(len=*), intent(in) :: label
  logical, intent(in), optional :: metric  ! J13G, J23G and F2H varying (hivi_metric_set)
  logical, intent(in), optional :: mapf_on ! map factors (hivi_mapf_set)

  real(RP), parameter :: dt = 1.0_RP
  ! tolerance from the accuracy of the linear solver, as in check_hivi_identity (relative to the change in the step)
  real(RP), parameter :: TOL_DP = 540.0_RP * 1.E-10_RP + 1.E-11_RP
  real(RP), parameter :: TOL_SP = 7.0E-3_RP
  real(RP), parameter :: TOL = merge( TOL_DP, TOL_SP, RP == DP )
  integer,  parameter :: NPAIR = 6
  character(len=16), parameter :: PNAME(NPAIR) = (/ "RHOT_t          ", "MOMX_t,MOMY_t   ", "DENS_t          ", &
                                                    "REF_dens        ", "num_diff(DENS)  ", "MOMZ_t          " /)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA), wdamp_coef(KA)

  ! forcing of the run (base: 0, pair: 1)
  real(RP) :: DENS_t(KA,IA,JA,0:1), MOMZ_t(KA,IA,JA,0:1), MOMX_t(KA,IA,JA,0:1), MOMY_t(KA,IA,JA,0:1)
  real(RP) :: RHOT_t(KA,IA,JA,0:1), REF_dens_l(KA,IA,JA,0:1), num_diff(KA,IA,JA,5,3,0:1)
  ! output
  real(RP) :: DENS_r(KA,IA,JA,0:1), MOMZ_r(KA,IA,JA,0:1), MOMX_r(KA,IA,JA,0:1), MOMY_r(KA,IA,JA,0:1)
  real(RP) :: RHOT_r(KA,IA,JA,0:1)
  real(RP) :: dPN(KA,IA,JA), drho(KA)
  ! control of the ghost levels with the metric (issue #3972): dPN with KS-1 and KE+1 equal to KS and KE
  real(RP) :: dPNc(KA,IA,JA)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: POTT(KA,IA,JA)
  real(RP) :: MAPF_l(IA,JA,2,4)
  real(RP) :: MOMZ_s(KA,IA,JA), MOMX_s(KA,IA,JA), MOMY_s(KA,IA,JA)
  logical  :: l_metric, l_mapf

  real(RP) :: fx, fy, fz, cz, fp, expect, alt
  real(RP) :: err(3), scl(3), resp(3), err_alt, errc(2)
  real(RP) :: dti, rr, dtb
  real(RP) :: dKK(KA,IA,JA), dnd(KA,IA,JA,3)
  integer  :: k, i, j, d, n, m

  write(*,*) "Test ", trim(label)

  l_metric = .false.; if ( present(metric)  ) l_metric = metric
  l_mapf   = .false.; if ( present(mapf_on) ) l_mapf   = mapf_on
  dti = hivi_dti( dt )
  rr  = dti / dt
  dtb = hivi_dtb( dt )
  J13G_l(:,:,:,:) = J13G(:,:,:,:)
  J23G_l(:,:,:,:) = J23G(:,:,:,:)
  MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  if ( l_mapf ) call hivi_mapf_set( MAPF_l )
  if ( l_metric ) call hivi_metric_set( J13G_l, J23G_l, .false. )
  call hivi_grid_apply( label, GSQRT, MAPF_l, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     REF_dens_l(k,i,j,0) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,i,j) = REF_dens_l(k,i,j,0) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                   * ( 1.0_RP + 0.01_RP * fx * cz + 0.005_RP * fy )
     REF_rhot_l(k,i,j) = RHOT_i(k,i,j)
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 2.0_RP * fx + 0.5_RP * fz )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 1.0_RP * fy + 0.3_RP * fx * cz )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * ( 0.2_RP * fx * fy + 0.05_RP * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP ) )
     DPRES0(k,i,j) = 20.0_RP * fx * fz
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  ! base run
  DENS_t(:,:,:,0) = 0.0_RP
  MOMZ_t(:,:,:,0) = 0.0_RP
  MOMX_t(:,:,:,0) = 0.0_RP
  MOMY_t(:,:,:,0) = 0.0_RP
  RHOT_t(:,:,:,0) = 0.0_RP
  num_diff(:,:,:,:,:,0) = 0.0_RP
  call run( 0 )

  do n = 1, NPAIR
     if ( n == 5 ) then
        ! num_diff(I_DENS): the momenta at rest (see above)
        MOMZ_s(:,:,:) = MOMZ_i(:,:,:)
        MOMX_s(:,:,:) = MOMX_i(:,:,:)
        MOMY_s(:,:,:) = MOMY_i(:,:,:)
        MOMZ_i(:,:,:) = 0.0_RP
        MOMX_i(:,:,:) = 0.0_RP
        MOMY_i(:,:,:) = 0.0_RP
        call run( 0 )
     end if
     DENS_t(:,:,:,1) = DENS_t(:,:,:,0)
     MOMZ_t(:,:,:,1) = MOMZ_t(:,:,:,0)
     MOMX_t(:,:,:,1) = MOMX_t(:,:,:,0)
     MOMY_t(:,:,:,1) = MOMY_t(:,:,:,0)
     RHOT_t(:,:,:,1) = RHOT_t(:,:,:,0)
     REF_dens_l(:,:,:,1) = REF_dens_l(:,:,:,0)
     num_diff(:,:,:,:,:,1) = num_diff(:,:,:,:,:,0)
     do j = 1, JA
     do i = 1, IA
     do k = 1, KA
        fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) + 0.3_RP * real(n,RP) )
        fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) + 0.2_RP * real(n,RP) )
        fz = sin( hivi_zphase(k) + 0.1_RP * real(n,RP) )
        fp = fx * fz + 0.5_RP * fy
        select case ( n )
        case ( 1 )
           RHOT_t(k,i,j,1) = 0.1_RP * fp
        case ( 2 )
           MOMX_t(k,i,j,1) = 0.1_RP * fp
           MOMY_t(k,i,j,1) = - 0.05_RP * fx * fy
        case ( 3 )
           ! DENS_t enters the buoyancy only through the pressure (and dtb; issue #3904): 1E-3 gave a buoyancy term of
           ! dMOMZ 0.8 times the 100 TOL of the power control and ghost-level controls of 65 with KMAX = 2 and 3
           DENS_t(k,i,j,1) = 1.E-2_RP * fp
        case ( 4 )
           REF_dens_l(k,i,j,1) = REF_dens_l(k,i,j,0) * ( 1.0_RP + 0.01_RP * fp )
        case ( 5 )
           do d = 1, 3
              num_diff(k,i,j,I_DENS,d,1) = 1.E-2_RP * real(d,RP) * fp
           end do
        case ( 6 )
           MOMZ_t(k,i,j,1) = 0.1_RP * fp
        end select
     end do
     end do
     end do
     call run( 1 )

     ! difference of the pressure
     dPN(:,:,:) = 0.0_RP
     do j = JS, JE
     do i = IS, IE
     do k = KS, KE
        dPN(k,i,j) = RT2P(k,i,j) * rr * ( RHOT_r(k,i,j,1) - RHOT_r(k,i,j,0) )
     end do
     end do
     end do
     call COMM_vars8( dPN, 1 )
     call COMM_wait ( dPN, 1 )
     dPNc(:,:,:) = dPN(:,:,:)
     dPN(KS-1,:,:) = dPN(KS+1,:,:)
     dPN(KE+1,:,:) = dPN(KE-1,:,:)
     dPNc(KS-1,:,:) = dPNc(KS,:,:)
     dPNc(KE+1,:,:) = dPNc(KE,:,:)

     ! the potential temperature as computed by the scheme
     POTT (:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
     ! the difference of the rate of change of the density at constant rho*theta at the stage
     dnd(:,:,:,:) = num_diff(:,:,:,I_DENS,:,1) - num_diff(:,:,:,I_DENS,:,0)
     call hivi_test_kk( dKK, POTT, ZERO, ZERO, ZERO, DENS_t(:,:,:,1) - DENS_t(:,:,:,0), &
                        RHOT_t(:,:,:,1) - RHOT_t(:,:,:,0), J13G_l, J23G_l, MAPF_l, nd_dens=dnd )

     err(:) = 0.0_RP
     scl(:) = 0.0_RP
     resp(:) = 0.0_RP
     err_alt = 0.0_RP
     errc(:) = 0.0_RP
     do j = JS, JE
     do i = IS, IE
        do k = KS, KE
           expect = dt * ( hivi_pgfx( dPN, k, i, j, GSQRT, J13G_l, RFDX, RCDZ ) * MAPF_l(i,j,1,I_UY) &
                           + MOMX_t(k,i,j,1) - MOMX_t(k,i,j,0) )
           err(1) = max( err(1), abs( MOMX_r(k,i,j,1) - MOMX_r(k,i,j,0) - expect ) )
           resp(1) = max( resp(1), abs( expect ) )
           alt = dt * ( hivi_pgfx( dPNc, k, i, j, GSQRT, J13G_l, RFDX, RCDZ ) * MAPF_l(i,j,1,I_UY) &
                        + MOMX_t(k,i,j,1) - MOMX_t(k,i,j,0) )
           errc(1) = max( errc(1), abs( MOMX_r(k,i,j,1) - MOMX_r(k,i,j,0) - alt ) )
           expect = dt * ( hivi_pgfy( dPN, k, i, j, GSQRT, J23G_l, RFDY, RCDZ ) * MAPF_l(i,j,2,I_XV) &
                           + MOMY_t(k,i,j,1) - MOMY_t(k,i,j,0) )
           err(2) = max( err(2), abs( MOMY_r(k,i,j,1) - MOMY_r(k,i,j,0) - expect ) )
           resp(2) = max( resp(2), abs( expect ) )
           alt = dt * ( hivi_pgfy( dPNc, k, i, j, GSQRT, J23G_l, RFDY, RCDZ ) * MAPF_l(i,j,2,I_XV) &
                        + MOMY_t(k,i,j,1) - MOMY_t(k,i,j,0) )
           errc(2) = max( errc(2), abs( MOMY_r(k,i,j,1) - MOMY_r(k,i,j,0) - alt ) )
           do m = 0, 1
              scl(1) = max( scl(1), abs( MOMX_r(k,i,j,m) - MOMX_i(k,i,j) ) )
              scl(2) = max( scl(2), abs( MOMY_r(k,i,j,m) - MOMY_i(k,i,j) ) )
           end do
           drho(k) = dPN(k,i,j) / ( RT2P(k,i,j) * POTT(k,i,j) ) - ( REF_dens_l(k,i,j,1) - REF_dens_l(k,i,j,0) ) &
                   + dtb * dKK(k,i,j)
        end do
        do k = KS, KE-1
           alt = dt * ( - J33G * ( dPN(k+1,i,j) - dPN(k,i,j) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW) &
                        + MOMZ_t(k,i,j,1) - MOMZ_t(k,i,j,0) )
           expect = alt - dt * 0.5_RP * GRAV * ( drho(k+1) + drho(k) )
           err(3) = max( err(3), abs( MOMZ_r(k,i,j,1) - MOMZ_r(k,i,j,0) - expect ) )
           err_alt = max( err_alt, abs( MOMZ_r(k,i,j,1) - MOMZ_r(k,i,j,0) - alt ) )
           resp(3) = max( resp(3), abs( expect ) )
           do m = 0, 1
              scl(3) = max( scl(3), abs( MOMZ_r(k,i,j,m) - MOMZ_i(k,i,j) ) )
           end do
        end do
     end do
     end do
     do d = 1, 3
        err(d) = hivi_gmax( err(d) )
        scl(d) = hivi_gmax( scl(d) )
        resp(d) = hivi_gmax( resp(d) )
     end do
     err_alt = hivi_gmax( err_alt )
     errc(1) = hivi_gmax( errc(1) )
     errc(2) = hivi_gmax( errc(2) )
     write(*,*) trim(label), " ", trim(PNAME(n)), " relative error dMOMX, dMOMY, dMOMZ: ", err(:) / scl(:), &
                ", response: ", resp(:) / scl(:), ", without the buoyancy: ", err_alt / scl(3)
     if ( l_metric ) then
        ! the pressure of the oracle at the ghost levels KS-1 and KE+1 (read with the metric) mirrored about KS
        ! and KE instead of KS+1 and KE-1 must fail it: asserted in double precision with KMAX <= 3 (issue #3972;
        ! the smallest over the pairs of the larger of the two ratios measured 2.7E3 with KMAX = 2 and 2.0E3 with
        ! KMAX = 3 with gfortran, but 999 with KMAX = 10, where only two of the ten levels read the ghosts; the
        ! threshold 1E2 leaves a margin for other compilers and FMA, still far above the tolerance)
        write(*,*) trim(label), " ", trim(PNAME(n)), " control (pressure at KS-1, KE+1 from KS, KE): ", &
                   "relative error dMOMX, dMOMY / TOL: ", errc(1) / ( TOL * scl(1) ), errc(2) / ( TOL * scl(2) )
        if ( RP == DP .and. KMAX <= 3 ) then
           call AssertGreaterThan(trim(label)//" "//trim(PNAME(n))//" control of the ghost levels", 1.E2_RP, &
                                  max( errc(1) / ( TOL * scl(1) ), errc(2) / ( TOL * scl(2) ) ))
        end if
     end if
     call AssertLessThan(trim(label)//" "//trim(PNAME(n))//" dMOMX", TOL * scl(1), err(1))
     call AssertLessThan(trim(label)//" "//trim(PNAME(n))//" dMOMY", TOL * scl(2), err(2))
     call AssertLessThan(trim(label)//" "//trim(PNAME(n))//" dMOMZ", TOL * scl(3), err(3))
     if ( RP == DP ) then
        call AssertGreaterThan(trim(label)//" "//trim(PNAME(n))//" power dMOMX", 100.0_RP * TOL * scl(1), resp(1))
        call AssertGreaterThan(trim(label)//" "//trim(PNAME(n))//" power dMOMZ", 100.0_RP * TOL * scl(3), err_alt)
     end if
     if ( n == 5 ) then
        MOMZ_i(:,:,:) = MOMZ_s(:,:,:)
        MOMX_i(:,:,:) = MOMX_s(:,:,:)
        MOMY_i(:,:,:) = MOMY_s(:,:,:)
        call run( 0 )
     end if
  end do

  if ( l_metric ) call hivi_metric_restore
  if ( l_mapf ) call hivi_mapf_restore
  call hivi_grid_apply_default( label//" restored" )

contains

  subroutine run( m )
    integer, intent(in) :: m
    real(RP) :: PROG_r(KA,IA,JA,VA)
    real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)

    mflx_r(:,:,:,:) = 0.0_RP
    call hivi_call( label, &
         DENS_r(:,:,:,m), MOMZ_r(:,:,:,m), MOMX_r(:,:,:,m), MOMY_r(:,:,:,m), RHOT_r(:,:,:,m), & ! (out)
         PROG_r,                                            & ! (out)
         mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         DENS_t(:,:,:,m), MOMZ_t(:,:,:,m), MOMX_t(:,:,:,m), MOMY_t(:,:,:,m), RHOT_t(:,:,:,m), & ! (in)
         PROG_i, PROG_i,                                    & ! (in)
         DPRES0, RT2P, CORIOLIS,                            & ! (in)
         num_diff(:,:,:,:,:,m), wdamp_coef, divdmp_coef, DDIV, & ! (in)
         flag_fct_momentum, flag_fct_t,                     & ! (in)
         flag_fct_along_stream,                             & ! (in)
         CDZ, FDZ, FDX, FDY,                                & ! (in)
         RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
         PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF_l,          & ! (in)
         REF_dens_l(:,:,:,m), REF_rhot_l,                   & ! (in)
         .false., .false., .false., .false., .false.,       & ! (in)
         dt, .true., .false.                                ) ! (in)
  end subroutine run

end subroutine check_hivi_response

!> Equivalent grid of FVM-HIVI with uniform map factors: a step with MAPF = ( m1u, m2u ) must be the step with
!> MAPF = 1 on the grid with the horizontal spacings divided by the map factors (CDX / m1u, CDY / m2u) and,
!> with metric, J13G * m1u and J23G * m2u (the metric terms carry the map factor of their direction).
!> The mass fluxes and rho*theta fluxes are then those with MAPF = 1 divided by MAPF(2) (x), MAPF(1) (y) and
!> MAPF(1) * MAPF(2) (z). The map factors are powers of two, so that the two steps agree at the rounding level.
!> Only num_diff(I_DENS) is not zero: the numerical diffusion of the momentum and rho*theta enters their fluxes
!> without the factor 1 / MAPF (as in FVM-HEVE), and is therefore not that of the equivalent grid.
!> ( m1u, m2u ) = ( 2, 1 ) distinguishes the two directions.
subroutine check_hivi_mapf_equiv( label, m1u, m2u, metric )
  use scale_const, only: &
     PI => CONST_PI

  character(len=*), intent(in) :: label
  real(RP),         intent(in) :: m1u, m2u    ! uniform map factors (powers of two)
  logical, intent(in), optional :: metric     ! J13G, J23G and F2H varying (hivi_metric_set)

  real(RP), parameter :: dt = 1.0_RP
  ! round-off bound of the comparisons, relative to the change in the step (fields) or the scale (fluxes)
  real(RP), parameter :: TOL = 1.E3_RP * epsilon(1.0_RP)
  integer,  parameter :: NCMP = 11
  character(len=8), parameter :: CNAME(NCMP) = (/ "DENS    ", "MOMZ    ", "MOMX    ", "MOMY    ", "RHOT    ", &
                                                  "MFLX_Z  ", "MFLX_X  ", "MFLX_Y  ", "TFLX_Z  ", "TFLX_X  ", "TFLX_Y  " /)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DENS_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: MAPF_l(IA,JA,2,4)
  real(RP) :: CDX_e(IA), FDX_e(IA-1), RCDX_e(IA), RFDX_e(IA-1)
  real(RP) :: CDY_e(JA), FDY_e(JA-1), RCDY_e(JA), RFDY_e(JA-1)
  ! output (1: map factors, 2: equivalent grid)
  real(RP) :: DENS_r(KA,IA,JA,2), MOMZ_r(KA,IA,JA,2), MOMX_r(KA,IA,JA,2), MOMY_r(KA,IA,JA,2), RHOT_r(KA,IA,JA,2)
  real(RP) :: mflx_r(KA,IA,JA,3,2), tflx_r(KA,IA,JA,3,2)

  real(RP) :: fac(3), fx, fy, fz, cz
  real(RP) :: err(NCMP), scl(NCMP)
  logical  :: l_metric
  integer  :: k, i, j, d, n

  write(*,*) "Test ", trim(label)

  l_metric = .false.; if ( present(metric) ) l_metric = metric

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                   * ( 1.0_RP + 0.01_RP * fx * cz + 0.005_RP * fy )
     REF_rhot_l(k,i,j) = RHOT_i(k,i,j) * ( 1.0_RP - 1.E-4_RP * fy * fz )
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 2.0_RP * fx + 0.5_RP * fz )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 1.0_RP * fy + 0.3_RP * fx * cz )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * ( 0.2_RP * fx * fy + 0.05_RP * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP ) )
     DENS_t(k,i,j) = 1.E-5_RP * fx * cz
     RHOT_t(k,i,j) = 1.E-2_RP * ( fy * fz + 0.5_RP * fx )
     DPRES0(k,i,j) = 20.0_RP * fx * fz
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  ! only the numerical diffusion of the density (see above)
  num_diff(:,:,:,:,:) = 0.0_RP
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) + 0.4_RP )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) + 0.7_RP )
     cz = cos( hivi_zphase(k) )
     do d = 1, 3
        num_diff(k,i,j,I_DENS,d) = 1.E-2_RP * real(d,RP) * ( fx * cz + 0.5_RP * fy )
     end do
  end do
  end do
  end do

  ! equivalent grid
  CDX_e(:) = CDX(:) / m1u
  FDX_e(:) = FDX(:) / m1u
  CDY_e(:) = CDY(:) / m2u
  FDY_e(:) = FDY(:) / m2u
  RCDX_e(:) = 1.0_RP / CDX_e(:)
  RFDX_e(:) = 1.0_RP / FDX_e(:)
  RCDY_e(:) = 1.0_RP / CDY_e(:)
  RFDY_e(:) = 1.0_RP / FDY_e(:)

  ! with the map factors
  J13G_l(:,:,:,:) = J13G(:,:,:,:)
  J23G_l(:,:,:,:) = J23G(:,:,:,:)
  call hivi_mapf_set( MAPF_l, m1u, m2u )
  if ( l_metric ) call hivi_metric_set( J13G_l, J23G_l, .false. )
  call hivi_grid_apply( label//" MAPF", GSQRT, MAPF_l, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  call run( 1, CDX, FDX, RCDX, RFDX, CDY, FDY, RCDY, RFDY, MAPF_l )
  if ( l_metric ) call hivi_metric_restore
  call hivi_mapf_restore

  ! on the equivalent grid
  if ( l_metric ) then
     call hivi_metric_set( J13G_l, J23G_l, .false. )
     J13G_l(:,:,:,:) = J13G_l(:,:,:,:) * m1u
     J23G_l(:,:,:,:) = J23G_l(:,:,:,:) * m2u
  end if
  call hivi_grid_apply( label//" equivalent grid", GSQRT, MAPF, J13G_l, J23G_l, CDZ, CDX_e, CDY_e, FDZ, FDX_e, FDY_e, &
                        RCDZ, RCDX_e, RCDY_e, RFDZ, RFDX_e, RFDY_e )
  call run( 2, CDX_e, FDX_e, RCDX_e, RFDX_e, CDY_e, FDY_e, RCDY_e, RFDY_e, MAPF )
  if ( l_metric ) call hivi_metric_restore
  call hivi_grid_apply_default( label//" restored" )

  err(:) = 0.0_RP
  scl(:) = 0.0_RP
  fac(ZDIR) = 1.0_RP / ( m1u * m2u )
  fac(XDIR) = 1.0_RP / m2u
  fac(YDIR) = 1.0_RP / m1u
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     call cmp( 1, DENS_r(k,i,j,1), DENS_r(k,i,j,2), DENS_r(k,i,j,2) - DENS_i(k,i,j) )
     if ( k < KE ) call cmp( 2, MOMZ_r(k,i,j,1), MOMZ_r(k,i,j,2), MOMZ_r(k,i,j,2) - MOMZ_i(k,i,j) )
     call cmp( 3, MOMX_r(k,i,j,1), MOMX_r(k,i,j,2), MOMX_r(k,i,j,2) - MOMX_i(k,i,j) )
     call cmp( 4, MOMY_r(k,i,j,1), MOMY_r(k,i,j,2), MOMY_r(k,i,j,2) - MOMY_i(k,i,j) )
     call cmp( 5, RHOT_r(k,i,j,1), RHOT_r(k,i,j,2), RHOT_r(k,i,j,2) - RHOT_i(k,i,j) )
     do d = 1, 3
        if ( d == ZDIR .and. k == KE ) cycle
        call cmp( 5+d, mflx_r(k,i,j,d,1), mflx_r(k,i,j,d,2) * fac(d), mflx_r(k,i,j,d,2) * fac(d) )
        call cmp( 8+d, tflx_r(k,i,j,d,1), tflx_r(k,i,j,d,2) * fac(d), tflx_r(k,i,j,d,2) * fac(d) )
     end do
  end do
  end do
  end do
  do n = 1, NCMP
     err(n) = hivi_gmax( err(n) )
     scl(n) = hivi_gmax( scl(n) )
  end do
  write(*,*) trim(label), " relative difference DENS, MOMZ, MOMX, MOMY, RHOT: ", err(1:5) / scl(1:5)
  write(*,*) trim(label), " relative difference MFLX(z,x,y), TFLX(z,x,y): ", err(6:11) / scl(6:11)
  do n = 1, NCMP
     call AssertLessThan(trim(label)//" "//trim(CNAME(n)), TOL * scl(n), err(n))
  end do

contains

  subroutine cmp( n, a, b, s )
    integer,  intent(in) :: n
    real(RP), intent(in) :: a, b, s
    err(n) = max( err(n), abs( a - b ) )
    scl(n) = max( scl(n), abs( s ) )
  end subroutine cmp

  subroutine run( m, CDX_l, FDX_l, RCDX_l, RFDX_l, CDY_l, FDY_l, RCDY_l, RFDY_l, MAPF_r )
    integer,  intent(in) :: m
    real(RP), intent(in) :: CDX_l(IA), FDX_l(IA-1), RCDX_l(IA), RFDX_l(IA-1)
    real(RP), intent(in) :: CDY_l(JA), FDY_l(JA-1), RCDY_l(JA), RFDY_l(JA-1)
    real(RP), intent(in) :: MAPF_r(IA,JA,2,4)
    real(RP) :: PROG_r(KA,IA,JA,VA)
    real(RP) :: momflx_r(KA,IA,JA,3,3)

    mflx_r(:,:,:,:,m) = 0.0_RP
    call hivi_call( label, &
         DENS_r(:,:,:,m), MOMZ_r(:,:,:,m), MOMX_r(:,:,:,m), MOMY_r(:,:,:,m), RHOT_r(:,:,:,m), & ! (out)
         PROG_r,                                            & ! (out)
         mflx_r(:,:,:,:,m), tflx_r(:,:,:,:,m), momflx_r,    & ! (inout,out,out)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         DENS_t, ZERO, ZERO, ZERO, RHOT_t,                  & ! (in)
         PROG_i, PROG_i,                                    & ! (in)
         DPRES0, RT2P, CORIOLIS,                            & ! (in)
         num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
         flag_fct_momentum, flag_fct_t,                     & ! (in)
         flag_fct_along_stream,                             & ! (in)
         CDZ, FDZ, FDX_l, FDY_l,                            & ! (in)
         RCDZ, RCDX_l, RCDY_l, RFDZ, RFDX_l, RFDY_l,        & ! (in)
         PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF_r,          & ! (in)
         REF_dens_l, REF_rhot_l,                            & ! (in)
         .false., .false., .false., .false., .false.,       & ! (in)
         dt, .true., .false.                                ) ! (in)
  end subroutine run

end subroutine check_hivi_mapf_equiv

!> Explicit part of FVM-HIVI with map factors and the Coriolis force, its entropy correction of the mass flux and its
!> buoyancy, with FVM-HEVE as the reference (issue #3904).
!> Both integrate the new variables (issue #3869): FVM-HEVE is set up in them (hivi_dyn_setup) with the same grid,
!> and both are called through hivi_call; the relations below hold for the outputs converted back.
!> HEVE updates the time n (MOM0, DENS0, RHOT0) with the explicit tendency, the pressure gradient force and the
!> buoyancy, all evaluated at the stage (MOM, DENS, RHOT):
!>   MOM_HEVE = MOM0 + dt * ( S + PGF[ DPRES ] + buoyancy[ DENS ] ),  DENS_HEVE = DENS0 + dt * k_D,
!>   RHOT_HEVE = RHOT0 + dt * k_Theta,
!> where S contains the advection (the horizontal part multiplied by MAPF(1) * MAPF(2)), the Coriolis force and
!> the metric term of the map factors (COEF_CF_U, COEF_CF_V), and k_D, k_Theta are the tendencies of the stage.
!> S is the same in HIVI. With the base state b (the time n) and the increment dti of hivi_mode_set, dtrk = dt,
!> r = dti / dtrk and dtb of hivi_dtb, the HIVI step must satisfy
!>   MOMX_HIVI = MOMX0 + dt * ( Su + MAPF(1) * PGFX[ P_N ] ),  Su = ( MOMX_HEVE - MOMX0 ) / dt - MAPF(1) * PGFX[ DPRES ],
!>   MOMY likewise (MAPF(2)),
!>   MOMZ_HIVI = MOMZ0 + dt * ( Sw - J33G dP_N/dz / GSQRT - 0.5 GRAV ( rho'(k+1) + rho'(k) ) ),
!>   Sw = ( MOMZ_HEVE - MOMZ0 ) / dt + J33G dDPRES/dz / GSQRT + 0.5 GRAV ( DDENS(k+1) + DDENS(k) ),
!>   P_N = DPRES0 + RT2P * ( RHOTb - RHOT ) + RT2P * r * ( RHOT_HIVI - RHOT0 ),
!>   rho' = DDENS + ( P_N - DPRES ) / ( RT2P * theta ) + dtb * KK,  KK = k_D - k_Theta / theta,
!> with DPRES = DPRES0 (REF_rhot = RHOT), DDENS = DENS - REF_dens and theta = RHOT / DENS of the stage; and the
!> returned mass flux is that of the momentum at the implicit level plus the entropy correction,
!>   GSQRT * ( MOMb + r * ( MOM_HIVI - MOM0 ) ) / MAPF + E  (J33G / ( MAPF(1) MAPF(2) ) for z),
!>   E = GSQRT * MOM * ( Q(i) + Q(i+1) ) / 2 / MAPF ... (hivi_test_e),  Q = theta_N / theta - 1,
!>   theta_N = RHOT0 / DENS0 + dti * ( k_Theta - theta * k_D ) / DENS  (hivi_test_q),
!> with k_D and k_Theta from the HEVE step: an oracle independent of the Ath of the tests (hivi_test_ath).
!> The state of the time n differs from that of the stage (by about 1E-3 in each variable), so that a term evaluated
!> with the time n instead of the stage (or the reverse) breaks the relations; the controls assert that this
!> difference, the pressure terms of the relations and the entropy correction (the sum of |E| over the faces against
!> that of the change of the mass flux from the stage) are beyond 1E3 times the tolerance, and with
!> IMPLICIT_OFFCENTER >= 0.1, the term of dtb in MOMZ as well.
!> Non-uniform map factors (hivi_mapf_set) and Coriolis parameter, flat terrain, num_diff = 0, no FCT.
!> Only in double precision, like check_hivi_column and check_hivi_bnd_heve; the metric coefficients are set up in
!> full for HEVE. Single precision cannot discriminate (measured on run.conf, 2x2, gfortran, before issue #3904): the
!> error of the form of develop in the momentum relations on these fields is 1.9E-5, 7.5E-6, 1.1E-4 of the
!> increment (MOMX, MOMY, MOMZ), that of FVM-HIVI 3.2E-5, 1.6E-5, 1.9E-4; with a tolerance of 10 times that of
!> develop, the pressure term of MOMZ is only 640 times it and the difference of the time n from the stage 0.7 (MOMZ)
!> to 61 (MOMX) times it, below the 1E3 required of the controls. So in the single-precision build no test compares
!> the Coriolis force and the metric terms of the map factors with flow with FVM-HEVE.
subroutine check_hivi_heve
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV

  real(RP), parameter :: dt = 1.0_RP
  ! tolerance from the accuracy of the linear solver, as in check_hivi_identity (relative to the change in the step)
  real(RP), parameter :: TOL = 540.0_RP * 1.E-10_RP + 1.E-11_RP

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  ! the time n
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: REF_dens_l(KA,IA,JA)
  real(RP) :: RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: CORIOLI_l(IA,JA), MAPF_l(IA,JA,2,4)
  ! output (1: HIVI, 2: HEVE)
  real(RP) :: DENS_r(KA,IA,JA,2), MOMZ_r(KA,IA,JA,2), MOMX_r(KA,IA,JA,2), MOMY_r(KA,IA,JA,2), RHOT_r(KA,IA,JA,2)
  real(RP) :: mflx_h(KA,IA,JA,3)

  character(len=4), parameter :: SNAME(2) = (/ "HIVI", "HEVE" /)

  real(RP) :: PN(KA,IA,JA), POTT(KA,IA,JA)
  real(RP) :: KK(KA,IA,JA), QTH(KA,IA,JA), EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  real(RP) :: drho(KA)
  real(RP) :: fx, fy, fz, cz, expect, pw, m12
  real(RP) :: err(3), scl(3), cpg(3), c0(3), emf(3), smf(3), cdtb
  real(DP) :: esum, isum
  ! the base state of the implicit terms
  real(RP) :: DENS_b(KA,IA,JA), MOMZ_b(KA,IA,JA), MOMX_b(KA,IA,JA), MOMY_b(KA,IA,JA), RHOT_b(KA,IA,JA)
  real(RP) :: dti, rr, dtb
  integer  :: k, i, j, d

  write(*,*) "Test HIVI HEVE reference MAPF Coriolis"

  do j = 1, JA
  do i = 1, IA
     fy = sin( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     CORIOLI_l(i,j) = 1.E-3_RP * ( 1.0_RP + 0.5_RP * fy )
  end do
  end do
  call set_grid

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                   * ( 1.0_RP + 0.01_RP * fx * cz + 0.005_RP * fy )
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 20.0_RP * fx + 5.0_RP * fz + 10.0_RP )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 10.0_RP * fy + 3.0_RP * fx * cz - 8.0_RP )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * ( 0.2_RP * fx * fy + 0.05_RP * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP ) )
     RHOT_t(k,i,j) = 1.E-2_RP * ( fy * fz + 0.5_RP * fx )
     DPRES0(k,i,j) = 20.0_RP * fx * fz
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  ! the time n: the stage times 1 + 1E-3 times a wave different for each variable
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     pw = 2.0_RP * PI * ( real(hivi_ig(i),RP) / real(IMAXG,RP) + 2.0_RP * real(hivi_jg(j),RP) / real(JMAXG,RP) ) &
        + 0.7_RP * real(k,RP)
     DENS_0(k,i,j) = DENS_i(k,i,j) * ( 1.0_RP + 1.E-3_RP * sin( pw ) )
     MOMZ_0(k,i,j) = MOMZ_i(k,i,j) * ( 1.0_RP + 1.E-3_RP * sin( pw + 1.0_RP ) )
     MOMX_0(k,i,j) = MOMX_i(k,i,j) * ( 1.0_RP + 1.E-3_RP * sin( pw + 2.0_RP ) )
     MOMY_0(k,i,j) = MOMY_i(k,i,j) * ( 1.0_RP + 1.E-3_RP * sin( pw + 3.0_RP ) )
     RHOT_0(k,i,j) = RHOT_i(k,i,j) * ( 1.0_RP + 1.E-3_RP * sin( pw + 4.0_RP ) )
  end do
  end do
  end do
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  ! FVM-HIVI (set up by the caller)
  call run( 1 )

  ! FVM-HEVE in the new variables, with the same grid
  call hivi_mapf_restore
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HEVE" )
  call set_grid
  call run( 2 )
  call hivi_mapf_restore
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call set_grid

  ! the base state and the increment of the implicit terms
  call hivi_base( DENS_b, DENS_0, DENS_i )
  call hivi_base( MOMZ_b, MOMZ_0, MOMZ_i )
  call hivi_base( MOMX_b, MOMX_0, MOMX_i )
  call hivi_base( MOMY_b, MOMY_0, MOMY_i )
  call hivi_base( RHOT_b, RHOT_0, RHOT_i )
  dti = hivi_dti( dt )
  rr  = dti / dt
  dtb = hivi_dtb( dt )

  ! pressure of HIVI at the implicit level
  PN(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     PN(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT_b(k,i,j) - RHOT_i(k,i,j) ) &
               + RT2P(k,i,j) * rr * ( RHOT_r(k,i,j,1) - RHOT_0(k,i,j) )
  end do
  end do
  end do
  call COMM_vars8( PN, 1 )
  call COMM_wait ( PN, 1 )

  ! the rate of change of the density at constant rho*theta at the stage from the HEVE step, the relative change of
  ! the potential temperature to the implicit level and the entropy correction of the mass flux
  POTT(:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
  KK(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     KK(k,i,j) = ( DENS_r(k,i,j,2) - DENS_0(k,i,j) ) / dt &
               - ( RHOT_r(k,i,j,2) - RHOT_0(k,i,j) ) / ( dt * POTT(k,i,j) )
  end do
  end do
  end do
  call hivi_test_q( QTH, KK, DENS_0, RHOT_0, DENS_i, POTT, dti )
  call hivi_test_e( EX, EY, EZ, QTH, MOMX_i, MOMY_i, MOMZ_i, J13G, J23G, MAPF_l )

  err(:) = 0.0_RP
  scl(:) = 0.0_RP
  cpg(:) = 0.0_RP
  c0(:) = 0.0_RP
  cdtb = 0.0_RP
  do j = JS, JE
  do i = IS, IE
     do k = KS, KE
        expect = MOMX_r(k,i,j,2) + dt * MAPF_l(i,j,1,I_UY) &
               * ( hivi_pgfx( PN, k, i, j, GSQRT, J13G, RFDX, RCDZ ) - hivi_pgfx( DPRES0, k, i, j, GSQRT, J13G, RFDX, RCDZ ) )
        err(1) = max( err(1), abs( MOMX_r(k,i,j,1) - expect ) )
        scl(1) = max( scl(1), abs( MOMX_r(k,i,j,1) - MOMX_0(k,i,j) ) )
        cpg(1) = max( cpg(1), abs( expect - MOMX_r(k,i,j,2) ) )
        c0(1) = max( c0(1), abs( MOMX_0(k,i,j) - MOMX_i(k,i,j) ) )
        expect = MOMY_r(k,i,j,2) + dt * MAPF_l(i,j,2,I_XV) &
               * ( hivi_pgfy( PN, k, i, j, GSQRT, J23G, RFDY, RCDZ ) - hivi_pgfy( DPRES0, k, i, j, GSQRT, J23G, RFDY, RCDZ ) )
        err(2) = max( err(2), abs( MOMY_r(k,i,j,1) - expect ) )
        scl(2) = max( scl(2), abs( MOMY_r(k,i,j,1) - MOMY_0(k,i,j) ) )
        cpg(2) = max( cpg(2), abs( expect - MOMY_r(k,i,j,2) ) )
        c0(2) = max( c0(2), abs( MOMY_0(k,i,j) - MOMY_i(k,i,j) ) )
        ! difference of the density of the buoyancy of HIVI from that of HEVE (DDENS at the stage)
        drho(k) = ( PN(k,i,j) - DPRES0(k,i,j) ) / ( RT2P(k,i,j) * POTT(k,i,j) ) + dtb * KK(k,i,j)
     end do
     do k = KS, KE-1
        expect = MOMZ_r(k,i,j,2) + dt * ( &
               - J33G * ( ( PN(k+1,i,j) - DPRES0(k+1,i,j) ) - ( PN(k,i,j) - DPRES0(k,i,j) ) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW) &
               - 0.5_RP * GRAV * ( drho(k+1) + drho(k) ) )
        err(3) = max( err(3), abs( MOMZ_r(k,i,j,1) - expect ) )
        scl(3) = max( scl(3), abs( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) )
        cpg(3) = max( cpg(3), abs( expect - MOMZ_r(k,i,j,2) ) )
        c0(3) = max( c0(3), abs( MOMZ_0(k,i,j) - MOMZ_i(k,i,j) ) )
        cdtb = max( cdtb, abs( dt * 0.5_RP * GRAV * dtb * ( KK(k+1,i,j) + KK(k,i,j) ) ) )
     end do
  end do
  end do
  do d = 1, 3
     err(d) = hivi_gmax( err(d) )
     scl(d) = hivi_gmax( scl(d) )
     cpg(d) = hivi_gmax( cpg(d) )
     c0(d) = hivi_gmax( c0(d) )
  end do
  cdtb = hivi_gmax( cdtb )

  ! the mass fluxes: of the momentum at the implicit level plus the entropy correction
  emf(:) = 0.0_RP
  smf(:) = 0.0_RP
  esum = 0.0_DP
  isum = 0.0_DP
  do j = JS, JE
  do i = IS, IE
     m12 = MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY)
     do k = KS, KE
        expect = GSQRT(k,i,j,I_UYZ) * ( MOMX_b(k,i,j) + rr * ( MOMX_r(k,i,j,1) - MOMX_0(k,i,j) ) ) / MAPF_l(i,j,2,I_UY) &
               + EX(k,i,j)
        emf(1) = max( emf(1), abs( mflx_h(k,i,j,XDIR) - expect ) )
        smf(1) = max( smf(1), abs( expect ) )
        isum = isum + abs( expect - EX(k,i,j) - GSQRT(k,i,j,I_UYZ) * MOMX_i(k,i,j) / MAPF_l(i,j,2,I_UY) )
        expect = GSQRT(k,i,j,I_XVZ) * ( MOMY_b(k,i,j) + rr * ( MOMY_r(k,i,j,1) - MOMY_0(k,i,j) ) ) / MAPF_l(i,j,1,I_XV) &
               + EY(k,i,j)
        emf(2) = max( emf(2), abs( mflx_h(k,i,j,YDIR) - expect ) )
        smf(2) = max( smf(2), abs( expect ) )
        isum = isum + abs( expect - EY(k,i,j) - GSQRT(k,i,j,I_XVZ) * MOMY_i(k,i,j) / MAPF_l(i,j,1,I_XV) )
        esum = esum + abs( EX(k,i,j) ) + abs( EY(k,i,j) )
     end do
     do k = KS, KE-1
        expect = J33G * ( MOMZ_b(k,i,j) + rr * ( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) ) / m12 + EZ(k,i,j)
        emf(3) = max( emf(3), abs( mflx_h(k,i,j,ZDIR) - expect ) )
        smf(3) = max( smf(3), abs( expect ) )
        isum = isum + abs( expect - EZ(k,i,j) - J33G * MOMZ_i(k,i,j) / m12 )
        esum = esum + abs( EZ(k,i,j) )
     end do
  end do
  end do
  do d = 1, 3
     emf(d) = hivi_gmax( emf(d) )
     smf(d) = hivi_gmax( smf(d) )
  end do
  esum = hivi_gsum( esum )
  isum = hivi_gsum( isum )

  write(*,*) "HIVI HEVE reference MAPF Coriolis relative error MOMX, MOMY, MOMZ: ", err(:) / scl(:)
  write(*,*) "HIVI HEVE reference MAPF Coriolis relative error MFLX_X, MFLX_Y, MFLX_Z: ", emf(:) / smf(:)
  write(*,*) "HIVI HEVE reference MAPF Coriolis controls / tolerance: the pressure terms ", cpg(:) / ( TOL * scl(:) ), &
             ", the time n - the stage ", c0(:) / ( TOL * scl(:) ), ", dtb ", cdtb / ( TOL * scl(3) ), &
             ", the entropy correction ", real( esum / isum, RP ) / TOL
  call AssertLessThan("HIVI HEVE reference MAPF Coriolis MOMX", TOL * scl(1), err(1))
  call AssertLessThan("HIVI HEVE reference MAPF Coriolis MOMY", TOL * scl(2), err(2))
  call AssertLessThan("HIVI HEVE reference MAPF Coriolis MOMZ", TOL * scl(3), err(3))
  do d = 1, 3
     ! round-off (the mass flux and the momentum come from the same solution)
     call AssertLessThan("HIVI HEVE reference MAPF Coriolis mass flux "//char(ichar('0')+d), &
                         1.E3_RP * epsilon(1.0_RP) * smf(d), emf(d))
  end do
  do d = 1, 3
     call AssertGreaterThan("HIVI HEVE reference MAPF Coriolis control pressure term "//char(ichar('0')+d), &
                            1.E3_RP * TOL * scl(d), cpg(d))
     call AssertGreaterThan("HIVI HEVE reference MAPF Coriolis control time n "//char(ichar('0')+d), &
                            1.E3_RP * TOL * scl(d), c0(d))
  end do
  call AssertGreaterThan("HIVI HEVE reference MAPF Coriolis control entropy correction", &
                         real( 1.E3_DP * TOL * isum, RP ), real( esum, RP ))
  if ( hivi_beta >= 0.1_RP ) &
  call AssertGreaterThan("HIVI HEVE reference MAPF Coriolis control dtb", 1.E3_RP * TOL * scl(3), cdtb)

  call hivi_mapf_restore
  call hivi_grid_apply_default( "HIVI HEVE reference MAPF Coriolis restored" )

contains

  !> the map factors and the Coriolis parameter of the check, also for the scheme set up again
  subroutine set_grid
    call hivi_mapf_set( MAPF_l, CORIOLI_l=CORIOLI_l )
    call hivi_grid_apply( "HIVI HEVE reference MAPF Coriolis", GSQRT, MAPF_l, J13G, J23G, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  end subroutine set_grid

  subroutine run( m )
    integer, intent(in) :: m
    real(RP) :: PROG_r(KA,IA,JA,VA)
    real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)

    mflx_r(:,:,:,:) = 0.0_RP
    call hivi_call( trim(SNAME(m))//" reference MAPF Coriolis", &
         DENS_r(:,:,:,m), MOMZ_r(:,:,:,m), MOMX_r(:,:,:,m), MOMY_r(:,:,:,m), RHOT_r(:,:,:,m), & ! (out)
         PROG_r,                                            & ! (out)
         mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
         DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
         PROG_i, PROG_i,                                    & ! (in)
         DPRES0, RT2P, CORIOLI_l,                           & ! (in)
         num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
         .false., .false.,                                  & ! (in)
         flag_fct_along_stream,                             & ! (in)
         CDZ, FDZ, FDX, FDY,                                & ! (in)
         RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
         PHI, GSQRT, J13G, J23G, J33G, MAPF_l,              & ! (in)
         REF_dens_l, RHOT_i,                                & ! (in)
         .false., .false., .false., .false., .false.,       & ! (in)
         dt, .true., .false.                                ) ! (in)
    if ( m == 1 ) mflx_h(:,:,:,:) = mflx_r(:,:,:,:)
  end subroutine run

end subroutine check_hivi_heve

!> MOMZ equation of FVM-HIVI in a horizontally uniform column, with FVM-HEVE as the reference of the explicit part
!> (both in the new variables, as in check_hivi_heve).
!> HIVI solves the vertical acoustic and buoyancy terms with the potential temperature at the faces of the flux
!> scheme in the upwind direction of MOMZ at the stage. The explicit tendency of MOMZ, Sw, and the tendencies of the
!> density and rho*theta of the stage, k_D and k_Theta, are obtained from an FVM-HEVE step, whose pressure and
!> density are those of the stage,
!>   Sw = ( MOMZ_HEVE - MOMZ0 ) / dt + J33G dDPRES0/dz / GSQRT + 0.5 GRAV ( DDENS(k+1) + DDENS(k) ),
!>   k_D = ( DENS_HEVE - DENS0 ) / dt,  k_Theta = ( RHOT_HEVE - RHOT0 ) / dt
!> (DPRES = DPRES0 with REF_rhot = RHOT, DDENS = DENS - REF_dens; HEVE without the FCT, which HIVI does not have),
!> and the HIVI step must satisfy (issue #3904; base state b, the time n, increment dti of hivi_mode_set, dtrk = dt,
!> r = dti / dtrk, dtb of hivi_dtb)
!>   MOMZ_HIVI = MOMZ0 + dt * ( Sw - J33G dP/dz / GSQRT - 0.5 GRAV ( rho'(k+1) + rho'(k) ) ),
!>   P = DPRES0 + RT2P * ( RHOTb - RHOT ) + RT2P * r * ( RHOT_HIVI - RHOT0 ),
!>   rho' = DDENS + ( P - DPRES0 ) / ( RT2P * theta ) + dtb * ( k_D - k_Theta / theta ),
!> and its vertical mass flux is J33G ( MOMZb + r ( MOMZ_HIVI - MOMZ0 ) ) / ( MAPF(1) MAPF(2) ) + E_z, with the
!> entropy correction E_z of hivi_test_e from Q of hivi_test_q (with k_D and k_Theta of HEVE).
!> The time n (MOMZ0, DENS0, RHOT0, ...) differs from the stage (by about 1E-3 in each variable, horizontally
!> uniform), so that a term evaluated with the time n instead of the stage (or the reverse) breaks the relation (the
!> control: the density of the time n in DDENS).
!> The horizontal momentum (no horizontal pressure gradient) must be that of HEVE.
!> Stratified column with heating, DDENS /= 0 and MOMZ of both signs, for each flux type.
!> Only in double precision: TOL (about 5.4e-8) is below the epsilon of single precision (1.2e-7). On the grid of
!> the module (HEVE takes the metrics from scale_atmos_dyn_fvm_metric).
subroutine check_hivi_column
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV
  use scale_atmos_dyn_fvm_flux, only: &
     ATMOS_DYN_FVM_flux_setup, &
     ATMOS_DYN_FVM_flux_valueW_Z

  real(RP), parameter :: dt = 1.0_RP
  ! tolerance from the accuracy of the linear solver, as in check_hivi_identity (relative to the change in the step)
  real(RP), parameter :: TOL = 540.0_RP * 1.E-10_RP + 1.E-11_RP
  integer,  parameter :: NTYPE = 5
  character(len=H_SHORT), parameter :: FTYPE(NTYPE) = (/ "UD1         ", "CD2         ", "UD3         ", &
                                                         "UD3KOREN1993", "CD4         " /)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  ! the time n
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  ! output (1: HIVI, 2: HEVE)
  real(RP) :: DENS_r(KA,IA,JA,2), MOMZ_r(KA,IA,JA,2), MOMX_r(KA,IA,JA,2), MOMY_r(KA,IA,JA,2), RHOT_r(KA,IA,JA,2)
  real(RP) :: mflx_r(KA,IA,JA,3,2), tflx_r(KA,IA,JA,3,2)

  character(len=4), parameter :: SNAME(2) = (/ "HIVI", "HEVE" /)

  real(RP) :: POTT(KA), P(KA), rho(KA)
  real(RP) :: PT3(KA,IA,JA), KK(KA,IA,JA), QTH(KA,IA,JA), EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  real(RP) :: sw, expect, alt
  real(RP) :: err(3), scl(3), err_alt, ce
  ! the base state of the implicit terms
  real(RP) :: DENS_b(KA,IA,JA), MOMZ_b(KA,IA,JA), RHOT_b(KA,IA,JA)
  real(RP) :: dti, rr, dtb
  integer  :: k, i, j, n, d

  write(*,*) "Test HIVI column"

  ! horizontally uniform
  do k = 1, KA
     REF_dens_l(k,:,:) = 1.2_RP - 0.01_RP * real(k,RP)
     DENS_i(k,:,:) = REF_dens_l(k,:,:) * ( 1.0_RP + 0.01_RP * sin( 0.9_RP * real(k,RP) ) )
     RHOT_i(k,:,:) = DENS_i(k,:,:) * ( 300.0_RP + 3.0_RP * real(k-KS,RP) )
     REF_rhot_l(k,:,:) = RHOT_i(k,:,:)
     MOMX_i(k,:,:) = 1.5_RP * DENS_i(k,:,:)
     MOMY_i(k,:,:) = - 0.7_RP * DENS_i(k,:,:)
     MOMZ_i(k,:,:) = 0.3_RP * DENS_i(k,:,:) * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP )
     RHOT_t(k,:,:) = 0.05_RP * sin( hivi_zphase(k) )
     DPRES0(k,:,:) = 10.0_RP * cos( 0.7_RP * real(k,RP) )
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  ! the time n: the stage times 1 + 1E-3 times a wave in z different for each variable
  do k = 1, KA
     DENS_0(k,:,:) = DENS_i(k,:,:) * ( 1.0_RP + 1.E-3_RP * sin( 1.3_RP * real(k,RP) ) )
     MOMZ_0(k,:,:) = MOMZ_i(k,:,:) * ( 1.0_RP + 1.E-3_RP * sin( 1.3_RP * real(k,RP) + 1.0_RP ) )
     MOMX_0(k,:,:) = MOMX_i(k,:,:) * ( 1.0_RP + 1.E-3_RP * sin( 1.3_RP * real(k,RP) + 2.0_RP ) )
     MOMY_0(k,:,:) = MOMY_i(k,:,:) * ( 1.0_RP + 1.E-3_RP * sin( 1.3_RP * real(k,RP) + 3.0_RP ) )
     RHOT_0(k,:,:) = RHOT_i(k,:,:) * ( 1.0_RP + 1.E-3_RP * sin( 1.3_RP * real(k,RP) + 4.0_RP ) )
  end do
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  call hivi_base( DENS_b, DENS_0, DENS_i )
  call hivi_base( MOMZ_b, MOMZ_0, MOMZ_i )
  call hivi_base( RHOT_b, RHOT_0, RHOT_i )

  do n = 1, NTYPE
     call ATMOS_DYN_FVM_flux_setup( FTYPE(n), DYN_FVM_FLUX_TYPE_TRACER )

     ! FVM-HIVI (set up by the caller)
     call run( 1 )

     ! FVM-HEVE in the new variables (the setup of the dynamics sets the flux scheme of the module)
     call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HEVE" )
     call ATMOS_DYN_FVM_flux_setup( FTYPE(n), DYN_FVM_FLUX_TYPE_TRACER )
     call hivi_grid_apply_default( "HEVE column" )
     call run( 2 )
     call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
     call ATMOS_DYN_FVM_flux_setup( FTYPE(n), DYN_FVM_FLUX_TYPE_TRACER )
     call hivi_grid_apply_default( "HIVI column" )
     dti = hivi_dti( dt )
     rr  = dti / dt
     dtb = hivi_dtb( dt )

     ! the tendencies of the stage from the HEVE step, the relative change of the potential temperature to the
     ! implicit level and the entropy correction of the mass flux
     PT3(:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
     KK(:,:,:) = 0.0_RP
     do j = JS, JE
     do i = IS, IE
     do k = KS, KE
        KK(k,i,j) = ( DENS_r(k,i,j,2) - DENS_0(k,i,j) ) / dt &
                  - ( RHOT_r(k,i,j,2) - RHOT_0(k,i,j) ) / ( dt * PT3(k,i,j) )
     end do
     end do
     end do
     call hivi_test_q( QTH, KK, DENS_0, RHOT_0, DENS_i, PT3, dti )
     call hivi_test_e( EX, EY, EZ, QTH, MOMX_i, MOMY_i, MOMZ_i, J13G, J23G, MAPF )

     err(:) = 0.0_RP
     scl(:) = 0.0_RP
     err_alt = 0.0_RP
     ce = 0.0_RP
     do j = JS, JE
     do i = IS, IE
        POTT(:) = PT3(:,i,j)
        do k = KS, KE
           P(k) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT_b(k,i,j) - RHOT_i(k,i,j) ) &
                + RT2P(k,i,j) * rr * ( RHOT_r(k,i,j,1) - RHOT_0(k,i,j) )
           rho(k) = ( DENS_i(k,i,j) - REF_dens_l(k,i,j) ) + ( P(k) - DPRES0(k,i,j) ) / ( RT2P(k,i,j) * POTT(k) ) &
                  + dtb * KK(k,i,j)
        end do
        do k = KS, KE-1
           ! from the HEVE step: the pressure and the density of the stage
           sw = ( MOMZ_r(k,i,j,2) - MOMZ_0(k,i,j) ) / dt &
              + J33G * ( DPRES0(k+1,i,j) - DPRES0(k,i,j) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW) &
              + 0.5_RP * GRAV * ( ( DENS_i(k+1,i,j) - REF_dens_l(k+1,i,j) ) + ( DENS_i(k,i,j) - REF_dens_l(k,i,j) ) )
           expect = MOMZ_0(k,i,j) + dt * ( sw - J33G * ( P(k+1) - P(k) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW) &
                                              - 0.5_RP * GRAV * ( rho(k+1) + rho(k) ) )
           ! control: with the density of the time n instead of that of the stage in DDENS
           alt = expect - dt * 0.5_RP * GRAV * ( ( DENS_0(k+1,i,j) - DENS_i(k+1,i,j) ) + ( DENS_0(k,i,j) - DENS_i(k,i,j) ) )
           err(1) = max( err(1), abs( MOMZ_r(k,i,j,1) - expect ) )
           err_alt = max( err_alt, abs( MOMZ_r(k,i,j,1) - alt ) )
           scl(1) = max( scl(1), abs( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) )
           ! the vertical mass flux
           expect = J33G * ( MOMZ_b(k,i,j) + rr * ( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) ) &
                  / ( MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) ) + EZ(k,i,j)
           err(3) = max( err(3), abs( mflx_r(k,i,j,ZDIR,1) - expect ) )
           scl(3) = max( scl(3), abs( expect ) )
           ce = max( ce, abs( EZ(k,i,j) ) )
        end do
     end do
     end do
     err(2) = max( maxval( abs( MOMX_r(KS:KE,IS:IE,JS:JE,1) - MOMX_r(KS:KE,IS:IE,JS:JE,2) ) ), &
                   maxval( abs( MOMY_r(KS:KE,IS:IE,JS:JE,1) - MOMY_r(KS:KE,IS:IE,JS:JE,2) ) ) )
     scl(2) = max( maxval( abs( MOMX_r(KS:KE,IS:IE,JS:JE,2) ) ), maxval( abs( MOMY_r(KS:KE,IS:IE,JS:JE,2) ) ) )
     do d = 1, 3
        err(d) = hivi_gmax( err(d) )
        scl(d) = hivi_gmax( scl(d) )
     end do
     err_alt = hivi_gmax( err_alt )
     ce = hivi_gmax( ce )
     write(*,*) "HIVI column ", trim(FTYPE(n)), " relative error MOMZ, MOMX/MOMY, MFLX_Z; MOMZ with DENS0: ", &
                err(1:3) / scl(1:3), err_alt / scl(1), "; max |E_z| / max |MFLX_Z|: ", ce / scl(3)
     call AssertLessThan("HIVI column "//trim(FTYPE(n))//" MOMZ", TOL * scl(1), err(1))
     call AssertLessThan("HIVI column "//trim(FTYPE(n))//" MOMX,MOMY", TOL * scl(2), err(2))
     ! round-off (the mass flux and the momentum come from the same solution)
     call AssertLessThan("HIVI column "//trim(FTYPE(n))//" MFLX_Z", 1.E3_RP * epsilon(1.0_RP) * scl(3), err(3))
     call AssertGreaterThan("HIVI column "//trim(FTYPE(n))//" power", 100.0_RP * TOL * scl(1), err_alt)
     call AssertGreaterThan("HIVI column "//trim(FTYPE(n))//" control E_z", 1.E3_RP * 1.E3_RP * epsilon(1.0_RP) * scl(3), ce)
  end do

  ! restore the flux scheme
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, DYN_FVM_FLUX_TYPE_TRACER )

contains

  subroutine run( m )
    integer, intent(in) :: m
    real(RP) :: PROG_r(KA,IA,JA,VA)
    real(RP) :: momflx_r(KA,IA,JA,3,3)

    mflx_r(:,:,:,:,m) = 0.0_RP
    call hivi_call( SNAME(m)//" column", &
         DENS_r(:,:,:,m), MOMZ_r(:,:,:,m), MOMX_r(:,:,:,m), MOMY_r(:,:,:,m), RHOT_r(:,:,:,m), & ! (out)
         PROG_r,                                            & ! (out)
         mflx_r(:,:,:,:,m), tflx_r(:,:,:,:,m), momflx_r,    & ! (inout,out,out)
         DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
         PROG_i, PROG_i,                                    & ! (in)
         DPRES0, RT2P, CORIOLIS,                            & ! (in)
         num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
         flag_fct_momentum .and. m /= 2, flag_fct_t .and. m /= 2, & ! (in)
         flag_fct_along_stream,                             & ! (in)
         CDZ, FDZ, FDX, FDY,                                & ! (in)
         RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
         PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
         REF_dens_l, REF_rhot_l,                            & ! (in)
         .false., .false., .false., .false., .false.,       & ! (in)
         dt, .true., .false.                                ) ! (in)
  end subroutine run

end subroutine check_hivi_column


!-------------------------------------------------------------------------------
! Tests of FVM-HIVI with prescribed (non-periodic) lateral boundaries (#3497).
! At a prescribed boundary face b (W: i = IS-1, E: i = IE, S: j = JS-1, N: j = JE) the normal momentum is that of the
! stage and the mass flux is the incoming mflx_hi (F_b), which the short step must not change; the momentum at b is
! returned as the input momentum. The rows of the cells next to b do not couple across b, and F_b enters only the right-hand side.
!-------------------------------------------------------------------------------

!> global sum (double precision)
real(DP) function hivi_gsum( val )
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD
  real(DP), intent(in) :: val
  real(DP) :: gv
  integer :: ierr
  call MPI_Allreduce( val, gv, 1, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
  hivi_gsum = gv
end function hivi_gsum

!> prescribed lateral boundaries (W, E, S, N) of this process: those of the domain, or all four (allflags);
!> and the range of the faces at which the momentum responds to the pressure (implicit faces)
subroutine hivi_bnd_flags( allflags, bnd, ifs, ife, jfs, jfe )
  use scale_prc_cartesC, only: &
     PRC_HAS_W, PRC_HAS_E, PRC_HAS_S, PRC_HAS_N
  logical, intent(in)  :: allflags
  logical, intent(out) :: bnd(4)
  integer, intent(out) :: ifs, ife, jfs, jfe
  if ( allflags ) then
     bnd(:) = .true.
  else
     bnd(1) = .not. PRC_HAS_W
     bnd(2) = .not. PRC_HAS_E
     bnd(3) = .not. PRC_HAS_S
     bnd(4) = .not. PRC_HAS_N
  end if
  ifs = IS-1; if ( bnd(1) ) ifs = IS
  ife = IE  ; if ( bnd(2) ) ife = IE-1
  jfs = JS-1; if ( bnd(3) ) jfs = JS
  jfe = JE  ; if ( bnd(4) ) jfe = JE-1
end subroutine hivi_bnd_flags

!> the cell (i,j) is in the halo outside a prescribed lateral boundary
logical function hivi_bnd_outside( bnd, i, j )
  logical, intent(in) :: bnd(4)
  integer, intent(in) :: i, j
  hivi_bnd_outside = ( bnd(1) .and. i < IS ) .or. ( bnd(2) .and. i > IE ) &
                .or. ( bnd(3) .and. j < JS ) .or. ( bnd(4) .and. j > JE )
end function hivi_bnd_outside

!> State of the tests of FVM-HIVI with prescribed lateral boundaries bnd (W, E, S, N):
!> - interior and the halo between the processes: the non-uniform state of check_hivi_heve (a function of the global
!>   indices, so that no exchange is needed, except across the boundary of a domain periodic in x or y, where the
!>   global indices do not wrap: a check that needs the same fluxes in the two processes at a shared face, such as a
!>   global budget, exchanges the input with hivi_bnd_exchange_input; a check local to each process need not);
!> - halo outside a prescribed boundary: a different state (density, potential temperature and momentum);
!> - normal momentum at the boundary faces IE (E) and JE (N): that of the halo state;
!> - mass flux mflx_i: zero except at the boundary faces, where it is GSQRT * MOM / MAPF times 0.6 - 1.2 cos(...)
!>   (an offset of the mass adjustment), which flips its sign against the momentum at some faces (asserted, if a
!>   boundary exists in any process).
subroutine hivi_bnd_state( label, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, mflx_i, REF_dens_l, MAPF_l, bnd )
  use scale_const, only: &
     PI => CONST_PI
  character(len=*), intent(in)  :: label
  real(RP),         intent(out) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA)
  real(RP),         intent(out) :: RHOT_i(KA,IA,JA)
  real(RP),         intent(out) :: mflx_i(KA,IA,JA,3)
  real(RP),         intent(out) :: REF_dens_l(KA,IA,JA)
  real(RP),         intent(in)  :: MAPF_l(IA,JA,2,4)
  logical,          intent(in)  :: bnd(4)

  real(RP) :: fx, fy, fz, cz, db, fac
  real(DP) :: nflip, nface
  integer  :: k, i, j

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     cz = cos( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     db = REF_dens_l(k,i,j) * ( 1.05_RP + 0.02_RP * sin( 0.7_RP * real(k,RP) ) )
     if ( hivi_bnd_outside( bnd, i, j ) ) then
        DENS_i(k,i,j) = db
        RHOT_i(k,i,j) = db * ( 305.0_RP + 2.5_RP * real(k-KS,RP) )
        MOMX_i(k,i,j) = db * ( 15.0_RP + 4.0_RP * cz + 3.0_RP * sin( 0.5_RP * real(hivi_jg(j),RP) ) )
        MOMY_i(k,i,j) = db * ( - 6.0_RP + 3.0_RP * fz + 2.0_RP * cos( 0.6_RP * real(hivi_ig(i),RP) ) )
        MOMZ_i(k,i,j) = db * 0.05_RP * fz
     else
        DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 0.01_RP * fx * fz + 0.005_RP * fy )
        RHOT_i(k,i,j) = DENS_i(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) ) &
                      * ( 1.0_RP + 0.01_RP * fx * cz + 0.005_RP * fy )
        MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 20.0_RP * fx + 5.0_RP * fz + 10.0_RP )
        MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 10.0_RP * fy + 3.0_RP * fx * cz - 8.0_RP )
        MOMZ_i(k,i,j) = DENS_i(k,i,j) * ( 0.2_RP * fx * fy + 0.05_RP * cos( 2.0_RP * PI * real(k,RP) / 5.0_RP ) )
     end if
     ! prescribed normal momentum at the eastern and northern boundary faces
     if ( bnd(2) .and. i == IE ) MOMX_i(k,i,j) = db * ( 15.0_RP + 4.0_RP * cz + 3.0_RP * sin( 0.5_RP * real(hivi_jg(j),RP) ) )
     if ( bnd(4) .and. j == JE ) MOMY_i(k,i,j) = db * ( - 6.0_RP + 3.0_RP * fz + 2.0_RP * cos( 0.6_RP * real(hivi_ig(i),RP) ) )
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP

  ! prescribed mass flux at the boundary faces
  mflx_i(:,:,:,:) = 0.0_RP
  nflip = 0.0_DP
  nface = 0.0_DP
  do j = JS, JE
  do k = KS, KE
     fac = 0.6_RP - 1.2_RP * cos( 0.9_RP * real(k,RP) + 1.7_RP * real(hivi_jg(j),RP) )
     if ( bnd(1) ) then
        mflx_i(k,IS-1,j,XDIR) = GSQRT(k,IS-1,j,I_UYZ) * MOMX_i(k,IS-1,j) / MAPF_l(IS-1,j,2,I_UY) * fac
        nface = nface + 1.0_DP
        if ( mflx_i(k,IS-1,j,XDIR) * MOMX_i(k,IS-1,j) < 0.0_RP ) nflip = nflip + 1.0_DP
     end if
     if ( bnd(2) ) then
        mflx_i(k,IE,j,XDIR) = GSQRT(k,IE,j,I_UYZ) * MOMX_i(k,IE,j) / MAPF_l(IE,j,2,I_UY) * fac
        nface = nface + 1.0_DP
        if ( mflx_i(k,IE,j,XDIR) * MOMX_i(k,IE,j) < 0.0_RP ) nflip = nflip + 1.0_DP
     end if
  end do
  end do
  do i = IS, IE
  do k = KS, KE
     fac = 0.6_RP - 1.2_RP * cos( 0.9_RP * real(k,RP) + 1.7_RP * real(hivi_ig(i),RP) )
     if ( bnd(3) ) then
        mflx_i(k,i,JS-1,YDIR) = GSQRT(k,i,JS-1,I_XVZ) * MOMY_i(k,i,JS-1) / MAPF_l(i,JS-1,1,I_XV) * fac
        nface = nface + 1.0_DP
        if ( mflx_i(k,i,JS-1,YDIR) * MOMY_i(k,i,JS-1) < 0.0_RP ) nflip = nflip + 1.0_DP
     end if
     if ( bnd(4) ) then
        mflx_i(k,i,JE,YDIR) = GSQRT(k,i,JE,I_XVZ) * MOMY_i(k,i,JE) / MAPF_l(i,JE,1,I_XV) * fac
        nface = nface + 1.0_DP
        if ( mflx_i(k,i,JE,YDIR) * MOMY_i(k,i,JE) < 0.0_RP ) nflip = nflip + 1.0_DP
     end if
  end do
  end do
  nface = hivi_gsum( nface )
  nflip = hivi_gsum( nflip )
  if ( nface > 0.0_DP ) then
     call AssertGreaterThan(label//" faces with the boundary mass flux against the momentum", 0.5_RP, real(nflip,RP))
  end if

end subroutine hivi_bnd_state

!> Common assertions of the tests with prescribed lateral boundaries: the mass flux at the boundary faces is returned
!> unchanged (bitwise), and the momentum there is the input momentum of the time n (MOM0; bitwise; the outputs of the short step are
!> preset, so that a face not written is detected). In the new variables (the bitwise equality does not hold through
!> a round trip of the conversion): mflx_r, MOMX_r and MOMY_r are the outputs of the scheme before the conversion back
!> (hivi_call: mflx_u, MOMX_u, MOMY_u), and the inputs in the present form are converted here as the adapter does
!> (the coefficients of the last hivi_grid_apply).
subroutine hivi_bnd_check_fixed( label, bnd, mflx_p, mflx_r, MOMX_p, MOMY_p, MOMX_r, MOMY_r )
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_flux_to_kgs, &
     AREAX_UYZ, &
     AREAY_XVZ
  character(len=*), intent(in) :: label
  logical,          intent(in) :: bnd(4)
  real(RP),         intent(in) :: mflx_p(KA,IA,JA,3), mflx_r(KA,IA,JA,3)
  real(RP),         intent(in) :: MOMX_p(KA,IA,JA), MOMY_p(KA,IA,JA)
  real(RP),         intent(in) :: MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA)
  real(RP) :: mflx_i(KA,IA,JA,3), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA)
  integer  :: d
  mflx_i(:,:,:,:) = mflx_p(:,:,:,:)
  do d = 1, 3
     call ATMOS_DYN_FVM_massflux_flux_to_kgs( mflx_i(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
  end do
  MOMX_i(:,:,:) = AREAX_UYZ(:,:,:) * MOMX_p(:,:,:)
  MOMY_i(:,:,:) = AREAY_XVZ(:,:,:) * MOMY_p(:,:,:)
  if ( bnd(1) ) then
     call AssertEqual(label//" mflx W", mflx_i(KS:KE,IS-1,JS:JE,XDIR), mflx_r(KS:KE,IS-1,JS:JE,XDIR))
     call AssertEqual(label//" MOMX W", MOMX_i(KS:KE,IS-1,JS:JE), MOMX_r(KS:KE,IS-1,JS:JE))
  end if
  if ( bnd(2) ) then
     call AssertEqual(label//" mflx E", mflx_i(KS:KE,IE,JS:JE,XDIR), mflx_r(KS:KE,IE,JS:JE,XDIR))
     call AssertEqual(label//" MOMX E", MOMX_i(KS:KE,IE,JS:JE), MOMX_r(KS:KE,IE,JS:JE))
  end if
  if ( bnd(3) ) then
     call AssertEqual(label//" mflx S", mflx_i(KS:KE,IS:IE,JS-1,YDIR), mflx_r(KS:KE,IS:IE,JS-1,YDIR))
     call AssertEqual(label//" MOMY S", MOMY_i(KS:KE,IS:IE,JS-1), MOMY_r(KS:KE,IS:IE,JS-1))
  end if
  if ( bnd(4) ) then
     call AssertEqual(label//" mflx N", mflx_i(KS:KE,IS:IE,JE,YDIR), mflx_r(KS:KE,IS:IE,JE,YDIR))
     call AssertEqual(label//" MOMY N", MOMY_i(KS:KE,IS:IE,JE), MOMY_r(KS:KE,IS:IE,JE))
  end if
end subroutine hivi_bnd_check_fixed

!> numerical diffusion of the tests with prescribed lateral boundaries: non-zero for all variables and directions,
!> also at the boundary faces (a function of the global indices, which do not wrap: in a domain periodic in x or y,
!> a check that is not local to each process exchanges its halo with hivi_bnd_exchange_input)
subroutine hivi_bnd_numdiff( num_diff )
  real(RP), intent(out) :: num_diff(KA,IA,JA,5,3)
  integer :: k, i, j, n, d
  do d = 1, 3
  do n = 1, 5
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     num_diff(k,i,j,n,d) = 1.E-3_RP * sin( 0.3_RP * real(k,RP) + 0.7_RP * real(hivi_ig(i),RP) &
                                         + 1.1_RP * real(hivi_jg(j),RP) + real(n,RP) + 2.0_RP * real(d,RP) )
  end do
  end do
  end do
  end do
  end do
end subroutine hivi_bnd_numdiff

!> Horizontally uniform state at rest with uniform heating RHOT_t(k), and a different state (pressure) in the halo
!> outside the prescribed boundaries; the boundary mass flux is zero. The solution must stay horizontally uniform:
!> the horizontal momentum at the implicit faces is zero and DENS, RHOT and MOMZ are equal in all columns
!> (to the accuracy of the linear solver). The halo pressure must not be read.
subroutine check_hivi_bnd_uniform( label, allflags )
  character(len=*), intent(in) :: label
  logical,          intent(in) :: allflags

  real(RP), parameter :: dt   = 1.0_RP
  real(RP), parameter :: SENT = 1234.5_RP
  ! about 10 times the largest relative error measured (DP: 1.8E-10, SP: 2.6E-6; from the accuracy of the solver)
  real(RP), parameter :: TOL  = merge( 2.E-9_RP, 3.E-5_RP, RP == DP )

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_i(KA,IA,JA,3), mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  ! the outputs of the scheme in the new variables (hivi_call), for hivi_bnd_check_fixed
  real(RP) :: mflx_u(KA,IA,JA,3), MOMX_u(KA,IA,JA), MOMY_u(KA,IA,JA)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: umax, wmax, sd, st, sw, scd, sct
  logical  :: bnd(4)
  integer  :: ifs, ife, jfs, jfe
  integer  :: k, i, j

  write(*,*) "Test ", trim(label)
  call hivi_bnd_flags( allflags, bnd, ifs, ife, jfs, jfe )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * ( 300.0_RP + 2.0_RP * real(k-KS,RP) )
     DENS_i(k,i,j) = REF_dens_l(k,i,j)
     RHOT_i(k,i,j) = REF_rhot_l(k,i,j)
     if ( hivi_bnd_outside( bnd, i, j ) ) then
        ! different pressure (DPRES = RT2P * ( RHOT - REF_rhot )) and density in the halo
        DENS_i(k,i,j) = DENS_i(k,i,j) * 1.01_RP
        RHOT_i(k,i,j) = RHOT_i(k,i,j) * 1.02_RP
     end if
     RHOT_t(k,i,j) = 1.E-2_RP * sin( hivi_zphase(k) )
  end do
  end do
  end do
  MOMZ_i(:,:,:) = 0.0_RP
  MOMX_i(:,:,:) = 0.0_RP
  MOMY_i(:,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  mflx_i(:,:,:,:) = 0.0_RP

  DPRES0  (:,:,:)     = 0.0_RP
  RT2P    (:,:,:)     = 470.0_RP
  DDIV    (:,:,:)     = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:)       = 0.0_RP

  MOMX_r(:,:,:) = SENT
  MOMY_r(:,:,:) = SENT
  mflx_r(:,:,:,:) = mflx_i(:,:,:,:)
  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       .false., .false.,                                  & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
       REF_dens_l, REF_rhot_l,                            & ! (in)
       bnd(1), bnd(2), bnd(3), bnd(4), .false.,           & ! (in)
       dt, .true., .false.,                               & ! (in)
       mflx_u = mflx_u, MOMX_u = MOMX_u, MOMY_u = MOMY_u  ) ! (out)

  call hivi_bnd_check_fixed( label, bnd, mflx_i, mflx_u, MOMX_i, MOMY_i, MOMX_u, MOMY_u )

  ! horizontal momentum at the implicit faces
  umax = hivi_gmax( max( maxval(abs(MOMX_r(KS:KE,ifs:ife,JS:JE))), maxval(abs(MOMY_r(KS:KE,IS:IE,jfs:jfe))) ) )
  wmax = hivi_gmax( maxval(abs(MOMZ_r(KS:KE-1,IS:IE,JS:JE))) )
  ! spread among the columns
  sd = 0.0_RP
  st = 0.0_RP
  sw = 0.0_RP
  do k = KS, KE
     sd = max( sd, hivi_gmax( maxval(DENS_r(k,IS:IE,JS:JE)) ) + hivi_gmax( - minval(DENS_r(k,IS:IE,JS:JE)) ) )
     st = max( st, hivi_gmax( maxval(RHOT_r(k,IS:IE,JS:JE)) ) + hivi_gmax( - minval(RHOT_r(k,IS:IE,JS:JE)) ) )
     if ( k < KE ) &
     sw = max( sw, hivi_gmax( maxval(MOMZ_r(k,IS:IE,JS:JE)) ) + hivi_gmax( - minval(MOMZ_r(k,IS:IE,JS:JE)) ) )
  end do
  scd = hivi_gmax( maxval(abs(DENS_r(KS:KE,IS:IE,JS:JE)-DENS_i(KS:KE,IS:IE,JS:JE))) )
  sct = hivi_gmax( maxval(abs(RHOT_r(KS:KE,IS:IE,JS:JE)-RHOT_i(KS:KE,IS:IE,JS:JE))) )
  write(*,*) trim(label), " relative |MOM_h|, spread DENS, RHOT, MOMZ: ", umax/wmax, sd/scd, st/sct, sw/wmax
  call AssertGreaterThan(label//" response", 0.0_RP, wmax)
  call AssertLessThan(label//" horizontal momentum", TOL * wmax, umax)
  call AssertLessThan(label//" uniform DENS", TOL * scd, sd)
  call AssertLessThan(label//" uniform RHOT", TOL * sct, st)
  call AssertLessThan(label//" uniform MOMZ", TOL * wmax, sw)

end subroutine check_hivi_bnd_uniform

!> General state with prescribed lateral boundaries (hivi_bnd_state), numerical diffusion and heating:
!> the step must be finite, the boundary mass flux unchanged and the boundary momentum that of the input
!> (DEBUG: check_pres, check_momz and the CHECK of undefined values).
!> The checks are local to each process, so the input is not exchanged (hivi_bnd_exchange_input): in a domain periodic
!> in x or y, the halo across the periodic boundary need not equal the interior of the neighbour.
subroutine check_hivi_bnd_fixed( label, allflags )
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  use scale_const, only: &
     PI => CONST_PI
  character(len=*), intent(in) :: label
  logical,          intent(in) :: allflags

  real(RP), parameter :: dt   = 1.0_RP
  real(RP), parameter :: SENT = 1234.5_RP

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_i(KA,IA,JA,3), mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  ! the outputs of the scheme in the new variables (hivi_call), for hivi_bnd_check_fixed
  real(RP) :: mflx_u(KA,IA,JA,3), MOMX_u(KA,IA,JA), MOMY_u(KA,IA,JA)
  real(RP) :: REF_dens_l(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  logical  :: bnd(4)
  integer  :: ifs, ife, jfs, jfe
  integer  :: k, i, j

  write(*,*) "Test ", trim(label)
  call hivi_bnd_flags( allflags, bnd, ifs, ife, jfs, jfe )
  call hivi_bnd_state( label, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, mflx_i, REF_dens_l, MAPF, bnd )
  call hivi_bnd_numdiff( num_diff )
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     RHOT_t(k,i,j) = 1.E-2_RP * sin( 0.4_RP * real(k,RP) + 0.9_RP * real(hivi_ig(i),RP) )
     DPRES0(k,i,j) = 20.0_RP * sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) ) &
                   * sin( hivi_zphase(k) )
  end do
  end do
  end do
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  MOMX_r(:,:,:) = SENT
  MOMY_r(:,:,:) = SENT
  mflx_r(:,:,:,:) = mflx_i(:,:,:,:)
  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       .false., .false.,                                  & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
       REF_dens_l, RHOT_i,                                & ! (in)
       bnd(1), bnd(2), bnd(3), bnd(4), .false.,           & ! (in)
       dt, .true., .false.,                               & ! (in)
       mflx_u = mflx_u, MOMX_u = MOMX_u, MOMY_u = MOMY_u  ) ! (out)

  call AssertEqual(label//" finite DENS", .true., all(ieee_is_finite(DENS_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite RHOT", .true., all(ieee_is_finite(RHOT_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMZ", .true., all(ieee_is_finite(MOMZ_r(KS:KE-1,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMX", .true., all(ieee_is_finite(MOMX_r(KS:KE,ifs:ife,JS:JE))))
  call AssertEqual(label//" finite MOMY", .true., all(ieee_is_finite(MOMY_r(KS:KE,IS:IE,jfs:jfe))))
  call hivi_bnd_check_fixed( label, bnd, mflx_i, mflx_u, MOMX_i, MOMY_i, MOMX_u, MOMY_u )

end subroutine check_hivi_bnd_fixed

!> Budgets with prescribed lateral boundaries (hivi_bnd_state), with numerical diffusion of the density also at the
!> boundary faces (it must not be added there):
!> - the change of the total mass is dt times the total prescribed mass flux into the domain;
!> - the change of the total rho*theta is dt times the total returned rho*theta flux into the domain plus RHOT_t;
!> - cell-wise continuity with the returned mass flux: DENS_r - DENS_i + dt * div(mflx_r) * M12 / GSQRT = 0;
!> - the vertical mass flux is J33G * F_N,Z / M12 + Fm[ F_N,X, F_N,Y ] plus its numerical diffusion, with the
!>   momentum at the implicit level F_N = MOMb + ( dti / dtrk ) * ( MOM_r - MOM0 ) (issue #3904; base state b and
!>   increment dti of hivi_mode_set, dtrk = dt) and that of the base state at the boundary faces (the prescribed mass
!>   flux there, with the time n and the stage differing there as well); with metric (J13G, J23G of
!>   hivi_metric_set), Fm is not zero; plus the entropy correction E_z (hivi_test_e, zero at no face here but with
!>   Fm of the momentum of the stage, also at the boundary faces) of Q (hivi_test_q) from the tendencies of the stage
!>   (hivi_test_kk: the prescribed mass flux at the boundary faces in Ath, no numerical diffusion of the density
!>   through them, that of rho*theta also there).
!> The time n differs from the stage by about 1E-3 (hivi_time_n); the changes are those from the time n.
!> In a domain periodic in x or y, the input is exchanged (hivi_bnd_exchange_input) and the metric of
!> hivi_metric_set is periodic, so that the processes on both sides of the periodic boundary compute the same flux.
subroutine check_hivi_bnd_budget( label, allflags, metric )
  character(len=*), intent(in) :: label
  logical,          intent(in) :: allflags
  logical,          intent(in) :: metric

  real(RP), parameter :: dt   = 1.0_RP
  real(RP), parameter :: SENT = 1234.5_RP
  ! about 10 times the largest error measured, in units of spacing(1) times the scale (DP and SP; the sums are
  ! accumulated in double precision)
  real(RP), parameter :: TOL_SUM  = 0.5_RP  ! totals (measured: 4.9E-2)
  real(RP), parameter :: TOL_CELL = 3.0_RP  ! cell-wise continuity (measured: 0.24)
  real(RP), parameter :: TOL_FM   = 20.0_RP ! vertical mass flux (measured: 1.9)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_i(KA,IA,JA,3), mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  ! the outputs of the scheme in the new variables (hivi_call), for hivi_bnd_check_fixed
  real(RP) :: mflx_u(KA,IA,JA,3), MOMX_u(KA,IA,JA), MOMY_u(KA,IA,JA)
  real(RP) :: REF_dens_l(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: FU(KA,IA,JA), FV(KA,IA,JA), FW(KA,IA,JA)
  ! the time n and the base state of the implicit terms
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: MOMZ_b(KA,IA,JA), MOMX_b(KA,IA,JA), MOMY_b(KA,IA,JA)
  real(RP) :: dti, rr
  real(RP) :: vol, div, expect, err, scl, emax(3), smax(3)
  real(DP) :: dm, fm, sm, dt_, ft, st, rt
  ! the entropy correction of the mass flux
  real(RP) :: POTT(KA,IA,JA), FUb(KA,IA,JA), FVb(KA,IA,JA), KK(KA,IA,JA), QTH(KA,IA,JA)
  real(RP) :: EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  logical  :: bnd(4)
  integer  :: ifs, ife, jfs, jfe
  integer  :: k, i, j

  write(*,*) "Test ", trim(label)
  call hivi_bnd_flags( allflags, bnd, ifs, ife, jfs, jfe )
  call hivi_bnd_state( label, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, mflx_i, REF_dens_l, MAPF, bnd )
  call hivi_bnd_numdiff( num_diff )
  if ( metric ) then
     call hivi_metric_set( J13G_l, J23G_l, .false. )
  else
     J13G_l(:,:,:,:) = J13G(:,:,:,:)
     J23G_l(:,:,:,:) = J23G(:,:,:,:)
  end if
  call hivi_grid_apply( label, GSQRT, MAPF, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     RHOT_t(k,i,j) = 1.E-2_RP * sin( 0.4_RP * real(k,RP) + 0.9_RP * real(hivi_ig(i),RP) )
  end do
  end do
  end do
  if ( .not. allflags ) then
     ! the budget is a global sum: the processes must compute the same flux at a shared face, also across the
     ! boundary of a domain periodic in x or y (with allflags, each process is a closed domain: no exchange)
     call hivi_bnd_exchange_input( DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, REF_dens_l, RHOT_t, num_diff )
  end if
  PROG_i(:,:,:,:) = 0.0_RP
  DPRES0(:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  ! the time n (from the exchanged stage, so that the processes have the same at a shared face), the base state and
  ! the increment of the implicit terms
  call hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i )
  call hivi_base( MOMZ_b, MOMZ_0, MOMZ_i )
  call hivi_base( MOMX_b, MOMX_0, MOMX_i )
  call hivi_base( MOMY_b, MOMY_0, MOMY_i )
  dti = hivi_dti( dt )
  rr  = dti / dt

  MOMX_r(:,:,:) = SENT
  MOMY_r(:,:,:) = SENT
  mflx_r(:,:,:,:) = mflx_i(:,:,:,:)
  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       .false., .false.,                                  & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF,            & ! (in)
       REF_dens_l, RHOT_i,                                & ! (in)
       bnd(1), bnd(2), bnd(3), bnd(4), .false.,           & ! (in)
       dt, .true., .false.,                               & ! (in)
       mflx_u = mflx_u, MOMX_u = MOMX_u, MOMY_u = MOMY_u  ) ! (out)

  call hivi_bnd_check_fixed( label, bnd, mflx_i, mflx_u, MOMX_0, MOMY_0, MOMX_u, MOMY_u )

  ! totals (the volume of a cell is GSQRT / ( MAPF(1) MAPF(2) ) CDZ CDX CDY, the area of a face CDZ CDY or CDZ CDX)
  dm = 0.0_DP; sm = 0.0_DP; dt_ = 0.0_DP; st = 0.0_DP; rt = 0.0_DP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     vol = GSQRT(k,i,j,I_XYZ) / ( MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) ) * CDZ(k) * CDX(i) * CDY(j)
     dm  = dm  + real( ( DENS_r(k,i,j) - DENS_0(k,i,j) ) * vol, DP )
     sm  = sm  + real( abs( DENS_i(k,i,j) ) * vol, DP )
     dt_ = dt_ + real( ( RHOT_r(k,i,j) - RHOT_0(k,i,j) ) * vol, DP )
     st  = st  + real( abs( RHOT_i(k,i,j) ) * vol, DP )
     rt  = rt  + real( RHOT_t(k,i,j) * vol, DP )
  end do
  end do
  end do
  ! fluxes into the domain through the prescribed boundaries
  fm = 0.0_DP; ft = 0.0_DP
  do j = JS, JE
  do k = KS, KE
     if ( bnd(1) ) then
        fm = fm + real( mflx_i(k,IS-1,j,XDIR) * CDZ(k) * CDY(j), DP )
        ft = ft + real( tflx_r(k,IS-1,j,XDIR) * CDZ(k) * CDY(j), DP )
     end if
     if ( bnd(2) ) then
        fm = fm - real( mflx_i(k,IE,j,XDIR) * CDZ(k) * CDY(j), DP )
        ft = ft - real( tflx_r(k,IE,j,XDIR) * CDZ(k) * CDY(j), DP )
     end if
  end do
  end do
  do i = IS, IE
  do k = KS, KE
     if ( bnd(3) ) then
        fm = fm + real( mflx_i(k,i,JS-1,YDIR) * CDZ(k) * CDX(i), DP )
        ft = ft + real( tflx_r(k,i,JS-1,YDIR) * CDZ(k) * CDX(i), DP )
     end if
     if ( bnd(4) ) then
        fm = fm - real( mflx_i(k,i,JE,YDIR) * CDZ(k) * CDX(i), DP )
        ft = ft - real( tflx_r(k,i,JE,YDIR) * CDZ(k) * CDX(i), DP )
     end if
  end do
  end do
  if ( allflags ) then
     ! each process is a closed box: the budget holds in each process
     dm = dm - real(dt,DP) * fm
     dt_ = dt_ - real(dt,DP) * ( ft + rt )
  else
     dm = hivi_gsum( dm ) - real(dt,DP) * hivi_gsum( fm )
     dt_ = hivi_gsum( dt_ ) - real(dt,DP) * ( hivi_gsum( ft ) + hivi_gsum( rt ) )
     sm = hivi_gsum( sm )
     st = hivi_gsum( st )
  end if
  sm = sm * real(spacing(1.0_RP),DP)
  st = st * real(spacing(1.0_RP),DP)
  emax(1) = hivi_gmax( real( abs(dm) / sm, RP ) )
  emax(2) = hivi_gmax( real( abs(dt_) / st, RP ) )
  write(*,*) trim(label), " error of the budget of mass, rho*theta / ( u * scale ): ", emax(1:2)
  call AssertLessThan(label//" mass budget", TOL_SUM, emax(1))
  call AssertLessThan(label//" rho*theta budget", TOL_SUM, emax(2))

  ! cell-wise continuity, and the vertical mass flux (of the momentum at the implicit level; that of the base state
  ! at the boundary faces)
  FU(:,:,:) = 0.0_RP
  FV(:,:,:) = 0.0_RP
  FU(KS:KE,ifs:ife,JS:JE) = MOMX_b(KS:KE,ifs:ife,JS:JE) &
                          + rr * ( MOMX_r(KS:KE,ifs:ife,JS:JE) - MOMX_0(KS:KE,ifs:ife,JS:JE) )
  FV(KS:KE,IS:IE,jfs:jfe) = MOMY_b(KS:KE,IS:IE,jfs:jfe) &
                          + rr * ( MOMY_r(KS:KE,IS:IE,jfs:jfe) - MOMY_0(KS:KE,IS:IE,jfs:jfe) )
  FW(:,:,:) = MOMZ_b(:,:,:) + rr * ( MOMZ_r(:,:,:) - MOMZ_0(:,:,:) )
  if ( bnd(1) ) FU(KS:KE,IS-1,JS:JE) = MOMX_b(KS:KE,IS-1,JS:JE)
  if ( bnd(2) ) FU(KS:KE,IE  ,JS:JE) = MOMX_b(KS:KE,IE  ,JS:JE)
  if ( bnd(3) ) FV(KS:KE,IS:IE,JS-1) = MOMY_b(KS:KE,IS:IE,JS-1)
  if ( bnd(4) ) FV(KS:KE,IS:IE,JE  ) = MOMY_b(KS:KE,IS:IE,JE  )
  ! the entropy correction: Ath with the prescribed mass flux at the boundary faces (as a momentum)
  POTT(:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
  FUb(:,:,:) = MOMX_i(:,:,:)
  FVb(:,:,:) = MOMY_i(:,:,:)
  do j = 1, JA
  do i = 1, IA
  do k = KS, KE
     if ( ( bnd(1) .and. i == IS-1 ) .or. ( bnd(2) .and. i == IE ) ) &
          FUb(k,i,j) = mflx_i(k,i,j,XDIR) * MAPF(i,j,2,I_UY) / GSQRT(k,i,j,I_UYZ)
     if ( ( bnd(3) .and. j == JS-1 ) .or. ( bnd(4) .and. j == JE ) ) &
          FVb(k,i,j) = mflx_i(k,i,j,YDIR) * MAPF(i,j,1,I_XV) / GSQRT(k,i,j,I_XVZ)
  end do
  end do
  end do
  call hivi_test_kk( KK, POTT, FUb, FVb, MOMZ_i, ZERO, RHOT_t, J13G_l, J23G_l, MAPF, &
                     nd_dens=num_diff(:,:,:,I_DENS,:), nd_rhot=num_diff(:,:,:,I_RHOT,:), &
                     FUm=MOMX_i, FVm=MOMY_i, zf=bnd )
  call hivi_test_q( QTH, KK, DENS_0, RHOT_0, DENS_i, POTT, dti )
  call hivi_test_e( EX, EY, EZ, QTH, MOMX_i, MOMY_i, MOMZ_i, J13G_l, J23G_l, MAPF, zf=bnd )
  emax(:) = 0.0_RP
  smax(:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
     do k = KS, KE
        div = ( ( mflx_r(k,i,j,ZDIR) - mflx_r(k-1,i,j,ZDIR) ) * RCDZ(k) &
              + ( mflx_r(k,i,j,XDIR) - mflx_r(k,i-1,j,XDIR) ) * RCDX(i) &
              + ( mflx_r(k,i,j,YDIR) - mflx_r(k,i,j-1,YDIR) ) * RCDY(j) ) &
            * MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) / GSQRT(k,i,j,I_XYZ)
        err = DENS_r(k,i,j) - DENS_0(k,i,j) + dt * div
        scl = ( abs( DENS_r(k,i,j) ) + abs( DENS_0(k,i,j) ) ) * spacing(1.0_RP)
        emax(1) = max( emax(1), abs(err) / scl )
     end do
     do k = KS, KE-1
        expect = J33G * FW(k,i,j) / ( MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) ) &
               + hivi_test_fm( FU, FV, k, i, j, J13G_l, J23G_l, MAPF ) &
               + GSQRT(k,i,j,I_XYW) * num_diff(k,i,j,I_DENS,ZDIR) / ( MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) ) &
               + EZ(k,i,j)
        emax(2) = max( emax(2), abs( mflx_r(k,i,j,ZDIR) - expect ) )
        smax(2) = max( smax(2), abs( mflx_r(k,i,j,ZDIR) ) )
        emax(3) = max( emax(3), abs( EZ(k,i,j) ) )
     end do
  end do
  end do
  emax(1) = hivi_gmax( emax(1) )
  emax(2) = hivi_gmax( emax(2) )
  smax(2) = hivi_gmax( smax(2) ) * spacing(1.0_RP)
  emax(3) = hivi_gmax( emax(3) )
  write(*,*) trim(label), " error of the continuity, the vertical mass flux / ( u * scale ): ", emax(1), emax(2) / smax(2), &
             "; max |E_z| / ( u * scale ): ", emax(3) / smax(2)
  call AssertLessThan(label//" continuity", TOL_CELL, emax(1))
  call AssertLessThan(label//" vertical mass flux", TOL_FM * smax(2), emax(2))

  if ( metric ) call hivi_metric_restore
  call hivi_grid_apply_default( label//" restored" )

end subroutine check_hivi_bnd_budget

!> Explicit part of FVM-HIVI with prescribed lateral boundaries, with FVM-HEVE as the reference (see check_hivi_heve):
!> on the implicit faces, MOM_HIVI = MOM_HEVE + dt * MAPF * ( PGF[ P_N ] - PGF[ DPRES ] ), and the MOMZ relation with
!> the density of the buoyancy rho' = DENS - REF_dens + ( P_N - DPRES ) / ( RT2P theta ) + dtb * KK, with the pressure
!> P_N at the implicit level and KK = k_D - k_Theta / theta from the HEVE step (issue #3904; see check_hivi_heve).
!> The returned mass flux at the implicit faces is that of the momentum at the implicit level F_N plus the entropy
!> correction E (hivi_test_e, of Q of hivi_test_q with k_D and k_Theta of HEVE; zero at the boundary faces), with the
!> metric part of the vertical mass flux of F_N, and of MOMb at the boundary faces (the base state in the scheme).
!> The time n differs from the stage by about 1E-3 (hivi_time_n), also at the boundary faces. At the boundary faces,
!> the mass flux of the two schemes is the prescribed one (bitwise), and the rho*theta flux is the same (to the
!> round-off).
!> With metric, the pressure below (above) the domain in the PGF of the difference P_N - DPRES is that of KS+1 (KE-1).
!> Centred and upwind schemes (ftype): the oracle does not depend on the potential temperature at the faces.
!> The two schemes are compared in each process with the same input, so the input is not exchanged
!> (hivi_bnd_exchange_input): in a domain periodic in x or y, the halo across the periodic boundary need not equal the
!> interior of the neighbour.
!> Only in double precision.
subroutine check_hivi_bnd_heve( label, metric, mapf_on, ftype )
  use scale_const, only: &
     PI   => CONST_PI, &
     GRAV => CONST_GRAV
  use scale_atmos_dyn_fvm_flux, only: &
     ATMOS_DYN_FVM_flux_setup
  character(len=*), intent(in) :: label
  logical,          intent(in) :: metric
  logical,          intent(in) :: mapf_on
  character(len=*), intent(in) :: ftype

  real(RP), parameter :: dt   = 1.0_RP
  real(RP), parameter :: SENT = 1234.5_RP
  ! tolerance from the accuracy of the linear solver, as in check_hivi_heve (relative to the change in the step)
  real(RP), parameter :: TOL  = 540.0_RP * 1.E-10_RP + 1.E-11_RP
  ! the rho*theta flux at the boundary faces, in units of spacing(1) times its magnitude
  ! (the two schemes compute it with the same expression; measured: 0)
  real(RP), parameter :: TOL_T = 4.0_RP

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA)
  real(RP) :: REF_dens_l(KA,IA,JA)
  real(RP) :: RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: CORIOLI_l(IA,JA), MAPF_l(IA,JA,2,4)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: mflx_i(KA,IA,JA,3)
  ! output (1: HIVI, 2: HEVE)
  real(RP) :: DENS_r(KA,IA,JA,2), MOMZ_r(KA,IA,JA,2), MOMX_r(KA,IA,JA,2), MOMY_r(KA,IA,JA,2), RHOT_r(KA,IA,JA,2)
  real(RP) :: mflx_r(KA,IA,JA,3,2), tflx_r(KA,IA,JA,3,2)

  character(len=4), parameter :: SNAME(2) = (/ "HIVI", "HEVE" /)
  ! the outputs of the schemes in the new variables (hivi_call), for hivi_bnd_check_fixed
  real(RP) :: mflx_u(KA,IA,JA,3,2), MOMX_u(KA,IA,JA,2), MOMY_u(KA,IA,JA,2)

  real(RP) :: PD(KA,IA,JA), POTT(KA,IA,JA), FU(KA,IA,JA), FV(KA,IA,JA)
  real(RP) :: KK(KA,IA,JA), QTH(KA,IA,JA), EX(KA,IA,JA), EY(KA,IA,JA), EZ(KA,IA,JA)
  real(RP) :: drho(KA)
  real(RP) :: fy, expect, m12
  real(RP) :: err(7), scl(7), ce
  ! the time n and the base state of the implicit terms
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: DENS_b(KA,IA,JA), MOMZ_b(KA,IA,JA), MOMX_b(KA,IA,JA), MOMY_b(KA,IA,JA), RHOT_b(KA,IA,JA)
  real(RP) :: dti, rr, dtb
  logical  :: bnd(4)
  integer  :: ifs, ife, jfs, jfe
  integer  :: k, i, j, d

  write(*,*) "Test ", trim(label)
  call hivi_bnd_flags( .false., bnd, ifs, ife, jfs, jfe )

  if ( mapf_on ) then
     do j = 1, JA
     do i = 1, IA
        fy = sin( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
        CORIOLI_l(i,j) = 1.E-3_RP * ( 1.0_RP + 0.5_RP * fy )
     end do
     end do
  else
     CORIOLI_l(:,:) = CORIOLIS(:,:)
     MAPF_l(:,:,:,:) = MAPF(:,:,:,:)
  end if
  if ( .not. metric ) then
     J13G_l(:,:,:,:) = J13G(:,:,:,:)
     J23G_l(:,:,:,:) = J23G(:,:,:,:)
  end if
  call set_grid

  call hivi_bnd_state( label, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, mflx_i, REF_dens_l, MAPF_l, bnd )
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     RHOT_t(k,i,j) = 1.E-2_RP * sin( 0.4_RP * real(k,RP) + 0.9_RP * real(hivi_ig(i),RP) )
     DPRES0(k,i,j) = 20.0_RP * sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) ) &
                   * sin( hivi_zphase(k) )
  end do
  end do
  end do
  PROG_i(:,:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  ! the time n, the base state and the increment of the implicit terms
  call hivi_time_n( DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i )
  call hivi_base( DENS_b, DENS_0, DENS_i )
  call hivi_base( MOMZ_b, MOMZ_0, MOMZ_i )
  call hivi_base( MOMX_b, MOMX_0, MOMX_i )
  call hivi_base( MOMY_b, MOMY_0, MOMY_i )
  call hivi_base( RHOT_b, RHOT_0, RHOT_i )
  dti = hivi_dti( dt )
  rr  = dti / dt
  dtb = hivi_dtb( dt )

  ! FVM-HIVI (set up by the caller)
  call run( 1 )

  call hivi_bnd_check_fixed( label, bnd, mflx_i, mflx_u(:,:,:,:,1), MOMX_0, MOMY_0, &
                             MOMX_u(:,:,:,1), MOMY_u(:,:,:,1) )

  ! FVM-HEVE in the new variables, with the same grid
  call restore_grid
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HEVE" )
  call set_grid
  call run( 2 )
  call restore_grid
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, "FVM-HIVI" )
  call set_grid

  ! difference of the pressure of HIVI at the implicit level from DPRES (= DPRES0), with the pressure below (above)
  ! the domain that of KS+1 (KE-1) (the pressure-independent offsets cancel)
  PD(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
     do k = KS, KE
        PD(k,i,j) = RT2P(k,i,j) * ( RHOT_b(k,i,j) - RHOT_i(k,i,j) ) &
                  + RT2P(k,i,j) * rr * ( RHOT_r(k,i,j,1) - RHOT_0(k,i,j) )
     end do
     PD(KS-1,i,j) = PD(KS+1,i,j)
     PD(KE+1,i,j) = PD(KE-1,i,j)
  end do
  end do
  call COMM_vars8( PD, 1 )
  call COMM_wait ( PD, 1 )

  ! the tendencies of the stage from the HEVE step, the relative change of the potential temperature to the implicit
  ! level and the entropy correction of the mass flux (zero at the boundary faces)
  POTT(:,:,:) = RHOT_i(:,:,:) / DENS_i(:,:,:)
  KK(:,:,:) = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     KK(k,i,j) = ( DENS_r(k,i,j,2) - DENS_0(k,i,j) ) / dt &
               - ( RHOT_r(k,i,j,2) - RHOT_0(k,i,j) ) / ( dt * POTT(k,i,j) )
  end do
  end do
  end do
  call hivi_test_q( QTH, KK, DENS_0, RHOT_0, DENS_i, POTT, dti )
  call hivi_test_e( EX, EY, EZ, QTH, MOMX_i, MOMY_i, MOMZ_i, J13G_l, J23G_l, MAPF_l, zf=bnd )
  ! the momentum at the implicit level (the base state at the boundary faces)
  FU(:,:,:) = 0.0_RP
  FV(:,:,:) = 0.0_RP
  FU(KS:KE,ifs:ife,JS:JE) = MOMX_b(KS:KE,ifs:ife,JS:JE) &
                          + rr * ( MOMX_r(KS:KE,ifs:ife,JS:JE,1) - MOMX_0(KS:KE,ifs:ife,JS:JE) )
  FV(KS:KE,IS:IE,jfs:jfe) = MOMY_b(KS:KE,IS:IE,jfs:jfe) &
                          + rr * ( MOMY_r(KS:KE,IS:IE,jfs:jfe,1) - MOMY_0(KS:KE,IS:IE,jfs:jfe) )
  if ( bnd(1) ) FU(KS:KE,IS-1,JS:JE) = MOMX_b(KS:KE,IS-1,JS:JE)
  if ( bnd(2) ) FU(KS:KE,IE  ,JS:JE) = MOMX_b(KS:KE,IE  ,JS:JE)
  if ( bnd(3) ) FV(KS:KE,IS:IE,JS-1) = MOMY_b(KS:KE,IS:IE,JS-1)
  if ( bnd(4) ) FV(KS:KE,IS:IE,JE  ) = MOMY_b(KS:KE,IS:IE,JE  )

  err(:) = 0.0_RP
  scl(:) = 0.0_RP
  ce = 0.0_RP
  do j = JS, JE
  do i = IS, IE
     m12 = MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY)
     do k = KS, KE
        if ( i <= ife ) then
           expect = MOMX_r(k,i,j,2) + dt * MAPF_l(i,j,1,I_UY) * hivi_pgfx( PD, k, i, j, GSQRT, J13G_l, RFDX, RCDZ )
           err(1) = max( err(1), abs( MOMX_r(k,i,j,1) - expect ) )
           scl(1) = max( scl(1), abs( MOMX_r(k,i,j,1) - MOMX_0(k,i,j) ) )
           expect = GSQRT(k,i,j,I_UYZ) * FU(k,i,j) / MAPF_l(i,j,2,I_UY) + EX(k,i,j)
           err(5) = max( err(5), abs( mflx_r(k,i,j,XDIR,1) - expect ) )
           scl(5) = max( scl(5), abs( expect ) )
           ce = max( ce, abs( EX(k,i,j) ) / max( abs( expect ), tiny(1.0_RP) ) )
        end if
        if ( j <= jfe ) then
           expect = MOMY_r(k,i,j,2) + dt * MAPF_l(i,j,2,I_XV) * hivi_pgfy( PD, k, i, j, GSQRT, J23G_l, RFDY, RCDZ )
           err(2) = max( err(2), abs( MOMY_r(k,i,j,1) - expect ) )
           scl(2) = max( scl(2), abs( MOMY_r(k,i,j,1) - MOMY_0(k,i,j) ) )
           expect = GSQRT(k,i,j,I_XVZ) * FV(k,i,j) / MAPF_l(i,j,1,I_XV) + EY(k,i,j)
           err(6) = max( err(6), abs( mflx_r(k,i,j,YDIR,1) - expect ) )
           scl(6) = max( scl(6), abs( expect ) )
        end if
        ! difference of the density of the buoyancy of HIVI from that of HEVE (DDENS at the stage)
        drho(k) = PD(k,i,j) / ( RT2P(k,i,j) * POTT(k,i,j) ) + dtb * KK(k,i,j)
     end do
     do k = KS, KE-1
        expect = MOMZ_r(k,i,j,2) + dt * ( &
               - J33G * ( PD(k+1,i,j) - PD(k,i,j) ) * RFDZ(k) / GSQRT(k,i,j,I_XYW) &
               - 0.5_RP * GRAV * ( drho(k+1) + drho(k) ) )
        err(3) = max( err(3), abs( MOMZ_r(k,i,j,1) - expect ) )
        scl(3) = max( scl(3), abs( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) )
        expect = J33G * ( MOMZ_b(k,i,j) + rr * ( MOMZ_r(k,i,j,1) - MOMZ_0(k,i,j) ) ) / m12 &
               + hivi_test_fm( FU, FV, k, i, j, J13G_l, J23G_l, MAPF_l ) + EZ(k,i,j)
        err(7) = max( err(7), abs( mflx_r(k,i,j,ZDIR,1) - expect ) )
        scl(7) = max( scl(7), abs( expect ) )
     end do
  end do
  end do
  ! the rho*theta flux at the boundary faces, in units of spacing(1) times its magnitude
  if ( bnd(1) ) call tflx_err( tflx_r(KS:KE,IS-1,JS:JE,XDIR,:) )
  if ( bnd(2) ) call tflx_err( tflx_r(KS:KE,IE  ,JS:JE,XDIR,:) )
  if ( bnd(3) ) call tflx_err( tflx_r(KS:KE,IS:IE,JS-1,YDIR,:) )
  if ( bnd(4) ) call tflx_err( tflx_r(KS:KE,IS:IE,JE  ,YDIR,:) )
  do d = 1, 7
     err(d) = hivi_gmax( err(d) )
     scl(d) = hivi_gmax( scl(d) )
  end do
  ce = hivi_gmax( ce )
  write(*,*) trim(label), " relative error MOMX, MOMY, MOMZ: ", err(1:3) / scl(1:3), &
             "; rho*theta flux at the boundary / ( u * scale ): ", err(4)
  write(*,*) trim(label), " relative error MFLX_X, MFLX_Y, MFLX_Z: ", err(5:7) / scl(5:7), "; max |E_x| / |MFLX_X|: ", ce
  call AssertLessThan(label//" MOMX", TOL * scl(1), err(1))
  call AssertLessThan(label//" MOMY", TOL * scl(2), err(2))
  call AssertLessThan(label//" MOMZ", TOL * scl(3), err(3))
  call AssertLessThan(label//" rho*theta flux at the boundary", TOL_T, err(4))
  ! round-off (the mass flux and the momentum come from the same solution)
  do d = 5, 7
     call AssertLessThan(label//" mass flux "//char(ichar('0')+d-4), 1.E3_RP * epsilon(1.0_RP) * scl(d), err(d))
  end do
  call AssertGreaterThan(label//" control entropy correction", 1.E6_RP * epsilon(1.0_RP), ce)
  ! the mass flux at the boundary faces is the prescribed one in both schemes
  if ( bnd(1) ) call AssertEqual(label//" mflx W HEVE", mflx_r(KS:KE,IS-1,JS:JE,XDIR,2), mflx_r(KS:KE,IS-1,JS:JE,XDIR,1))
  if ( bnd(2) ) call AssertEqual(label//" mflx E HEVE", mflx_r(KS:KE,IE  ,JS:JE,XDIR,2), mflx_r(KS:KE,IE  ,JS:JE,XDIR,1))
  if ( bnd(3) ) call AssertEqual(label//" mflx S HEVE", mflx_r(KS:KE,IS:IE,JS-1,YDIR,2), mflx_r(KS:KE,IS:IE,JS-1,YDIR,1))
  if ( bnd(4) ) call AssertEqual(label//" mflx N HEVE", mflx_r(KS:KE,IS:IE,JE  ,YDIR,2), mflx_r(KS:KE,IS:IE,JE  ,YDIR,1))

  ! restore
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, DYN_FVM_FLUX_TYPE_TRACER )
  if ( metric ) call hivi_metric_restore
  if ( mapf_on ) call hivi_mapf_restore
  call hivi_grid_apply_default( label//" restored" )

contains

  !> the map factors, the Coriolis parameter, the metric and the flux scheme of the check, also for the scheme set up
  !> again (the setup of the dynamics sets those of the module)
  subroutine set_grid
    if ( mapf_on ) call hivi_mapf_set( MAPF_l, CORIOLI_l=CORIOLI_l )
    if ( metric ) call hivi_metric_set( J13G_l, J23G_l, .false. )
    call hivi_grid_apply( label, GSQRT, MAPF_l, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
    call ATMOS_DYN_FVM_flux_setup( ftype, DYN_FVM_FLUX_TYPE_TRACER )
  end subroutine set_grid

  subroutine restore_grid
    if ( metric ) call hivi_metric_restore
    if ( mapf_on ) call hivi_mapf_restore
  end subroutine restore_grid

  subroutine run( m )
    integer, intent(in) :: m
    real(RP) :: PROG_r(KA,IA,JA,VA)
    real(RP) :: momflx_r(KA,IA,JA,3,3)

    MOMX_r(:,:,:,m) = SENT
    MOMY_r(:,:,:,m) = SENT
    mflx_r(:,:,:,:,m) = mflx_i(:,:,:,:)
    call hivi_call( label//" "//SNAME(m), &
         DENS_r(:,:,:,m), MOMZ_r(:,:,:,m), MOMX_r(:,:,:,m), MOMY_r(:,:,:,m), RHOT_r(:,:,:,m), & ! (out)
         PROG_r,                                            & ! (out)
         mflx_r(:,:,:,:,m), tflx_r(:,:,:,:,m), momflx_r,    & ! (inout,out,out)
         DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
         DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
         ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
         PROG_i, PROG_i,                                    & ! (in)
         DPRES0, RT2P, CORIOLI_l,                           & ! (in)
         num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
         .false., .false.,                                  & ! (in)
         flag_fct_along_stream,                             & ! (in)
         CDZ, FDZ, FDX, FDY,                                & ! (in)
         RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
         PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF_l,          & ! (in)
         REF_dens_l, RHOT_i,                                & ! (in)
         bnd(1), bnd(2), bnd(3), bnd(4), .false.,           & ! (in)
         dt, .true., .false.,                               & ! (in)
         mflx_u = mflx_u(:,:,:,:,m), MOMX_u = MOMX_u(:,:,:,m), MOMY_u = MOMY_u(:,:,:,m) ) ! (out)
  end subroutine run

  subroutine tflx_err( t )
    real(RP), intent(in) :: t(:,:,:) ! (face, HIVI/HEVE)
    integer :: a, b
    do b = 1, size(t,2)
    do a = 1, size(t,1)
       err(4) = max( err(4), abs( t(a,b,1) - t(a,b,2) ) / ( max( abs(t(a,b,2)), tiny(1.0_RP) ) * spacing(1.0_RP) ) )
    end do
    end do
  end subroutine tflx_err

end subroutine check_hivi_bnd_heve

!> Short time integrators (ttype: RK4 and RK3 of FVM-HIVI; RK7s6o and RK11s8o of FVM-HEVE, issue #3860) with the
!> prescribed lateral boundaries of the domain (hivi_bnd_state): the result must be finite and bounded, the density must
!> follow the returned mass flux cell-wise, the mass flux at the boundary faces must be the prescribed one (bitwise at
!> W/S; within a few ulp at E/N, where it passes through the combination of the stages), and the momentum at the
!> boundary faces and in the halo must be that of the input (bitwise; within a few ulp at the E/N faces in RK3, where it
!> passes through the combination). In a periodic domain (no prescribed boundary) only the first three are checked.
!> In a domain periodic in x or y, the halo of the input state is exchanged (hivi_bnd_exchange_input).
!> The dynamics is set up again with ttype and stype before the step and with the settings of test_atmos_dyn_run after
!> it (dyn_setup_again), which also resets the RK stage arrays to UNDEF.
!> With RK7s6o and RK11s8o, the momentum at the western (southern) faces IS-1 (JS-1), which they do not update, must
!> be that of the input in all cases (bitwise; issue #3860). RK4 and RK3 leave there the value of the last short step,
!> which FVM-HIVI also computes at the face IS-1 (JS-1) between the processes.
!> The short step stype (default: FVM-HIVI) must be the registered one (ATMOS_DYN_Tstep_short_regist).
subroutine check_hivi_bnd_rk( label, ttype, stype )
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_to_nv, &
     ATMOS_DYN_FVM_massflux_flux_to_kgs
  use scale_atmos_dyn_tinteg_short_rk7s6o, only: &
     RKCoef_b_7s6o_Lawson1967
  use scale_atmos_dyn_tinteg_short_rk11s8o, only: &
     RKCoef_b_11s8o_CooperVerner1972
  character(len=*), intent(in) :: label
  character(len=*), intent(in) :: ttype
  character(len=*), intent(in), optional :: stype

  real(RP), parameter :: dt = 1.0_RP
  ! cell-wise continuity, in units of spacing(1) times the density (about 10 times the largest error measured with
  ! RK3 and RK4, 1.2 in DP and SP; 2.7 with RK7s6o)
  real(RP), parameter :: TOL_CELL = 15.0_RP
  ! a few ulp
  real(RP), parameter :: NULP = 4.0_RP
  ! a few ulp times the sum of |b_s| of the integrator, for the E/N mass flux, which passes through the combination
  ! sum_s b_s F_s of the stages (sum |b_s| is 1 for RK3, RK4 and RK11s8o, and about 10.5 for RK7s6o (Lawson 1967);
  ! the largest error measured is 2 ulp for RK4 and RK11s8o and 12 ulp for RK7s6o, in DP and SP)
  real(RP) :: nulp_en

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_i(KA,IA,JA,3), mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: mf(KA,IA,JA,3)
  ! the compared fields of the exact assertions: the present form, or with FVM-HIVI the new variables (the outputs of
  ! the integrator before the conversion back, and the inputs converted as the adapter does), so that a round trip of
  ! the conversion does not enter (_c: inputs, _o: outputs)
  real(RP) :: mfc_i(KA,IA,JA,3), mfc_o(KA,IA,JA,3)
  real(RP) :: MXc_i(KA,IA,JA), MXc_o(KA,IA,JA), MYc_i(KA,IA,JA), MYc_o(KA,IA,JA), wk(KA,IA,JA,3)
  integer  :: d
  real(RP) :: REF_dens_l(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: div, err, vmax
  logical  :: bnd(4), exact_en, ok
  integer  :: ifs, ife, jfs, jfe
  integer  :: k, i, j
  character(len=H_SHORT) :: stype_

  stype_ = "FVM-HIVI"
  if ( present(stype) ) stype_ = stype
  select case ( ttype )
  case ( "RK7s6o" )
     nulp_en = NULP * sum( abs( RKCoef_b_7s6o_Lawson1967(:) ) )
  case ( "RK11s8o" )
     nulp_en = NULP * sum( abs( RKCoef_b_11s8o_CooperVerner1972(:) ) )
  case default
     nulp_en = NULP
  end select

  write(*,*) "Test ", trim(label)
  call hivi_bnd_flags( .false., bnd, ifs, ife, jfs, jfe )
  call hivi_bnd_state( label, DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, mflx_i, REF_dens_l, MAPF, bnd )
  call hivi_bnd_numdiff( num_diff )
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     RHOT_t(k,i,j) = 1.E-2_RP * sin( 0.4_RP * real(k,RP) + 0.9_RP * real(hivi_ig(i),RP) )
  end do
  end do
  end do
  call hivi_bnd_exchange_input( DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i, REF_dens_l, RHOT_t, num_diff )
  DENS_e(:,:,:) = DENS_i(:,:,:)
  MOMZ_e(:,:,:) = MOMZ_i(:,:,:)
  MOMX_e(:,:,:) = MOMX_i(:,:,:)
  MOMY_e(:,:,:) = MOMY_i(:,:,:)
  RHOT_e(:,:,:) = RHOT_i(:,:,:)
  PROG_e(:,:,:,:) = 0.0_RP
  mflx_e(:,:,:,:) = mflx_i(:,:,:,:)
  DPRES0(:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  ! FVM-HIVI and FVM-HEVE integrate the new variables: through the adapter
  call hivi_dyn_setup( ttype, stype_ )
  call hivi_grid_apply_default( label )
  ! the inputs in the new variables (the coefficients of the grid of the module)
  call ATMOS_DYN_FVM_massflux_to_nv( wk(:,:,:,1), wk(:,:,:,2), MXc_i, MYc_i, wk(:,:,:,3), &
                                     DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i )
  mfc_i(:,:,:,:) = mflx_i(:,:,:,:)
  do d = 1, 3
     call ATMOS_DYN_FVM_massflux_flux_to_kgs( mfc_i(:,:,:,d), d, 1, KA, 1, IA, 1, JA )
  end do
  call hivi_tinteg_call( label, &
       DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
       mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
       ZERO, ZERO, ZERO, ZERO, RHOT_t,                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
       .false., .false.,                                  & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
       REF_dens_l, RHOT_i,                                & ! (in)
       bnd(1), bnd(2), bnd(3), bnd(4), .false.,           & ! (in)
       dt, .false.,                                       & ! (in)
       MOMX_u = MXc_o, MOMY_u = MYc_o, mflx_u = mfc_o     ) ! (out)

  if ( stype_ == "FVM-HIVI" ) then
     call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, stype_ )
  else
     call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, DYN_TYPE )
  end if
  call hivi_grid_apply_default( label//" restored" )

  call AssertEqual(label//" finite DENS", .true., all(ieee_is_finite(DENS_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite RHOT", .true., all(ieee_is_finite(RHOT_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMZ", .true., all(ieee_is_finite(MOMZ_e(KS:KE-1,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMX", .true., all(ieee_is_finite(MOMX_e(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(label//" finite MOMY", .true., all(ieee_is_finite(MOMY_e(KS:KE,IS:IE,JS:JE))))
  ! bounded: the initial momentum is at most about 45 kg/m2/s and the density deviation a few percent
  vmax = hivi_gmax( max( maxval(abs(MOMZ_e(KS:KE-1,IS:IE,JS:JE))), &
                         maxval(abs(MOMX_e(KS:KE,IS:IE,JS:JE))),   &
                         maxval(abs(MOMY_e(KS:KE,IS:IE,JS:JE)))    ) )
  write(*,*) trim(label), " max |momentum|: ", vmax
  call AssertLessThan(label//" bounded momentum", 100.0_RP, vmax)
  vmax = hivi_gmax( maxval(abs(DENS_e(KS:KE,IS:IE,JS:JE)/DENS_i(KS:KE,IS:IE,JS:JE)-1.0_RP)) )
  write(*,*) trim(label), " max relative density change: ", vmax
  call AssertLessThan(label//" bounded density", 0.1_RP, vmax)

  ! cell-wise continuity with the returned mass flux; the integrators return the horizontal mass flux at the faces
  ! IS..IE (JS..JE) and at the prescribed boundary faces, so the flux at the faces IS-1 (JS-1) between the processes
  ! is taken from the neighbour (the halo outside a boundary is not filled)
  mf(:,:,:,:) = mflx_e(:,:,:,:)
  call COMM_vars8( mf(:,:,:,XDIR), 1 )
  call COMM_vars8( mf(:,:,:,YDIR), 2 )
  call COMM_wait ( mf(:,:,:,XDIR), 1, .false. )
  call COMM_wait ( mf(:,:,:,YDIR), 2, .false. )
  err = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     div = ( ( mf(k,i,j,ZDIR) - mf(k-1,i,j,ZDIR) ) * RCDZ(k) &
           + ( mf(k,i,j,XDIR) - mf(k,i-1,j,XDIR) ) * RCDX(i) &
           + ( mf(k,i,j,YDIR) - mf(k,i,j-1,YDIR) ) * RCDY(j) ) &
         * MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) / GSQRT(k,i,j,I_XYZ)
     err = max( err, abs( DENS_e(k,i,j) - DENS_i(k,i,j) + dt * div ) &
                   / ( ( abs( DENS_e(k,i,j) ) + abs( DENS_i(k,i,j) ) ) * spacing(1.0_RP) ) )
  end do
  end do
  end do
  err = hivi_gmax( err )
  write(*,*) trim(label), " error of the continuity / ( u * scale ): ", err
  call AssertLessThan(label//" continuity", TOL_CELL, err)

  ! mass flux at the boundary faces
  if ( bnd(1) ) call AssertEqual(label//" mflx W", mfc_i(KS:KE,IS-1,JS:JE,XDIR), mfc_o(KS:KE,IS-1,JS:JE,XDIR))
  if ( bnd(3) ) call AssertEqual(label//" mflx S", mfc_i(KS:KE,IS:IE,JS-1,YDIR), mfc_o(KS:KE,IS:IE,JS-1,YDIR))
  err = 0.0_RP
  if ( bnd(2) ) err = max( err, maxval( abs( mfc_o(KS:KE,IE,JS:JE,XDIR) - mfc_i(KS:KE,IE,JS:JE,XDIR) ) &
                                        / spacing( mfc_i(KS:KE,IE,JS:JE,XDIR) ) ) )
  if ( bnd(4) ) err = max( err, maxval( abs( mfc_o(KS:KE,IS:IE,JE,YDIR) - mfc_i(KS:KE,IS:IE,JE,YDIR) ) &
                                        / spacing( mfc_i(KS:KE,IS:IE,JE,YDIR) ) ) )
  err = hivi_gmax( err )
  write(*,*) trim(label), " error of the mass flux at the E/N boundary faces / ulp: ", err
  if ( bnd(2) ) call AssertEqual(label//" mflx E", .true., &
       all( abs( mfc_o(KS:KE,IE,JS:JE,XDIR) - mfc_i(KS:KE,IE,JS:JE,XDIR) ) <= nulp_en * spacing( mfc_i(KS:KE,IE,JS:JE,XDIR) ) ))
  if ( bnd(4) ) call AssertEqual(label//" mflx N", .true., &
       all( abs( mfc_o(KS:KE,IS:IE,JE,YDIR) - mfc_i(KS:KE,IS:IE,JE,YDIR) ) <= nulp_en * spacing( mfc_i(KS:KE,IS:IE,JE,YDIR) ) ))

  ! momentum at the boundary faces and in the halo outside the boundaries
  exact_en = ( ttype == "RK4" .or. ttype == "RK7s6o" .or. ttype == "RK11s8o" )
  ok = .true.
  do j = 1, JA
  do i = 1, IA
     if ( hivi_bnd_outside( bnd, i, j ) ) then
        ok = ok .and. all( MXc_o(KS:KE,i,j) == MXc_i(KS:KE,i,j) ) &
                .and. all( MYc_o(KS:KE,i,j) == MYc_i(KS:KE,i,j) )
     end if
  end do
  end do
  call AssertEqual(label//" momentum in the halo", .true., ok)
  ! the momentum at the faces IS-1 (JS-1) is not updated, also between the processes (before any exchange)
  if ( ttype == "RK7s6o" .or. ttype == "RK11s8o" ) then
     call AssertEqual(label//" MOMX IS-1", MXc_i(KS:KE,IS-1,JS:JE), MXc_o(KS:KE,IS-1,JS:JE))
     call AssertEqual(label//" MOMY JS-1", MYc_i(KS:KE,IS:IE,JS-1), MYc_o(KS:KE,IS:IE,JS-1))
  end if
  if ( bnd(2) ) then
     if ( exact_en ) then
        call AssertEqual(label//" MOMX E", MXc_i(KS:KE,IE,JS:JE), MXc_o(KS:KE,IE,JS:JE))
     else
        call AssertEqual(label//" MOMX E", .true., &
             all( abs( MXc_o(KS:KE,IE,JS:JE) - MXc_i(KS:KE,IE,JS:JE) ) <= NULP * spacing( MXc_i(KS:KE,IE,JS:JE) ) ))
     end if
  end if
  if ( bnd(4) ) then
     if ( exact_en ) then
        call AssertEqual(label//" MOMY N", MYc_i(KS:KE,IS:IE,JE), MYc_o(KS:KE,IS:IE,JE))
     else
        call AssertEqual(label//" MOMY N", .true., &
             all( abs( MYc_o(KS:KE,IS:IE,JE) - MYc_i(KS:KE,IS:IE,JE) ) <= NULP * spacing( MYc_i(KS:KE,IS:IE,JE) ) ))
     end if
  end if

end subroutine check_hivi_bnd_rk

!=============================================================================

!> The 2-D (y-z) branches of the kernels against their 3-D branches on the column IS (#3796):
!> ATMOS_DYN_divergence_nv and ATMOS_DYN_Tstep_tracer_fvm_heve without FCT, with the fields, GSQRT, J23G
!> and the map factors uniform in x, J13G = 0 and no mass flux and no numerical diffusion in x, so that
!> the x terms of the 3-D form are zero. The 2-D form is the 3-D form without the x terms. The divergence is
!> computed from the momenta converted to the new variables (ATMOS_DYN_FVM_massflux_to_nv) with the metric of the
!> mass-flux form set up with the same grid (hivi_grid_apply).
!> GSQRT and the map factors differ among the positions and vary in j (and GSQRT and J23G in k), and m1
!> is not 1. scale_atmos_dyn_fvm_metric is set up again with these map factors and GSQRT, and restored
!> afterwards (hivi_mapf_restore). The tracer step (in the new variables of the large step, issue #3869) reads the
!> masses of the cells D0, D = VOL_XYZ DENS0_l, VOL_XYZ DENS_l of the metric of the mass-flux form, which is set up
!> with the same grid (hivi_grid_apply) and restored afterwards (hivi_grid_apply_default).
!> The 2-D branches compute only the column IS; their other columns are not compared.
!> FCT (ATMOS_DYN_FVM_fct) is not checked here: its 2-D branches fill its work arrays only on the column IS,
!> while its loops over the blocks read them on all the columns, which aborts in the debug build of this
!> 3-D job (CHECK of the undefined values). It is checked in 2-D by ./unit_atmos_dyn_average with
!> run_dyn_2d_mapf.conf.
subroutine check_twod_mapf
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_fvm_metric, only: &
     ATMOS_DYN_FVM_metric_setup, &
     ATMOS_DYN_FVM_metric_finalize
  use scale_atmos_dyn_common, only: &
     ATMOS_DYN_divergence_nv
  use scale_atmos_dyn_tstep_tracer_fvm_heve, only: &
     ATMOS_DYN_Tstep_tracer_fvm_heve
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_to_nv, &
     VOL_XYZ

  real(RP), parameter :: dtl = 1.0_RP
  ! round-off bound, relative to the scale of the result (or the change in the step)
  real(RP), parameter :: TOL = 1.E3_RP * epsilon(1.0_RP)
  ! offsets of the staggered positions I_XY, I_UY, I_XV, I_UV in y
  real(RP), parameter :: OY(4) = (/ 0.0_RP, 0.0_RP, 0.5_RP, 0.5_RP /)
  ! GSQRT in each position
  real(RP), parameter :: G0(7) = (/ 1.25_RP, 1.3_RP, 1.1_RP, 1.05_RP, 1.15_RP, 1.2_RP, 0.9_RP /)

  real(RP) :: GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: MAPF_l(IA,JA,2,4)
  real(RP) :: MOMZ_l(KA,IA,JA), MOMX_l(KA,IA,JA), MOMY_l(KA,IA,JA)
  real(RP) :: DDIV_2d(KA,IA,JA), DDIV_3d(KA,IA,JA)
  real(RP) :: NV_l(KA,IA,JA,5)
  real(RP) :: QTRC_l(KA,IA,JA), RHOQ_t(KA,IA,JA), DENS0_l(KA,IA,JA), DENS_l(KA,IA,JA)
  real(RP) :: D0_l(KA,IA,JA), D_l(KA,IA,JA)
  real(RP) :: mflx(KA,IA,JA,3), num_diff_q(KA,IA,JA,3)
  real(RP) :: QTRCo_2d(KA,IA,JA), QTRCo_3d(KA,IA,JA)
  real(RP) :: qflx_2d(KA,IA,JA,3), qflx_3d(KA,IA,JA,3)

  real(RP) :: ay, ac, zc, zf
  real(RP) :: err, scl
  integer  :: k, i, j, n

  write(*,*) "Test 2-D branches with the map factors"

  do n = 1, 7
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ay = 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP)
     GSQRT_l(k,i,j,n) = G0(n) + 0.05_RP * sin( ay + 0.3_RP * real(n,RP) ) + 0.002_RP * real(k,RP)
     J13G_l (k,i,j,n) = 0.0_RP
     J23G_l (k,i,j,n) = -0.1_RP + 0.005_RP * real(k,RP) + 0.03_RP * cos( ay + 0.2_RP * real(n,RP) )
  end do
  end do
  end do
  end do
  do n = 1, 4
  do j = 1, JA
  do i = 1, IA
     ay = 2.0_RP * PI * ( real(modulo(hivi_jg(j)-1,JMAXG),RP) + OY(n) ) / real(JMAXG,RP)
     MAPF_l(i,j,1,n) = 1.4_RP + 0.2_RP * sin( ay + 0.4_RP * real(n,RP) )
     MAPF_l(i,j,2,n) = 1.1_RP + 0.15_RP * cos( ay - 0.3_RP * real(n,RP) )
  end do
  end do
  end do

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ay = 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP)
     ac = 2.0_RP * PI * ( real(hivi_jg(j),RP) + 0.5_RP ) / real(JMAXG,RP)
     zc = PI * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP)
     zf = PI * real(k-KS+1,RP) / real(KMAX,RP)
     if ( k >= KS .and. k < KE ) then
        MOMZ_l(k,i,j) = 0.3_RP * sin( ay ) * sin( zf )
     else
        MOMZ_l(k,i,j) = 0.0_RP
     end if
     MOMX_l(k,i,j) = 2.0_RP + 0.5_RP * cos( zc ) + 0.3_RP * sin( ay )
     MOMY_l(k,i,j) = 3.0_RP + 2.0_RP * cos( ac + 0.2_RP ) + 0.5_RP * sin( zc )
     DENS0_l(k,i,j) = 1.2_RP * ( 1.0_RP + 0.01_RP * sin( ay ) * cos( zc ) )
     DENS_l (k,i,j) = DENS0_l(k,i,j) * ( 1.0_RP + 0.002_RP * cos( ay + 0.3_RP ) )
     QTRC_l (k,i,j) = 0.01_RP * ( 1.0_RP + 0.3_RP * sin( ay + 0.5_RP ) * cos( zc ) )
     RHOQ_t (k,i,j) = 1.E-6_RP * cos( ay ) * sin( zc )
     if ( k >= KS .and. k < KE ) then
        mflx(k,i,j,ZDIR) = 0.2_RP * cos( ay + 0.1_RP ) * sin( zf )
        num_diff_q(k,i,j,ZDIR) = 1.E-4_RP * sin( ay ) * cos( zf )
     else
        mflx(k,i,j,ZDIR) = 0.0_RP
        num_diff_q(k,i,j,ZDIR) = 0.0_RP
     end if
     mflx(k,i,j,XDIR) = 0.0_RP
     mflx(k,i,j,YDIR) = 3.0_RP + 2.0_RP * cos( ac + 0.2_RP ) + 0.5_RP * sin( zc )
     num_diff_q(k,i,j,XDIR) = 0.0_RP
     num_diff_q(k,i,j,YDIR) = 1.E-4_RP * cos( ac ) * sin( zc )
  end do
  end do
  end do

  call ATMOS_DYN_FVM_metric_finalize
  call ATMOS_DYN_FVM_metric_setup( CORIOLIS, MAPF_l, GSQRT_l, CDZ, RCDX, RCDY, RFDX, RFDY )

  ! ATMOS_DYN_divergence_nv, on the momenta in the new variables
  call hivi_grid_apply( "2-D divergence with the map factors", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  call ATMOS_DYN_FVM_massflux_to_nv( NV_l(:,:,:,1), NV_l(:,:,:,2), NV_l(:,:,:,3), NV_l(:,:,:,4), NV_l(:,:,:,5), &
                                     DENS0_l, MOMZ_l, MOMX_l, MOMY_l, DENS0_l )
  DDIV_2d(:,:,:) = 0.0_RP
  DDIV_3d(:,:,:) = 0.0_RP
  call ATMOS_DYN_divergence_nv( DDIV_2d, NV_l(:,:,:,2), NV_l(:,:,:,3), NV_l(:,:,:,4), .true. )
  call ATMOS_DYN_divergence_nv( DDIV_3d, NV_l(:,:,:,2), NV_l(:,:,:,3), NV_l(:,:,:,4), .false. )
  err = hivi_gmax( maxval( abs( DDIV_2d(KS:KE,IS,JS:JE) - DDIV_3d(KS:KE,IS,JS:JE) ) ) )
  scl = hivi_gmax( maxval( abs( DDIV_3d(KS:KE,IS,JS:JE) ) ) )
  write(*,*) "2-D divergence with the map factors: relative difference from 3-D: ", err / scl
  call AssertGreaterThan("2-D divergence with the map factors: not zero", 0.0_RP, scl)
  call AssertLessThan("2-D divergence with the map factors", TOL * scl, err)

  ! ATMOS_DYN_Tstep_tracer_fvm_heve without FCT (mflx and num_diff_q in [kg/s]: the values are free)
  call hivi_grid_apply( "2-D tracer step with the map factors", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  D0_l(:,:,:) = VOL_XYZ(:,:,:) * DENS0_l(:,:,:)
  D_l (:,:,:) = VOL_XYZ(:,:,:) * DENS_l (:,:,:)
  QTRCo_2d(:,:,:) = QTRC_l(:,:,:)
  QTRCo_3d(:,:,:) = QTRC_l(:,:,:)
  call ATMOS_DYN_Tstep_tracer_fvm_heve( QTRCo_2d, qflx_2d, QTRC_l, QTRC_l, RHOQ_t, D0_l, D_l, DENS0_l, DENS_l, &
                                        mflx, num_diff_q, CDZ, .true., dtl, .false., .true., .true. )
  call ATMOS_DYN_Tstep_tracer_fvm_heve( QTRCo_3d, qflx_3d, QTRC_l, QTRC_l, RHOQ_t, D0_l, D_l, DENS0_l, DENS_l, &
                                        mflx, num_diff_q, CDZ, .false., dtl, .false., .true., .true. )
  err = hivi_gmax( maxval( abs( QTRCo_2d(KS:KE,IS,JS:JE) - QTRCo_3d(KS:KE,IS,JS:JE) ) ) )
  scl = hivi_gmax( maxval( abs( QTRCo_3d(KS:KE,IS,JS:JE) - QTRC_l(KS:KE,IS,JS:JE) ) ) )
  write(*,*) "2-D tracer step with the map factors: relative difference from 3-D: ", err / scl
  call AssertGreaterThan("2-D tracer step with the map factors: active", 0.0_RP, scl)
  call AssertLessThan("2-D tracer step with the map factors", TOL * scl, err)
  err = hivi_gmax( max( maxval( abs( qflx_2d(KS:KE-1,IS,JS:JE,ZDIR) - qflx_3d(KS:KE-1,IS,JS:JE,ZDIR) ) ), &
                        maxval( abs( qflx_2d(KS:KE  ,IS,JS:JE,YDIR) - qflx_3d(KS:KE  ,IS,JS:JE,YDIR) ) ) ) )
  scl = hivi_gmax( max( maxval( abs( qflx_3d(KS:KE-1,IS,JS:JE,ZDIR) ) ), maxval( abs( qflx_3d(KS:KE,IS,JS:JE,YDIR) ) ) ) )
  call AssertLessThan("2-D tracer fluxes with the map factors", TOL * scl, err)

  call hivi_grid_apply_default( "2-D tracer step with the map factors restored" )
  call hivi_mapf_restore

end subroutine check_twod_mapf

!=============================================================================

!> ATMOS_DYN_divergence_nv (the divergence of the momenta in the new variables of the large step, issue #3869)
!> against the present form, a copy of the deleted ATMOS_DYN_divergence (divergence_present_oracle), on a grid with
!> terrain (J13G, J23G not zero, GSQRT varying in x, y and z) and map factors, with the fields varying in x, y and z,
!> in the 3-D (TwoD = .false.) and 2-D (TwoD = .true., the column IS) branches of both. In the four-process job of
!> run.conf the columns IE+1 and JE+1 at the process boundaries, where the new form reads the coefficients exchanged
!> from the neighbour and the present form the metric of the halo, are compared too (the grid is a function of the
!> global indices, periodic). On j = JS to JE+1, i = IS to IE+1 (IS in 2-D), k = KS to KE: within TOLD times the scale
!> of the terms at the point (the largest of the vertical, x and y terms of the present form divided by the volume,
!> not |DDIV|, which cancels); at KS-1 and KE+1 exactly zero. Controls: the oracle with J13G (3-D only), J23G or
!> RMAPF perturbed (relative DPERT) must exceed the tolerance.
subroutine check_divergence_nv
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  use scale_const, only: &
     PI    => CONST_PI, &
     UNDEF => CONST_UNDEF
  use scale_atmos_dyn_fvm_metric, only: &
     ATMOS_DYN_FVM_metric_setup, &
     ATMOS_DYN_FVM_metric_finalize, &
     RMAPF, &
     F2H_UYZ, &
     F2H_XVZ
  use scale_atmos_dyn_common, only: &
     ATMOS_DYN_divergence_nv
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_to_nv

  ! round-off bound, relative to the scale of the terms
  real(RP), parameter :: TOLD = 1.E2_RP * epsilon(1.0_RP)
  ! relative perturbation of the controls: 1e-6, or in single precision 1e3 times the tolerance (1e-6 is below it)
  real(RP), parameter :: DPERT = max( 1.E-6_RP, 1.E3_RP * TOLD )
  ! offsets of the staggered positions I_XY, I_UY, I_XV, I_UV in x and y
  real(RP), parameter :: OX(4) = (/ 0.0_RP, 0.5_RP, 0.0_RP, 0.5_RP /)
  real(RP), parameter :: OY(4) = (/ 0.0_RP, 0.0_RP, 0.5_RP, 0.5_RP /)
  ! GSQRT in each position
  real(RP), parameter :: G0(7) = (/ 1.25_RP, 1.3_RP, 1.1_RP, 1.05_RP, 1.15_RP, 1.2_RP, 0.9_RP /)

  real(RP) :: GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: MAPF_l(IA,JA,2,4), RMAPF_p(IA,JA,2,4)
  real(RP) :: J13G_p(KA,IA,JA,7), J23G_p(KA,IA,JA,7)
  real(RP) :: MOMZ_l(KA,IA,JA), MOMX_l(KA,IA,JA), MOMY_l(KA,IA,JA), DENS_l(KA,IA,JA)
  real(RP) :: NV_l(KA,IA,JA,5)
  real(RP) :: DDIV_nv(KA,IA,JA), DDIV_or(KA,IA,JA), DDIV_c(KA,IA,JA), scl(KA,IA,JA), wk(KA,IA,JA)

  real(RP) :: ax, ay, zc, zf
  real(RP) :: ratio, zero_max, smin
  logical  :: twod
  integer  :: k, i, j, n, ie_, it
  character(len=4) :: br

  write(*,*) "Test the divergence of the momenta in the new variables against the present form"

  do n = 1, 7
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     GSQRT_l(k,i,j,n) = G0(n) + 0.05_RP * sin( ay + 0.3_RP * real(n,RP) ) + 0.04_RP * cos( ax - 0.2_RP * real(n,RP) ) &
                      + 0.002_RP * real(k,RP)
     J13G_l (k,i,j,n) = 0.08_RP - 0.004_RP * real(k,RP) + 0.03_RP * sin( ax + ay + 0.1_RP * real(n,RP) )
     J23G_l (k,i,j,n) = -0.1_RP + 0.005_RP * real(k,RP) + 0.03_RP * cos( ay - ax + 0.2_RP * real(n,RP) )
  end do
  end do
  end do
  end do
  do n = 1, 4
  do j = 1, JA
  do i = 1, IA
     ax = 2.0_RP * PI * ( real(hivi_igw(i)-1,RP) + OX(n) ) / real(IMAXG,RP)
     ay = 2.0_RP * PI * ( real(hivi_jgw(j)-1,RP) + OY(n) ) / real(JMAXG,RP)
     MAPF_l(i,j,1,n) = 1.4_RP + 0.2_RP * sin( ay + 0.4_RP * real(n,RP) ) + 0.1_RP * cos( ax )
     MAPF_l(i,j,2,n) = 1.1_RP + 0.15_RP * cos( ay - 0.3_RP * real(n,RP) ) + 0.1_RP * sin( ax + 0.2_RP )
  end do
  end do
  end do

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     zc = PI * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP)
     zf = PI * real(k-KS+1,RP) / real(KMAX,RP)
     if ( k >= KS .and. k < KE ) then
        MOMZ_l(k,i,j) = 0.3_RP * sin( ay + 0.5_RP * ax ) * sin( zf )
     else
        MOMZ_l(k,i,j) = 0.0_RP
     end if
     MOMX_l(k,i,j) = 2.0_RP + 0.5_RP * cos( zc ) + 0.3_RP * sin( ay ) + 0.4_RP * cos( ax + 0.3_RP )
     MOMY_l(k,i,j) = 3.0_RP + 2.0_RP * cos( ay + 0.2_RP ) + 0.5_RP * sin( zc ) + 0.3_RP * sin( ax - 0.1_RP )
     DENS_l(k,i,j) = 1.2_RP
  end do
  end do
  end do

  call ATMOS_DYN_FVM_metric_finalize
  call ATMOS_DYN_FVM_metric_setup( CORIOLIS, MAPF_l, GSQRT_l, CDZ, RCDX, RCDY, RFDX, RFDY )
  call hivi_grid_apply( "divergence in the new variables", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )
  call ATMOS_DYN_FVM_massflux_to_nv( NV_l(:,:,:,1), NV_l(:,:,:,2), NV_l(:,:,:,3), NV_l(:,:,:,4), NV_l(:,:,:,5), &
                                     DENS_l, MOMZ_l, MOMX_l, MOMY_l, DENS_l )

  do it = 1, 2
     twod = ( it == 2 )
     if ( twod ) then
        br = "2-D"
        ie_ = IS
     else
        br = "3-D"
        ie_ = IE+1
     end if

     DDIV_nv(:,:,:) = UNDEF
     call ATMOS_DYN_divergence_nv( DDIV_nv, NV_l(:,:,:,2), NV_l(:,:,:,3), NV_l(:,:,:,4), twod )
     call divergence_present_oracle( DDIV_or, scl, MOMZ_l, MOMX_l, MOMY_l, GSQRT_l, J13G_l, J23G_l, MAPF_l, RMAPF, twod )
     ! NaN must fail: maxval may drop it
     call AssertEqual("divergence in the new variables, "//trim(br)//": finite", .true., &
                      all( ieee_is_finite( DDIV_nv(KS:KE,IS:ie_,JS:JE+1) ) ))

     ratio = hivi_gmax( maxval( abs( DDIV_nv(KS:KE,IS:ie_,JS:JE+1) - DDIV_or(KS:KE,IS:ie_,JS:JE+1) ) &
                              / scl(KS:KE,IS:ie_,JS:JE+1) ) )
     smin = - hivi_gmax( - minval( scl(KS:KE,IS:ie_,JS:JE+1) ) )
     write(*,*) "divergence in the new variables, "//trim(br)//": largest difference from the present form / scale: ", &
                ratio, ", smallest scale: ", smin
     call AssertGreaterThan("divergence in the new variables, "//trim(br)//": scale not zero", 0.0_RP, smin)
     call AssertLessThan("divergence in the new variables, "//trim(br)//", against the present form", TOLD, ratio)
     ! the columns at the process boundaries alone
     ratio = hivi_gmax( max( maxval( abs( DDIV_nv(KS:KE,ie_,JS:JE+1) - DDIV_or(KS:KE,ie_,JS:JE+1) ) &
                                     / scl(KS:KE,ie_,JS:JE+1) ), &
                             maxval( abs( DDIV_nv(KS:KE,IS:ie_,JE+1) - DDIV_or(KS:KE,IS:ie_,JE+1) ) &
                                     / scl(KS:KE,IS:ie_,JE+1) ) ) )
     write(*,*) "divergence in the new variables, "//trim(br)//": at the columns IE+1 and JE+1: ", ratio
     zero_max = hivi_gmax( max( maxval( abs( DDIV_nv(KS-1,IS:ie_,JS:JE+1) ) ), &
                                maxval( abs( DDIV_nv(KE+1,IS:ie_,JS:JE+1) ) ) ) )
     call AssertEqual("divergence in the new variables, "//trim(br)//": zero at KS-1 and KE+1", 0.0_RP, zero_max)

     ! controls
     do n = 1, 3
        if ( twod .and. n == 1 ) cycle ! no J13G in 2-D
        J13G_p(:,:,:,:) = J13G_l(:,:,:,:)
        J23G_p(:,:,:,:) = J23G_l(:,:,:,:)
        RMAPF_p(:,:,:,:) = RMAPF(:,:,:,:)
        select case ( n )
        case ( 1 )
           J13G_p(:,:,:,:) = J13G_l(:,:,:,:) * ( 1.0_RP + DPERT )
        case ( 2 )
           J23G_p(:,:,:,:) = J23G_l(:,:,:,:) * ( 1.0_RP + DPERT )
        case ( 3 )
           RMAPF_p(:,:,:,:) = RMAPF(:,:,:,:) * ( 1.0_RP + DPERT )
        end select
        call divergence_present_oracle( DDIV_c, wk, MOMZ_l, MOMX_l, MOMY_l, GSQRT_l, J13G_p, J23G_p, MAPF_l, RMAPF_p, &
                                        twod )
        ratio = hivi_gmax( maxval( abs( DDIV_nv(KS:KE,IS:ie_,JS:JE+1) - DDIV_c(KS:KE,IS:ie_,JS:JE+1) ) &
                                 / scl(KS:KE,IS:ie_,JS:JE+1) ) )
        write(*,*) "divergence in the new variables, "//trim(br)//": control ", n, ": ", ratio
        call AssertGreaterThan("divergence in the new variables, "//trim(br)//": control (perturbed J13G, J23G, RMAPF)", &
                               TOLD, ratio)
     end do
  end do

  call hivi_grid_apply_default( "divergence in the new variables restored" )
  call hivi_mapf_restore

end subroutine check_divergence_nv

!> The present form of the divergence of the momenta: a copy of ATMOS_DYN_divergence of develop 4a8cc5740 (deleted by
!> issue #3869), on the host, with RMAPF, F2H_UYZ and F2H_XVZ of scale_atmos_dyn_fvm_metric (RMAPF as an argument,
!> for the control), J33G and the widths of the module. Also returns the scale of the terms at each point, the largest
!> of the absolute values of the vertical, x and y terms times m1 m2 / GSQRT (one at KS-1 and KE+1)
subroutine divergence_present_oracle( DDIV, scl, MOMZ, MOMX, MOMY, GSQRT_l, J13G_l, J23G_l, MAPF_l, RMAPF_l, TwoD )
  use scale_atmos_dyn_fvm_metric, only: &
     F2H_UYZ, &
     F2H_XVZ
  real(RP), intent(out) :: DDIV(KA,IA,JA), scl(KA,IA,JA)
  real(RP), intent(in)  :: MOMZ(KA,IA,JA), MOMX(KA,IA,JA), MOMY(KA,IA,JA)
  real(RP), intent(in)  :: GSQRT_l(KA,IA,JA,7), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP), intent(in)  :: MAPF_l(IA,JA,2,4), RMAPF_l(IA,JA,2,4)
  logical,  intent(in)  :: TwoD

  real(RP) :: mflx_z(KA,IA,JA)
  real(RP) :: tz, tx, ty, fac
  integer  :: k, i, j, ie_

  DDIV(:,:,:) = 0.0_RP
  scl (:,:,:) = 1.0_RP
  mflx_z(:,:,:) = 0.0_RP
  if ( TwoD ) then
     ie_ = IS
  else
     ie_ = IE+1
  end if

  do j = JS, JE+1
  do i = IS, ie_
  do k = KS, KE-1
     mflx_z(k,i,j) = ( J23G_l(k,i,j  ,I_XVW) * ( F2H_XVZ(k,i,j  ) * MOMY(k+1,i,j  ) + (1.0_RP-F2H_XVZ(k,i,j  )) * MOMY(k,i,j  ) ) &
                     + J23G_l(k,i,j-1,I_XVW) * ( F2H_XVZ(k,i,j-1) * MOMY(k+1,i,j-1) + (1.0_RP-F2H_XVZ(k,i,j-1)) * MOMY(k,i,j-1) ) ) * 0.5_RP &
                   * RMAPF_l(i,j,1,I_XY) & ! [{x,v,z->x,y,w}]
                   + J33G * MOMZ(k,i,j) * RMAPF_l(i,j,1,I_XY) * RMAPF_l(i,j,2,I_XY)
     if ( .not. TwoD ) then
        mflx_z(k,i,j) = mflx_z(k,i,j) &
                      + ( J13G_l(k,i  ,j,I_UYW) * ( F2H_UYZ(k,i  ,j) * MOMX(k+1,i  ,j) + (1.0_RP-F2H_UYZ(k,i  ,j)) * MOMX(k,i  ,j) ) &
                        + J13G_l(k,i-1,j,I_UYW) * ( F2H_UYZ(k,i-1,j) * MOMX(k+1,i-1,j) + (1.0_RP-F2H_UYZ(k,i-1,j)) * MOMX(k,i-1,j) ) ) * 0.5_RP &
                      * RMAPF_l(i,j,2,I_XY) ! [{u,y,z->x,y,w}]
     end if
  enddo
  enddo
  enddo

  do j = JS, JE+1
  do i = IS, ie_
  do k = KS, KE
     fac = MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY) / GSQRT_l(k,i,j,I_XYZ)
     tz = ( mflx_z(k,i,j) - mflx_z(k-1,i,j) ) * RCDZ(k) * fac
     ty = ( GSQRT_l(k,i,j  ,I_XVZ) * MOMY(k,i,j  ) * RMAPF_l(i,j  ,1,I_XV) &
          - GSQRT_l(k,i,j-1,I_XVZ) * MOMY(k,i,j-1) * RMAPF_l(i,j-1,1,I_XV) ) * RCDY(j) * fac
     if ( TwoD ) then
        tx = 0.0_RP
     else
        tx = ( GSQRT_l(k,i  ,j,I_UYZ) * MOMX(k,i  ,j) * RMAPF_l(i  ,j,2,I_UY) &
             - GSQRT_l(k,i-1,j,I_UYZ) * MOMX(k,i-1,j) * RMAPF_l(i-1,j,2,I_UY) ) * RCDX(i) * fac
     end if
     DDIV(k,i,j) = tz + tx + ty
     scl (k,i,j) = max( abs(tz), abs(tx), abs(ty) )
  enddo
  enddo
  enddo

end subroutine divergence_present_oracle


!-------------------------------------------------------------------------------
! The checks of the tracer advection with the mass fluxes integrated over the faces [kg/s] (issue #3869): the tracer
! step against the present form (check_tracer_kgs_oracle), the scaling of the halos of the mass flux at the lateral
! boundaries of the domain (check_massflux_scale_halo) and the conversion of the fluxes to the output form
! (check_flux_to_output), on the grid of kgs_grid set up with hivi_grid_apply and restored afterwards
! (hivi_grid_apply_default).
!-------------------------------------------------------------------------------

!> The grid of the checks of the tracer advection in [kg/s]: GSQRT and the map factors varying by 10 to 30 % among the
!> points, the staggered positions and the two directions, and the widths of the cells CDX, CDY varying by 20 %
!> (their reciprocals, and the distances of the centres FDX, FDY consistent with them), all functions of the global
!> indices wrapped in a periodic direction (hivi_igw, hivi_jgw), so that the halo toward a neighbour process equals
!> its interior. At a lateral boundary of the domain the halo cells are 1.5 times as wide as the boundary cell (the
!> area of a halo face differs from that of the boundary face). CDZ is that of the module; J13G = J23G = 0.
subroutine kgs_grid( GSQRT_l, MAPF_l, J13G_l, J23G_l, CDX_l, CDY_l, FDX_l, FDY_l, RCDX_l, RCDY_l, RFDX_l, RFDY_l )
  use scale_const, only: &
     PI => CONST_PI
  real(RP), intent(out) :: GSQRT_l(KA,IA,JA,7), MAPF_l(IA,JA,2,4)
  real(RP), intent(out) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP), intent(out) :: CDX_l(IA), CDY_l(JA), FDX_l(IA-1), FDY_l(JA-1)
  real(RP), intent(out) :: RCDX_l(IA), RCDY_l(JA), RFDX_l(IA-1), RFDY_l(JA-1)

  real(RP) :: ax, ay
  integer  :: k, i, j, n

  do n = 1, 7
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     GSQRT_l(k,i,j,n) = 1.0_RP + 0.15_RP * sin( 0.6_RP * real(k,RP) + ax + 0.4_RP * real(n,RP) ) &
                               + 0.08_RP * cos( ay + 0.3_RP * real(n,RP) )
  end do
  end do
  end do
  end do
  J13G_l(:,:,:,:) = 0.0_RP
  J23G_l(:,:,:,:) = 0.0_RP
  do n = 1, 4
  do j = 1, JA
  do i = 1, IA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     MAPF_l(i,j,1,n) = 1.25_RP + 0.2_RP * sin( ax + 0.3_RP * real(n,RP) ) + 0.1_RP * cos( ay + 0.2_RP * real(n,RP) )
     MAPF_l(i,j,2,n) = 1.15_RP + 0.15_RP * cos( ay - 0.4_RP * real(n,RP) ) + 0.1_RP * sin( ax + 0.1_RP * real(n,RP) )
  end do
  end do
  end do
  do i = 1, IA
     CDX_l(i) = width( hivi_igw(i), IMAXG, 0.4_RP )
     RCDX_l(i) = 1.0_RP / CDX_l(i)
  end do
  do j = 1, JA
     CDY_l(j) = width( hivi_jgw(j), JMAXG, 1.1_RP )
     RCDY_l(j) = 1.0_RP / CDY_l(j)
  end do
  do i = 1, IA-1
     FDX_l(i) = 0.5_RP * ( CDX_l(i) + CDX_l(i+1) )
     RFDX_l(i) = 1.0_RP / FDX_l(i)
  end do
  do j = 1, JA-1
     FDY_l(j) = 0.5_RP * ( CDY_l(j) + CDY_l(j+1) )
     RFDY_l(j) = 1.0_RP / FDY_l(j)
  end do

contains

  !> width of the cell of the global index ig (1 to ng inside the domain; outside, the halo at a lateral boundary)
  real(RP) function width( ig, ng, ph )
    integer,  intent(in) :: ig, ng
    real(RP), intent(in) :: ph
    if ( ig < 1 ) then
       width = 1.5_RP * w( 1, ph )
    else if ( ig > ng ) then
       width = 1.5_RP * w( ng, ph )
    else
       width = w( ig, ph )
    end if
  end function width

  real(RP) function w( ig, ph )
    integer,  intent(in) :: ig
    real(RP), intent(in) :: ph
    w = 500.0_RP * ( 1.0_RP + 0.2_RP * sin( 2.0_RP * PI * real(ig,RP) / 7.0_RP + ph ) )
  end function w

end subroutine kgs_grid

!> The tracer step in the new variables of the large step (ATMOS_DYN_Tstep_tracer_fvm_heve; issue #3869) against the
!> present form of the step written here (the oracle): the fluxes by the kernels of the mass-flux form
!> (fluxMF[ZXY]_XYZ_tracer, which do not depend on the units) with the present inputs, the mass flux mflx_P
!> (rho vel GSQRT / mapf) and num_diff GSQRT(face) nd_P, the low-order fluxes by fluxMF[ZXY]_XYZ_ud1 on the ranges of the
!> step (IS-1:IE+1, JS-1:JE+1), the limiter ATMOS_DYN_fvm_fct with RCDZ, RCDX, RCDY, GSQRT(I_XYZ) and MAPF(I_XY) of the
!> grid, its correction on the faces of the step, and the present update
!>   q = ( q0 dens0 G + dtl ( - ( dqz RCDZ + dqx RCDX + dqy RCDY ) m1 m2 + RHOQ_t G ) ) / ( dens G ).
!> The step is given the same quantities integrated over the faces, mflx_P CAREA and GSQRT(face) CAREA nd_P (CAREAZ_XY,
!> CAREAX_ZY, CAREAY_ZX of scale_atmos_dyn_fvm_metric_massflux), and the masses of the cells VOL_XYZ dens0, VOL_XYZ dens on
!> the inner cells (UNDEF elsewhere, as in the large step). Its result and its fluxes divided by CAREA must equal the
!> present ones within the rounding, for the schemes CD2, UD3, UD3KOREN1993 and CD4, without and with FCT (with
!> FLAG_FCT_ALONG_STREAM false and true), with FLAG_NUM_DIFF true, and false with num_diff = 0 on the present side. The
!> same for ATMOS_DYN_Tstep_tracer_fvm_heve_ref, with the flux of the reference tracer qflx_ref_P CAREA and a reference
!> tracer whose ratio to the tracer is not uniform. The fluxes of CD2 and UD1 are also checked against their definition
!> in plain loops (0 at the levels KS-1 and KE). The grid is that of kgs_grid: the metric, the map factors and the
!> widths of the cells vary by 10 to 30 %; the Courant number with the map factors is about 0.15 to 0.25, and the
!> tracer has jumps, on which the limiter is active. The controls, each of which must exceed 100 times the tolerance:
!> the step given D0 := D, RHOQ_t / VOL_XYZ (the source without VOL_XYZ), num_diff of one direction without its CAREA,
!> the mass flux of one direction without its CAREA, and the densities D0, D in place of DENS0, DENS (the limiter), and
!> the present side with RCDZ, RCDX, RCDY doubled in the limiter. The tolerances are in units of epsilon of the
!> precision, relative to the largest tracer and the largest flux of each direction.
subroutine check_tracer_kgs_oracle
  use scale_const, only: &
     UNDEF => CONST_UNDEF, &
     EPS   => CONST_EPS,   &
     PI    => CONST_PI
  use scale_atmos_dyn_fvm_flux, only: &
     ATMOS_DYN_FVM_flux_setup,         &
     ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer, &
     ATMOS_DYN_FVM_fluxMFX_XYZ_tracer, &
     ATMOS_DYN_FVM_fluxMFY_XYZ_tracer
  use scale_atmos_dyn_fvm_flux_ud1, only: &
     ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1, &
     ATMOS_DYN_FVM_fluxMFX_XYZ_ud1, &
     ATMOS_DYN_FVM_fluxMFY_XYZ_ud1
  use scale_atmos_dyn_fvm_fct, only: &
     ATMOS_DYN_fvm_fct
  use scale_atmos_dyn_tstep_tracer_fvm_heve, only: &
     ATMOS_DYN_Tstep_tracer_fvm_heve
  use scale_atmos_dyn_tstep_tracer_fvm_heve_ref, only: &
     ATMOS_DYN_Tstep_tracer_fvm_heve_ref
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     VOL_XYZ,   &
     CAREAX_ZY, &
     CAREAY_ZX, &
     CAREAZ_XY

  real(RP), parameter :: dtl = 1.0_RP
  ! tolerances in units of epsilon, relative to max|q| (TOLQ) and to max|flux| of each direction (TOLF): about 4 times
  ! the largest measured with gfortran in double and single precision (2.1 and 25: the fluxes after the correction of
  ! the limiter cancel in part)
  real(RP), parameter :: TOLQ = 8.0_RP
  real(RP), parameter :: TOLF = 100.0_RP
  character(len=16), parameter :: schemes(4) = [ character(len=16) :: 'CD2', 'UD3', 'UD3KOREN1993', 'CD4' ]
  character(len=1),  parameter :: dname(3) = [ 'Z', 'X', 'Y' ]

  real(RP) :: GSQRT_l(KA,IA,JA,7), MAPF_l(IA,JA,2,4), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: CDX_l(IA), CDY_l(JA), FDX_l(IA-1), FDY_l(JA-1)
  real(RP) :: RCDX_l(IA), RCDY_l(JA), RFDX_l(IA-1), RFDY_l(JA-1)

  real(RP) :: q(KA,IA,JA), q0(KA,IA,JA), qref(KA,IA,JA), qn(KA,IA,JA)
  real(RP) :: dens0(KA,IA,JA), dens(KA,IA,JA), rhoq(KA,IA,JA), rhoqc(KA,IA,JA)
  real(RP) :: d0(KA,IA,JA), d(KA,IA,JA)
  real(RP) :: mflxP(KA,IA,JA,3), mflxF(KA,IA,JA,3), mflxC(KA,IA,JA,3)
  real(RP) :: ndP(KA,IA,JA,3), ndG(KA,IA,JA,3), ndF(KA,IA,JA,3), ndC(KA,IA,JA,3), nd0(KA,IA,JA,3)
  real(RP) :: qrefP(KA,IA,JA,3), qrefF(KA,IA,JA,3)
  real(RP) :: qoP(KA,IA,JA), qoF(KA,IA,JA)
  real(RP) :: qfP(KA,IA,JA,3), qfF(KA,IA,JA,3), qlP(KA,IA,JA,3), qaP(KA,IA,JA,3)

  real(RP) :: ax, ay, rq, rf, rqmax, rfmax, rc, rcmin, err, scl, v
  logical  :: fct, along, flag
  integer  :: ns, ic, ind, n
  integer  :: k, i, j
  character(len=96) :: label

  write(*,*) "Test the tracer step in kg/s against the present form"

  call kgs_grid( GSQRT_l, MAPF_l, J13G_l, J23G_l, CDX_l, CDY_l, FDX_l, FDY_l, RCDX_l, RCDY_l, RFDX_l, RFDY_l )
  call hivi_grid_apply( "tracer step in kg/s", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX_l, CDY_l, FDZ, FDX_l, FDY_l, RCDZ, RCDX_l, RCDY_l, RFDZ, RFDX_l, RFDY_l )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     dens0(k,i,j) = 1.2_RP * ( 1.0_RP + 0.05_RP * sin( ax + 0.3_RP ) * cos( 0.4_RP * real(k,RP) ) + 0.03_RP * cos( ay ) )
     dens (k,i,j) = dens0(k,i,j) * ( 1.0_RP + 0.02_RP * sin( ax + ay + 0.5_RP * real(k,RP) ) )
     ! jumps, on which the limiter is active
     q0(k,i,j) = 0.01_RP * ( 1.0_RP + 0.3_RP * sin( ax + 0.2_RP ) * cos( 0.5_RP * real(k,RP) + ay ) ) &
               + merge( 0.02_RP, 0.0_RP, mod( hivi_igw(i) + hivi_jgw(j) + k, 5 ) == 0 )
     q   (k,i,j) = q0(k,i,j) * ( 1.0_RP + 0.05_RP * cos( ax - 0.3_RP * real(k,RP) ) )
     ! the reference tracer of the step with a reference tracer: the ratio q0 / qref is not uniform
     qref(k,i,j) = q0(k,i,j) * ( 2.0_RP + 0.5_RP * sin( 0.7_RP * real(k,RP) + ax - ay ) )
     rhoq(k,i,j) = 1.2E-4_RP * sin( ax + 0.7_RP * real(k,RP) ) * cos( ay )
     ! the present form: Courant numbers of about 0.15 to 0.25 with the map factors
     mflxP(k,i,j,XDIR) = 45.0_RP * ( 1.0_RP + 0.3_RP * sin( ax + 0.2_RP * real(k,RP) ) )
     mflxP(k,i,j,YDIR) = -35.0_RP * ( 1.0_RP + 0.3_RP * cos( ay + 0.3_RP * real(k,RP) + ax ) )
     ndP(k,i,j,XDIR) = 0.05_RP * sin( 0.4_RP * real(k+hivi_jgw(j),RP) + ax )
     ndP(k,i,j,YDIR) = 0.05_RP * cos( 0.6_RP * real(hivi_igw(i)+hivi_jgw(j)+k,RP) )
     if ( k >= KS .and. k < KE ) then
        mflxP(k,i,j,ZDIR) = 20.0_RP * sin( ax + 0.5_RP * real(k,RP) ) * cos( ay )
        ndP(k,i,j,ZDIR) = 0.05_RP * cos( 0.3_RP * real(k+hivi_igw(i),RP) )
     else
        mflxP(k,i,j,ZDIR) = 0.0_RP
        ndP(k,i,j,ZDIR) = 0.0_RP
     end if
     do n = 1, 3
        qrefP(k,i,j,n) = 0.02_RP * mflxP(k,i,j,n) * ( 1.0_RP + 0.1_RP * cos( 0.9_RP * real(k,RP) + ay + real(n,RP) ) )
     end do
  end do
  end do
  end do
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ndG(k,i,j,ZDIR) = GSQRT_l(k,i,j,I_XYW) * ndP(k,i,j,ZDIR)
     ndG(k,i,j,XDIR) = GSQRT_l(k,i,j,I_UYZ) * ndP(k,i,j,XDIR)
     ndG(k,i,j,YDIR) = GSQRT_l(k,i,j,I_XVZ) * ndP(k,i,j,YDIR)
     mflxF(k,i,j,ZDIR) = mflxP(k,i,j,ZDIR) * CAREAZ_XY(i,j)
     mflxF(k,i,j,XDIR) = mflxP(k,i,j,XDIR) * CAREAX_ZY(k,j)
     mflxF(k,i,j,YDIR) = mflxP(k,i,j,YDIR) * CAREAY_ZX(k,i)
     ndF(k,i,j,ZDIR) = ndG(k,i,j,ZDIR) * CAREAZ_XY(i,j)
     ndF(k,i,j,XDIR) = ndG(k,i,j,XDIR) * CAREAX_ZY(k,j)
     ndF(k,i,j,YDIR) = ndG(k,i,j,YDIR) * CAREAY_ZX(k,i)
     qrefF(k,i,j,ZDIR) = qrefP(k,i,j,ZDIR) * CAREAZ_XY(i,j)
     qrefF(k,i,j,XDIR) = qrefP(k,i,j,XDIR) * CAREAX_ZY(k,j)
     qrefF(k,i,j,YDIR) = qrefP(k,i,j,YDIR) * CAREAY_ZX(k,i)
  end do
  end do
  end do
  nd0(:,:,:,:) = 0.0_RP
  d0(:,:,:) = UNDEF
  d (:,:,:) = UNDEF
  d0(KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * dens0(KS:KE,IS:IE,JS:JE)
  d (KS:KE,IS:IE,JS:JE) = VOL_XYZ(KS:KE,IS:IE,JS:JE) * dens (KS:KE,IS:IE,JS:JE)

  !--- the fluxes of CD2 and UD1 against their definition
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, 'CD2' )
  qfP(:,:,:,:) = UNDEF
  qlP(:,:,:,:) = UNDEF
  ! The flux routines launch their kernels asynchronously and close their data regions without a wait: keep the
  ! arrays on the device around the calls and wait before they are copied back.
  !$acc data copy(qfP, qlP) copyin(mflxP, q, q0, ndG)
  call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer( qfP(:,:,:,ZDIR), mflxP(:,:,:,ZDIR), q, ndG(:,:,:,ZDIR), CDZ, IS, IE, JS, JE, .true. )
  call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer( qfP(:,:,:,XDIR), mflxP(:,:,:,XDIR), q, ndG(:,:,:,XDIR), CDZ, IS, IE, JS, JE, .true. )
  call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer( qfP(:,:,:,YDIR), mflxP(:,:,:,YDIR), q, ndG(:,:,:,YDIR), CDZ, IS, IE, JS, JE, .true. )
  call ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1( qlP(:,:,:,ZDIR), mflxP(:,:,:,ZDIR), q0, ndG(:,:,:,ZDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
  call ATMOS_DYN_FVM_fluxMFX_XYZ_ud1( qlP(:,:,:,XDIR), mflxP(:,:,:,XDIR), q0, ndG(:,:,:,XDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
  call ATMOS_DYN_FVM_fluxMFY_XYZ_ud1( qlP(:,:,:,YDIR), mflxP(:,:,:,YDIR), q0, ndG(:,:,:,YDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
  !$acc wait
  !$acc end data
  err = 0.0_RP
  scl = 0.0_RP
  do j = JS, JE
  do i = IS, IE
  do k = KS-1, KE
     if ( k >= KS .and. k < KE ) then
        v = mflxP(k,i,j,ZDIR) * 0.5_RP * ( q(k,i,j) + q(k+1,i,j) ) + ndG(k,i,j,ZDIR)
     else
        v = 0.0_RP
     end if
     err = max( err, abs( qfP(k,i,j,ZDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  do j = JS, JE
  do i = IS-1, IE
  do k = KS, KE
     v = mflxP(k,i,j,XDIR) * 0.5_RP * ( q(k,i,j) + q(k,i+1,j) ) + ndG(k,i,j,XDIR)
     err = max( err, abs( qfP(k,i,j,XDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  do j = JS-1, JE
  do i = IS, IE
  do k = KS, KE
     v = mflxP(k,i,j,YDIR) * 0.5_RP * ( q(k,i,j) + q(k,i,j+1) ) + ndG(k,i,j,YDIR)
     err = max( err, abs( qfP(k,i,j,YDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  err = hivi_gmax( err )
  scl = hivi_gmax( scl )
  write(*,*) "tracer step in kg/s: CD2 fluxes against the definition (eps): ", err / ( scl * epsilon(1.0_RP) )
  call AssertGreaterThan("tracer step in kg/s: CD2 fluxes not zero", 0.0_RP, scl)
  call AssertLessThan("tracer step in kg/s: CD2 fluxes against the definition", TOLF * epsilon(1.0_RP) * scl, err)
  err = 0.0_RP
  scl = 0.0_RP
  do j = JS-1, JE+1
  do i = IS-1, IE+1
  do k = KS-1, KE
     if ( k >= KS .and. k < KE ) then
        v = mflxP(k,i,j,ZDIR) * merge( q0(k,i,j), q0(k+1,i,j), mflxP(k,i,j,ZDIR) >= 0.0_RP )
     else
        v = 0.0_RP
     end if
     err = max( err, abs( qlP(k,i,j,ZDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  do j = JS-1, JE+1
  do i = IS-2, IE+1
  do k = KS, KE
     v = mflxP(k,i,j,XDIR) * merge( q0(k,i,j), q0(k,i+1,j), mflxP(k,i,j,XDIR) >= 0.0_RP )
     err = max( err, abs( qlP(k,i,j,XDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  do j = JS-2, JE+1
  do i = IS-1, IE+1
  do k = KS, KE
     v = mflxP(k,i,j,YDIR) * merge( q0(k,i,j), q0(k,i,j+1), mflxP(k,i,j,YDIR) >= 0.0_RP )
     err = max( err, abs( qlP(k,i,j,YDIR) - v ) )
     scl = max( scl, abs( v ) )
  end do
  end do
  end do
  err = hivi_gmax( err )
  scl = hivi_gmax( scl )
  write(*,*) "tracer step in kg/s: UD1 fluxes against the definition (eps): ", err / ( scl * epsilon(1.0_RP) )
  call AssertGreaterThan("tracer step in kg/s: UD1 fluxes not zero", 0.0_RP, scl)
  call AssertLessThan("tracer step in kg/s: UD1 fluxes against the definition", TOLF * epsilon(1.0_RP) * scl, err)

  !--- the step and the step with a reference tracer against the present form
  rqmax = 0.0_RP
  rfmax = 0.0_RP
  do ns = 1, size(schemes)
     call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, trim(schemes(ns)) )
     do ic = 1, 3
        fct   = ( ic >= 2 )
        along = ( ic == 3 )
        do ind = 0, 1
           flag = ( ind == 1 )
           if ( flag ) then
              call present_step( fct, along, ndG, 1.0_RP )
           else
              call present_step( fct, along, nd0, 1.0_RP )
           end if
           call tested_step( d0, d, dens0, dens, rhoq, mflxF, ndF, fct, along, flag )
           call compare( rq, rf )
           write(label,'(3a,l1,a,l1,a,l1,a)') 'tracer step in kg/s: ', trim(schemes(ns)), ' (FCT=', fct, &
                ', along stream=', along, ', num_diff=', flag, ')'
           write(*,*) trim(label), ': QTRC, fluxes (eps): ', rq, rf
           call AssertLessThan(trim(label)//" QTRC", TOLQ, rq)
           call AssertLessThan(trim(label)//" fluxes", TOLF, rf)
           rqmax = max( rqmax, rq )
           rfmax = max( rfmax, rf )
        end do
     end do
     do ind = 0, 1
        flag = ( ind == 1 )
        if ( flag ) then
           call present_ref( ndG )
        else
           call present_ref( nd0 )
        end if
        qoF(:,:,:) = q0(:,:,:)
        call ATMOS_DYN_Tstep_tracer_fvm_heve_ref( qoF, qfF, q0, rhoq, qref, d0, d, qrefF, ndF, CDZ, &
                                                  .false., dtl, flag )
        call compare( rq, rf )
        write(label,'(3a,l1,a)') 'tracer step with a reference tracer in kg/s: ', trim(schemes(ns)), &
             ' (num_diff=', flag, ')'
        write(*,*) trim(label), ': QTRC, fluxes (eps): ', rq, rf
        call AssertLessThan(trim(label)//" QTRC", TOLQ, rq)
        call AssertLessThan(trim(label)//" fluxes", TOLF, rf)
        rqmax = max( rqmax, rq )
        rfmax = max( rfmax, rf )
     end do
  end do
  write(*,*) "tracer step in kg/s: the largest differences from the present form (eps): QTRC ", rqmax, &
             ", fluxes ", rfmax, "; tolerances ", TOLQ, TOLF

  !--- the controls (UD3, FCT along the stream, num_diff)
  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, 'UD3' )
  rcmin = huge(1.0_RP)
  call present_step( .true., .true., ndG, 1.0_RP )
  ! the mass at the beginning of the step taken as that of its end
  call tested_step( d, d, dens0, dens, rhoq, mflxF, ndF, .true., .true., .true. )
  call control( "D0 := D" )
  ! the source without VOL_XYZ
  rhoqc(:,:,:) = rhoq(:,:,:) / VOL_XYZ(:,:,:)
  call tested_step( d0, d, dens0, dens, rhoqc, mflxF, ndF, .true., .true., .true. )
  call control( "RHOQ_t without VOL_XYZ" )
  ! the limiter with the masses in place of the densities
  call tested_step( d0, d, d0, d, rhoq, mflxF, ndF, .true., .true., .true. )
  call control( "FCT with D0, D as the densities" )
  do n = 1, 3
     ndC(:,:,:,:) = ndF(:,:,:,:)
     ndC(:,:,:,n) = ndG(:,:,:,n)
     call tested_step( d0, d, dens0, dens, rhoq, mflxF, ndC, .true., .true., .true. )
     call control( "num_diff "//dname(n)//" without CAREA" )
     mflxC(:,:,:,:) = mflxF(:,:,:,:)
     mflxC(:,:,:,n) = mflxP(:,:,:,n)
     call tested_step( d0, d, dens0, dens, rhoq, mflxC, ndF, .true., .true., .true. )
     call control( "mass flux "//dname(n)//" without CAREA" )
  end do
  ! the limiter of the present side with the factors of the differences of the fluxes doubled
  call present_step( .true., .true., ndG, 2.0_RP )
  call tested_step( d0, d, dens0, dens, rhoq, mflxF, ndF, .true., .true., .true. )
  call control( "FCT with RCDZ, RCDX, RCDY doubled" )
  write(*,*) "tracer step in kg/s: the smallest control / tolerance: ", rcmin

  call ATMOS_DYN_FVM_flux_setup( DYN_FVM_FLUX_TYPE, DYN_FVM_FLUX_TYPE_TRACER )
  call hivi_grid_apply_default( "tracer step in kg/s restored" )

contains

  !> the present form of ATMOS_DYN_Tstep_tracer_fvm_heve (3-D) into qoP and qfP; num_diff nd; rfac multiplies the
  !> factors of the differences of the fluxes in the limiter (1: the present form)
  subroutine present_step( fct, along, nd, rfac )
    logical,  intent(in) :: fct, along
    real(RP), intent(in) :: nd(KA,IA,JA,3)
    real(RP), intent(in) :: rfac

    qfP(:,:,:,:) = UNDEF
    qlP(:,:,:,:) = UNDEF
    ! The flux routines launch their kernels asynchronously and close their data regions without a wait: keep the
    ! arrays on the device around the calls and wait before they are copied back.
    !$acc data copy(qfP, qlP) copyin(mflxP, q, q0, nd)
    call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer( qfP(:,:,:,ZDIR), mflxP(:,:,:,ZDIR), q, nd(:,:,:,ZDIR), CDZ, IS, IE, JS, JE, .true. )
    call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer( qfP(:,:,:,XDIR), mflxP(:,:,:,XDIR), q, nd(:,:,:,XDIR), CDZ, IS, IE, JS, JE, .true. )
    call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer( qfP(:,:,:,YDIR), mflxP(:,:,:,YDIR), q, nd(:,:,:,YDIR), CDZ, IS, IE, JS, JE, .true. )
    if ( fct ) then
       call ATMOS_DYN_FVM_fluxMFZ_XYZ_ud1( qlP(:,:,:,ZDIR), mflxP(:,:,:,ZDIR), q0, nd(:,:,:,ZDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
       call ATMOS_DYN_FVM_fluxMFX_XYZ_ud1( qlP(:,:,:,XDIR), mflxP(:,:,:,XDIR), q0, nd(:,:,:,XDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
       call ATMOS_DYN_FVM_fluxMFY_XYZ_ud1( qlP(:,:,:,YDIR), mflxP(:,:,:,YDIR), q0, nd(:,:,:,YDIR), CDZ, IS-1, IE+1, JS-1, JE+1, .true. )
    end if
    !$acc wait
    !$acc end data
    if ( fct ) then
       call ATMOS_DYN_fvm_fct( qaP, q0, dens0, dens, qfP, qlP, mflxP, &
                               RCDZ(:) * rfac, RCDX_l(:) * rfac, RCDY_l(:) * rfac, &
                               GSQRT_l(:,:,:,I_XYZ), MAPF_l(:,:,:,I_XY), .false., dtl, along )
       qfP(KS-1:KE,IS:IE,JS:JE,ZDIR) = qfP(KS-1:KE,IS:IE,JS:JE,ZDIR) - qaP(KS-1:KE,IS:IE,JS:JE,ZDIR)
       qfP(KS:KE,IS-1:IE,JS:JE,XDIR) = qfP(KS:KE,IS-1:IE,JS:JE,XDIR) - qaP(KS:KE,IS-1:IE,JS:JE,XDIR)
       qfP(KS:KE,IS:IE,JS-1:JE,YDIR) = qfP(KS:KE,IS:IE,JS-1:JE,YDIR) - qaP(KS:KE,IS:IE,JS-1:JE,YDIR)
    end if
    call present_update( q0 )
  end subroutine present_step

  !> the present form of ATMOS_DYN_Tstep_tracer_fvm_heve_ref into qoP and qfP
  subroutine present_ref( nd )
    real(RP), intent(in) :: nd(KA,IA,JA,3)
    integer :: k, i, j
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       if ( qref(k,i,j) > EPS ) then
          qn(k,i,j) = q0(k,i,j) / qref(k,i,j)
       else
          qn(k,i,j) = 0.0_RP
       end if
    end do
    end do
    end do
    qfP(:,:,:,:) = UNDEF
    ! The flux routines launch their kernels asynchronously and close their data regions without a wait: keep the
    ! arrays on the device around the calls and wait before they are copied back.
    !$acc data copy(qfP) copyin(qrefP, qn, nd)
    call ATMOS_DYN_FVM_fluxMFZ_XYZ_tracer( qfP(:,:,:,ZDIR), qrefP(:,:,:,ZDIR), qn, nd(:,:,:,ZDIR), CDZ, IS, IE, JS, JE, .true. )
    call ATMOS_DYN_FVM_fluxMFX_XYZ_tracer( qfP(:,:,:,XDIR), qrefP(:,:,:,XDIR), qn, nd(:,:,:,XDIR), CDZ, IS, IE, JS, JE, .true. )
    call ATMOS_DYN_FVM_fluxMFY_XYZ_tracer( qfP(:,:,:,YDIR), qrefP(:,:,:,YDIR), qn, nd(:,:,:,YDIR), CDZ, IS, IE, JS, JE, .true. )
    !$acc wait
    !$acc end data
    call present_update( q0 )
  end subroutine present_ref

  !> the present update of the tracer (with GSQRT, the map factors and the reciprocals of the widths)
  subroutine present_update( qbase )
    real(RP), intent(in) :: qbase(KA,IA,JA)
    integer :: k, i, j
    qoP(:,:,:) = q(:,:,:)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       qoP(k,i,j) = ( qbase(k,i,j) * dens0(k,i,j) * GSQRT_l(k,i,j,I_XYZ) &
                    + dtl * ( - ( ( qfP(k,i,j,ZDIR) - qfP(k-1,i  ,j  ,ZDIR) ) * RCDZ(k) &
                                + ( qfP(k,i,j,XDIR) - qfP(k  ,i-1,j  ,XDIR) ) * RCDX_l(i) &
                                + ( qfP(k,i,j,YDIR) - qfP(k  ,i  ,j-1,YDIR) ) * RCDY_l(j) &
                                ) * MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY) &
                            + rhoq(k,i,j) * GSQRT_l(k,i,j,I_XYZ) ) ) / ( dens(k,i,j) * GSQRT_l(k,i,j,I_XYZ) )
    end do
    end do
    end do
  end subroutine present_update

  !> ATMOS_DYN_Tstep_tracer_fvm_heve into qoF and qfF
  subroutine tested_step( d0_t, d_t, dens0_t, dens_t, rhoq_t, mflx_t, nd_t, fct, along, flag )
    real(RP), intent(in) :: d0_t(KA,IA,JA), d_t(KA,IA,JA), dens0_t(KA,IA,JA), dens_t(KA,IA,JA), rhoq_t(KA,IA,JA)
    real(RP), intent(in) :: mflx_t(KA,IA,JA,3), nd_t(KA,IA,JA,3)
    logical,  intent(in) :: fct, along, flag
    qoF(:,:,:) = q(:,:,:)
    call ATMOS_DYN_Tstep_tracer_fvm_heve( qoF, qfF, q, q0, rhoq_t, d0_t, d_t, dens0_t, dens_t, mflx_t, nd_t, CDZ, &
                                          .false., dtl, fct, along, flag )
  end subroutine tested_step

  !> the differences of qoF from qoP relative to max|qoP|, and of qfF / CAREA from qfP relative to max|qfP| of each
  !> direction (the largest of the three), on the inner cells and the faces of the step, in units of epsilon
  subroutine compare( rq, rf )
    real(RP), intent(out) :: rq, rf
    real(RP) :: e(3), s(3), eq, sq
    integer :: k, i, j, n
    eq = hivi_gmax( maxval( abs( qoF(KS:KE,IS:IE,JS:JE) - qoP(KS:KE,IS:IE,JS:JE) ) ) )
    sq = hivi_gmax( maxval( abs( qoP(KS:KE,IS:IE,JS:JE) ) ) )
    rq = eq / ( sq * epsilon(1.0_RP) )
    e(:) = 0.0_RP
    s(:) = 0.0_RP
    do j = JS, JE
    do i = IS, IE
    do k = KS-1, KE
       e(ZDIR) = max( e(ZDIR), abs( qfF(k,i,j,ZDIR) / CAREAZ_XY(i,j) - qfP(k,i,j,ZDIR) ) )
       s(ZDIR) = max( s(ZDIR), abs( qfP(k,i,j,ZDIR) ) )
    end do
    end do
    end do
    do j = JS, JE
    do i = IS-1, IE
    do k = KS, KE
       e(XDIR) = max( e(XDIR), abs( qfF(k,i,j,XDIR) / CAREAX_ZY(k,j) - qfP(k,i,j,XDIR) ) )
       s(XDIR) = max( s(XDIR), abs( qfP(k,i,j,XDIR) ) )
    end do
    end do
    end do
    do j = JS-1, JE
    do i = IS, IE
    do k = KS, KE
       e(YDIR) = max( e(YDIR), abs( qfF(k,i,j,YDIR) / CAREAY_ZX(k,i) - qfP(k,i,j,YDIR) ) )
       s(YDIR) = max( s(YDIR), abs( qfP(k,i,j,YDIR) ) )
    end do
    end do
    end do
    rf = 0.0_RP
    do n = 1, 3
       rf = max( rf, hivi_gmax( e(n) ) / ( hivi_gmax( s(n) ) * epsilon(1.0_RP) ) )
    end do
  end subroutine compare

  !> a control: the difference (QTRC or a flux) must exceed 100 times its tolerance
  subroutine control( name )
    character(len=*), intent(in) :: name
    real(RP) :: rq, rf
    call compare( rq, rf )
    rc = max( rq / TOLQ, rf / TOLF )
    rcmin = min( rcmin, rc )
    write(*,*) "tracer step in kg/s: control ", name, ": difference / tolerance: ", rc
    call AssertGreaterThan("tracer step in kg/s: control "//name, 100.0_RP, rc)
  end subroutine control

end subroutine check_tracer_kgs_oracle

!> The halos of the mass flux of the large step in [kg/s] at the lateral boundaries of the domain (issue #3869): the
!> present path (A: the mass flux in the present form exchanged, its vertical component with FILL_BND, the halos filled
!> by ATMOS_DYN_fill_mass_flux_halo, then multiplied by CAREA at every point) against that of the large step (B: the
!> mass flux times CAREA on the faces of the large step, ISB:IEB, JSB:JEB, the same exchange and fill, then
!> ATMOS_DYN_FVM_massflux_scale_halo), on k = KS to KE of all the points of the three components, on the grid of
!> kgs_grid, whose halo cells at the lateral boundaries are 1.5 times as wide as the boundary cells. The control: B
!> without the scaling differs by more than 100 times the tolerance in the layouts with a lateral boundary, and equals
!> B bitwise in a layout periodic in x and y (the routine changes nothing there). On the grid of the module (uniform)
!> the factors HALO_FACX, HALO_FACY are exactly 1 and A equals B bitwise.
subroutine check_massflux_scale_halo
  use scale_const, only: &
     PI => CONST_PI
  use scale_prc_cartesC, only: &
     PRC_HAS_W, &
     PRC_HAS_E, &
     PRC_HAS_S, &
     PRC_HAS_N, &
     PRC_TwoD
  use scale_atmos_dyn_common, only: &
     ATMOS_DYN_fill_mass_flux_halo
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_scale_halo, &
     CAREAX_ZY, &
     CAREAY_ZX, &
     CAREAZ_XY, &
     HALO_FACX, &
     HALO_FACY

  ! tolerance in units of epsilon, relative to max|A| of each component (about 4 times the largest measured, 1.4)
  real(RP), parameter :: TOL = 6.0_RP

  real(RP) :: GSQRT_l(KA,IA,JA,7), MAPF_l(IA,JA,2,4), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: CDX_l(IA), CDY_l(JA), FDX_l(IA-1), FDY_l(JA-1)
  real(RP) :: RCDX_l(IA), RCDY_l(JA), RFDX_l(IA-1), RFDY_l(JA-1)
  real(RP) :: P(KA,IA,JA,3), A(KA,IA,JA,3), B(KA,IA,JA,3), B0(KA,IA,JA,3)
  real(RP) :: err, ctl, ax, ay
  logical  :: bnd(4), anybnd
  integer  :: k, i, j, n

  write(*,*) "Test the scaling of the halos of the mass flux in kg/s"

  bnd(1) = ( .not. PRC_HAS_W ) .and. ( .not. PRC_TwoD )
  bnd(2) = ( .not. PRC_HAS_E ) .and. ( .not. PRC_TwoD )
  bnd(3) = .not. PRC_HAS_S
  bnd(4) = .not. PRC_HAS_N
  anybnd = hivi_gmax( merge( 1.0_RP, 0.0_RP, any(bnd) ) ) > 0.0_RP

  call kgs_grid( GSQRT_l, MAPF_l, J13G_l, J23G_l, CDX_l, CDY_l, FDX_l, FDY_l, RCDX_l, RCDY_l, RFDX_l, RFDY_l )
  call hivi_grid_apply( "halos of the mass flux in kg/s", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX_l, CDY_l, FDZ, FDX_l, FDY_l, RCDZ, RCDX_l, RCDY_l, RFDZ, RFDX_l, RFDY_l )
  call paths
  err = 0.0_RP
  ctl = 0.0_RP
  do n = 1, 3
     if ( n == XDIR .and. PRC_TwoD ) cycle
     err = max( err, hivi_gmax( maxval( abs( B (KS:KE,:,:,n) - A(KS:KE,:,:,n) ) ) ) &
                   / hivi_gmax( maxval( abs( A(KS:KE,:,:,n) ) ) ) )
     ctl = max( ctl, hivi_gmax( maxval( abs( B0(KS:KE,:,:,n) - A(KS:KE,:,:,n) ) ) ) &
                   / hivi_gmax( maxval( abs( A(KS:KE,:,:,n) ) ) ) )
  end do
  err = err / epsilon(1.0_RP)
  ctl = ctl / epsilon(1.0_RP)
  write(*,*) "halos of the mass flux in kg/s: difference (eps) ", err, ", control without the scaling (eps) ", ctl, &
             ", tolerance ", TOL, ", lateral boundaries ", anybnd
  call AssertLessThan("halos of the mass flux in kg/s", TOL, err)
  if ( anybnd ) then
     call AssertGreaterThan("halos of the mass flux in kg/s: control without the scaling", 100.0_RP * TOL, ctl)
  else
     call AssertEqual("halos of the mass flux in kg/s: no change without lateral boundaries", &
                      B0(KS:KE,:,:,:), B(KS:KE,:,:,:))
  end if

  ! the grid of the module: uniform widths of the cells
  call hivi_grid_apply_default( "halos of the mass flux in kg/s restored" )
  call AssertEqual("halos of the mass flux in kg/s: HALO_FACX of a uniform grid", .true., all( HALO_FACX(:) == 1.0_RP ))
  call AssertEqual("halos of the mass flux in kg/s: HALO_FACY of a uniform grid", .true., all( HALO_FACY(:) == 1.0_RP ))
  call paths
  call AssertEqual("halos of the mass flux in kg/s: uniform grid", A(KS:KE,:,:,:), B(KS:KE,:,:,:))

contains

  !> the paths A and B (and B0, B before the scaling) on the grid set up
  subroutine paths
    integer :: k, i, j, n
    P(:,:,:,:) = 0.0_RP
    do n = 1, 3
    do j = JSB, JEB
    do i = ISB, IEB
    do k = KS, KE
       ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
       ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
       P(k,i,j,n) = 10.0_RP * ( 1.0_RP + 0.3_RP * sin( 0.5_RP * real(k,RP) + ax + 0.7_RP * real(n,RP) ) ) &
                  * ( 1.0_RP + 0.2_RP * cos( ay + 0.4_RP * real(n,RP) ) )
    end do
    end do
    end do
    end do
    A(:,:,:,:) = P(:,:,:,:)
    call exchange_fill( A )
    do j = 1, JA
    do i = 1, IA
    do k = KS, KE
       A(k,i,j,ZDIR) = A(k,i,j,ZDIR) * CAREAZ_XY(i,j)
       A(k,i,j,XDIR) = A(k,i,j,XDIR) * CAREAX_ZY(k,j)
       A(k,i,j,YDIR) = A(k,i,j,YDIR) * CAREAY_ZX(k,i)
    end do
    end do
    end do
    B(:,:,:,:) = 0.0_RP
    do j = JSB, JEB
    do i = ISB, IEB
    do k = KS, KE
       B(k,i,j,ZDIR) = P(k,i,j,ZDIR) * CAREAZ_XY(i,j)
       B(k,i,j,XDIR) = P(k,i,j,XDIR) * CAREAX_ZY(k,j)
       B(k,i,j,YDIR) = P(k,i,j,YDIR) * CAREAY_ZX(k,i)
    end do
    end do
    end do
    call exchange_fill( B )
    B0(:,:,:,:) = B(:,:,:,:)
    call ATMOS_DYN_FVM_massflux_scale_halo( B, bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD )
  end subroutine paths

  !> the exchange and the fill of the halos of the large step
  subroutine exchange_fill( v )
    real(RP), intent(inout) :: v(KA,IA,JA,3)
    integer :: m
    do m = 1, 3
       if ( m == XDIR .and. PRC_TwoD ) cycle
       call COMM_vars8( v(:,:,:,m), 1 )
       call COMM_wait ( v(:,:,:,m), 1, m == ZDIR )
    end do
    ! ATMOS_DYN_fill_mass_flux_halo launches its kernels asynchronously and closes its data region without a wait:
    ! keep v on the device around the call and wait before it is copied back.
    !$acc data copy(v)
    call ATMOS_DYN_fill_mass_flux_halo( v, bnd(1), bnd(2), bnd(3), bnd(4), PRC_TwoD )
    !$acc wait
    !$acc end data
  end subroutine exchange_fill

end subroutine check_massflux_scale_halo

!> The conversion of the fluxes integrated over the faces to the output form (ATMOS_DYN_FVM_massflux_flux_to_output;
!> issue #3869) against the formulas of the present output (multiply_flux_by_metric_xyz of the large step) applied to
!> F / (the area of the face in the coordinates) in plain loops: z, F / ( CDX CDY ) m1 m2 (I_XY) on KS-1:KE, IS:IE,
!> JS:JE; x, F / ( CDZ CDY ) m2(I_UY) / GSQRT(I_UYZ) on KS:KE, ISB:IEB, JS:JE; y, F / ( CDZ CDX ) m1(I_XV) / GSQRT(I_XVZ)
!> on KS:KE, IS:IE, JSB:JEB (the ranges of the monitor), and then on the ranges of the history with
!> FILE_HISTORY_CARTESC_BOUNDARY (halo = .true. of flux_to_output of the large step: all three on ISB:IEB, JSB:JEB,
!> including the halo cells at the lateral boundaries, 1.5 times as wide as the boundary cells), on the grid of
!> kgs_grid; the points outside the ranges are not changed. The control: m1 in place of m2 (and m2 in place of m1 in y)
!> differs by more than 100 times the tolerance (J33G is 1 in this job, so that AREAZJ_XY in place of AREAZ_XY cannot
!> be a control).
subroutine check_flux_to_output
  use scale_const, only: &
     PI => CONST_PI
  use scale_atmos_dyn_fvm_metric_massflux, only: &
     ATMOS_DYN_FVM_massflux_flux_to_output

  ! tolerance in units of epsilon, relative to max|expected| of each direction (about 4 times the largest measured, 1.5)
  real(RP), parameter :: TOL = 6.0_RP

  real(RP) :: GSQRT_l(KA,IA,JA,7), MAPF_l(IA,JA,2,4), J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: CDX_l(IA), CDY_l(JA), FDX_l(IA-1), FDY_l(JA-1)
  real(RP) :: RCDX_l(IA), RCDY_l(JA), RFDX_l(IA-1), RFDY_l(JA-1)
  real(RP) :: F(KA,IA,JA,3), O(KA,IA,JA,3), O2(KA,IA,JA,3)
  real(RP) :: e(3), c(3), s(3), v, vc, ax, ay, err, ctl
  integer  :: rng(6,3)
  integer  :: k, i, j, n, iset
  character(len=32) :: lbl

  write(*,*) "Test the conversion of the fluxes in kg/s to the output form"

  call kgs_grid( GSQRT_l, MAPF_l, J13G_l, J23G_l, CDX_l, CDY_l, FDX_l, FDY_l, RCDX_l, RCDY_l, RFDX_l, RFDY_l )
  call hivi_grid_apply( "output of the fluxes in kg/s", GSQRT_l, MAPF_l, J13G_l, J23G_l, &
                        CDZ, CDX_l, CDY_l, FDZ, FDX_l, FDY_l, RCDZ, RCDX_l, RCDY_l, RFDZ, RFDX_l, RFDY_l )

  do n = 1, 3
  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     ax = 2.0_RP * PI * real(hivi_igw(i),RP) / real(IMAXG,RP)
     ay = 2.0_RP * PI * real(hivi_jgw(j),RP) / real(JMAXG,RP)
     F(k,i,j,n) = 1.0E5_RP * ( 1.0_RP + 0.3_RP * sin( 0.6_RP * real(k,RP) + ax - ay + real(n,RP) ) )
  end do
  end do
  end do
  end do
  do iset = 1, 2
    if ( iset == 1 ) then
       lbl = ""
       rng(:,ZDIR) = (/ KS-1, KE, IS,  IE,  JS,  JE  /)
       rng(:,XDIR) = (/ KS,   KE, ISB, IEB, JS,  JE  /)
       rng(:,YDIR) = (/ KS,   KE, IS,  IE,  JSB, JEB /)
    else
       lbl = " (with the boundary halos)"
       rng(:,ZDIR) = (/ KS-1, KE, ISB, IEB, JSB, JEB /)
       rng(:,XDIR) = (/ KS,   KE, ISB, IEB, JSB, JEB /)
       rng(:,YDIR) = (/ KS,   KE, ISB, IEB, JSB, JEB /)
    end if
    O(:,:,:,:) = F(:,:,:,:)
    do n = 1, 3
       call ATMOS_DYN_FVM_massflux_flux_to_output( O(:,:,:,n), n, rng(1,n), rng(2,n), rng(3,n), rng(4,n), &
                                                   rng(5,n), rng(6,n) )
    end do

    e(:) = 0.0_RP
    c(:) = 0.0_RP
    s(:) = 0.0_RP
    O2(:,:,:,:) = O(:,:,:,:)
    do n = 1, 3
    do j = rng(5,n), rng(6,n)
    do i = rng(3,n), rng(4,n)
    do k = rng(1,n), rng(2,n)
       select case ( n )
       case ( ZDIR )
          v  = F(k,i,j,n) / ( CDX_l(i) * CDY_l(j) ) * MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,2,I_XY)
          vc = F(k,i,j,n) / ( CDX_l(i) * CDY_l(j) ) * MAPF_l(i,j,1,I_XY) * MAPF_l(i,j,1,I_XY)
       case ( XDIR )
          v  = F(k,i,j,n) / ( CDZ(k) * CDY_l(j) ) * MAPF_l(i,j,2,I_UY) / GSQRT_l(k,i,j,I_UYZ)
          vc = F(k,i,j,n) / ( CDZ(k) * CDY_l(j) ) * MAPF_l(i,j,1,I_UY) / GSQRT_l(k,i,j,I_UYZ)
       case ( YDIR )
          v  = F(k,i,j,n) / ( CDZ(k) * CDX_l(i) ) * MAPF_l(i,j,1,I_XV) / GSQRT_l(k,i,j,I_XVZ)
          vc = F(k,i,j,n) / ( CDZ(k) * CDX_l(i) ) * MAPF_l(i,j,2,I_XV) / GSQRT_l(k,i,j,I_XVZ)
       end select
       e(n) = max( e(n), abs( O(k,i,j,n) - v ) )
       c(n) = max( c(n), abs( O(k,i,j,n) - vc ) )
       s(n) = max( s(n), abs( v ) )
       O2(k,i,j,n) = F(k,i,j,n)
    end do
    end do
    end do
    end do
    err = 0.0_RP
    ctl = huge(1.0_RP)
    do n = 1, 3
       err = max( err, hivi_gmax( e(n) ) / ( hivi_gmax( s(n) ) * epsilon(1.0_RP) ) )
       ctl = min( ctl, hivi_gmax( c(n) ) / ( hivi_gmax( s(n) ) * epsilon(1.0_RP) ) )
    end do
    write(*,*) "output of the fluxes in kg/s"//trim(lbl)//": difference (eps) ", err, ", smallest control (eps) ", ctl, &
               ", tolerance ", TOL
    call AssertLessThan("output of the fluxes in kg/s"//trim(lbl), TOL, err)
    call AssertGreaterThan("output of the fluxes in kg/s"//trim(lbl)//": control with the other map factor", &
                           100.0_RP * TOL, ctl)
    call AssertEqual("output of the fluxes in kg/s"//trim(lbl)//": the points outside the ranges unchanged", F, O2)
  end do

  call hivi_grid_apply_default( "output of the fluxes in kg/s restored" )

end subroutine check_flux_to_output

!> U1 (issue #4111): ATMOS_DYN_prep_pres_composition, the tendency X of rho*theta equivalent to the change of the
!> pressure by the tendencies of the tracers, against the equation of state p = P00 ( Rtot rhot / P00 )**( CPtot / CVtot )
!> in double precision. Columns from 1000 to 300 hPa (the log term is not small), the two tracers of the job given the
!> properties of the pairs of species (vapour, liquid), (vapour, ice), (liquid, ice) and (vapour, a tracer without
!> mass), and the cases: the tendencies of the tracers only (a phase change and its loss), the tendency of the density
!> only (DENS_tp), that of the nudging only (DENS_tqd), and all of them. The step of the tracers over dt gives
!> q1 = ( DENS q + RHOQ_t dt ) / ( DENS + ( DENS_tp + DENS_tqd ) dt ); the jump of the pressure at fixed rho*theta,
!> J = p(rhot, q1) - p(rhot, q), must be the change by X dt: r = max |p(rhot + X dt, q) - p(rhot, q1)| / max |J| is the
!> Taylor remainder, r <= C e with e the largest relative change of q and of the density. In double precision halving
!> dt halves r (2 +- 0.2). The tracer without mass gives X = 0 exactly, and X is zero outside the inner cells
subroutine check_pres_composition
  use scale_atmos_dyn_common, only: &
     ATMOS_DYN_prep_pres_composition
  use scale_const, only: &
     P00   => CONST_PRE00, &
     Rdry  => CONST_Rdry,  &
     CVdry => CONST_CVdry, &
     CPdry => CONST_CPdry, &
     Rvap  => CONST_Rvap,  &
     CVvap => CONST_CVvap, &
     CPvap => CONST_CPvap, &
     CL    => CONST_CL,    &
     CI    => CONST_CI
  use scale_prc, only: &
     PRC_LOCAL_COMM_WORLD, &
     PRC_myrank
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  integer,  parameter :: NPAIR = 4, NCASE = 4, NDT = 3
  real(DP), parameter :: C_TAYLOR = 4.0_DP ! the bound of r / e (measured up to 1.23)
  real(DP), parameter :: C_ROUND  = 1.0E2_DP ! the bound of the rounding of X in r / epsilon of RP (measured up to 1.41)
  real(DP), parameter :: C_CTRL   = 10.0_DP  ! the margin of r of X = 0 (r = 1) over the tolerance
  character(len=8), parameter :: PNAME(NPAIR) = [ 'QV,QC   ', 'QV,QI   ', 'QC,QI   ', 'QV,none ' ]
  character(len=8), parameter :: CNAME(NCASE) = [ 'RHOQ_t  ', 'DENS_tp ', 'DENS_tqd', 'all     ' ]
  ! the species: vapour, liquid, ice, without mass
  real(RP) :: sr(4), scv(4), scp(4), sm(4)
  integer  :: pair(2,NPAIR)
  real(RP), allocatable :: rhot0(:,:,:), dens0(:,:,:), q0(:,:,:,:), dtp(:,:,:), dtqd(:,:,:), rqt(:,:,:,:), x(:,:,:)
  real(RP), allocatable :: zero(:,:,:)
  real(RP) :: ar(QA), acv(QA), acp(QA), am(QA), qc(QA)
  real(DP) :: dt, frac, pres, temp, rt, cv, cp, q1(QA), d1, p0, p1, px, e, num, den, r(NDT), eps_rp, ratio, tol
  real(DP) :: buf(3), gbuf(3)
  integer  :: kk, ii, jj, n, ip, ic, idt, ierr, nout, nnz, nbad, gnbad

  if ( QA < 2 ) then
     if ( PRC_myrank == 0 ) write(*,*) "check_pres_composition: skipped (fewer than two tracers)"
     return
  end if
  sr  = [ real(Rvap,RP),  0.0_RP,      0.0_RP,      0.0_RP ]
  scv = [ real(CVvap,RP), real(CL,RP), real(CI,RP), 0.0_RP ]
  scp = [ real(CPvap,RP), real(CL,RP), real(CI,RP), 0.0_RP ]
  sm  = [ 1.0_RP,         1.0_RP,      1.0_RP,      0.0_RP ]
  pair = reshape( [ 1, 2, 1, 3, 2, 3, 1, 4 ], [ 2, NPAIR ] )
  eps_rp = real( epsilon(1.0_RP), DP )

  allocate( rhot0(KA,IA,JA), dens0(KA,IA,JA), q0(KA,IA,JA,QA), dtp(KA,IA,JA), dtqd(KA,IA,JA), rqt(KA,IA,JA,QA) )
  allocate( x(KA,IA,JA), zero(KA,IA,JA) )
  zero(:,:,:) = 0.0_RP

  do ip = 1, NPAIR
     ar(:) = 0.0_RP
     acv(:) = 0.0_RP
     acp(:) = 0.0_RP
     am(:) = 0.0_RP
     do n = 1, 2
        ar(n)  = sr (pair(n,ip))
        acv(n) = scv(pair(n,ip))
        acp(n) = scp(pair(n,ip))
        am(n)  = sm (pair(n,ip))
     end do
     ! the columns: p from 1000 hPa (KS) to 300 hPa (KE), T from 290 K to 230 K, varying a little in i and j
     q0(:,:,:,:) = 0.0_RP
     do jj = 1, JA
     do ii = 1, IA
     do kk = 1, KA
        frac = real( min( max( kk - KS, 0 ), KE - KS ), DP ) / real( max( KE - KS, 1 ), DP )
        frac = frac * ( 1.0_DP + 0.01_DP * sin( real( ii + 2 * jj, DP ) ) )
        pres = 1.0E5_DP * 0.3_DP**frac
        temp = 290.0_DP - 60.0_DP * frac
        q0(kk,ii,jj,1) = real( 0.012_DP * ( 1.0_DP - 0.9_DP * frac ), RP )
        q0(kk,ii,jj,2) = real( 1.0E-3_DP * ( 1.0_DP + frac ), RP )
        qc(:) = q0(kk,ii,jj,:)
        call u1_tot( qc, ar, acv, acp, am, rt, cv, cp )
        dens0(kk,ii,jj) = real( pres / ( rt * temp ), RP )
        rhot0(kk,ii,jj) = real( real( P00, DP ) / rt * ( pres / real( P00, DP ) )**( cv / cp ), RP )
     end do
     end do
     end do

     do ic = 1, NCASE
        do idt = 1, NDT
           ! dt = 2, 1 and 0.1 s: the changes of q up to about 2e-3 (of the density up to about 1e-2 relative)
           dt = merge( 2.0_DP, merge( 1.0_DP, 0.1_DP, idt == 2 ), idt == 1 )
           rqt(:,:,:,:) = 0.0_RP
           dtp(:,:,:) = 0.0_RP
           dtqd(:,:,:) = 0.0_RP
           do jj = 1, JA
           do ii = 1, IA
           do kk = 1, KA
              if ( ic == 1 .or. ic == 4 ) then
                 ! the first species to the second at 5e-4 /s of its mixing ratio times 1 +- 0.5, and a loss of the
                 ! second (it leaves the air only in the case 4)
                 rqt(kk,ii,jj,1) = - 5.0E-4_RP * ( 1.0_RP + 0.5_RP * sin( 0.7_RP * real(kk,RP) ) ) &
                                 * q0(kk,ii,jj,1) / 0.012_RP * dens0(kk,ii,jj)
                 rqt(kk,ii,jj,2) = - 0.8_RP * rqt(kk,ii,jj,1)
              end if
              if ( ic == 2 .or. ic == 4 ) &
                   dtp(kk,ii,jj) = - 3.0E-3_RP * dens0(kk,ii,jj) * ( 1.0_RP + 0.3_RP * cos( real(kk,RP) ) )
              if ( ic == 3 .or. ic == 4 ) &
                   dtqd(kk,ii,jj) = 2.0E-3_RP * dens0(kk,ii,jj) * ( 1.0_RP + 0.3_RP * sin( real(kk,RP) ) )
           end do
           end do
           end do
           call ATMOS_DYN_prep_pres_composition( x, rhot0, q0, dens0, dtp, dtqd, rqt, ar, acv, acp, am )
           !$acc wait
           ! max() may drop NaN: the non-finite values of X on the inner cells are counted and asserted apart
           nbad = count( .not. ieee_is_finite( x(KS:KE,IS:IE,JS:JE) ) )
           call MPI_Allreduce( nbad, gnbad, 1, MPI_INTEGER, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
           call AssertEqual( 'pres_composition '//trim(PNAME(ip))//' '//trim(CNAME(ic))//' X finite', 0, gnbad )
           num = 0.0_DP
           den = 0.0_DP
           e = 0.0_DP
           do jj = JS, JE
           do ii = IS, IE
           do kk = KS, KE
              d1 = real( dens0(kk,ii,jj), DP ) + ( real( dtp(kk,ii,jj), DP ) + real( dtqd(kk,ii,jj), DP ) ) * dt
              e = max( e, abs( d1 / real( dens0(kk,ii,jj), DP ) - 1.0_DP ) )
              do n = 1, QA
                 q1(n) = ( real( dens0(kk,ii,jj), DP ) * real( q0(kk,ii,jj,n), DP ) + real( rqt(kk,ii,jj,n), DP ) * dt ) / d1
                 e = max( e, abs( q1(n) - real( q0(kk,ii,jj,n), DP ) ) )
              end do
              qc(:) = q0(kk,ii,jj,:)
              p0 = u1_pres( real( rhot0(kk,ii,jj), DP ), qc )
              p1 = u1_pres_dp( real( rhot0(kk,ii,jj), DP ), q1 )
              px = u1_pres( real( rhot0(kk,ii,jj), DP ) + real( x(kk,ii,jj), DP ) * dt, qc )
              num = max( num, abs( px - p1 ) )
              den = max( den, abs( p1 - p0 ) )
           end do
           end do
           end do
           buf = [ num, den, e ]
           call MPI_Allreduce( buf, gbuf, 3, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )
           num = gbuf(1)
           den = gbuf(2)
           e = gbuf(3)
           r(idt) = num / den
           ! the tolerance: the Taylor remainder, and in single precision the rounding of X (relative to the change
           ! of the pressure; the bound tol <= 1 / C_CTRL below guarantees that X = 0, r = 1, fails)
           tol = C_TAYLOR * e
           if ( RP /= DP ) tol = max( tol, C_ROUND * eps_rp )
           if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,A,F4.1,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') &
                'check_pres_composition: ', trim(PNAME(ip)), ' ', trim(CNAME(ic)), ' dt = ', dt, &
                ': r = ', r(idt), ', e = ', e, ', r / e = ', r(idt) / e, ', r / eps = ', r(idt) / eps_rp, &
                ', tol = ', tol
           call AssertEqual( 'pres_composition '//trim(PNAME(ip))//' '//trim(CNAME(ic))//' r <= C e', .true., &
                r(idt) <= tol )
           ! r = 1 for X = 0 (the pressure is then p0, so num = den): this bound guarantees that X = 0 fails
           call AssertEqual( 'pres_composition '//trim(PNAME(ip))//' '//trim(CNAME(ic))//' tol <= 1 / C_CTRL', &
                .true., tol <= 1.0_DP / C_CTRL )
        end do
        if ( RP == DP ) then
           ratio = r(1) / r(2)
           if ( PRC_myrank == 0 ) write(*,'(1x,A,A,A,A,A,ES10.3)') 'check_pres_composition: ', trim(PNAME(ip)), ' ', &
                trim(CNAME(ic)), ': r(2 s) / r(1 s) = ', ratio
           call AssertEqual( 'pres_composition '//trim(PNAME(ip))//' '//trim(CNAME(ic))//' r(2 s) / r(1 s) is 2 +- 0.2', &
                .true., abs( ratio - 2.0_DP ) <= 0.2_DP )
        end if
     end do

     ! zero outside the inner cells
     nout = 0
     do jj = 1, JA
     do ii = 1, IA
     do kk = 1, KA
        if ( kk >= KS .and. kk <= KE .and. ii >= IS .and. ii <= IE .and. jj >= JS .and. jj <= JE ) cycle
        if ( x(kk,ii,jj) /= 0.0_RP ) nout = nout + 1
     end do
     end do
     end do
     call AssertEqual( 'pres_composition '//trim(PNAME(ip))//' zero outside the inner cells', 0, nout )
  end do

  ! the tracer without mass: X = 0 exactly, with the density tendency too (its own tendency only)
  ar(2) = 0.0_RP
  acv(2) = 0.0_RP
  acp(2) = 0.0_RP
  am(2) = 0.0_RP
  ar(1) = real(Rvap,RP)
  acv(1) = real(CVvap,RP)
  acp(1) = real(CPvap,RP)
  am(1) = 1.0_RP
  rqt(:,:,:,:) = 0.0_RP
  rqt(:,:,:,2) = 1.0E3_RP
  call ATMOS_DYN_prep_pres_composition( x, rhot0, q0, dens0, zero, zero, rqt, ar, acv, acp, am )
  !$acc wait
  nnz = count( x(:,:,:) /= 0.0_RP )
  call AssertEqual( 'pres_composition the tracer without mass gives zero', 0, nnz )

  deallocate( rhot0, dens0, q0, dtp, dtqd, rqt, x, zero )

contains

  !> the totals Rtot, CVtot and CPtot of the tracers q (double precision)
  subroutine u1_tot( q, ar, acv, acp, am, rt, cv, cp )
    real(RP), intent(in)  :: q(QA), ar(QA), acv(QA), acp(QA), am(QA)
    real(DP), intent(out) :: rt, cv, cp
    integer :: m
    rt = real( Rdry, DP )
    cv = real( CVdry, DP )
    cp = real( CPdry, DP )
    do m = 1, QA
       rt = rt + real( q(m), DP ) * ( real( ar (m), DP ) - real( Rdry,  DP ) * real( am(m), DP ) )
       cv = cv + real( q(m), DP ) * ( real( acv(m), DP ) - real( CVdry, DP ) * real( am(m), DP ) )
       cp = cp + real( q(m), DP ) * ( real( acp(m), DP ) - real( CPdry, DP ) * real( am(m), DP ) )
    end do
  end subroutine u1_tot

  !> the pressure of the equation of state (double precision) with the tracers q of the working precision
  real(DP) function u1_pres( rhot, q )
    real(DP), intent(in) :: rhot
    real(RP), intent(in) :: q(QA)
    real(DP) :: qd(QA)
    qd(:) = real( q(:), DP )
    u1_pres = u1_pres_dp( rhot, qd )
  end function u1_pres

  !> the pressure of the equation of state (double precision)
  real(DP) function u1_pres_dp( rhot, q )
    real(DP), intent(in) :: rhot, q(QA)
    real(DP) :: rt, cv, cp
    integer :: m
    rt = real( Rdry, DP )
    cv = real( CVdry, DP )
    cp = real( CPdry, DP )
    do m = 1, QA
       rt = rt + q(m) * ( real( ar (m), DP ) - real( Rdry,  DP ) * real( am(m), DP ) )
       cv = cv + q(m) * ( real( acv(m), DP ) - real( CVdry, DP ) * real( am(m), DP ) )
       cp = cp + q(m) * ( real( acp(m), DP ) - real( CPdry, DP ) * real( am(m), DP ) )
    end do
    u1_pres_dp = real( P00, DP ) * ( rt * rhot / real( P00, DP ) )**( cp / cv )
  end function u1_pres_dp

end subroutine check_pres_composition


!> The time level of the vertically implicit terms of FVM-HEVI, IMPLICIT_SCHEME = CENTERED (issue #4088; double
!> precision, periodic in x and y, KMAX >= 10; the namelist PARAM_ATMOS_DYN_TSTEP_FVM_HEVI by dyn_setup, hevi_scheme): the
!> amplification of a vertical acoustic mode against the linear analysis (check_hevi_stiff), the lateral pressure
!> gradient of the implicit level (check_hevi_pressure) and the temporal order (check_hevi_order), each with the
!> control BACKWARD, and the growth with flow (check_hevi_growth); the defaults of the namelist (CENTERED with
!> IMPLICIT_OFFCENTER = 0.1, issue #4111) also by check_hevi_stiff
subroutine test_hevi_implicit
  use scale_prc_cartesC, only: &
     PRC_PERIODIC_X, PRC_PERIODIC_Y
  ! omega dt of the stiff-mode checks
  integer,  parameter :: NW = 4
  real(RP), parameter :: WDT(NW) = (/ 0.5_RP, 2.0_RP, 10.0_RP, 100.0_RP /)
  integer :: n

  if ( RP /= DP .or. .not. ( PRC_PERIODIC_X .and. PRC_PERIODIC_Y ) .or. KMAX < 10 ) return

  write(*,*) "Test HEVI implicit time level (CENTERED)"

  do n = 1, NW
     ! the defaults by the integrator: 1/3 (RK4), 1/4 (RK3, RK3WS2002)
     call check_hevi_stiff( "RK4",       "CENTERED", -1.0_RP, 0.0_RP, WDT(n) )
     call check_hevi_stiff( "RK3",       "CENTERED", -1.0_RP, 0.0_RP, WDT(n) )
     call check_hevi_stiff( "RK3WS2002", "CENTERED", -1.0_RP, 0.0_RP, WDT(n) )
     ! given IMPLICIT_STAGE_WEIGHT and IMPLICIT_OFFCENTER
     call check_hevi_stiff( "RK4",       "CENTERED", 0.25_RP, 0.1_RP, WDT(n) )
     call check_hevi_stiff( "RK3",       "CENTERED", 0.3_RP,  0.05_RP, WDT(n) )
     ! no item in the namelist: the defaults CENTERED, the theta of the integrator and IMPLICIT_OFFCENTER = 0.1
     call check_hevi_stiff( "RK4",       "CENTERED", -1.0_RP, 0.1_RP, WDT(n), nml_default=.true. )
     call check_hevi_stiff( "RK3",       "CENTERED", -1.0_RP, 0.1_RP, WDT(n), nml_default=.true. )
     call check_hevi_stiff( "RK3WS2002", "CENTERED", -1.0_RP, 0.1_RP, WDT(n), nml_default=.true. )
     ! the control: BACKWARD (its own amplification)
     call check_hevi_stiff( "RK4",       "BACKWARD", -1.0_RP, 0.0_RP, WDT(n) )
     call check_hevi_stiff( "RK3WS2002", "BACKWARD", -1.0_RP, 0.0_RP, WDT(n) )
  end do

  call check_hevi_pressure( "RK4", -1.0_RP, 0.05_RP )
  call check_hevi_pressure( "RK3", -1.0_RP, 0.0_RP )

  call check_hevi_order( "RK4" )
  call check_hevi_order( "RK3" )
  call check_hevi_order( "RK3WS2002" )
  ! with the Rayleigh damping of W (issue #4112)
  call check_hevi_order( "RK4", tau_s=TAU_SPONGE )
  call check_hevi_order( "RK3", tau_s=TAU_SPONGE )
  call check_hevi_order( "RK3WS2002", tau_s=TAU_SPONGE )

  call check_hevi_growth( "RK4", 1.5_RP )
  call check_hevi_growth( "RK3WS2002", 1.0_RP )

  ! back to FVM-HEVE (the dynamics as set up in test_atmos_dyn_run)
  hevi_scheme = ''
  hevi_theta = -1.0_RP
  hevi_beta = 0.0_RP
  call hivi_dyn_setup( DYN_Tinteg_Short_TYPE, DYN_TYPE )
  call hivi_grid_apply_default( "HEVI implicit restored" )

end subroutine test_hevi_implicit

!> The growth with flow of FVM-HEVI (issue #4088): a stratified state (N = NBV, hivi_wave_base) with the uniform flow
!> U0 in x, theta' of the wavelengths of 2 to 5 cells in x times the first vertical mode, short steps of dt with the
!> integrator ttype up to T2 (no damping: no numerical diffusion, no divergence damping). The energy of W (the sum of
!> W**2) is averaged over the samples every DTSAMP in [DTSAMP, T1] (E1) and in [T2 - T1, T2] (E2); the amplitude
!> ratio sqrt( E2 / E1 ): CENTERED (the default theta) at most RMAX; the control BACKWARD (the unstable modes of the
!> first-order time level with flow) at least RMIN_CONTROL. Measured (dx = dz = 500 m, U0 = 100 m/s): RK4 with
!> dt = 1.5 s 1.01 and 8.1, RK3WS2002 with dt = 1 s 0.97 and 7.3
subroutine check_hevi_growth( ttype, dt )
  use scale_const, only: &
     PI => CONST_PI
  character(len=*), intent(in) :: ttype
  real(RP),         intent(in) :: dt

  real(RP), parameter :: NBV = 0.02_RP, U0 = 100.0_RP, AMP = 1.E-2_RP
  real(RP), parameter :: T1 = 240.0_RP, T2 = 900.0_RP, DTSAMP = 10.0_RP
  real(RP), parameter :: RMAX = 1.1_RP, RMIN_CONTROL = 3.0_RP

  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA), RT2P(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), DDIV(KA,IA,JA), num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: pott0(KA), c2(KA)
  real(RP) :: h, th, xg, t, e, e1, e2, ratio(2)
  integer  :: k, i, j, m, n, step, nstep, nsamp, n1, n2
  character(len=64) :: label

  h = FZ(KE) - FZ(KS-1)
  nstep = nint( T2 / dt )
  nsamp = nint( DTSAMP / dt )

  call hivi_wave_base( NBV, pott0, REF_dens_l, REF_rhot_l, RT2P, c2 )
  DPRES0(:,:,:) = 0.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP

  do m = 1, 2
     ! 1: CENTERED, 2: BACKWARD (the control)
     hevi_scheme = merge( "CENTERED", "BACKWARD", m == 1 )
     hevi_theta = -1.0_RP
     hevi_beta = 0.0_RP
     label = "HEVI growth "//trim(ttype)//" "//trim(hevi_scheme)
     write(*,*) "Test ", trim(label)
     call hivi_dyn_setup( ttype, "FVM-HEVI" )
     call hivi_grid_apply_default( label )

     do j = 1, JA
     do i = 1, IA
     do k = 1, KA
        xg = real(hivi_igw(i),RP) - 0.5_RP
        th = 0.0_RP
        do n = 2, 5
           th = th + AMP * cos( 2.0_RP * PI * xg / real(n,RP) + real(n,RP) )
        end do
        th = th * sin( PI * ( CZ(k) - FZ(KS-1) ) / h )
        if ( k < KS .or. k > KE ) th = 0.0_RP
        DENS_e(k,i,j) = REF_rhot_l(k,i,j) / ( pott0(k) + th )
        RHOT_e(k,i,j) = REF_rhot_l(k,i,j)
     end do
     end do
     end do
     do j = 1, JA
     do i = 1, IA-1
     do k = 1, KA
        MOMX_e(k,i,j) = U0 * 0.5_RP * ( DENS_e(k,i,j) + DENS_e(k,i+1,j) )
     end do
     end do
     end do
     MOMX_e(:,IA,:) = U0 * DENS_e(:,IA,:)
     MOMY_e(:,:,:) = 0.0_RP
     MOMZ_e(:,:,:) = 0.0_RP
     PROG_e(:,:,:,:) = 0.0_RP
     mflx_e(:,:,:,:) = 0.0_RP
     call COMM_vars8( MOMX_e, 3 )
     call COMM_wait ( MOMX_e, 3 )

     e1 = 0.0_RP
     e2 = 0.0_RP
     n1 = 0
     n2 = 0
     do step = 1, nstep
        call hivi_tinteg_call( label, &
             DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
             mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
             ZERO, ZERO, ZERO, ZERO, ZERO,                      & ! (in)
             DPRES0, RT2P, CORIOLIS,                            & ! (in)
             num_diff, wdamp_coef, 0.0_RP, DDIV,                & ! (in)
             .false., .false.,                                  & ! (in)
             flag_fct_along_stream,                             & ! (in)
             CDZ, FDZ, FDX, FDY,                                & ! (in)
             RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
             PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
             REF_dens_l, REF_rhot_l,                            & ! (in)
             .false., .false., .false., .false., .false.,       & ! (in)
             dt, .false.                                        ) ! (in)
        call COMM_vars8( DENS_e, 1 )
        call COMM_vars8( MOMZ_e, 2 )
        call COMM_vars8( MOMX_e, 3 )
        call COMM_vars8( MOMY_e, 4 )
        call COMM_vars8( RHOT_e, 5 )
        call COMM_wait ( DENS_e, 1 )
        call COMM_wait ( MOMZ_e, 2 )
        call COMM_wait ( MOMX_e, 3 )
        call COMM_wait ( MOMY_e, 4 )
        call COMM_wait ( RHOT_e, 5 )
        if ( mod( step, nsamp ) == 0 ) then
           t = real(step,RP) * dt
           e = real( hivi_gsum( real( sum( ( MOMZ_e(KS:KE-1,IS:IE,JS:JE) / DENS_e(KS:KE-1,IS:IE,JS:JE) )**2 ), &
                                      DP ) ), RP )
           if ( t <= T1 + 0.5_RP * dt ) then
              e1 = e1 + e
              n1 = n1 + 1
           end if
           if ( t >= T2 - T1 - 0.5_RP * dt ) then
              e2 = e2 + e
              n2 = n2 + 1
           end if
        end if
     end do
     ratio(m) = sqrt( ( e2 / real(n2,RP) ) / ( e1 / real(n1,RP) ) )
     write(*,*) trim(label), " mean energy of W in the first and the last ", T1, " s: ", e1 / real(n1,RP), &
          e2 / real(n2,RP), ", amplitude ratio ", ratio(m)
  end do

  label = "HEVI growth "//trim(ttype)
  call AssertLessThan(trim(label)//" CENTERED: amplitude ratio", RMAX, ratio(1))
  call AssertGreaterThan(trim(label)//" control BACKWARD: amplitude ratio", RMIN_CONTROL, ratio(2))

end subroutine check_hevi_growth

!> The amplification factor per step of the linear analysis of issue #4088 for dy/dt = i omega y with the vertically
!> implicit term at the time level of the scheme, z = i omega dt: the stages of the short time integrator ttype (RK4,
!> RK3: Heun's third order, RK3WS2002) replayed with stage s of step c_s dt, k_s = q ( y0 + theta ( Y_s - y0 ) ),
!> q = z / ( 1 - ( 1 - theta ) gamma z ) for CENTERED; k_s = z Y_s / ( 1 - c_s z ) for BACKWARD (the implicit level
!> Y_s + c_s dt k_s)
complex(DP) function hevi_amp( ttype, scheme, z, theta, gamma )
  character(len=*), intent(in) :: ttype, scheme
  complex(DP),      intent(in) :: z
  real(DP),         intent(in) :: theta, gamma
  real(DP)    :: c(4)
  complex(DP) :: r(4), y, kk, q
  integer     :: s, ns

  select case ( ttype )
  case ( "RK4" )
     ns = 4
     c(1:4) = (/ 0.5_DP, 0.5_DP, 1.0_DP, 1.0_DP /)
  case ( "RK3" )
     ns = 3
     c(1:3) = (/ 1.0_DP / 3.0_DP, 2.0_DP / 3.0_DP, 1.0_DP /)
  case default ! RK3WS2002
     ns = 3
     c(1:3) = (/ 1.0_DP / 3.0_DP, 0.5_DP, 1.0_DP /)
  end select
  q = z / ( 1.0_DP - ( 1.0_DP - theta ) * gamma * z )
  y = (1.0_DP, 0.0_DP)
  do s = 1, ns
     if ( scheme == "CENTERED" ) then
        kk = q * ( 1.0_DP + theta * ( y - 1.0_DP ) )
     else
        kk = z * y / ( 1.0_DP - c(s) * z )
     end if
     r(s) = 1.0_DP + c(s) * kk
     y = r(s)
  end do
  select case ( ttype )
  case ( "RK4" )
     hevi_amp = 1.0_DP + ( 2.0_DP * ( r(1) - 1.0_DP ) + 4.0_DP * ( r(2) - 1.0_DP ) + 2.0_DP * ( r(3) - 1.0_DP ) &
                         + ( r(4) - 1.0_DP ) ) / 6.0_DP
  case ( "RK3" )
     hevi_amp = ( 3.0_DP * r(1) + 3.0_DP * r(3) - 2.0_DP ) / 4.0_DP
  case default
     hevi_amp = r(3)
  end select

end function hevi_amp

!> The default IMPLICIT_STAGE_WEIGHT of CENTERED with the short time integrator ttype (issue #4088), or theta if given
!> (>= 0)
real(DP) function hevi_theta_of( ttype, theta )
  character(len=*), intent(in) :: ttype
  real(RP),         intent(in) :: theta
  if ( theta >= 0.0_RP ) then
     hevi_theta_of = real( theta, DP )
  else if ( ttype == "RK4" ) then
     hevi_theta_of = 1.0_DP / 3.0_DP
  else
     hevi_theta_of = 0.25_DP
  end if
end function hevi_theta_of

!> A vertical acoustic mode of FVM-HEVI (issue #4088): a column at rest, horizontally uniform (no lateral term), with
!> the gravity switched off (CONST_GRAV = 0, PHI = 0) and a uniform base state (rho0, theta0, RT2P), so that the
!> highest vertical mode of the staggered grid, p' = A cos( m PI ( k - KS + 1/2 ) / KMAX ) with m = KMAX - 1 and
!> W = 0 (a standing wave), is an eigenmode of the scheme with the frequency omega = 2 c / dz sin( m PI / ( 2 KMAX ) ),
!> c**2 = RT2P theta0. The short step is dt = wdt / omega; after N calls of the integrator the energy
!> E = sum MOMZ**2 / rho0 + sum p'**2 / ( rho0 c**2 ) of the column decays by |R|**(2 N), R = hevi_amp from the
!> literal theta, gamma = ( 1 + IMPLICIT_OFFCENTER ) / 2 and the stages of the integrator (N = NSTEPMAX, or fewer for
!> a strongly damped mode). Pass: | ln( E_N / E_0 ) / ( 2 N ) - ln|R| | <= TOL. The control, BACKWARD (|R| = 0.85, 0.37, 0.31, 0.33 with RK4 at
!> omega dt = 0.5, 2, 10, 100) is checked against its own amplification; CENTERED with theta = 0 would give |R| = 1
!> at large omega dt, theta of the stage at the base (dti from dtrk) other values (doc/run-dyn-hevi-massflux.md)
!> nml_default: the group of the namelist is given without items, the arguments being the expected defaults
subroutine check_hevi_stiff( ttype, scheme, theta, beta, wdt, nml_default )
  use scale_const, only: &
     PI    => CONST_PI, &
     CONST_GRAV
  character(len=*), intent(in) :: ttype, scheme
  real(RP),         intent(in) :: theta, beta, wdt
  logical,          intent(in), optional :: nml_default

  integer,  parameter :: NSTEPMAX = 10
  ! measured: 1E-11 (CENTERED), 4E-8 (BACKWARD, whose mode decays to 1E-4 of the amplitude)
  real(RP), parameter :: TOL = 1.0E-6_RP
  real(RP), parameter :: RHO0 = 1.0_RP, POTT0 = 300.0_RP, CS = 350.0_RP, AMP = 10.0_RP

  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: grav_save, omega, dt, e0, e1, rate, pp
  real(DP) :: th, ga, amp_r
  integer  :: k, m, step, nstep
  character(len=96) :: label

  write(label,'(A,A,A,A,A,F4.2,A,F4.2,A,F6.1)') "HEVI stiff ", trim(ttype), " ", trim(scheme), &
       " theta=", real( hevi_theta_of( ttype, theta ), RP ), " beta=", beta, " omega dt=", wdt
  if ( present(nml_default) ) then
     if ( nml_default ) label = trim(label)//" (default)"
  end if
  write(*,*) "Test ", trim(label)

  grav_save = CONST_GRAV
  CONST_GRAV = 0.0_RP
  !$acc update device(CONST_GRAV)

  hevi_scheme = scheme
  hevi_theta = theta
  hevi_beta = beta
  if ( present(nml_default) ) hevi_nml_default = nml_default
  call hivi_dyn_setup( ttype, "FVM-HEVI" )
  hevi_nml_default = .false.
  call hivi_grid_apply_default( label )

  m = KMAX - 1
  omega = 2.0_RP * CS / CDZ(KS) * sin( PI * real(m,RP) / real(2*KMAX,RP) )
  dt = wdt / omega

  REF_dens_l(:,:,:) = RHO0
  REF_rhot_l(:,:,:) = RHO0 * POTT0
  RT2P(:,:,:) = CS**2 / POTT0
  DPRES0(:,:,:) = 0.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  RHOT_e(:,:,:) = RHO0 * POTT0
  do k = KS, KE
     RHOT_e(k,:,:) = RHO0 * POTT0 + AMP * cos( PI * real(m,RP) * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP) ) &
                   / RT2P(k,:,:)
  end do
  DENS_e(:,:,:) = RHOT_e(:,:,:) / POTT0
  MOMZ_e(:,:,:) = 0.0_RP
  MOMX_e(:,:,:) = 0.0_RP
  MOMY_e(:,:,:) = 0.0_RP
  PROG_e(:,:,:,:) = 0.0_RP
  mflx_e(:,:,:,:) = 0.0_RP

  ! the steps: NSTEPMAX, or fewer so that the amplitude stays above 1E-4 of the initial one (the rounding of the
  ! state is 1E-16 of the base state, 1E-12 of the amplitude)
  th = hevi_theta_of( ttype, theta )
  ga = 0.5_DP * ( 1.0_DP + real( beta, DP ) )
  amp_r = abs( hevi_amp( ttype, scheme, cmplx( 0.0_DP, real( wdt, DP ), kind=DP ), th, ga ) )
  nstep = NSTEPMAX
  if ( amp_r**NSTEPMAX < 1.0E-4_DP ) nstep = max( 1, int( log( 1.0E-4_DP ) / log( amp_r ) ) )

  e0 = hevi_energy()
  do step = 1, nstep
     call hivi_tinteg_call( label, &
          DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
          mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
          ZERO, ZERO, ZERO, ZERO, ZERO,                      & ! (in)
          DPRES0, RT2P, CORIOLIS,                            & ! (in)
          num_diff, wdamp_coef, 0.0_RP, DDIV,                & ! (in)
          .false., .false.,                                  & ! (in)
          flag_fct_along_stream,                             & ! (in)
          CDZ, FDZ, FDX, FDY,                                & ! (in)
          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
          ZERO, GSQRT, J13G, J23G, J33G, MAPF,               & ! (in)
          REF_dens_l, REF_rhot_l,                            & ! (in)
          .false., .false., .false., .false., .false.,       & ! (in)
          dt, .false.                                        ) ! (in)
     call COMM_vars8( DENS_e, 1 )
     call COMM_vars8( MOMZ_e, 2 )
     call COMM_vars8( MOMX_e, 3 )
     call COMM_vars8( MOMY_e, 4 )
     call COMM_vars8( RHOT_e, 5 )
     call COMM_wait ( DENS_e, 1 )
     call COMM_wait ( MOMZ_e, 2 )
     call COMM_wait ( MOMX_e, 3 )
     call COMM_wait ( MOMY_e, 4 )
     call COMM_wait ( RHOT_e, 5 )
  end do
  e1 = hevi_energy()

  CONST_GRAV = grav_save
  !$acc update device(CONST_GRAV)

  rate = log( e1 / e0 ) / real( 2 * nstep, RP )
  write(*,*) trim(label), ": |R| of the scheme ", exp( rate ), ", of the analysis ", amp_r, &
       ", ln difference ", rate - real( log( amp_r ), RP )
  call AssertLessThan( trim(label)//" amplification of the mode", TOL, abs( rate - real( log( amp_r ), RP ) ) )

contains

  !> the energy of the column (IS, JS), the same in every column
  real(RP) function hevi_energy()
    real(RP) :: e
    e = 0.0_RP
    do k = KS, KE-1
       e = e + MOMZ_e(k,IS,JS)**2 / RHO0
    end do
    do k = KS, KE
       pp = RT2P(k,IS,JS) * ( RHOT_e(k,IS,JS) - REF_rhot_l(k,IS,JS) )
       e = e + pp**2 / ( RHO0 * CS**2 )
    end do
    hevi_energy = e
  end function hevi_energy

end subroutine check_hevi_stiff

!> The lateral pressure gradient of FVM-HEVI with CENTERED (issue #4088): one direct short step (hivi_call) of the
!> stage of step dtrk = DT / 2 of the short time step DT (as the first stage of RK4), with the metric (hivi_metric_set),
!> the stage different from the time n (RHOT, DENS, MOMZ; MOMX = MOMY = 0 at the stage, so that the momenta are not
!> advected), the tendencies of DENS and RHOT. MOMX and MOMY are the time n plus dtrk times the pressure gradient force
!> (hivi_pgfx, hivi_pgfy) of the pressure of the implicit level rebuilt from the outputs with the literal theta and
!> dti = ( 1 - theta ) gamma DT: RHOT_Z = RHOT0 + theta ( RHOT_s - RHOT0 ) + dti / dtrk ( RHOT_r - RHOT0 ),
!> P = DPRES0 + RT2P ( RHOT_Z - REF_rhot ); below and above the domain DPRES0 + RT2P(KS+1) ( RHOT_Z(KS+1) - REF_rhot )
!> - DENS_Z(KS) ( PHI(KS-1) - PHI(KS+1) ) (and KE), as the stage pressure. Pass: within TOL of the change; controls:
!> the pressure of the stage, and dti from dtrk, differ by more than 1E3 times the tolerance
subroutine check_hevi_pressure( ttype, theta, beta )
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  character(len=*), intent(in) :: ttype
  real(RP),         intent(in) :: theta, beta

  real(RP), parameter :: DT = 2.0_RP, TOL = 1.0E-10_RP
  real(RP) :: DENS_0(KA,IA,JA), MOMZ_0(KA,IA,JA), MOMX_0(KA,IA,JA), MOMY_0(KA,IA,JA), RHOT_0(KA,IA,JA)
  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: DENS_t(KA,IA,JA), RHOT_t(KA,IA,JA)
  real(RP) :: DENS_r(KA,IA,JA), MOMZ_r(KA,IA,JA), MOMX_r(KA,IA,JA), MOMY_r(KA,IA,JA), RHOT_r(KA,IA,JA)
  real(RP) :: PROG_i(KA,IA,JA,VA), PROG_r(KA,IA,JA,VA)
  real(RP) :: mflx_r(KA,IA,JA,3), tflx_r(KA,IA,JA,3), momflx_r(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: J13G_l(KA,IA,JA,7), J23G_l(KA,IA,JA,7)
  real(RP) :: P(KA,IA,JA,3), RZ(KA,IA,JA), DZ_(KA,IA,JA)
  real(RP) :: dtrk, dti, ths, rr(3), err(2,3), scl(2), expect, fx, fy, fz
  integer  :: k, i, j, c, d
  character(len=96) :: label

  ths = real( hevi_theta_of( ttype, theta ), RP )
  write(label,'(A,A,A,F4.2,A,F4.2)') "HEVI pressure of the implicit level ", trim(ttype), " theta=", ths, &
       " beta=", beta
  write(*,*) "Test ", trim(label)

  hevi_scheme = "CENTERED"
  hevi_theta = theta
  hevi_beta = beta
  call hivi_dyn_setup( ttype, "FVM-HEVI" )
  call hivi_metric_set( J13G_l, J23G_l, .false. )
  call hivi_grid_apply( label, GSQRT, MAPF, J13G_l, J23G_l, CDZ, CDX, CDY, FDZ, FDX, FDY, &
                        RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY )

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI_() * real(hivi_igw(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI_() * real(hivi_jgw(j),RP) / real(JMAXG,RP) )
     fz = sin( hivi_zphase(k) )
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * ( 300.0_RP + 3.0_RP * real(k,RP) )
     DENS_0(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 2.E-3_RP * fx * fz )
     RHOT_0(k,i,j) = REF_rhot_l(k,i,j) * ( 1.0_RP + 1.E-3_RP * fy * fz )
     DENS_i(k,i,j) = DENS_0(k,i,j) * ( 1.0_RP - 1.E-3_RP * fy )
     RHOT_i(k,i,j) = RHOT_0(k,i,j) * ( 1.0_RP + 2.E-3_RP * fx * fy )
     MOMZ_0(k,i,j) = 0.2_RP * fx
     MOMZ_i(k,i,j) = 0.5_RP * fx * fy
     MOMX_0(k,i,j) = 3.0_RP + fy
     MOMY_0(k,i,j) = -2.0_RP + fx
     DENS_t(k,i,j) = 1.E-4_RP * fy * fz
     RHOT_t(k,i,j) = 0.03_RP * fx * fz
     DPRES0(k,i,j) = 10.0_RP * fx * fy
     RT2P(k,i,j) = 400.0_RP + 10.0_RP * real(k,RP)
  end do
  end do
  end do
  MOMZ_0(1:KS-1,:,:) = 0.0_RP
  MOMZ_0(KE:KA ,:,:) = 0.0_RP
  MOMZ_i(1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE:KA ,:,:) = 0.0_RP
  MOMX_i(:,:,:) = 0.0_RP
  MOMY_i(:,:,:) = 0.0_RP
  PROG_i(:,:,:,:) = 0.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  mflx_r(:,:,:,:) = 0.0_RP

  dtrk = 0.5_RP * DT
  dti = ( 1.0_RP - ths ) * 0.5_RP * ( 1.0_RP + beta ) * DT

  call hivi_call( label, &
       DENS_r, MOMZ_r, MOMX_r, MOMY_r, RHOT_r,            & ! (out)
       PROG_r,                                            & ! (out)
       mflx_r, tflx_r, momflx_r,                          & ! (inout,out,out)
       DENS_0, MOMZ_0, MOMX_0, MOMY_0, RHOT_0,            & ! (in)
       DENS_i, MOMZ_i, MOMX_i, MOMY_i, RHOT_i,            & ! (in)
       DENS_t, ZERO, ZERO, ZERO, RHOT_t,                  & ! (in)
       PROG_i, PROG_i,                                    & ! (in)
       DPRES0, RT2P, CORIOLIS,                            & ! (in)
       num_diff, wdamp_coef, 0.0_RP, DDIV,                & ! (in)
       .false., .false.,                                  & ! (in)
       flag_fct_along_stream,                             & ! (in)
       CDZ, FDZ, FDX, FDY,                                & ! (in)
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
       PHI, GSQRT, J13G_l, J23G_l, J33G, MAPF,            & ! (in)
       REF_dens_l, REF_rhot_l,                            & ! (in)
       .false., .false., .false., .false., .false.,       & ! (in)
       dtrk, .true., .false., dt_=DT                      ) ! (in)
  ! a NaN would be lost in the maxima below (max and the MPI reduction)
  call AssertEqual(trim(label)//" finite DENS", .true., all(ieee_is_finite(DENS_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(label)//" finite RHOT", .true., all(ieee_is_finite(RHOT_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(label)//" finite MOMX", .true., all(ieee_is_finite(MOMX_r(KS:KE,IS:IE,JS:JE))))
  call AssertEqual(trim(label)//" finite MOMY", .true., all(ieee_is_finite(MOMY_r(KS:KE,IS:IE,JS:JE))))

  ! the pressure: 1, of the implicit level (the oracle); 2, of the stage (control); 3, of the implicit level with
  ! dti = ( 1 - theta ) gamma dtrk (control)
  rr(1) = dti / dtrk
  rr(2) = 0.0_RP
  rr(3) = ( 1.0_RP - ths ) * 0.5_RP * ( 1.0_RP + beta )
  do c = 1, 3
     RZ(:,:,:) = 0.0_RP
     DZ_(:,:,:) = 0.0_RP
     do j = JS, JE
     do i = IS, IE
     do k = KS, KE
        if ( c == 2 ) then
           RZ(k,i,j) = RHOT_i(k,i,j)
           DZ_(k,i,j) = DENS_i(k,i,j)
        else
           RZ(k,i,j) = RHOT_0(k,i,j) + ths * ( RHOT_i(k,i,j) - RHOT_0(k,i,j) ) + rr(c) * ( RHOT_r(k,i,j) - RHOT_0(k,i,j) )
           DZ_(k,i,j) = DENS_0(k,i,j) + ths * ( DENS_i(k,i,j) - DENS_0(k,i,j) ) + rr(c) * ( DENS_r(k,i,j) - DENS_0(k,i,j) )
        end if
     end do
     end do
     end do
     call COMM_vars8( RZ, 1 )
     call COMM_vars8( DZ_, 2 )
     call COMM_wait ( RZ, 1 )
     call COMM_wait ( DZ_, 2 )
     do j = 1, JA
     do i = 1, IA
        do k = KS, KE
           P(k,i,j,c) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RZ(k,i,j) - REF_rhot_l(k,i,j) )
        end do
        P(KS-1,i,j,c) = DPRES0(KS-1,i,j) + RT2P(KS+1,i,j) * ( RZ(KS+1,i,j) - REF_rhot_l(KS+1,i,j) ) &
                      - DZ_(KS,i,j) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
        P(KE+1,i,j,c) = DPRES0(KE+1,i,j) + RT2P(KE-1,i,j) * ( RZ(KE-1,i,j) - REF_rhot_l(KE-1,i,j) ) &
                      - DZ_(KE,i,j) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
     end do
     end do
  end do

  err(:,:) = 0.0_RP
  scl(:) = 0.0_RP
  do c = 1, 3
  do j = JS, JE
  do i = IS, IE
  do k = KS, KE
     expect = MOMX_0(k,i,j) + dtrk * hivi_pgfx( P(:,:,:,c), k, i, j, GSQRT, J13G_l, RFDX, RCDZ ) * MAPF(i,j,1,I_UY)
     err(1,c) = max( err(1,c), abs( MOMX_r(k,i,j) - expect ) )
     if ( c == 1 ) scl(1) = max( scl(1), abs( expect - MOMX_0(k,i,j) ) )
     expect = MOMY_0(k,i,j) + dtrk * hivi_pgfy( P(:,:,:,c), k, i, j, GSQRT, J23G_l, RFDY, RCDZ ) * MAPF(i,j,2,I_XV)
     err(2,c) = max( err(2,c), abs( MOMY_r(k,i,j) - expect ) )
     if ( c == 1 ) scl(2) = max( scl(2), abs( expect - MOMY_0(k,i,j) ) )
  end do
  end do
  end do
  end do
  do d = 1, 2
     scl(d) = hivi_gmax( scl(d) )
     do c = 1, 3
        err(d,c) = hivi_gmax( err(d,c) ) / scl(d)
     end do
     write(*,*) trim(label), " ", trim(merge("MOMX","MOMY",d==1)), " |error| / change: ", err(d,1), &
          ", controls (the pressure of the stage, dti from dtrk) ", err(d,2), err(d,3)
     call AssertLessThan( trim(label)//" "//trim(merge("MOMX","MOMY",d==1)), TOL, err(d,1) )
     call AssertGreaterThan( trim(label)//" "//trim(merge("MOMX","MOMY",d==1))//" control: stage pressure", &
          1.0E3_RP * TOL, err(d,2) )
     call AssertGreaterThan( trim(label)//" "//trim(merge("MOMX","MOMY",d==1))//" control: dti from dtrk", &
          1.0E3_RP * TOL, err(d,3) )
  end do

  call hivi_metric_restore
  call hivi_grid_apply_default( trim(label)//" restored" )

contains

  real(RP) function PI_()
    use scale_const, only: CONST_PI
    PI_ = CONST_PI
  end function PI_

end subroutine check_hevi_pressure

!> The temporal order of FVM-HEVI with CENTERED (issue #4088), as check_hivi_order: the state of check_hivi_order
!> integrated over TEND with the short time steps DTS; the ratio of the differences of successive halvings is 4 within
!> 0.4 (3.6 to 4.4) for every variable with CENTERED (the default theta of the integrator), and the largest ratio of
!> the control BACKWARD (first order in the vertically implicit terms) is below RMAX_CONTROL.
!> With tau_s (issue #4112; KMAX >= 10): the same with the Rayleigh damping of W, as check_hivi_order: CENTERED with
!> the damping, the ratio 3.6 to 4.4 for every variable; the control CENTERED with the damping of develop (- wdamp_coef
!> MOMZ of the step start, as the tendency MOMZ_t with wdamp_coef = 0), the ratio of MOMZ below RMAX_SPONGE_CONTROL.
subroutine check_hevi_order( ttype, tau_s )
  use scale_const, only: &
     PI => CONST_PI
  use, intrinsic :: ieee_arithmetic, only: &
     ieee_is_finite
  character(len=*), intent(in) :: ttype
  real(RP), intent(in), optional :: tau_s

  real(RP), parameter :: TEND = 2.0_RP
  integer,  parameter :: NDT  = 3
  real(RP), parameter :: DTS(NDT) = (/ 0.25_RP, 0.125_RP, 0.0625_RP /)
  real(RP), parameter :: RMIN = 3.6_RP, RMAX = 4.4_RP, RMAX_CONTROL = 2.5_RP
  ! the control of the Rayleigh damping (tau_s): the damping of develop (issue #4112)
  real(RP), parameter :: RMAX_SPONGE_CONTROL = 3.0_RP
  integer,  parameter :: NV = 5
  character(len=4), parameter :: VNAME(NV) = (/ "DENS", "MOMZ", "MOMX", "MOMY", "RHOT" /)

  real(RP) :: DENS_i(KA,IA,JA), MOMZ_i(KA,IA,JA), MOMX_i(KA,IA,JA), MOMY_i(KA,IA,JA), RHOT_i(KA,IA,JA)
  real(RP) :: DENS_e(KA,IA,JA), MOMZ_e(KA,IA,JA), MOMX_e(KA,IA,JA), MOMY_e(KA,IA,JA), RHOT_e(KA,IA,JA)
  real(RP) :: PROG_e(KA,IA,JA,VA)
  real(RP) :: mflx_e(KA,IA,JA,3), tflx_e(KA,IA,JA,3), momflx_e(KA,IA,JA,3,3)
  real(RP) :: REF_dens_l(KA,IA,JA), REF_rhot_l(KA,IA,JA)
  real(RP) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), DDIV(KA,IA,JA)
  real(RP) :: num_diff(KA,IA,JA,5,3), wdamp_coef(KA)
  real(RP) :: res(KA,IA,JA,NV,NDT)
  real(RP) :: coef_s(KA), MOMZ_t(KA,IA,JA)
  real(RP) :: fx, fy, fz, fw, pott, d1, d2, ratio(NV)
  integer  :: k, i, j, m, n, v, step, nstep
  logical  :: sponge, old_damp
  character(len=64) :: label

  do j = 1, JA
  do i = 1, IA
  do k = 1, KA
     fx = sin( 2.0_RP * PI * real(hivi_ig(i),RP) / real(IMAXG,RP) )
     fy = cos( 2.0_RP * PI * real(hivi_jg(j),RP) / real(JMAXG,RP) )
     fz = sin( PI * ( real(k-KS,RP) + 0.5_RP ) / real(KMAX,RP) )
     fw = sin( PI * real(k-KS+1,RP) / real(KMAX,RP) )
     pott = 300.0_RP + 3.0_RP * real(k-KS,RP)
     REF_dens_l(k,i,j) = 1.2_RP - 0.01_RP * real(k,RP)
     REF_rhot_l(k,i,j) = REF_dens_l(k,i,j) * pott
     DENS_i(k,i,j) = REF_dens_l(k,i,j) * ( 1.0_RP + 1.E-3_RP * fx * fz )
     RHOT_i(k,i,j) = DENS_i(k,i,j) * pott * ( 1.0_RP + 1.E-3_RP * fy * fz )
     MOMX_i(k,i,j) = DENS_i(k,i,j) * ( 5.0_RP + 2.0_RP * fy )
     MOMY_i(k,i,j) = DENS_i(k,i,j) * ( - 3.0_RP + 1.0_RP * fx )
     MOMZ_i(k,i,j) = DENS_i(k,i,j) * 0.05_RP * fx * fy * fw
  end do
  end do
  end do
  MOMZ_i(   1:KS-1,:,:) = 0.0_RP
  MOMZ_i(KE  :KA  ,:,:) = 0.0_RP
  DPRES0(:,:,:) = 0.0_RP
  RT2P(:,:,:) = 470.0_RP
  DDIV(:,:,:) = 0.0_RP
  num_diff(:,:,:,:,:) = 0.0_RP
  wdamp_coef(:) = 0.0_RP
  sponge = present(tau_s)
  if ( sponge ) call order_sponge_coef( tau_s, coef_s )
  MOMZ_t(:,:,:) = 0.0_RP

  do m = 1, 2
     ! 1: CENTERED, 2: BACKWARD (the control); with the damping (tau_s) both CENTERED, 2 with the damping of develop
     ! (the control)
     hevi_scheme = merge( "CENTERED", "BACKWARD", m == 1 .or. sponge )
     hevi_theta = -1.0_RP
     hevi_beta = 0.0_RP
     label = "HEVI order "//trim(ttype)//" "//trim(hevi_scheme)
     old_damp = sponge .and. m == 2
     if ( sponge ) then
        wdamp_coef(:) = merge( 0.0_RP * coef_s(:), coef_s(:), old_damp )
        label = trim(label)//merge(" sponge develop", " sponge        ", old_damp)
     end if
     write(*,*) "Test ", trim(label)
     call hivi_dyn_setup( ttype, "FVM-HEVI" )
     call hivi_grid_apply_default( label )
     do n = 1, NDT
        DENS_e(:,:,:) = DENS_i(:,:,:)
        MOMZ_e(:,:,:) = MOMZ_i(:,:,:)
        MOMX_e(:,:,:) = MOMX_i(:,:,:)
        MOMY_e(:,:,:) = MOMY_i(:,:,:)
        RHOT_e(:,:,:) = RHOT_i(:,:,:)
        PROG_e(:,:,:,:) = 0.0_RP
        mflx_e(:,:,:,:) = 0.0_RP
        nstep = nint( TEND / DTS(n) )
        do step = 1, nstep
           ! the control: the damping of develop, - wdamp_coef MOMZ of the step start in every stage
           if ( old_damp ) then
              do j = 1, JA
              do i = 1, IA
              do k = KS, KE-1
                 MOMZ_t(k,i,j) = - coef_s(k) * MOMZ_e(k,i,j)
              end do
              end do
              end do
           end if
           call hivi_tinteg_call( label, &
                DENS_e, MOMZ_e, MOMX_e, MOMY_e, RHOT_e, PROG_e,    & ! (inout)
                mflx_e, tflx_e, momflx_e,                          & ! (inout,out,out)
                ZERO, MOMZ_t, ZERO, ZERO, ZERO,                    & ! (in)
                DPRES0, RT2P, CORIOLIS,                            & ! (in)
                num_diff, wdamp_coef, divdmp_coef, DDIV,           & ! (in)
                .false., .false.,                                  & ! (in)
                flag_fct_along_stream,                             & ! (in)
                CDZ, FDZ, FDX, FDY,                                & ! (in)
                RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                & ! (in)
                PHI, GSQRT, J13G, J23G, J33G, MAPF,                & ! (in)
                REF_dens_l, REF_rhot_l,                            & ! (in)
                .false., .false., .false., .false., .false.,       & ! (in)
                DTS(n), .false.                                    ) ! (in)
           call COMM_vars8( DENS_e, 1 )
           call COMM_vars8( MOMZ_e, 2 )
           call COMM_vars8( MOMX_e, 3 )
           call COMM_vars8( MOMY_e, 4 )
           call COMM_vars8( RHOT_e, 5 )
           call COMM_wait ( DENS_e, 1 )
           call COMM_wait ( MOMZ_e, 2 )
           call COMM_wait ( MOMX_e, 3 )
           call COMM_wait ( MOMY_e, 4 )
           call COMM_wait ( RHOT_e, 5 )
        end do
        res(:,:,:,1,n) = DENS_e(:,:,:)
        res(:,:,:,2,n) = MOMZ_e(:,:,:)
        res(:,:,:,3,n) = MOMX_e(:,:,:)
        res(:,:,:,4,n) = MOMY_e(:,:,:)
        res(:,:,:,5,n) = RHOT_e(:,:,:)
     end do
     ! a NaN would be lost in maxval and the MPI reduction below
     call AssertEqual(trim(label)//" finite", .true., all(ieee_is_finite(res(KS:KE,IS:IE,JS:JE,:,:))))
     do v = 1, NV
        if ( v == 2 ) then
           d1 = hivi_gmax( maxval( abs( res(KS:KE-1,IS:IE,JS:JE,v,1) - res(KS:KE-1,IS:IE,JS:JE,v,2) ) ) )
           d2 = hivi_gmax( maxval( abs( res(KS:KE-1,IS:IE,JS:JE,v,2) - res(KS:KE-1,IS:IE,JS:JE,v,3) ) ) )
        else
           d1 = hivi_gmax( maxval( abs( res(KS:KE,IS:IE,JS:JE,v,1) - res(KS:KE,IS:IE,JS:JE,v,2) ) ) )
           d2 = hivi_gmax( maxval( abs( res(KS:KE,IS:IE,JS:JE,v,2) - res(KS:KE,IS:IE,JS:JE,v,3) ) ) )
        end if
        ratio(v) = d1 / d2
        write(*,*) trim(label), " ", VNAME(v), " differences of the time steps, ratio: ", d1, d2, ratio(v)
     end do
     if ( m == 1 ) then
        do v = 1, NV
           call AssertGreaterThan(trim(label)//" "//VNAME(v)//" order (ratio)", RMIN, ratio(v))
           call AssertLessThan(trim(label)//" "//VNAME(v)//" order (ratio)", RMAX, ratio(v))
        end do
     else if ( sponge ) then
        ! the control: the damping of develop (first order) fails the criterion in MOMZ
        call AssertLessThan(trim(label)//" control: order of MOMZ (ratio)", RMAX_SPONGE_CONTROL, ratio(2))
     else
        call AssertLessThan(trim(label)//" control: order (largest ratio)", RMAX_CONTROL, maxval( ratio(:) ))
     end if
  end do

end subroutine check_hevi_order

! private
subroutine copy
  DENS_o(:,:,:) = DENS(:,:,:)
  MOMZ_o(:,:,:) = MOMZ(:,:,:)
  MOMX_o(:,:,:) = MOMX(:,:,:)
  MOMY_o(:,:,:) = MOMY(:,:,:)
  RHOT_o(:,:,:) = RHOT(:,:,:)
  QTRC_o(:,:,:,:) = QTRC(:,:,:,:)
end subroutine copy


end module test_atmos_dyn
