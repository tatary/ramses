module rt_parameters
  use hydro_parameters
  use constants

#ifdef NGROUPS
  integer,parameter::nGroups=NGROUPS          ! # of photon groups (set in Makefile)
#else
  integer,parameter::nGroups=1
#endif
  integer,parameter::nRTvar=nGroups*(1+ndim) ! # of RT variables (photon density and flux)

  real(dp)::rt_c=0., rt_c2=0.                ! RT constants in user units (set in init_rt)
  real(dp)::rt_c_cgs=c_cgs                                 !   Reduced lightspeed [cm s-1]
  real(dp),parameter::one_over_c_cgs=3.335640484668562d-11 !         Save some computation
  real(dp),allocatable,dimension(:,:)::lambda1,lambda4                   ! HLL eigenvalues
#ifndef NPRE
  real(dp),parameter::smallNp=1d-30                 !               Minimum photon density
#else
#if NPRE==4
  real(dp),parameter::smallNp=1d-30                 !               Minimum photon density
#else
  real(dp),parameter::smallNp=1d-50                 !               Minimum photon density
#endif
#endif
  ! Ion species---------------------------------------------------------------------------
#ifdef NIONS
  integer,parameter::nIons=NIONS                    !   # of ion species (set in Makefile)
#else
  integer,parameter::nIons=3                        !   HII and optionally HI, HeII, HeIII
#endif
  integer::nIonsUsed=0                              ! # species used (as opposed to alloc)
  integer::iIons=6                                  !    Starting index of ion states in U
  ! Ionization energies
  real(dp),dimension(nIons)::ionEvs                 !                       Set in rt_init
  real(dp),parameter::ionEv_HI    = 11.20d0
  real(dp),parameter::ionEv_HII   = 13.60d0
  real(dp),parameter::ionEv_HeII  = 24.59d0
  real(dp),parameter::ionEv_HeIII = 54.42d0
  logical::isHe=.true.                              !     He ionization fractions tracked?
  logical::isH2=.false.                             !                          H2 tracked?
  integer::ixHI=0, ixHII=0, ixHeII=0, ixHeIII=0     !      Indexes of ionization fractions
  logical::is_SED_single_Z=.false.                  !                   Tracks if single Z
  !                 in SED interpolation

  ! RT_PARAMS namelist--------------------------------------------------------------------
  logical::rt_advect=.false.           ! Advection of photons?                           !
  logical::rt_smooth=.false.           ! Smooth the discrete RT update of op. splitting  !
  real(dp)::rt_Tconst=-1               ! If pos. use this value for all T-depend. rates  !
  logical::rt_isTconst=.false.         ! Const rates activated?                          !
  logical::rt_star=.false.             ! Activate radiation from star particles?         !
  logical::rt_AGN=.false.              ! Activate radiation from sink particles on central cloud !
  logical::rt_sink=.false.             ! Activate radiation from sinks
  real(dp)::rt_esc_frac=1d0            ! Escape fraction of light from stellar particles !
  logical::rt_is_init_xion=.false.     ! Initialize ionization from T profile?           !
  character(LEN=10)::rt_flux_scheme='glf'                                                !
  logical::rt_use_hll=.false.          ! Use hll flux (or the default glf)               !
  logical::rt_is_outflow_bound=.false. ! Make all boundaries=outflow for RT              !
  real(dp)::rt_courant_factor=0.8d0    ! Courant factor for RT timesteps                 !
  logical::rt_refine=.false.           ! Refine on RT-related conditions?                !
  real(dp)::rt_err_grad_n=-1.0         ! Photon number density gradient for refinement   !
  real(dp)::rt_floor_n=1d-10           ! Photon number density floor for refinement      !
  real(dp)::rt_err_grad_xHI=-1.0       ! Ionization state gradient for refinement        !
  real(dp)::rt_err_grad_xHII=-1.0      ! Ionization state gradient for refinement        !
  real(dp)::rt_refine_aexp=-1.0        ! Start a for RT gradient refinement              !
  real(dp)::rt_floor_xHI=1d-10         ! Ionization state floor for refinement           !
  real(dp)::rt_floor_xHII=1d-10        ! Ionization state floor for refinement           !
  real(dp)::rt_c_fraction=1d0          ! Actual lightspeed fraction for RT lightspeed    !
  integer::rt_nsubcycle=1              ! Maximum number of RT-steps during one hydro/    !
  ! gravity/etc timestep                            !
  logical::rt_otsa=.true.              ! Use on-the-spot approximation                   !
  logical::rt_isDiffuseUVsrc=.false.   ! UV emission from low-density cells              !
  real(dp)::rt_UVsrc_nHmax=-1d0        ! Density threshold for UV emission               !
  logical::upload_equilibrium_x=.false.! Enforce equilibrium xion when uploading         !
  integer::heat_unresolved_HII=0       ! Subgrid model heating unresolved HII regions    !
  integer::iHIIheat=6                  ! Var index for HII heating                       !
  logical::cosmic_rays=.false.         ! Include cosmic ray ionisation                   !

  character(LEN=128)::hll_evals_file=''! File HLL eigenvalues                            !
  character(LEN=128)::sed_dir=''       ! Dir containing stellar energy distributions     !
  character(LEN=128)::uv_file=''       ! File containing stellar energy distributions    !
  logical::cloudy_metal_cooling=.false.! Use cloudy metallicity cooling tables           !
  character(LEN=128)::cloudy_metal_file='' ! File containing cloudy metallicity cooling tables   !
  logical::attn_after_chem=.false.     ! calculate attenuation after chemistry           !
  logical::rt_skip_convergence=.false. ! skip convergence check for the photon density and fluxes !
  logical::attn_new_abund=.false.      ! with attn_after_chem: attenuate with the abundances after the chemistry update (as ks) instead of before !
  logical::relax_x_by_ne=.false.       ! relax the xHI/xHII/xHe subcycle tests using the electron budget (TO ADDED) !
  ! TO ADDED 2026-12-10: floor of the flux in the subcycle test of the photon flux (code=2), in units of c_red*Np of
  ! the group. The test compares the change of every flux component with |Fp|+Fp_MIN+rt_Fp_floor*c_red*Np; with 0
  ! (default, previous behaviour) a component that is negligible against c_red*Np (near-isotropic radiation) halves
  ! the step whenever it changes by half of itself (docs/rt_fp_floor.md).
  real(dp)::rt_Fp_floor=0d0
  ! TO ADDED 2026-12-16: floor of the photon density in the subcycle test of the photon density (code=1), in units of
  ! nH, for the EUV groups only (groupL0 >= 13.6 eV). The test compares the change with Np+Np_MIN+rt_Np_floor*nH; with
  ! 0 (default, previous behaviour) a cell with next to no ionizing photons halves the step whenever their density
  ! changes by 20%. Not applied to LW and below: weak LW matters for H2 in primordial gas (docs/rt_np_floor.md).
  real(dp)::rt_Np_floor=0d0
  ! LW self-shielding of the H2 photodissociation (ported from patch/ks 2026-11-12, docs/merge_ks.md 方針 3).
  ! Default: off (upstream Nickerson+2018 behaviour, bit-identical).
  logical::sec_ion=.false.             ! secondary ionisation and heating by photo-electrons (Ricotti+2002 fits, from patch/ks):
                                       ! applied to every group (the fits give no secondaries below 28 eV primary energy)
  logical::PEH_all_FUV=.false.         ! photoelectric heating from every group with 5.4 < group_egy <= 13.6 eV (FUV + LW,
                                       ! as ks and the Habing/Bakes & Tielens definition of G0) instead of iPEH_group alone
  logical::isH2Katz=.false.            ! ks (Katz+2017) H2 chemistry: H- channel formation with Glover+2010 rates, GA08 collisional
                                       ! dissociation with LTE blending, no H2 chemistry above T_H2chem_max, Baczynski+2015 H2
                                       ! photoionisation cross-sections and 15.2 eV threshold. Default: upstream (Nickerson+2018)
  integer::LWgroup=-1                  ! photon group of the Lyman-Werner band (<=0: no shielding)
  logical::p3_noFUV=.false.            ! FG (sf_fg) Pop III stars: no LW/FUV photons (group LWgroup)
  logical::p3_noEUV=.false.            ! FG (sf_fg) Pop III stars: no photons above the LW group (groups LWgroup+1:)
  ! FG sink BH radiation (sf_fg, BH_model 1/2; set_BH_SED in rt_spectra): power law alpha=-1.5, 11.2 eV - 10 keV
  real(dp),dimension(1:nGroups)::L_to_Ndot_BH=0d0        ! bolometric L [erg/s] -> photon emissivity per group [1/s]
  real(dp),dimension(1:nGroups)::egy_BH=0d0              ! mean photon energy per group [eV]
  real(dp),dimension(1:nGroups,1:nIons)::csn_BH=0d0      ! mean cross-section [cm^2]
  real(dp),dimension(1:nGroups,1:nIons)::cse_BH=0d0      ! energy-weighted cross-section [cm^2]
  character(LEN=8)::LW_ss_model='none' ! 'WGH19' Wolcott-Green & Haiman 2019 (ks default), 'DB96' Draine & Bertoldi 1996, 'G09' Gnedin+2009 form
  logical::LW_ss_dust=.true.           ! also multiply by the dust shielding exp(-sigma_d Z N_H) (Gnedin+2009)
  logical::LW_abs_thin=.true.          ! .true.: shielding only reduces the dissociation rate; .false.: also the LW photon absorption
  logical::LW_abs_atom=.false.         ! absorption of LW photons by atomic H (5.23e-25 cm2, Wolcott-Green & Haiman 2011)
  logical::LW_ss_from_incident_surface_yH2=.false. ! shielding from the unshielded equilibrium xH2 (ks production .true.)

  ! RT_GROUPS namelist--------------------------------------------------------------------
  integer::sedprops_update=-1                      ! Update sedprops from star populations
  ! negative: never update, 0:update on init, pos x: update every x coarse steps
  logical::SED_isEgy=.false. ! Integrate energy out of SEDs rather than photon count
  ! Grop props: avg and energy weigthed photoionization c-section (cm2), avg. energy (ev).
  ! Indexes nGroups, nIons stand for photon group vs species (e.g. 1=H, 2=He).
  integer,dimension(nGroups)::iGroups=1                          ! Start indices of groups
  real(dp),dimension(nGroups,nIons)::group_csn=0, group_cse=0    !    Cross sections (cm2)
  real(dp),dimension(nGroups)::group_egy=0                       !  Avg photon energy (ev)
  real(dp),dimension(nGroups)::group_egy_AGNfrac=0               !  Fraction of AGN energy
  real(dp),dimension(nGroups)::groupL0=13.60                     ! Wavelength lower limits
  real(dp),dimension(nGroups)::groupL1=0                         ! Wavelength upper limits
  integer,dimension(nGroups)::group_on=1                         ! Wavelength emitted by stars
  integer,dimension(nIons)::spec2group=0                 !Ion -> group # in recombinations

  ! Imposed boundary condition variables
  real(dp),dimension(1:MAXBOUND,1:nrtvar)::rt_boundary_var
  real(dp),dimension(1:MAXBOUND)::rt_n_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_u_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_v_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_w_bound=0.0d0

  ! Initial condition RT regions parameters----------------------------------------------
  integer                           ::rt_nregion=0
  character(LEN=10),dimension(1:MAXREGION)::rt_region_type='square'
  real(dp),dimension(1:MAXREGION)   ::rt_reg_x_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_y_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_z_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_x=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_y=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_z=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_exp_region=2.0
  integer,dimension(1:MAXREGION)    ::rt_reg_group=1
  real(dp),dimension(1:MAXREGION)   ::rt_n_region=0.                      ! Photon density
  real(dp),dimension(1:MAXREGION)   ::rt_u_region=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_v_region=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_w_region=0.                         ! Photon flux

  ! RT source regions parameters----------------------------------------------------------
  integer                           ::rt_nsource=0
  character(LEN=10),dimension(1:MAXREGION)::rt_source_type='square'
  real(dp),dimension(1:MAXREGION)   ::rt_src_x_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_y_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_z_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_x=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_y=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_z=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_exp_source=2.0
  integer, dimension(1:MAXREGION)   ::rt_src_group=1
  real(dp),dimension(1:MAXREGION)   ::rt_n_source=0.                      ! Photon density
  real(dp),dimension(1:MAXREGION)   ::rt_u_source=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_v_source=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_w_source=0.                         ! Photon flux

  ! Indexing in flux_module
  integer,parameter::ifrt1=0                                                           ! 0
  integer,parameter::jfrt1=1-ndim/2                                               ! 0 or 1
  integer,parameter::kfrt1=1-ndim/3                                               ! 0 or 1

  ! Cooling statistics: avg loop # per cell, maximum loop #, # of cooling calls-----------
  logical::rt_output_coolstats=.false.    ! Output cooling statistics                     !
  integer*8::tot_cool_loopcnt=0,max_cool_loopcnt=0,n_cool_cells=0
  ! timer_sf_wait: largest and summed number of iterations of the cooling loop (per vector of cells) since the last
  ! call of sf_wait_diag (update_time.f90); reset there
  integer*8::sfw_cool_loopmax=0,sfw_cool_loopsum=0
  ! timer_sf_wait (2026-12-27): which cells need many substeps in rt_solve_cooling, and which timestep test keeps their
  ! substep short (docs/cool_stiff_diag.md). Filled in rt_solve_cooling, one column per thread; written and reset once
  ! per coarse step by cool_diag_report (rt_cooling_module.f90) to cool_stiff_<job>.dat. Results are not changed.
  ! Categories of the timestep tests (cdg_ncat): 1..nGroups photon density of the group, nGroups+1..2 nGroups its flux,
  ! then T, xH2, xHI, xHII, He (any species), n_e.
  integer,parameter::cdg_ncat=2*nGroups+6
  integer,parameter::cdg_nbin=20                 ! bins of the substeps of one cell in one call: [2^(b-1), 2^b)
  integer,parameter::cdg_nstiff=64               ! a cell with at least this many substeps in one call is 'stiff'
  integer,parameter::cdg_nrec=18+2*nIons+4*nGroups+2*cdg_ncat   ! length of the record of one cell
  integer*8,dimension(:,:),allocatable::cdg_hist_n,cdg_hist_s   ! (bin,thread): cells, their substeps
  integer*8,dimension(:,:),allocatable::cdg_lim,cdg_rej         ! (category,thread), stiff cells: accepted substeps
                                                                ! held by the test / substeps rejected by it
  integer*8,dimension(:,:),allocatable::cdg_cnt                 ! (1:3,thread), stiff cells: cells, substeps, accepted
                                                                ! substeps after which the substep was doubled
  real(dp),dimension(:,:),allocatable::cdg_rec                  ! (1:cdg_nrec,thread): cell with the most substeps
  integer,dimension(:),allocatable::cdg_new                     ! (thread): its index in the vector if set by the last call
  integer*8,dimension(20)::loopCodes=0

  ! SED statistics: Radiation emitted, total, last coarse step [#photons/10^50]-----------
  logical::showSEDstats=.true.
  real(dp)::tot_nPhot, step_nPhot, step_nStar, step_mStar

  ! H2 parameters ------------------------------------------------------------------------
  ! Self-shielding factor, see Nickerson, Teyssier, & Rosdahl (2018)
  ! Array to track which groups are in the Lyman-Werner band, 11.2 eV to 13.6 eV
  real(dp),dimension(1:NGROUPS)::ssh2 = 1d0, isLW = 0d0
end module rt_parameters
