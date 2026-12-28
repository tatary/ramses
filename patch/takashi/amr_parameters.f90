module amr_parameters

  ! Define real types
  integer,parameter::sp=kind(1.0E0)
#ifndef NPRE
  integer,parameter::dp=kind(1.0E0) ! default
#else
#if NPRE==4
  integer,parameter::dp=kind(1.0E0) ! real*4
#else
  integer,parameter::dp=kind(1.0D0) ! real*8
#endif
#endif
#ifdef QUADHILBERT
  integer,parameter::qdp=kind(1.0_16) ! real*16
#else
  integer,parameter::qdp=kind(1.0_8) ! real*8
#endif
  integer,parameter::MAXOUT=1000
  integer,parameter::MAXLEVEL=100

  ! Define integer types (for particle IDs mostly)
  ! Warning: compiler needs to accept fortran standard 2003.
  ! Specific numbers for fortran kinds are, in principle, implementation
  ! dependent, so "i8b=8" with "integer(i8b)" is implementation-dependent.
  ! See portability note for non-gcc compilers: (boud 2016-11-29) -
  ! https://gcc.gnu.org/onlinedocs/gfortran/ISO_005fFORTRAN_005fENV.html
  ! The selected_int_kind approach below is more likely to be portable:
  integer,parameter::i4b=selected_int_kind(9) ! since log(2*10^9)/log(2)=30.9
#ifndef LONGINT
  !integer,parameter::i8b=4  ! default long int are 4-byte int
  integer,parameter::i8b=selected_int_kind(9) ! since log(2*10^9)/log(2)=30.9
#else
  integer, parameter :: i8b=selected_int_kind(18) ! since log(2*10^18)/log(2)=60.8
  !integer,parameter::i8b=8  ! long int are 8-byte int
#endif /* LONGINT */

  ! Number of dimensions
#ifndef NDIM
  integer,parameter::ndim=1
#else
  integer,parameter::ndim=NDIM
#endif
  integer,parameter::twotondim=2**ndim
  integer,parameter::threetondim=3**ndim
  integer,parameter::twondim=2*ndim

  ! Vectorization parameter
#ifndef NVECTOR
  integer,parameter::nvector=500  ! Size of vector sweeps
#else
  integer,parameter::nvector=NVECTOR
#endif

  integer, parameter :: nstride = 65536

  ! Run control
  logical::verbose =.false.   ! Write everything
  logical::hydro   =.false.   ! Hydro activated
  logical::pic     =.false.   ! Particle In Cell activated
  logical::poisson =.false.   ! Poisson solver activated
  logical::cosmo   =.false.   ! Cosmology activated
  logical::star    =.false.   ! Star formation activated
  logical::sink    =.false.   ! Sink particles activated
  logical::stellar = .false.  ! stellar particles for sink feedback
  logical::rt      =.false.   ! Radiative transfer activated
  logical::debug   =.false.   ! Debug mode activated
  logical::static  =.false.   ! Static mode activated
  logical::static_dm=.false.  ! Static mode for dm only activated
  logical::static_gas=.false. ! Static mode for gas only activated
  logical::static_stars=.false.! Static mode for stars only activated
  logical::tracer  =.false.   ! Tracer particles activated
  logical::MC_tracer = .false.! Use Monte Carlo tracer particle (https://arxiv.org/abs/1810.11401)
  logical::lightcone=.false.  ! Enable lightcone generation
  logical::clumpfind=.false.  ! Enable clump finder
  logical::unbind=.false.     ! Enable particle unbinding for the clump finder
  logical::make_mergertree=.false. ! Make on the fly mergertrees
  logical::aton=.false.       ! Enable ATON coarse grid radiation transfer

  ! Mesh parameters
  integer::nx=1,ny=1,nz=1                  ! Number of coarse cells in each dimension
  integer::levelmin=1                      ! Full refinement up to levelmin
  integer::nlevelmax=1                     ! Maximum number of level
  integer::ngridmax=0                      ! Maximum number of grids
  integer,dimension(1:MAXLEVEL)::nexpand=1 ! Number of mesh expansion
  integer::nexpand_bound=1                 ! Number of mesh expansion for virtual boundaries
  real(dp)::boxlen=1.0D0                   ! Box length along x direction
  character(len=128)::ordering='hilbert'
  logical::cost_weighting=.true.           ! Activate load balancing according to cpu time
  real(dp)::cost_weight_power=1.0d0        ! Power applied to the per-level cost weights (cost_weighting only)
  ! two-tier domain decomposition (ported from patch/ks 2026-11-13, docs/merge_ks.md; ks NOTES_handover_two_tier_2026-11-05.md)
  logical::two_tier_balance=.false.        ! grids at level<=Ls: Hilbert partition balanced by memory; level>Ls: another one balanced by cost
  integer::two_tier_level=0                ! Ls; 0: chosen at every load balance from two_tier_fine_frac; <0: every candidate is scored (two_tier_auto_ls)
  real(dp)::two_tier_fine_frac=0.02d0      ! auto Ls: coarsest level such that the octs at levels>Ls are at most this fraction of all octs
  real(dp)::two_tier_auto_tol=0.05d0       ! two_tier_level<0: the current Ls is kept while its time score is within this fraction of the best
  real(dp)::two_tier_auto_memmax=0.7d0     ! two_tier_level<0: candidates whose estimated max(octs/ngridmax, particles/npartmax) exceeds this are excluded
  real(dp)::two_tier_auto_ghost=0.5d0      ! two_tier_level<0: work of a tier-mismatch ghost oct in units of an owned oct
  integer::two_tier_test_shift=0           ! test mode: fine-tier interval i goes to cpu mod(i-1+shift,ncpu)+1 (maximises the tier mismatch)
  logical::cost_time_weighting=.false.     ! Scale each rank's cell costs by its measured compute time per unit cost
  real(dp)::cost_time_relax=1.0d0          ! Relaxation of the time factor between load balances (1: use the latest measurement)
  integer::timer_ranks_every=0             ! Write timer_ranks_<job>_n<step>.dat every N coarse steps (0: only at outputs and the end)
  logical::omp_hydro=.true.                ! OpenMP: thread the hydro Godunov sweeps (OPENMP=1 builds)
  logical::omp_rt=.true.                   ! OpenMP: thread the RT Godunov sweeps
  logical::omp_cooling=.true.              ! OpenMP: thread the cooling / chemistry sweeps
  logical::omp_poisson=.true.              ! OpenMP: thread the Poisson solvers (phi_fine_cg and the fine-level multigrid)
  logical::omp_cg=.false.                  ! OpenMP: also thread the CG iteration (needs omp_poisson); slower at ~2400 grids per rank (TODO.md 2d-4)
  logical::omp_sf=.true.                   ! OpenMP: thread star_formation (unit conversions and the rate of each cell; the Poisson draws stay serial)
  ! TO ADDED 2026-12-09: choose the subcycling of each level at run time (amr_step). nsubcycle stays the maximum:
  ! a level with nsubcycle=2 takes its finer level in one step when no finer level needs a shorter step than its
  ! own, so a coarse level with a short time step (hot SN bubble) no longer forces the fine levels down by 2**n.
  logical::dynamic_subcycle=.false.
  logical::timer_sf_wait=.false.          ! diagnostic: MPI_BARRIER (timer 'sf - wait') before the reductions of star_formation + per-step record sf_wait_steps_<job>.dat (sf_wait_diag); with sf_fg also splits 'star formation' of star_formation_fg into 'sf - summary/log open/lists/cells/candidates/finish/log close'
  logical::omp_rho=.true.                  ! OpenMP: thread rho_fine (multipole_fine, cic_from_multipole, particle CIC; the additions stay serial and ordered)
  logical::omp_flag=.true.                 ! OpenMP: thread the refinement flags (hydro_flag, smooth_fine)
  integer,parameter::omp_mg_mingrid=256    ! levels with fewer active grids on this rank are solved serially
  ! Recursive bisection tree parameters
  integer::nbilevelmax=1                   ! Max steps of bisection partitioning
  integer::nbinodes=3                      ! Max number of internal nodes
  integer::nbileafnodes=2                  ! Max number of leaf (terminal) nodes
  real(dp)::bisec_tol=0.05d0               ! Tolerance for bisection load balancing

  ! Step parameters
  integer::nrestart=0            ! New run or backup file number
  integer::nrestart_quad=0       ! Restart with double precision Hilbert keys
  real(dp)::trestart=0           ! Restart time
  logical::restart_remap=.false. ! Force load balance on restart
  integer::nstepmax=1000000      ! Maximum number of time steps
  integer::ncontrol=1            ! Write control variables
  integer::nremap=0              ! Load balancing frequency (0: never)
  integer,allocatable,dimension(:)::remap_pscalar

  ! Output parameters
  integer::iout=1                ! Increment for output times
  integer::ifout=1               ! Increment for output files
  integer::ifout_stars_log=-1    ! Last output number for which stars_*.out was (re)created this session
  integer::noutput=0             ! Total number of predefined outputs
  integer::foutput=1000000       ! Frequency of outputs
  logical::gadget_output=.false. ! Output in gadget format
  logical::output_now=.false.    ! write output next step
  real(dp)::walltime_hrs=-1      ! Wallclock time for submitted job
  real(dp)::minutes_dump=1       ! Dump an output minutes before walltime ends
  real(dp)::restart_hrs=0        ! Restart time in hours
  logical(dp)::finish_run=.false.! trigger cleanup after walltime end dump
  real(dp)::delta_tout=HUGE(1.0D0)         ! time difference between outputs
  real(dp)::delta_aout=HUGE(1.0D0)         ! expansion factor difference between outputs
  real(dp),dimension(1:MAXOUT)::aout=HUGE(1.0D0)      ! Output expansion factors
  real(dp),dimension(1:MAXOUT)::tout=HUGE(1.0D0)      ! Output times
  real(dp)::tout_next=HUGE(1.0D0)     ! next output time using delta_tout
  real(dp)::aout_next=HUGE(1.0D0)     ! next output expansion factor using delta_aout
  real(dp)::dtexpout_Myr=-1d0         ! proper-time interval of outputs in Myr, counted from the start (aexp_ini); <=0: off (merge_ks: ks name)
  real(dp)::texpout_next=HUGE(1.0D0)  ! next output proper time (code units) for dtexpout_Myr; set by set_texpout_next

  ! Lightcone parameters
  real(dp)::thetay_cone=12.5d0
  real(dp)::thetaz_cone=12.5d0
  real(dp)::zmax_cone=2d0

  ! Cosmology and physical parameters
  real(dp)::boxlen_ini               ! Box size in h-1 Mpc
  real(dp)::omega_b=0.045d0          ! Omega Baryon
  real(dp)::omega_m=1                ! Omega Matter
  real(dp)::omega_l=0                ! Omega Lambda
  real(dp)::omega_k=0                ! Omega Curvature
  real(dp)::h0     =1                ! Hubble constant in km/s/Mpc
  real(dp)::aexp   =1                ! Current expansion factor
  real(dp)::hexp   =0                ! Current Hubble parameter
  real(dp)::texp   =0                ! Current proper time
  real(dp)::n_sink = -1              ! Sink particle density threshold in H/cc
  real(dp)::rho_sink = -1            ! Sink particle density threshold in g/cc
  real(dp)::d_sink = -1              ! Sink particle density threshold in user units
  real(dp)::m_star =-1               ! Star particle mass in units of mass_sph
  real(dp)::n_star =0.1d0            ! Star formation density threshold in H/cc
  real(dp)::eps_star=0               ! Star formation efficiency
  real(dp)::T2_star=0                ! Typical ISM polytropic temperature
  real(dp)::g_star =1.6d0            ! Typical ISM polytropic index
  real(dp)::jeans_ncells=-1          ! Jeans polytropic EOS
  real(dp)::del_star=200             ! Minimum overdensity to define ISM
  real(dp)::eta_sn =0                ! Supernova mass fraction
  real(dp)::eta_ssn=0.95d0           ! Single supernova ejected mass fraction (sf_imf=.true. only)
  real(dp)::yield  =0                ! Supernova yield
  real(dp)::f_ek   =1                ! Supernovae kinetic energy fraction (only between 0 and 1)
  real(dp)::rbubble=0                ! Supernovae superbubble radius in pc
  real(dp)::f_w    =0                ! Supernovae mass loading factor
  real(dp)::f_esn  =1                ! Supernovae energy in units of 1d51 erg
  real(dp)::f_ewind=1                ! Factor on the energy and momentum of the stellar winds (0: mass and metals only; 2026-12-28)
  real(dp)::f_esn_loop=0.01d0        ! Supernovae loop magnetic energy fraction (SOLVERmhd only)
  integer ::ndebris=1                ! Supernovae debris particle number
  real(dp)::mass_gmc=-1              ! Stochastic exploding GMC mass
  real(dp)::z_ave  =0                ! Average metal abundance
  real(dp)::B_ave  =0                ! Average magnetic field
  real(dp)::z_reion=8.5d0            ! Reionization redshift
  real(dp)::T2_start                 ! Starting gas temperature
  real(dp)::T2max=huge(1._dp)        ! Temperature ceiling for cooling_fine
  real(dp)::t_delay=1.0d1            ! Feedback time delay in Myr
  real(dp)::t_diss =20               ! Dissipation timescale for feedback
  real(dp)::t_sne =10                ! Supernova blast time
  real(dp)::J21    =0                ! UV flux at threshold in 10^21 units
  real(dp)::a_spec =1                ! Slope of the UV spectrum
  real(dp)::beta_fix=0               ! Pressure fix parameter
  real(dp)::kappa_IR=0               ! IR dust opacity
  real(dp)::ind_rsink=4              ! Number of cells defining the radius of the sphere where AGN feedback is active
  real(dp)::ir_eff=0.75d0            ! efficiency of the IR feedback (only when ir_feedback=.true.)
  real(dp)::sf_trelax=0              ! Relaxation time for star formation (cosmo=.false. only)
  real(dp)::sf_tdiss=0               ! Dissipation timescale for subgrid turbulence in units of turbulent crossing time
  integer::sf_model=3                ! Virial star formation model
  logical ::sf_sigma_noconv=.false.   ! sf_model 6/7: remove the isotropic converging flow from the 3x3x3 velocity dispersion
  logical ::sf_alpha_meandens=.false. ! sf_model 6/7: virial parameter with the mean density of the 3x3x3 cube
  real(dp)::sf_b_turb=0.6928203230275509d0 ! sf_model=6: turbulent forcing parameter b in sigma_s^2 = ln(1 + b^2 M^2), with M = sigma_1d/c_s.
                                     ! Default = 0.4*sqrt(3): the natural (mixed) forcing b = 0.4 of Federrath et al. is defined for the
                                     ! 3D rms Mach number, sigma_3d = sqrt(3) sigma_1d. Until 2026-11-24 the default was the
                                     ! single-precision literal 0.4 (= 0.40000000596046448); set that value to reproduce older runs.
                                     ! Federrath's b (1/3 solenoidal, ~0.4 natural mix, 1 compressive) is calibrated for the 3D rms
                                     ! Mach number; with the 1D Mach number used here the same forcing is b*sqrt(3): 0.69 for the natural mix.
  integer::nlevel_collapse=3         ! Number of levels to follow initial dark matter collapse (cosmo=.true. only)
  real(dp)::mass_star_max=120        ! Maximum mass of a star in solar mass
  real(dp)::mass_sne_min=10          ! Minimum mass of a single supernova in solar mass
  integer::momentum_feedback=0       ! Use supernovae momentum feedback if cooling radius not resolved
  integer::strict_equilibrium=0      ! Hydro scheme to preserve exactly hydrostatic equilibrium

  ! PIC dust parameters
  real(dp)::charge_to_mass=0.0       ! Charge to mass ratio for dust grains
  real(dp)::t_stop=0.0               ! Stopping time for dust grains
  real(dp)::stopping_rate=-1.0       ! When greater than or equal to zero, overrides t_stop for constant_t_stop==.true. Allows for zero drag.
  real(dp)::grain_size=0.0           ! Grain size parameter rho_d^i r_d/(rho_g l_0). May wan to get rid of t_stop.
  logical::boris=.false.             ! Activate boris pusher for PIC solver for grain dynamics
  logical::constant_t_stop=.false.    ! Dictates whether stopping time is constant t_stop, or uses grain_size, gas density, velocity, etc.
  logical::second_order=.false.      ! Only works for constant t-stop
  real(dp)::dust_to_gas=1.0          ! Dust-to-gas mass ratio.
  real(dp),dimension(1:3)::accel_gr=0 ! constant external grain force
  integer,dimension(1:MAXOUT)::trajectories=0 ! determines whether or not to output trajectories, which particles to output, and how many.
  logical :: supersonic_drag=.true.   ! if true, Epstein drag is used. If false, drag depends only on density and the sound speed.
  integer :: ndust=1                  ! Determines how many dust grains we has as a multiple of the resolution.
  real(dp):: ddex=0.0                 ! Determines how many decades the dust spectrum spans.
  real(dp):: charge_slope=0.0         ! Determines how the grain charge scales with grain size (power law option)

  logical ::self_shielding=.false.
  ! H2 cooling options (ported from patch/ks 2026-11-12; defaults = upstream RAMSES-RT)
  character(len=10)::H2coolfunc=''   ! ''/'Hollenbach': HM79 tables (upstream); 'Galli': Galli & Palla 1998; 'Glover': Glover & Abel 2008 + Glover 2015 LTE
  logical ::H2_fesc=.false.          ! H2 line cooling x escape fraction (Fukushima+2018) from the Jeans-length H2 column
  logical ::H2_Hm_cool=.false.       ! H- radiative attachment cooling (H + e -> H- + hnu)
  logical ::H2_chem_cool=.false.     ! chemical cooling/heating of H2 formation/dissociation (implies H2_Hm_cool)
  real(dp)::fclump_H2dust=1d0        ! clumping factor of the dust-surface H2 formation rate (isH2Katz only)
  logical ::pressure_fix=.false.
  logical ::nordlund_fix=.true.
  logical ::cooling=.false.
  logical ::neq_chem=.false.            ! Non-equilbrium chemistry activated
  logical ::isothermal=.false.          ! Enable equation of state for gas (heating and cooling disabled if .true.)
  logical ::barotropic_eos=.false.      ! New keyword to replace the confusing name "isothermal"
  logical ::metal=.false.
  logical ::haardt_madau=.false.
  logical ::delayed_cooling=.false.
  logical ::smbh=.false.
  logical ::agn=.false.
  logical ::use_proper_time=.false.
  logical ::convert_birth_times=.false. ! Convert stellar birthtimes: conformal -> proper
  logical ::ir_feedback=.false.         ! Activate ir feedback from accreting sinks
  logical ::sf_virial=.false.           ! Activate SF Virial criterion
  logical ::sf_log_properties=.false.   ! Log in ascii files birth properties of stars and supernovae
  logical ::sf_imf=.false.              ! Activate IMF sampling for SN feedback when resolution allows it
  logical ::sf_compressive=.false.      ! Advect compressive and solenoidal turbulence terms separately

  !------------------------------------------------------------------------------------------------
  ! FG (first-galaxy, patch/ks) star formation: sf_fg=.true. calls star_formation_fg instead of
  ! star_formation and interprets the particle families as in patch/ks (pm_commons). All of the
  ! following are only used when sf_fg=.true. (docs/merge_ks.md). Defaults are those of patch/ks.
  !------------------------------------------------------------------------------------------------
  logical ::sf_fg=.false.
  ! Pop II
  integer :: pop2_model = 2  !1 -> rho cond, 2 -> + div v cond (fiducial), 3 -> + phi cond, 4 -> SFC (star-forming cloud), 5 -> SFC star-by-star
  real(dp) :: pop2_njeans = 4. !rho_th for pop2 formation determined by the condition lamJ = pop2_njeans*dxmin, n_star is used if pop2_njeans <= 0
  real(dp) :: Tpop2 = 1d4     !threshold T for pop2 formation (cf. T<1e4 in Ricotti+ 2016)
  ! loc_vir (velocity-dispersion condition of Pop II / Pop III) was removed on 2026-11-24 (Ramses-FG 00ab333: div v < 0 instead;
  ! the Pop III density-peak test is always applied). A namelist that still sets loc_vir stops at start-up.
  logical :: pop2_peak_only = .false. ! Pop II forms only in cells that are the density maximum of their 27-cell cube
  logical :: pop2_SFC_marker = .false. ! local Pop II models (pop2_model 1-3): massless FAM_SFC marker where the SFC condition (cell condition, div v < 0, density peak of the 27-cell cube; kind 1) or the star formation condition of the local model (kind 2) is met (NOTES_pop2_model_comparison)
  logical :: pop2_H2depSF = .false. !whether PopII SF efficiency is multiplied by the H2 abundance or not
  logical :: nonlocal_depletion = .false. !depleting gas at star formation from a finite spherical region instead of the cell including the particle
  logical :: nonlocal_depletion_batch = .true. !merge_ks: deplete the spheres of all new stars at once (collective calls independent of the number of stars); .false. = ks sequential version
  real(dp) :: nH_postSF = -1d0 !density of post-star-forming cell in cm-3 (not used if negative or nonlocal_depletion = .false.)
  ! Pop III
  integer :: pop3_model = 1  !1 -> 80+40 Msun binary (fiducial), 2 -> + the first Pop III 1000 Msun, 3 -> mpop3max, 4 -> mdot-dep mass (single), 5 -> mdot-dep (binary), 6 -> mdot-dep (multiple), 7/8 -> Salpeter/flat IMF 10-500 Msun
  real(dp) :: Zpop3 = 1d-5     ! Metallicity for Pop III formation in Zsun ( Z < Zpop3*Zsun )
  real(dp) :: dpop3 = 0.1      ! Density for Pop III formation in H/cc (nH > dpop3); <0: the Pop II Jeans condition
  real(dp) :: mpop3max = 300   ! Pop III star mass for pop3_model=3 [Msun]
  real(dp) :: mpop3_SNprog = -1d0 !progenitor mass regarding pop3 SN (same as mpop3max if negative, used only for pop3_model = 3)
  real(dp) :: pop3_dist_min_pc = 1d2 !minimum stellar distance for pop3 formation (pc)
  real(dp) :: pop3_tMyr_suppress_newstar = 2d0 !time for suppressing successive pop3 formation (Myr)
  ! TO ADDED 2026-12-20: no Pop III star unless (Menc/M_BE) of the cloud (the infalling shell with the largest
  ! Menc/M_BE, pop3_model 4-6) is at least this value (<= 0: no condition). See docs/pop3_menc_mbe.md.
  real(dp) :: pop3_MencMBE_min = -1d0
  ! TO ADDED 2026-12-20: a candidate dropped by pop3_MencMBE_min leaves a FAM_P3WAIT marker (pm_commons); no
  ! candidate within pop3_wait_dist_pc [physical pc] of it for pop3_wait_ff free-fall times of the candidate
  ! cell (sqrt(3 pi / 32 G rho)). pop3_wait_ff <= 0: no marker, the candidate is tried again at every step.
  real(dp) :: pop3_wait_ff = 0.1d0
  real(dp) :: pop3_wait_dist_pc = 1d0
  real(dp) :: p3_output_minmass = -1d0 !ugvtk output around a new Pop III only above this mass [Msun] (<0: all)
  ! ugvtk (nested uniform-grid VTK output, output_analysis.f90; &OUTPUT_PARAMS): TO ADDED master switch, rest as in ks
  logical  :: ugvtk = .false.          !master switch of the ugvtk output (ks has none: there the output is always on)
  integer  :: idp_ugvtk = -1           !idp of the star followed by the ugvtk output at formation and at given ages (no output if negative)
  integer  :: NI_ugvtk = 64            !cells on a side of each ugvtk level
  ! TO ADDED 2026-12-23: particles and sinks inside the nest, one file per set (ugvtk_output_particles, docs/ugvtk_particles.md)
  logical  :: ugvtk_part = .false.     !also write ugvtk/SFC<idp>.<nstep>.part.vtk with the formation set of an SFC / SFC marker
  integer  :: ugvtk_part_lrange = 12   !the region is the cube of the level nlevelmax - ugvtk_part_lrange + 1 (not coarser than the set; <= 0: the whole set)
  logical  :: SFC_output_at_given_age = .false. !ugvtk output around every SFC / SFC marker at the ages SFC_tout_Myr (expensive)
  ! TO ADDED 2026-11-27: the ages of that output [Myr] (&OUTPUT_PARAMS; ks: fixed list 0.1, 1, 3, 5, 10). Entries <= 0 are unused.
  ! The file suffix is made from the value: _3Myr for whole Myr, otherwise _100kyr (rounded to 1 kyr)
  integer,parameter :: SFC_Ntout_max = 20
  ! TO MODIFIED 2026-12-03: all unused here; read_params puts the default list in when the namelist gives none. With the
  ! defaults stored here a shorter list in the namelist kept the trailing defaults (4 values -> the fifth, 10, stayed).
  real(dp),dimension(1:SFC_Ntout_max) :: SFC_tout_Myr = -1d0
  ! SFC (star-forming cloud) model, pop2_model = 4/5
  real(dp) :: SFC_dist_min_pc = 1d2 !minimum distance for simulataneous SFC formation (pc)
  real(dp) :: SFC_nH_min = -1d3 !minimum (outer-boundary) density for SFC (cm-3)
  real(dp) :: SFC_f_nH_min = 1d-1 !minimum (outer-boundary) density factor for SFC (nH_min = SFC_f_nH_min * nH_cen)
  character(LEN=128) :: SFC_fate = 'crop' !fate of SFC after SF ('crop'; 'homog' is obsolete)
  real(dp) :: SFC_f_star = -1d-1 !constant star formation efficiency in SFC (He+2019 formula if negative)
  integer :: SFC_f_star_Zdep = 0 !low-metallicity factor of the He+2019 efficiency: 0 fixed 0.2; 1 Sugimura+2024 eq. 2; 2 He+2019 sec. 3.4
  real(dp) :: SFC_f_rhocrop = 2d0 !ratio of threshold density for crop and average density (SFC_fate = 'crop')
  real(dp) :: SFC_f_rhoSF = 1d0 !ratio of threshold density for star formation and average density (SFC_distribution = 'mass_weight')
  character(LEN=128) :: SFC_distribution = 'mass_weight' !stellar distribution in SFC ('spherical' or 'mass_weight')
  real(dp) :: SFC_rsize_min_pc = 1d0 !minimum size for SFC (pc)
  logical :: SFC_flg_thin = .false. !let photons freely escape from active SFC (cooling side; not ported yet)
  real(dp) :: SFC_t_life = 1d1 !life time of active SFC in Myr
  real(dp) :: SFC_output_minmass = 0d0 !ugvtk output around a new SFC only above this mass [Msun] (<=0: all). TO MODIFIED 2026-12-03: also for an SFC marker (mass by the same cut)
  ! TO ADDED 2026-12-03: age outputs (SFC_output_at_given_age) only around an SFC / SFC marker whose cloud mass at
  ! formation is at least this [Msun] (<=0: all). The mass is the SFC mass (boundary by SFC_nH_min, SFC_f_nH_min,
  ! SFC_rsize_min_pc); for a marker the same boundary is applied without cropping. It is kept in mp0 of the
  ! FAM_SFC particle, so the build needs INIT_STELLAR_MASS; particles of a restart written before this have mp0 = 0.
  real(dp) :: SFC_age_output_minmass = 0d0
  ! star-by-star (pop2_model = 5) IMF
  logical :: star_by_star = .false. ! use star-by-star feedback models (for radiation and SN)
  character(len=16) :: sbs_imf_name='Chabrier' ! IMF name (either Chabrier or Chon)
  real(dp) :: sbs_Mmin = 1d0   ! minimum resolved stellar mass [Msun]
  ! FG feedback (merge_ks 2026-11-13): Pop III SNe (feedback.f90), SN energy reservoir (sn_energy_reservoir.f90)
  real(dp) :: pop3_ESN = 1d50      ! Pop III SN energy [erg] for pop3_model 1/2 (ks production 3d52); other models: Wise+2012 by mass
  logical  :: SN_reservoir = .false.   ! store the SN heat and release it into a cooling-radius sphere (volume weighted) before the next refinement
  logical  :: SN_radius_search = .false. ! evaluate/log the SN injection radii (set by SN_reservoir)
  logical  :: wind_ejecta_sphere = .false. ! batched winds: the wind mass and metals of the packet-emitting particles leave with the packets, into the same sphere (docs/sn_ejecta_sphere.md)
  logical  :: SN_ejecta_sphere = .false. ! SN (Pop III, Pop II CC/Ia): ejecta mass, metals and momentum go into the same sphere as the SN heat (docs/sn_ejecta_sphere.md)
  real(dp) :: Ncell_SN_max = 4d0   ! radius search cap: r_max = Ncell_SN_max * host dx
  ! Temperature cap of the SN sphere (2026-12-07): when the hottest cell of the chosen sphere would be heated by more
  ! than SN_dT_max [K] (SNe inside old bubbles, where the sphere stops at r_max long before the cooling radius), the
  ! radius grows beyond r_max, up to Ncell_SN_dT * host dx, until the hottest cell stays below the cap. 0: off.
  real(dp) :: SN_dT_max = 0d0      ! [K] cap on the temperature increase of the hottest cell of the SN sphere; 0: off
  real(dp) :: Ncell_SN_dT = 64d0   ! radius limit of the extension: r <= Ncell_SN_dT * host dx
  ! Batched stellar winds (2026-11-26, docs/wind_batch.md): the wind energy of young star particles (the part scaled
  ! by msp0/mp0, age <= agemax) is released in packets of E_wind_batch into a sphere of radius Ncell_wind * host dx
  ! (volume weighted, through the SN reservoir) instead of into the host cell every step.
  real(dp) :: E_wind_batch = 0d0   ! [erg] packet size; 0: off (wind energy into the host cell every step)
  real(dp) :: Ncell_wind = 4d0     ! radius of the wind sphere in units of the host cell width
  ! wind_momentum (2026-12-21, docs/wind_batch.md): the packets carry the wind momentum msp0 * int mdot v f da instead of
  ! the wind energy; it goes into the same sphere as a radial kick (same momentum density in every cell, pointing away
  ! from the particle). No thermal energy from the packets. Needs E_wind_batch > 0 (it still sets when a packet leaves).
  logical  :: wind_momentum = .false.
  ! T_wind_ejecta (2026-12-21): with wind_momentum and wind_ejecta_sphere the wind mass of a packet enters the sphere
  ! with the thermal energy of ionized gas (mu = 0.6) at this temperature. Without it the wind mass arrives cold:
  ! in an evacuated sphere (wind mass >> gas mass) the temperature collapses and the thermal energy is lost in the
  ! kinetic energy (ks M5e10 job 365705: 'invalid dual energy for pressure rescue' at level 24).
  ! 2026-12-28: with f_ewind = 0 (no packets) the wind mass enters the host cell step by step with the thermal energy
  ! of this temperature instead of none. mu is 0.6 for T_wind_ejecta >= 1e4 K and 1.22 (neutral atomic) below. Negative (default): 1e4 K if f_ewind > 0, 10 K if
  ! f_ewind = 0 (set in read_hydro_params).
  ! T_sn_ejecta (2026-12-28): with f_esn = 0 the SN ejecta (CC and Ia) enter the host cell step by step; they carry the
  ! thermal energy of this temperature (mu as for T_wind_ejecta) instead of none. Not used when f_esn > 0.
  real(dp) :: T_sn_ejecta = 1d1  ! [K]; 0: SN ejecta mass without thermal energy (f_esn = 0 only)
  real(dp) :: T_wind_ejecta = -1d0  ! [K]; <0: 1e4 K (f_ewind > 0) or 10 K (f_ewind = 0); 0: wind mass without thermal energy
  real(dp) :: fcool_stop = -1d0    ! >0: cooling is disabled for fcool_stop x sound-crossing time after a SN (needs a free passive scalar: ivar_coolstop=nvar)
  integer  :: ivar_coolstop = -1   ! index of the cooling-stop timer scalar (set in read_hydro_params when fcool_stop>0)
  ! FG sink / BH (sink_particle_fg.f90, &SINK_PARAMS, only with sf_fg; merge_ks 2026-11-13)
  logical  :: bhpop3 = .false.              ! sinks from Pop III remnant BHs (FAM_BH) / dead Pop II (FAM_DEAD) particles
  integer  :: BH_model = 2                  ! 0 test particle, 1 BHL + 0.1 efficiency, 2 SR20 + RIAF/std/slim (fiducial), 3 BHL + thermal feedback, 4 BHL without radiation
  real(dp) :: sink_mass_min_pop3BH = 0d0    ! minimum FAM_BH mass [Msun] converted to a sink (negative: never)
  real(dp) :: sink_mass_min_pop2BH = -1d0   ! minimum FAM_DEAD mass [Msun] converted to a sink (negative: never)
  logical  :: no_sinkcloud_refine = .false. ! sink cloud particles do not count for the particle refinement criterion (rho_fine)
  ! patch/ks refinement options (&REFINE_PARAMS; defaults keep the upstream behaviour)
  real(dp) :: jeans_refine_nH = 0d0          ! Jeans refinement only in cells with nH above this value [H/cc]
  logical  :: strict_Npart_refine = .false.  ! m_refine counts baryon particles by number instead of mass/mass_sph (rho_fine)
  real(dp) :: Mmin_strict_Npart_refine = -1d0 ! with strict_Npart_refine: baryon particles lighter than this [code units] do not count
  real(dp) :: sgagn_T2max = 1d9             ! BH_model=3: maximum T/mu [K] reached by the thermal feedback
  logical  :: sink_check_vars = .false.     ! check that msink/xsink/vsink agree on all ranks (ALLREDUCEs per sink and call)
  logical ::cooling_ism = .false.      ! Use cooling module from Audit & Hennebelle 2005 (non-RT)
  ! instead of ramses classical cooling
  integer :: pressure_fix_cond = 1
  ! Pressure-fix selection criterion:
  !   0: Original RAMSES criterion:
  !      apply the pressure fix when e_cons < e_trunc.
  !   1: Energy-increasing-only criterion:
  !      apply the pressure fix only when e_cons < e_trunc and
  !      e_cons < e_prim. This prevents the pressure fix from reducing
  !      the thermal energy, which can otherwise erase injected feedback energy.
  !   2: High-Mach-flow criterion:
  !      apply the pressure fix only when e_cons < e_trunc and
  !      e_cons < 2 * e_kin / pressure_fix_maxMach**2.
  !      This confines the correction to sufficiently high-Mach flows.
  real(dp) :: pressure_fix_maxMach = 1d1  ! Mach-number threshold used when pressure_fix_cond = 2
  ! pressure_fix_cond = 3 (patch/ks): mode 1 plus a thermal-fraction gate,
  !      e_cons < e_trunc .and. e_cons < e_prim .and. e_cons < pressure_fix_eta * E_total;
  !      a non-positive e_cons is always replaced by e_prim.
  real(dp) :: pressure_fix_eta = 0.05d0   ! thermal / total energy threshold used when pressure_fix_cond = 3
  logical :: Zsolar_Asplund=.false.

  ! EOS parameters
  character(len=20)::barotropic_eos_form='legacy'  !Type of barotropic EOS: choose from:
  !'isothermal': constant temperature T0
  !'polytrope': T = T0*(rho/rho0)**(gamma-1) or P ~ rho**gamma for ideal gas
  !'double_polytrope': isothermal with T0 below rho0 and polytropic with gamma above
  !'custom': for patching your own eos
  !'legacy': same as polytrop but using the old n_star, g_star and T2_star
  real(dp)::polytrope_rho=1.0d50        ! sets rho0 in EOS = density normalisation or knee-density, in g/cm3
  real(dp)::polytrope_rho_cu=1.0d50     ! rho0 in code units
  real(dp)::polytrope_index=1.0d0       ! sets gamma in EOS = polytropic index
  real(dp)::T_eos=10                    ! sets T0 in EOS: isothermal temperature or temperature normalisation, in K
  real(dp)::mu_gas=1d0                  ! molecular weight
  real(dp)::T2_eos=10                   ! = T/mu, used in the computations

  ! Movie
  integer,parameter::NMOV=5
  integer::imovout=0             ! Increment for output times
  integer::imov=1                ! Initialize
  real(kind=8)::tstartmov=0,astartmov=0
  real(kind=8)::tendmov=0,aendmov=0
  real(kind=8),allocatable,dimension(:)::amovout,tmovout
  logical::movie=.false.
  integer::nw_frame=512 ! prev: nx_frame, width of frame in pixels
  integer::nh_frame=512 ! prev: ny_frame, height of frame in pixels
  integer::levelmax_frame=0
  real(kind=8),dimension(1:4*NMOV)::xcentre_frame=0d0
  real(kind=8),dimension(1:4*NMOV)::ycentre_frame=0d0
  real(kind=8),dimension(1:4*NMOV)::zcentre_frame=0d0
  real(kind=8),dimension(1:2*NMOV)::deltax_frame=0d0
  real(kind=8),dimension(1:2*NMOV)::deltay_frame=0d0
  real(kind=8),dimension(1:2*NMOV)::deltaz_frame=0d0
  real(kind=8),dimension(1:NMOV)::dtheta_camera=0d0
  real(kind=8),dimension(1:NMOV)::dphi_camera=0d0
  real(kind=8),dimension(1:NMOV)::theta_camera=0d0
  real(kind=8),dimension(1:NMOV)::phi_camera=0d0
  real(kind=8),dimension(1:NMOV)::tstart_theta_camera=0d0
  real(kind=8),dimension(1:NMOV)::tstart_phi_camera=0d0
  real(kind=8),dimension(1:NMOV)::tend_theta_camera=0d0
  real(kind=8),dimension(1:NMOV)::tend_phi_camera=0d0
  real(kind=8),dimension(1:NMOV)::focal_camera=0d0
  real(kind=8),dimension(1:NMOV)::dist_camera=0d0
  real(kind=8),dimension(1:NMOV)::ddist_camera=0d0
  real(kind=8),dimension(1:NMOV)::smooth_frame=1d0
  real(kind=8),dimension(1:NMOV)::varmin_frame=-1d60
  real(kind=8),dimension(1:NMOV)::varmax_frame=1d60
  integer,dimension(1:NMOV)::ivar_frame=0
  logical,dimension(1:NMOV)::perspective_camera=.false.
  logical,dimension(1:NMOV)::zoom_only_frame=.false.
  character(LEN=NMOV)::proj_axis='z' ! x->x, y->y, projection along z
  character(LEN=6),dimension(1:NMOV)::shader_frame='square'
  character(LEN=10),dimension(1:NMOV)::method_frame='mean_mass'
  character(len=10),dimension(1:50)::movie_vars_txt=''
  integer::n_movie_vars
  integer::i_mv_temp=-1,  i_mv_dens=-1,       i_mv_p=-1
  integer::i_mv_speed=-1, i_mv_metallicity=-1
  integer::i_mv_vx=-1,    i_mv_vy=-1,         i_mv_vz=-1
  integer::i_mv_dm=-1,    i_mv_stars=-1,      i_mv_lum=-1
  integer::i_mv_var=-1,   i_mv_xh2=-1,        i_mv_xhi=-1
  integer:: i_mv_xhii=-1, i_mv_xheii=-1,      i_mv_xheiii=-1
  integer::i_mv_fp=-1,    i_mv_pmag=-1
  integer,dimension(1:50)::movie_vars=-1
  integer,dimension(1:50)::movie_var_number=1


  ! Refinement parameters for each level
  real(dp),dimension(1:MAXLEVEL)::m_refine =-1   ! Lagrangian threshold
  real(dp),dimension(1:MAXLEVEL)::r_refine =-1   ! Radius of refinement region
  real(dp),dimension(1:MAXLEVEL)::x_refine = 0   ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::y_refine = 0   ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::z_refine = 0   ! Center of refinement region
  real(dp),dimension(1:MAXLEVEL)::exp_refine = 2 ! Exponent for distance
  real(dp),dimension(1:MAXLEVEL)::a_refine = 1   ! Ellipticity (Y/X)
  real(dp),dimension(1:MAXLEVEL)::b_refine = 1   ! Ellipticity (Z/X)
  real(dp)::var_cut_refine=-1                    ! Threshold for variable-based refinement
  real(dp)::mass_cut_refine=-1                   ! Mass threshold for particle-based refinement
  integer::ivar_refine=-1                        ! Variable index for refinement
  logical::sink_refine=.false.                   ! Fully refine on sink particles

  ! Initial condition files for each level
  logical::multiple=.false.
  character(LEN=80),dimension(1:MAXLEVEL)::initfile=' '
  character(LEN=20)::filetype='ascii'

  ! Initial condition regions parameters
  integer,parameter::MAXREGION=100
  integer                           ::nregion=0
  character(LEN=10),dimension(1:MAXREGION)::region_type='square'
  real(dp),dimension(1:MAXREGION)   ::x_center=0
  real(dp),dimension(1:MAXREGION)   ::y_center=0
  real(dp),dimension(1:MAXREGION)   ::z_center=0
  real(dp),dimension(1:MAXREGION)   ::length_x=1d10
  real(dp),dimension(1:MAXREGION)   ::length_y=1d10
  real(dp),dimension(1:MAXREGION)   ::length_z=1d10
  real(dp),dimension(1:MAXREGION)   ::exp_region=2

  ! Boundary conditions parameters
  integer,parameter::MAXBOUND=100
  logical                           ::simple_boundary=.false.
  integer                           ::nboundary=0
  integer                           ::icoarse_min=0
  integer                           ::icoarse_max=0
  integer                           ::jcoarse_min=0
  integer                           ::jcoarse_max=0
  integer                           ::kcoarse_min=0
  integer                           ::kcoarse_max=0
  integer ,dimension(1:MAXBOUND)    ::boundary_type=0
  integer ,dimension(1:MAXBOUND)    ::ibound_min=0
  integer ,dimension(1:MAXBOUND)    ::ibound_max=0
  integer ,dimension(1:MAXBOUND)    ::jbound_min=0
  integer ,dimension(1:MAXBOUND)    ::jbound_max=0
  integer ,dimension(1:MAXBOUND)    ::kbound_min=0
  integer ,dimension(1:MAXBOUND)    ::kbound_max=0
  logical                           ::no_inflow=.false.

  ! Number of processes sharing one token
  ! Only one process can write at a time in an I/O group
  integer::IOGROUPSIZE=0           ! Main snapshot
  integer::IOGROUPSIZECONE=0       ! Lightcone
  integer::IOGROUPSIZEREP=0        ! Subfolder size
  logical::withoutmkdir=.false.    ! If true mkdir should be done before the run
  logical::print_when_io=.false.   ! If true print when IO
  logical::synchro_when_io=.false. ! If true synchronize when IO



end module amr_parameters
