module poisson_commons
  use amr_commons
  use poisson_parameters

  real(dp),allocatable,dimension(:)  ::phi,phi_old       ! Potential
  real(dp),allocatable,dimension(:)  ::rho               ! Density
  real(dp),allocatable,dimension(:,:)::f                 ! 3-force

  real(dp),allocatable,dimension(:)  ::rho_top   ! Density at last CIC level

  ! Multigrid lookup table for amr -> mg index mapping
  integer, allocatable, dimension(:) :: lookup_mg   ! Lookup table
  integer, allocatable, dimension(:) :: lookup_mg_backup ! Persistent copy of lookup_mg (upstream PR #345)

  ! Communicator arrays for multigrid levels
#ifdef LIGHT_MPI_COMM
  type(communicator_light), allocatable, dimension(:,:) :: active_mg
  type(communicator_varoct), allocatable, dimension(:) :: emission_mg
#else
  type(communicator), allocatable, dimension(:,:) :: active_mg
  type(communicator), allocatable, dimension(:,:) :: emission_mg
#endif

  ! Send/recv Multigrid temporary communicator (light) used in build_parent_comms_mg subroutine
  type communicator_mg
    integer                       ::ngrid
    integer, dimension(:), pointer::igrid
  end type communicator_mg

  ! Minimum MG level
  integer :: levelmin_mg

  ! Multigrid safety switch
  logical, allocatable, dimension(:) :: safe_mode

  ! Automatic solver choice (cg_auto): per level
  logical, allocatable, dimension(:) :: use_cg        ! current method (.true. = CG)
  logical, allocatable, dimension(:) :: cg_failed     ! CG hit itermax once: never use CG again
  real(dp),allocatable, dimension(:) :: t_solve_mg    ! last local solve time with multigrid (<0: none)
  real(dp),allocatable, dimension(:) :: t_solve_cg    ! last local solve time with CG (<0: none)
  logical, allocatable, dimension(:) :: cg_trial_due  ! next solve at this level also times the other method
  ! cg_precond: work arrays of the preconditioner (z and the intermediate y), marker of the own grids of the solve
  real(dp),allocatable,dimension(:)::cg_zw,cg_yw
  integer,allocatable,dimension(:)::cg_own,cg_cell
  integer,allocatable,dimension(:,:)::cg_nb
  integer::cg_stamp=0
  logical, allocatable, dimension(:) :: cg_warm_ok    ! cg_warm_start: phi of this level holds a CG solution of this run
  ! CG time breakdown per level, local sums over the run (cg_timer_output): 1 ghost exchange,
  ! 2 MPI_ALLREDUCE, 3 whole solve, 4 number of solves, 5 number of iterations, 6 set-up before the iterations
  real(dp),allocatable, dimension(:,:) :: cg_stat
  ! timer_sf_wait: time and number of calls per level, local sums over the run (poisson_timer_output):
  ! 1-2 multigrid solves, 3-4 CG solves, 5-6 force_fine, 7 the rest of 'poisson' (save phi, synchro, ghosts of uold)
  ! 8-10 (2026-12-19) direct force of the sinks inside force_fine (f_gas_sink_fg): 8 loop over sinks and cells
  ! (local work), 9 the reductions and ghost exchanges after it, 10 number of sinks with the direct force summed
  ! over the calls
  real(kind=8),dimension(1:10,1:MAXLEVEL) :: pois_stat=0d0
  integer :: cg_auto_step=-1                           ! coarse step at which the trial flags were last set

  ! Multipole coefficients
  real(dp),dimension(1:ndim+1)::multipole

end module poisson_commons
