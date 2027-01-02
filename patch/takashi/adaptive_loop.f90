subroutine adaptive_loop
  use amr_commons
  use hydro_commons
  use pm_commons
  use poisson_commons
  use cooling_module
#ifdef RT
  use rt_hydro_commons
  use rt_cooling_module, only: cool_diag_report
#endif
#if USE_TURB==1
  use turb_commons
#endif
  use mpi_mod
  implicit none
#ifndef WITHOUTMPI
  integer(kind=8)::n_step
  integer::info,tot_pt
  real(kind=8)::tt1,tt2,muspt,muspt_this_step,wallsec,dumpsec
  real(kind=8)::restart_sec
  real(kind=4)::real_mem,real_mem_tot
  real(kind=8),save::tstart=0,trestart_wall=0
#endif
  integer::ilevel,idim,ivar
  character(LEN=80)::timer_ranks_file

#ifndef WITHOUTMPI
  tt1=MPI_WTIME()
  ! for calculating total run time
  if (tstart.eq.0.0) then
    tstart = MPI_WTIME()
    trestart_wall = tstart
  end if
#endif

  call init_amr                      ! Initialize AMR variables
  call init_time                     ! Initialize time variables
  if(hydro)call init_hydro           ! Initialize hydro variables
#ifdef RT
  if(rt.or.neq_chem) &
  & call rt_init_hydro          ! Initialize radiation variables
#endif
  if(poisson)call init_poisson       ! Initialize poisson variables
#ifdef ATON
  if(aton)call init_radiation        ! Initialize radiation variables
#endif
#if USE_TURB==1
  if(turb) call init_turb
#endif
  if(nrestart==0)call init_refine    ! Build initial AMR grid

#ifdef grackle
  if(use_grackle==0)then
    if(cooling.and..not.neq_chem.and..not.cooling_ism) &
      call set_table(dble(aexp))    ! Initialize cooling look up table
  endif
#else
  if(cooling.and..not.neq_chem.and..not.cooling_ism) &
    call set_table(dble(aexp))    ! Initialize cooling look up table
#endif
  if(pic)call init_part              ! Initialize particle variables
  if(pic)call init_tree              ! Initialize particle tree
  if(nrestart==0)call init_refine_2  ! Build initial AMR grid again

#ifndef WITHOUTMPI
  muspt=0
  tot_pt=-1
  tt2=MPI_WTIME()
  if(myid==1)write(*,*)'Time elapsed since startup:',tt2-tt1
  call output_hosts                  ! Which node each rank runs on
#endif

  if(myid==1)then
    write(*,*)'Initial mesh structure'
    do ilevel=1,nlevelmax
      if(numbtot(1,ilevel)>0)write(*,999)ilevel,numbtot(1:4,ilevel)
    end do
  end if

  nstep_coarse_old=nstep_coarse

  if(myid==1)write(*,*)'Starting time integration'

  do ! Main time loop
    call timer('coarse levels','start')

#ifndef WITHOUTMPI
    tt1=MPI_WTIME()
#endif

    if(verbose)write(*,*)'Entering amr_step_coarse'

    epot_tot=0.0D0  ! Reset total potential energy
    ekin_tot=0.0D0  ! Reset total kinetic energy
    mass_tot=0.0D0  ! Reset total mass
    eint_tot=0.0D0  ! Reset total internal energy
#ifdef SOLVERmhd
    emag_tot=0.0D0  ! Reset total magnetic energy
#endif

    ! Make new refinements
    if(levelmin.lt.nlevelmax.and.(.not.static.or.(nstep_coarse_old.eq.nstep_coarse.and.restart_remap)))then
      call refine_coarse
      do ilevel=1,levelmin
        call build_comm(ilevel)
        call make_virtual_fine_int(cpu_map(1),ilevel)
        if(hydro)then
#ifdef SOLVERmhd
          do ivar=1,nvar+3
#else
          do ivar=1,nvar
#endif
            call make_virtual_fine_dp(uold(1,ivar),ilevel)
#ifdef SOLVERmhd
          end do
#else
          end do
#endif
          if(momentum_feedback>0)call make_virtual_fine_dp(pstarold(1),ilevel)
          if(strict_equilibrium>0)call make_virtual_fine_dp(rho_eq(1),ilevel)
          if(strict_equilibrium>0)call make_virtual_fine_dp(p_eq(1),ilevel)
          if(simple_boundary)call make_boundary_hydro(ilevel)
        endif
#ifdef RT
        if(rt)then
          do ivar=1,nrtvar
            call make_virtual_fine_dp(rtuold(1,ivar),ilevel)
          end do
          if(simple_boundary)call rt_make_boundary_hydro(ilevel)
        endif
#endif
        if(poisson)then
          call make_virtual_fine_dp(phi(1),ilevel)
          do idim=1,ndim
            call make_virtual_fine_dp(f(1,idim),ilevel)
          end do
        end if
        if(ilevel<levelmin)call refine_fine(ilevel)
      end do
    endif

    ! MC Tracer !
    ! Reset fluxes
    if(MC_tracer) then
      fluxes = 0_dp
    end if

    ! Call base level
    call amr_step(levelmin,1)
    call timer('coarse levels','start')

    if(levelmin.lt.nlevelmax.and.(.not.static.or.(nstep_coarse_old.eq.nstep_coarse.and.restart_remap)))then
      do ilevel=levelmin-1,1,-1
        ! Hydro book-keeping
        if(hydro)then
          call upload_fine(ilevel)
#ifdef SOLVERmhd
          do ivar=1,nvar+3
#else
          do ivar=1,nvar
#endif
            call make_virtual_fine_dp(uold(1,ivar),ilevel)
#ifdef SOLVERmhd
          end do
#else
          end do
#endif
          if(momentum_feedback>0)call make_virtual_fine_dp(pstarold(1),ilevel)
          if(strict_equilibrium>0)call make_virtual_fine_dp(rho_eq(1),ilevel)
          if(strict_equilibrium>0)call make_virtual_fine_dp(p_eq(1),ilevel)
          if(simple_boundary)call make_boundary_hydro(ilevel)
        end if
#ifdef RT
        ! Radiation book-keeping
        if(rt)then
          call rt_upload_fine(ilevel)
          do ivar=1,nrtvar
            call make_virtual_fine_dp(rtuold(1,ivar),ilevel)
          end do
          if(simple_boundary)call rt_make_boundary_hydro(ilevel)
        end if
#endif
        ! Gravity book-keeping
        if(poisson)then
          call make_virtual_fine_dp(phi(1),ilevel)
          do idim=1,ndim
            call make_virtual_fine_dp(f(1,idim),ilevel)
          end do
        end if
      end do

      ! Build refinement map
      do ilevel=levelmin-1,1,-1
        call flag_fine(ilevel,2)
      end do
      call flag_coarse
    endif

    ! New coarse time-step
    nstep_coarse=nstep_coarse+1

#ifndef WITHOUTMPI
    tt2=MPI_WTIME()
    if(mod(nstep_coarse,ncontrol)==0)then
      call getmem(real_mem)
      call MPI_ALLREDUCE(real_mem,real_mem_tot,1,MPI_REAL,MPI_MAX,MPI_COMM_WORLD,info)
      if(myid==1)then
        if (tot_pt==0) muspt=0 ! dont count first timestep
        n_step = int(numbtot(1,levelmin),kind=8)*twotondim
        do ilevel=levelmin+1,nlevelmax
          ! TO MODIFIED 2026-12-09: the steps actually taken (was product(nsubcycle(levelmin:ilevel-1)); the same
          ! unless dynamic_subcycle)
          n_step = n_step + int(numbtot(1,ilevel),kind=8)*nstep_level(ilevel)*(twotondim-1)
        enddo
        muspt_this_step = (tt2-tt1)*1e6/n_step*ncpu
        muspt = muspt + muspt_this_step
        tot_pt = tot_pt + 1
        write(*,'(a,f8.2,a,f12.2,a,f12.2,a)')' Time elapsed since last coarse step:', &
        & tt2-tt1,' s',muspt_this_step,' mus/pt',muspt/max(tot_pt,1),' mus/pt (av)'
        ! TO ADDED 2026-12-09 (dynamic_subcycle): steps each level took in this coarse step, levelmin first
        ! (product of nsubcycle when no level was taken in one step)
        if(dynamic_subcycle)then
          do ilevel=nlevelmax,levelmin,-1
            if(nstep_level(ilevel)>0)exit
          end do
          write(*,'(a,i3,a,i3,a,*(1x,i0))')' Steps per level',levelmin,' -',ilevel,':',nstep_level(levelmin:ilevel)
        end if
        call writemem(real_mem_tot)
        write(*,*)'Total running time:', NINT((tt2-tstart)*100.0)*0.01,'s'
      endif
#ifdef RT
      ! timer_sf_wait: cells that needed many cooling substeps in this coarse step (rt_cooling_module.f90)
      if(timer_sf_wait)call cool_diag_report
#endif
      if(timer_sf_wait)call dt_diag_report   ! dt limit diagnostic (courant_fine.f90)
      if(timer_ranks_every>0)then
        if(mod(nstep_coarse,timer_ranks_every)==0)then
          call timer_ranks_filename(nstep_coarse,timer_ranks_file)
          call output_timer_ranks(timer_ranks_file)
        end if
      end if
      if(restart_hrs.gt.0.d0) then
        restart_sec = restart_hrs*3600  ! Convert from hours to seconds
        if(restart_sec.lt.tt2-trestart_wall) then
          output_now=.true.
          if(myid==1) write(*,*) 'Dumping restart files'
          trestart_wall = tt2
        endif
      endif
      if(walltime_hrs.gt.0d0) then
        wallsec = walltime_hrs*3600     ! Convert from hours to seconds
        dumpsec = minutes_dump*60       ! Convert minutes before end to seconds
        if(wallsec-dumpsec.lt.tt2-tstart) then
          output_now=.true.
          finish_run=.true.
          if(myid==1) write(*,*) 'Dumping snapshot before walltime runs out'
          ! Now set walltime to a negative number so we don't keep printing outputs
          walltime_hrs = -1d0
        endif
      endif
    endif
#endif

  end do

999 format(' Level ',I2,' has ',I10,' grids (',3(I8,','),')')

end subroutine adaptive_loop
