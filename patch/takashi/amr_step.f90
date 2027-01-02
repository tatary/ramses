recursive subroutine amr_step(ilevel,icount)
  use sn_energy_reservoir, only: prepare_sn_reservoir !FG feedback (merge_ks)
  use output_analysis, only: output_analysis_data, save_phi_sync_for_output !ugvtk (merge_ks)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use tracer_utils, only: reset_tracer_move_flag
#ifdef RT
  use rt_hydro_commons
  use SED_module
  use UV_module
  use coolrates_module, only: update_coolrates_tables
  use rt_cooling_module, only: update_UVrates
#endif
  use sink_feedback_parameters, only: sn_feedback_sink
#if USE_TURB==1
  use turb_commons
#endif
  use mpi_mod
  implicit none
#ifndef WITHOUTMPI
  integer::mpi_err
#endif
  integer, intent(in)::ilevel,icount
  !-------------------------------------------------------------------!
  ! This routine is the adaptive-mesh/adaptive-time-step main driver. !
  ! Each routine is called using a specific order, don't change it,   !
  ! unless you check all consequences first.                          !
  !-------------------------------------------------------------------!
  integer::i,idim,ivar,icpu,j,iskip
  real(dp)::dt_req,sub_fac   ! dynamic_subcycle
  real(kind=8)::tp0            ! timer_sf_wait: 'poisson' split (pois_stat)
  real(dp)::wall_time
#ifdef SOLVERmhd
  logical::mhd_feedback_active_tot
#endif
  logical::ok_defrag,output_now_all
  logical,save::first_step=.true.
  logical,save::flg_phi_sync_for_output=.false. !ugvtk (merge_ks)

  if(numbtot(1,ilevel)==0)return

  if(verbose)write(*,999)icount,ilevel

  ! TO ADDED 2026-12-09: count the steps of each level in this coarse step (mus/pt in adaptive_loop)
  if(ilevel==levelmin)nstep_level=0
  nstep_level(ilevel)=nstep_level(ilevel)+1

  !ugvtk (merge_ks, patch/ks): save phi_sync_for_output only in the first cycle
  if(ilevel==levelmin) then
    flg_phi_sync_for_output = .true. ! reset flag
  else if (icount == 2) then
    flg_phi_sync_for_output = .false. ! not store until flag is reset
  end if

  !-------------------------------------------
  ! Make new refinements and update boundaries
  !-------------------------------------------
  call prepare_sn_reservoir(ilevel) !FG feedback (merge_ks): release pending SN heat before AMR changes and newdt_fine
  call timer('refine','start')
  if(levelmin.lt.nlevelmax .and.(.not.static.or.(nstep_coarse_old.eq.nstep_coarse.and.restart_remap)))then
    if(ilevel==levelmin.or.icount>1)then
      do i=ilevel,nlevelmax
        if(i>levelmin)then

          !--------------------------
          ! Build communicators
          !--------------------------
          ! separate timer label for build_comm and the exchanges of the whole state (TODO.md 2d-7);
          ! 'refine' is then refine_fine alone
          call timer('refine - comm','start')
          call build_comm(i)

          !--------------------------
          ! Update boundaries
          !--------------------------
          call make_virtual_fine_int(cpu_map(1),i)
          if(hydro)then
#ifdef SOLVERmhd
            call make_virtual_fine_dp_nv(uold,nvar+3,1,nvar+3,i)
#else
            call make_virtual_fine_dp_nv(uold,nvar,1,nvar,i)
#endif
            if(momentum_feedback>0)call make_virtual_fine_dp(pstarold(1),i)
            if(strict_equilibrium>0)call make_virtual_fine_dp(rho_eq(1),i)
            if(strict_equilibrium>0)call make_virtual_fine_dp(p_eq(1),i)
            if(simple_boundary)call make_boundary_hydro(i)
          end if
#ifdef RT
          if(rt)then
            call make_virtual_fine_dp_nv(rtuold,nrtvar,1,nrtvar,i)
            if(simple_boundary)call rt_make_boundary_hydro(i)
          end if
#endif
          if(poisson)then
            call make_virtual_fine_dp(phi(1),i)
            call make_virtual_fine_dp_nv(f,ndim,1,ndim,i)
            if(simple_boundary)call make_boundary_force(i)
          end if
        end if

        !--------------------------
        ! Refine grids
        !--------------------------
        call timer('refine','start')
        call refine_fine(i)
      end do
    end if
  end if

  !--------------------------
  ! Load balance
  !--------------------------
  call timer('load balance','start')
  ok_defrag=.false.
  if(levelmin.lt.nlevelmax)then
    if(ilevel==levelmin)then
      if(nremap>0)then
        ! Skip first load balance because it has been performed before file dump
        if(nrestart>0.and.first_step)then
          if(nrestart.eq.nrestart_quad) restart_remap=.true.
          if(restart_remap) then
            call load_balance
            call defrag
            ok_defrag=.true.
          endif
          first_step=.false.
        else if(nrestart<0.and.first_step)then
          if(nrestart.eq.nrestart_quad) restart_remap=.true.
          if(restart_remap) then
            call load_balance
            call defrag
            ok_defrag=.true.
          endif
          first_step=.false.
        else
          if(MOD(nstep_coarse,nremap)==0)then
            call load_balance
            call defrag
            ok_defrag=.true.
          endif
        end if
      end if
    endif
  end if

  !-----------------
  ! Update sink cloud particle properties
  !-----------------
#if NDIM==3
  call timer('sinks','start')
  if(sink)then
    if(sf_fg)then
      call update_cloud_fg(ilevel) ! FG sink (sink_particle_fg.f90)
    else
      call update_cloud(ilevel)
    end if
  end if
#endif
  !-----------------
  ! Particle leakage
  !-----------------
  call timer('particles','start')
  if(pic)call make_tree_fine(ilevel)

  !------------------------
  ! Output results to files
  !------------------------
  if(ilevel==levelmin)then

#ifdef WITHOUTMPI
    output_now_all = output_now
#else
    ! check if any of the processes received a signal for output
    call MPI_BARRIER(MPI_COMM_WORLD,mpi_err)
    call MPI_ALLREDUCE(output_now,output_now_all,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,mpi_err)
#endif
    output_now = .false.
    ! dtexpout_Myr (merge_ks): outputs every dtexpout_Myr of proper time; texpout_next is computed
    ! from the current texp on the first call (also after a restart, so no extra restart record)
    if(dtexpout_Myr>0d0.and.texpout_next==HUGE(1.0D0))call set_texpout_next
    if(mod(nstep_coarse,foutput)==0.or.aexp>=aout(iout).or.t>=tout(iout) &
    &.or.aexp>=aout_next.or.t>=tout_next.or.texp>=texpout_next)then
      call timer('io','start')
      if(.not.ok_defrag)then
        call defrag
      endif

      ! Run the clumpfinder, (produce output, don't keep arrays alive on output)
      ! CAREFUL: create_output is used to destinguish between the case where
      ! the clumpfinder is called from create_sink or directly from amr_step.
#if NDIM==3
      if(clumpfind .and. ndim==3) call clump_finder(.true.,.false.)
#endif

      call dump_all
    endif

    if (output_now_all.EQV..true.) then
      ! output the restart file
      call timer('io','start')
      if(.not.ok_defrag)then
        call defrag
      endif

      call dump_restart

      if (finish_run) then
        ! Stop here, right after the walltime-triggered restart dump. The upstream trick
        ! (tout(iout)=t, aout(iout)=aexp) only ends the run when iout==noutput: with a later
        ! output still pending (e.g. aout + aend) it wrote one extra output_XXXXX at the next
        ! coarse step and then kept running until the job was killed.
        if(myid==1)write(*,*)'Stopping after the walltime restart dump'
        call clean_end
      endif
    endif

    ! Dump lightcone
    if(lightcone .and. ndim==3) call output_cone()

    ! FG sink: acc_rate accumulates the mass accreted over the coarse step (grow_sink_fg) and is
    ! normalised in create_sink_fg; reset after the outputs (patch/ks: must be done after dump_all)
    if(sink.and.sf_fg)acc_rate=0d0

  endif

  !ugvtk (merge_ks, patch/ks): output around the star idp_ugvtk / SFCs at given ages (acts at the finest level only)
  if(ugvtk) call output_analysis_data(ilevel)

  !----------------------------
  ! Output frame to movie dump (without synced levels)
  !----------------------------
  if(movie) then
    if(imov.le.imovout)then
      if(aexp>=amovout(imov).or.t>=tmovout(imov))then
        call timer('movie','start')
        call output_frame()
      endif
    endif
  end if

  !-----------------------------------------------------------
  ! Put here all stuffs that are done only at coarse time step
  !-----------------------------------------------------------
  if(ilevel==levelmin)then
    !----------------------------------------------------
    ! Kinetic feedback from giant molecular clouds
    !----------------------------------------------------
    call timer('feedback','start')
    if(hydro.and.star.and.eta_sn>0.and.f_w>0)call kinetic_feedback

  endif

  !----------------------------------------------------
  ! Feedback on sink particles
  !----------------------------------------------------
  if(stellar) then
    call make_stellar_from_sinks
  endif
  if (sn_feedback_sink) then
    call make_sn_stellar
  endif

  !--------------------
  ! Poisson source term
  !--------------------
  if(poisson)then
    ! timer_sf_wait (2026-12-17): 'poisson' is split into 'poisson - save phi', '- synchro', '- mg', '- cg'
    ! (poisson_solve_level), '- force', '- ghost'; per level in pois_stat (poisson_timer_output)
    if(timer_sf_wait)then
      call timer('poisson - save phi','start')
    else
      call timer('poisson','start')
    end if
    tp0=wall_time()
    !save old potential for time-extrapolation at level boundaries
    call save_phi_old(ilevel)
    pois_stat(7,ilevel)=pois_stat(7,ilevel)+wall_time()-tp0
    call timer('rho','start')
    call rho_fine(ilevel,icount)
  endif

  !-------------------------------------------
  ! Sort particles between ilevel and ilevel+1
  !-------------------------------------------
  if(pic)then
    ! Remove particles to finer levels
    call timer('particles','start')
    call kill_tree_fine(ilevel)
    ! Update boundary conditions for remaining particles
    call virtual_tree_fine(ilevel)
  end if

  !---------------
  ! Gravity update
  !---------------
  if(poisson)then
    if(timer_sf_wait)then
      call timer('poisson - synchro','start')
    else
      call timer('poisson','start')
    end if
    tp0=wall_time()

    ! Remove gravity source term with half time step and old force
    if(hydro)then
      call synchro_hydro_fine(ilevel,-0.5*dtnew(ilevel),1)
    endif
    pois_stat(7,ilevel)=pois_stat(7,ilevel)+wall_time()-tp0

    ! Compute gravitational potential
    ! Multigrid or CG, by cg_levelmin or automatically (cg_auto): poisson_auto.f90
    call poisson_solve_level(ilevel,icount)
    !when there is no old potential...
    if (nstep==0)call save_phi_old(ilevel)

    !ugvtk (merge_ks, patch/ks): save phi at the first cycle of all levels
    if (ugvtk .and. flg_phi_sync_for_output) call save_phi_sync_for_output(ilevel)

    ! Compute gravitational acceleration
    if(timer_sf_wait)call timer('poisson - force','start')
    tp0=wall_time()
    call force_fine(ilevel,icount)
    pois_stat(5,ilevel)=pois_stat(5,ilevel)+wall_time()-tp0; pois_stat(6,ilevel)=pois_stat(6,ilevel)+1d0

    ! Synchronize remaining particles for gravity
    if(pic)then
      call timer('particles','start')
      if(static_dm.or.static_stars)then
        call synchro_fine_static(ilevel)
      else
        call synchro_fine(ilevel)
      end if
    end if

    if(hydro)then
      if(timer_sf_wait)then
        call timer('poisson - synchro','start')
      else
        call timer('poisson','start')
      end if
      tp0=wall_time()

      ! Add gravity source term with half time step and new force
      call synchro_hydro_fine(ilevel,+0.5*dtnew(ilevel),1)

      ! Update boundaries
      if(timer_sf_wait)call timer('poisson - ghost','start')
#ifdef SOLVERmhd
      call make_virtual_fine_dp_nv(uold,nvar+3,1,nvar+3,ilevel)
#else
      call make_virtual_fine_dp_nv(uold,nvar,1,nvar,ilevel)
#endif
      if(simple_boundary)call make_boundary_hydro(ilevel)
      pois_stat(7,ilevel)=pois_stat(7,ilevel)+wall_time()-tp0

      ! Compute Bondi-Hoyle accretion parameters
#if NDIM==3
      call timer('sinks','start')
      if(sink.and.hydro)then
        if(sf_fg)then
          call collect_acczone_avg_fg(ilevel)
        else
          call collect_acczone_avg(ilevel)
        end if
      end if
#endif
    end if
  end if

#ifdef RT
  ! Turn on RT in case of rt_stars and first stars just created:
  ! Update photon packages according to star particles and sink particles
  call timer('radiative transfer','start')
  if(rt .and. rt_star) call update_star_RT_feedback(ilevel)
#if NDIM==3
  if(rt .and. rt_sink) call update_sink_RT_feedback
#endif
#endif

#if USE_TURB==1
  ! Compute turbulent forcing
  call timer('turb','start')
  if (turb .and. turb_type/=3) then
    ! Calculate turbulent acceleration on each cell in this level
    call calc_turb_forcing(ilevel)
  end if
#endif

  !----------------------
  ! Compute new time step
  !----------------------
  call timer('courant','start')
  call newdt_fine(ilevel)
  dt_own(ilevel)=dtnew(ilevel)   ! TO ADDED 2026-12-09 (dynamic_subcycle): what this level needs by itself
  if(ilevel>levelmin)then
    dtnew(ilevel)=MIN(dtnew(ilevel-1)/real(nsub_now(ilevel-1)),dtnew(ilevel))
  end if
  ! TO ADDED 2027-01-02 (dt limit diagnostic, timer_sf_wait only; docs/dt_limit_diag.md): steps of this level, the
  ! steps that use the level's own limit (not the one handed down from the coarser level) by condition, and the
  ! shortest of those steps
  if(timer_sf_wait)then
    dtd_n(ilevel)=dtd_n(ilevel)+1
    if(dt_own(ilevel)<=dtnew(ilevel))then
      dtd_bind(dtd_lastcat(ilevel),ilevel)=dtd_bind(dtd_lastcat(ilevel),ilevel)+1
      if(dt_own(ilevel)<dtd_min(ilevel))then
        dtd_min(ilevel)=dt_own(ilevel)
        dtd_mincat(ilevel)=dtd_lastcat(ilevel)
        dtd_minstep(ilevel)=nstep
        if(dtd_lastcat(ilevel)==dtd_ncat.and.dtd_cand_ok(ilevel))dtd_cell(:,ilevel)=dtd_cand(:,ilevel)
      end if
    end if
  end if

  ! Set unew equal to uold
  call timer('hydro - set unew','start')
  if(hydro)call set_unew(ilevel)

#ifdef RT
  ! Set rtunew equal to rtuold
  call timer('radiative transfer','start')
  if(rt)call rt_set_unew(ilevel)
#endif

  !---------------------------
  ! Recursive call to amr_step
  !---------------------------
  if(ilevel<nlevelmax)then
    ! TO ADDED 2026-12-09 (dynamic_subcycle): a finer level i can run 2**n times per step of level ilevel+1 (n =
    ! number of levels with nsubcycle=2 in between), so ilevel+1 has to step at most at dt_req = min_i 2**n*dt_own(i).
    ! If the step of this level is already that short, one step of ilevel+1 is enough. dt_own is the value of the
    ! previous step of each level; the fresh newdt_fine still limits every level (and shortens this step, as
    ! always), so a stale value costs efficiency, not stability.
    nsub_now(ilevel)=nsubcycle(ilevel)
    if(dynamic_subcycle.and.nsubcycle(ilevel)==2.and.numbtot(1,ilevel+1)>0)then
      dt_req=huge(1.0_dp)
      sub_fac=1.0_dp
      do i=ilevel+1,nlevelmax
        if(numbtot(1,i)==0)exit
        dt_req=min(dt_req,sub_fac*dt_own(i))   ! dt_own=0 (level not stepped yet) keeps nsubcycle
        sub_fac=sub_fac*nsubcycle(i)
      end do
      if(dtnew(ilevel)<=dt_req)nsub_now(ilevel)=1
    end if
    if(numbtot(1,ilevel+1)>0)then
      if(nsub_now(ilevel)==2)then
        call amr_step(ilevel+1,1)
        call amr_step(ilevel+1,2)
      else
        call amr_step(ilevel+1,1)
      endif
    else
      ! Otherwise, update time and finer level time-step
      dtold(ilevel+1)=dtnew(ilevel)/dble(nsubcycle(ilevel))
      dtnew(ilevel+1)=dtnew(ilevel)/dble(nsubcycle(ilevel))
      call update_time(ilevel)
#if NDIM==3
      if(sink)then
        if(sf_fg)then
          call update_sink_fg(ilevel)
        else
          call update_sink(ilevel)
        end if
      end if
#endif
    end if
  else
    call update_time(ilevel)
#if NDIM==3
    if(sink)then
      if(sf_fg)then
        call update_sink_fg(ilevel)
      else
        call update_sink(ilevel)
      end if
    end if
#endif
  end if

  ! Thermal feedback from stars
#if NDIM==3
  call timer('feedback','start')
  !------------------------------------------------------------------------
  ! Added by Mizuki Ono (2026/06/25): magnetic loop injection in thermal_feedback
  ! writes B into unew of neighbouring cells, which may be virtual boundary
  ! cells. Reverse-communicate them and zero the virtual copies so that the
  ! field is not added twice.
  !------------------------------------------------------------------------
  if(hydro.and.star.and.eta_sn>0)then
#ifdef SOLVERmhd
    mhd_feedback_active = .false.
#endif
    call thermal_feedback(ilevel)
#ifdef SOLVERmhd
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(mhd_feedback_active,mhd_feedback_active_tot,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,mpi_err)
#else
    mhd_feedback_active_tot = mhd_feedback_active
#endif
    if (mhd_feedback_active_tot) then
      call make_virtual_reverse_dp(unew(1,6),ilevel)
      call make_virtual_reverse_dp(unew(1,7),ilevel)
      call make_virtual_reverse_dp(unew(1,8),ilevel)
      call make_virtual_reverse_dp(unew(1,nvar+1),ilevel)
      call make_virtual_reverse_dp(unew(1,nvar+2),ilevel)
      call make_virtual_reverse_dp(unew(1,nvar+3),ilevel)
      ! Reset magnetic field to 0 for virtual boundary cells to avoid double addition
      do icpu=1,ncpu
        do j=1,twotondim
          iskip=ncoarse+(j-1)*ngridmax
          if (reception(icpu,ilevel)%ngrid > 0) then
#ifdef LIGHT_MPI_COMM
            if (associated(reception(icpu,ilevel)%pcomm)) then
              if (associated(reception(icpu,ilevel)%pcomm%igrid)) then
                do i=1,reception(icpu,ilevel)%ngrid
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,6)=0.0
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,7)=0.0
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,8)=0.0
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,nvar+1)=0.0
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,nvar+2)=0.0
                  unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,nvar+3)=0.0
                end do
              end if
            end if
#else
            if (associated(reception(icpu,ilevel)%igrid)) then
              do i=1,reception(icpu,ilevel)%ngrid
                unew(reception(icpu,ilevel)%igrid(i)+iskip,6)=0.0
                unew(reception(icpu,ilevel)%igrid(i)+iskip,7)=0.0
                unew(reception(icpu,ilevel)%igrid(i)+iskip,8)=0.0
                unew(reception(icpu,ilevel)%igrid(i)+iskip,nvar+1)=0.0
                unew(reception(icpu,ilevel)%igrid(i)+iskip,nvar+2)=0.0
                unew(reception(icpu,ilevel)%igrid(i)+iskip,nvar+3)=0.0
              end do
            end if
#endif
          end if
        end do
      end do
    end if
#endif
  end if
#endif

  ! Density threshold or Bondi accretion onto sink particle
#if NDIM==3
  if(sink.and.hydro)then
    call timer('sinks','start')
    if(sf_fg)then
      call grow_sink_fg(ilevel,.false.)
    else
      call grow_sink(ilevel,.false.)
    end if
  end if
#endif
  !-----------
  ! Hydro step
  !-----------
  if((hydro).and.(.not.static_gas))then

    ! Start the reverse update of the boundaries (virtual cells -> owner)
    ! before the hydro solver: godunov_fine only modifies the active cells
    ! of level ilevel and the coarser neighbour cells, never the virtual
    ! cells of level ilevel, so the communication overlaps with the solver.
    ! The received contributions are added after the solver, exactly as
    ! in the blocking version.
    call timer('hydro - rev ghostzones','start')
#ifdef SOLVERmhd
    call make_virtual_reverse_dp_start(unew,nvar+3,1,nvar+3,1,ilevel,1)
#else
    call make_virtual_reverse_dp_start(unew,nvar,1,nvar,1,ilevel,1)
#endif

    ! Hyperbolic solver
    call timer('hydro - godunov','start')
    call godunov_fine(ilevel)

    ! Complete the reverse update of the boundaries
    call timer('hydro - rev ghostzones','start')
#ifdef SOLVERmhd
    call make_virtual_reverse_dp_end(unew,nvar+3,1,nvar+3,1,ilevel,1)
#else
    call make_virtual_reverse_dp_end(unew,nvar,1,nvar,1,ilevel,1)
#endif
    ! MC Tracer
    ! Communicate fluxes accross boundaries
    if(MC_tracer)then
      call timer('tracer','start')
      do ivar=1,twondim
        call make_virtual_reverse_dp(fluxes(1,ivar),ilevel-1)
        call make_virtual_fine_dp(fluxes(1,ivar),ilevel-1)
      end do
    end if

    if(momentum_feedback>0)then
      call make_virtual_reverse_dp(pstarnew(1),ilevel)
    endif
    if(pressure_fix)then
      call make_virtual_reverse_dp(enew(1),ilevel)
      call make_virtual_reverse_dp(divu(1),ilevel)
    endif

    ! Set uold equal to unew
    call timer('hydro - set uold','start')
    call set_uold(ilevel)

    ! Add gravity source term with half time step and old force
    ! in order to complete the time step
    if(timer_sf_wait.and.poisson)then
      call timer('poisson - synchro','start')
    else
      call timer('poisson','start')
    end if
    tp0=wall_time()
    if(poisson)call synchro_hydro_fine(ilevel,+0.5*dtnew(ilevel),1)
    if(poisson)pois_stat(7,ilevel)=pois_stat(7,ilevel)+wall_time()-tp0

#if USE_TURB==1
    ! Compute turbulent forcing
    call timer('turb','start')
    if (turb .AND. turb_type/=3) then
      ! Euler step, adding turbulent acceleration
      call synchro_hydro_fine(ilevel,dtnew(ilevel),2)
    end if
#endif

    ! Restriction operator
    call timer('hydro upload fine','start')
    call upload_fine(ilevel)

  endif

  !---------------------
  ! Do RT/Chemistry step
  !---------------------
#ifdef RT
  if(rt .and. rt_advect) then
    call timer('radiative transfer','start')
    call rt_step(ilevel)
  else
    ! Still need a chemistry call if RT is defined but not
    ! actually doing radiative transfer (i.e. rt==false):
    call timer('cooling','start')
    if(hydro .and. (neq_chem.or.cooling.or.T2_star>0.0.or.barotropic_eos))call cooling_fine(ilevel)
  endif
  ! Regular updates and book-keeping:
  if(ilevel==levelmin) then
    call timer('radiative transfer','start')
    if(cosmo) call update_rt_c
    if(cosmo .and. haardt_madau) call update_UVrates(aexp)
    if(cosmo .and. rt_isDiffuseUVsrc) call update_UVsrc
    call timer('cooling','start')
    if(cosmo) call update_coolrates_tables(dble(aexp))
    call timer('radiative transfer','start')
    if(ilevel==levelmin) call output_rt_stats
  endif
#else
  call timer('cooling','start')
  if((hydro).and.(.not.static_gas)) then
    if(neq_chem.or.cooling.or.T2_star>0.0.or.barotropic_eos)call cooling_fine(ilevel)
  endif
#endif

#if NDIM==3
  ! Density and momentum for star_formation: start the owner -> virtual
  ! exchange here if rt_step did not (star_formation completes it).
  ! (sf_fg: star_formation_fg acts at nlevelmax only and completes it there)
  if(hydro.and.star.and.(.not.static_gas).and.((.not.sf_fg).or.ilevel==nlevelmax))then
     if(.not.async_fwd(1)%active)then
        call timer('hydro - ghostzones','start')
#ifdef SOLVERmhd
        call make_virtual_fine_dp_start(uold,nvar+3,1,4,ilevel,1)
#else
        call make_virtual_fine_dp_start(uold,nvar,1,4,ilevel,1)
#endif
     end if
  end if
#endif

  !---------------
  ! Move particles
  !---------------
  if(pic)then
    call timer('particles','start')
    if(static_dm.or.static_stars)then
      call move_fine_static(ilevel) ! Only remaining particles
    else
      call move_fine(ilevel) ! Only remaining particles
    end if
  end if

  !----------------------------------
  ! Star formation in leaf cells only
  !----------------------------------
#if NDIM==3
  call timer('star formation','start')
  if(hydro.and.star.and.(.not.static_gas))then
    if(sf_fg)then
#ifdef RT
      call star_formation_fg(ilevel)   ! patch/ks star formation (Pop II / Pop III / SFC), merge_ks
#endif
    else
      call star_formation(ilevel)
    end if
  end if
  if(timer_sf_wait.and.sf_fg)call timer('sf - after','start') ! diagnostic (see star_formation_fg)
#endif
  !---------------------------------------
  ! Update physical and virtual boundaries
  !---------------------------------------
  if((hydro).and.(.not.static_gas))then
    call timer('hydro - ghostzones','start')
#ifdef SOLVERmhd
    call make_virtual_fine_dp_nv(uold,nvar+3,1,nvar+3,ilevel)
#else
    call make_virtual_fine_dp_nv(uold,nvar,1,nvar,ilevel)
#endif
    if(momentum_feedback>0)call make_virtual_fine_dp(pstarold(1),ilevel)
    if(strict_equilibrium>0)call make_virtual_fine_dp(rho_eq(1),ilevel)
    if(strict_equilibrium>0)call make_virtual_fine_dp(p_eq(1),ilevel)
    if(simple_boundary)call make_boundary_hydro(ilevel)
  endif

#ifdef SOLVERmhd
  ! Magnetic diffusion step
  if((hydro).and.(.not.static_gas))then
    if(eta_mag>0d0.and.ilevel==levelmin)then
      call timer('hydro - diffusion','start')
      call diffusion
    endif
  end if
#endif

  !-----------------------
  ! Compute refinement map
  !-----------------------
  call timer('flag','start')
  if(.not.static.or.(nstep_coarse_old.eq.nstep_coarse.and.restart_remap)) call flag_fine(ilevel,icount)

  !----------------------------
  ! Merge finer level particles
  !----------------------------
  call timer('particles','start')
  if(pic)call merge_tree_fine(ilevel)

  !---------------
  ! Radiation step
  !---------------
#ifdef ATON
  if(aton.and.ilevel==levelmin)then
    call timer('aton','start')
    call rad_step(dtnew(ilevel))
  endif
#endif

  if(sink)then
    call timer('sinks','start')
    !-------------------------------
    ! Update coarser level sink velocity
    !-------------------------------
    if(ilevel>levelmin)then
      vsold(1:nsink,1:ndim,ilevel-1)=vsnew(1:nsink,1:ndim,ilevel-1)
      if(nsub_now(ilevel-1)==1)vsnew(1:nsink,1:ndim,ilevel-1)=vsnew(1:nsink,1:ndim,ilevel)
      if(icount==2)vsnew(1:nsink,1:ndim,ilevel-1)= &
        (vsold(1:nsink,1:ndim,ilevel)*dtold(ilevel)+vsnew(1:nsink,1:ndim,ilevel)*dtnew(ilevel))/ &
        (dtold(ilevel)+dtnew(ilevel))
    end if
    !---------------
    ! Sink production
    !---------------
#if NDIM==3
    if(ilevel==levelmin)then
      ! separate label: create_sink(_fg) runs once per coarse step and sweeps all levels (particle trees, accretion
      ! zones, upload + ghost exchange of all variables); 'sinks' is then the per-level-step part
      call timer('sinks - create','start')
      if(sf_fg)then
        call create_sink_fg
      else
        call create_sink
      end if
    end if
#endif
  end if

  !-------------------------------
  ! Update coarser level time-step
  !-------------------------------
  if(ilevel>levelmin)then
    if(nsub_now(ilevel-1)==1)dtnew(ilevel-1)=dtnew(ilevel)
    if(icount==2)dtnew(ilevel-1)=dtold(ilevel)+dtnew(ilevel)
  end if

  ! Reset move flag flag
  if(MC_tracer) then
    call timer('tracer','start')
    ! Decrease the move flag by 1
    call reset_tracer_move_flag(ilevel)
  end if

999 format(' Entering amr_step(',i1,') for level',i2)

end subroutine amr_step

!##########################################################################
!##########################################################################
!##########################################################################
!##########################################################################

#ifdef RT
subroutine rt_step(ilevel)
  use amr_parameters, only: dp, hydro, star, static_gas
  use amr_commons,    only: levelmin, t, dtnew, myid
  use hydro_parameters, only: nvar
  use hydro_commons,  only: uold
  use rt_cooling_module, only: update_UVrates
  use rt_hydro_commons
  use UV_module
  use SED_module,     only: star_RT_feedback
  use mpi_mod
  implicit none
  integer, intent(in) :: ilevel

!--------------------------------------------------------------------------
!  Radiative transfer and chemistry step. Either do one step on ilevel,
!  with radiation field updates in coarser level neighbours, or, if
!  rt_nsubsteps>1, do many substeps in ilevel only, using Dirichlet
!  boundary conditions for the level boundaries.
!--------------------------------------------------------------------------

  real(dp) :: dt_hydro, t_left, dt_rt, t_save
  integer  :: i_substep, ivar
  logical  :: last_sub

  dt_hydro = dtnew(ilevel)                   ! Store hydro timestep length
  t_left = dt_hydro
  ! We shift the time backwards one hydro-dt, to get evolution of stellar
  ! ages within the hydro timestep, in the case of rt subcycling:
  t_save=t ; t=t-t_left

  i_substep = 0
  do while (t_left > 0)                      !                RT sub-cycle
    i_substep = i_substep + 1
    call timer('rt - courant','start')
    call get_rt_courant_coarse(dt_rt)
    ! Temporarily change timestep length to rt step:
    dtnew(ilevel) = MIN(t_left, dt_rt/2**(ilevel-levelmin))
    t = t + dtnew(ilevel) ! Shift the time forwards one dt_rt
    last_sub = (dtnew(ilevel) >= t_left)   ! last RT subcycle of this hydro step

    ! If (myid==1) write(*,900) dt_hydro, dtnew(ilevel), i_substep, ilevel
    call timer('rt - set unew','start')
    if (i_substep > 1) call rt_set_unew(ilevel)

    call timer('rt - star feedback','start')
    if(rt_star) call star_RT_feedback(ilevel,dtnew(ilevel))
#if NDIM==3
    if(rt_sink) call sink_RT_feedback(ilevel,dtnew(ilevel))
#endif

    ! Start the reverse update of the boundaries before the solver
    ! (rt_godunov_fine and add_rt_sources never modify the virtual cells
    ! of level ilevel), complete it after: the communication overlaps
    ! with the solver. Only the photon densities iGroups(1:nGroups) can
    ! be non-zero in the virtual cells (star_RT_feedback adds to them;
    ! rt_set_unew zeroes everything), so only those are exchanged.
    call timer('rt - rev ghostzones','start')
    call make_virtual_reverse_dp_start(rtunew,nrtvar,1,iGroups(nGroups),ndim+1,ilevel,2)

    ! Hyperbolic solver
    call timer('rt - godunov','start')
    if(rt_advect) call rt_godunov_fine(ilevel,dtnew(ilevel))

    call timer('rt - sources','start')
    call add_rt_sources(ilevel,dtnew(ilevel))

    ! Complete the reverse update of the boundaries
    call timer('rt - rev ghostzones','start')
    call make_virtual_reverse_dp_end(rtunew,nrtvar,1,iGroups(nGroups),ndim+1,ilevel,2)

    ! Set rtuold equal to rtunew
    call timer('rt - set uold','start')
    call rt_set_uold(ilevel)

    ! Cooling, then update the virtual copies of rtuold. The grids that
    ! other cpus need (emission grids) are cooled first, their values are
    ! sent, and the remaining grids are cooled while the messages are in
    ! flight (cooling touches only the cells of its own grids).
    call timer('cooling','start')
    if(neq_chem.or.cooling.or.T2_star>0.0.or.barotropic_eos)call cooling_fine_part(ilevel,1)
    call timer('rt - ghostzones','start')
    call make_virtual_fine_dp_start(rtuold,nrtvar,1,nrtvar,ilevel,2)
#if NDIM==3
    ! After the last subcycle, uold of these grids is final: also start
    ! sending density and momentum to the virtual copies for
    ! star_formation, which completes the exchange (slot 1) itself.
    if(last_sub .and. hydro .and. star .and. (.not.static_gas) .and. ((.not.sf_fg).or.ilevel==nlevelmax))then
#ifdef SOLVERmhd
       call make_virtual_fine_dp_start(uold,nvar+3,1,4,ilevel,1)
#else
       call make_virtual_fine_dp_start(uold,nvar,1,4,ilevel,1)
#endif
    end if
#endif
    call timer('cooling','start')
    if(neq_chem.or.cooling.or.T2_star>0.0.or.barotropic_eos)call cooling_fine_part(ilevel,2)
    call timer('rt - ghostzones','start')
    call make_virtual_fine_dp_end(rtuold,nrtvar,1,nrtvar,ilevel,2)
    if(simple_boundary)call rt_make_boundary_hydro(ilevel)

    t_left = t_left - dtnew(ilevel)
  end do                                   !          End RT subcycle loop
  call timer('rt - upload fine','start')
  dtnew(ilevel) = dt_hydro                 ! Restore hydro timestep length
  t = t_save       ! Restore original time (otherwise tiny roundoff error)

  ! Restriction operator to update coarser level split cells
  call rt_upload_fine(ilevel)
  call timer('radiative transfer','start')

  if (myid==1 .and. rt_nsubcycle .gt. 1) write(*,901) ilevel, i_substep

  !900 format (' dt_hydro=', 1pe12.3, ' dt_rt=', 1pe12.3, ' i_sub=', I5, ' level=', I5)
901 format (' Performed level', I3, ' RT-step with ', I5, ' subcycles')

end subroutine rt_step
#endif
