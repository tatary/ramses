! merge_ks (2026-11-13): ported from patch/ks (use mpi_mod). Hooks: amr_step (prepare), refine_utils
! (refine/coarsen/ghosts), load_balance (ghosts, defrag reorder), init_hydro/output_hydro (checkpoint
! trailer), feedback (deposit). ivar_coolstop/fcool_stop live in amr_parameters here.
! TO ADDED: Pending SN thermal energy, separate from advected hydro variables.
module sn_energy_reservoir
  use amr_commons
  use hydro_commons
  use sn_sphere_stats, only: sn_radius_choice
  use sn_feedback_radius, only: sn_radius_periodic_axes
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: sn_pending, sn_pending_coolstop, init_sn_reservoir, deposit_sn_reservoir, apply_sn_reservoir
  public :: prepare_sn_reservoir, refine_sn_reservoir, coarsen_sn_reservoir
  public :: reorder_sn_reservoir, write_sn_reservoir, read_sn_reservoir, virtual_sn_ejecta
  ! Physical energy [erg] per CODE cell volume. Only owned leaves enter the budget.
  ! Holding erg fixed avoids changing un-injected energy when aexp/units change.
  ! No pressure, cooling or advection until consumed.
  real(dp), allocatable :: sn_pending(:)
  ! TO ADDED: 0/1 request to set a timer when pending heat is applied; new events mark only their host.
  ! Stored as real for existing AMR/MPI field transfers. It is neither energy nor an advected timer.
  real(dp), allocatable :: sn_pending_coolstop(:)
  ! SN_ejecta_sphere (2026-12-12): pending ejecta that travel with the heat, in code units per code cell volume:
  ! column 1 mass density, 2 metal density, 3..ndim+2 momentum density. Allocated only with SN_ejecta_sphere.
  ! Code mass does not change with aexp; the kinetic energy of the ejecta is part of sn_pending [erg].
  integer, parameter :: nej=ndim+2
  ! wind_momentum (2026-12-21): ndim more columns, nej+1..nej+ndim, with the pending radial kick of the wind packets
  ! (momentum density). Unlike the ejecta momentum its kinetic energy is not in sn_pending: apply_sn_reservoir adds
  ! the change of the kinetic energy of the cell to the total energy, so the internal energy is untouched.
  real(dp), allocatable :: sn_pending_ej(:,:)
  ! TO ADDED: Globally identical conservative flag; no collective is needed.
  ! A scheduled levelmin subtree flush consumes every owned pending leaf.
  logical :: pending_possible=.false.
  ! merge_ks: diagnostics, released energy [erg] and cells since the last report (rank local)
  real(dp) :: released_erg=0.0_dp
  real(dp) :: released_ej(2)=0.0_dp ! SN_ejecta_sphere: released ejecta and metal mass [code units]
  real(dp) :: capped_kick=0.0_dp ! wind_momentum: part of the packet momentum removed by the velocity cap (kick_vmax) [code units]
  real(dp) :: deposited_kick=0.0_dp ! wind_momentum: radial momentum put into the reservoir, sum of |dp| per packet and cell [code units]
  integer :: released_cells=0
contains
  subroutine init_sn_reservoir()
    if(.not.SN_reservoir)return
    if(allocated(sn_pending))return
    allocate(sn_pending(ncoarse+twotondim*ngridmax))
    allocate(sn_pending_coolstop(size(sn_pending))) !TO ADDED
    sn_pending=0.0_dp
    sn_pending_coolstop=0.0_dp !TO ADDED
    if(wind_momentum)then
      allocate(sn_pending_ej(size(sn_pending),nej+ndim))
      sn_pending_ej=0.0_dp
    else if(SN_ejecta_sphere.or.wind_ejecta_sphere)then
      allocate(sn_pending_ej(size(sn_pending),nej))
      sn_pending_ej=0.0_dp
    endif
    pending_possible=.true.
  end subroutine init_sn_reservoir

  ! TO MODIFIED: All ranks supply the same event list/decisions and energies in ERG.
  ! Volume weighting gives selected cells the same energy-density increment. Only owners
  ! write the reservoir; no reverse ghost accumulation is needed.
  subroutine deposit_sn_reservoir(positions, energies, choices, coolstop, ejecta, kick, kick_vmax)
    real(dp), intent(in) :: positions(:,:), energies(:)
    type(sn_radius_choice), intent(in) :: choices(:)
    logical, intent(in), optional :: coolstop ! .false.: no cooling-stop request on the host (wind packets)
    ! SN_ejecta_sphere: (6,nevent) mass, metal mass, momentum(3) [code units] and kinetic energy [erg] of the
    ! ejecta of each event; they go to the cells that receive the energy, with the same volume weights
    real(dp), intent(in), optional :: ejecta(:,:)
    ! wind_momentum: radial momentum of each event [code units]; a cell of the sphere at distance r gets the momentum
    ! density kick/V_sphere * r/(0.75 R), pointing from the event to the cell centre. Nothing in a single cell.
    real(dp), intent(in), optional :: kick(:)
    ! 2026-12-28: largest velocity [code units] a packet may give to a cell (the wind speed 2E/p of the packet). The
    ! momentum density is the same in every cell at a given distance, so the velocity kick is dp/rho: a nearly empty
    ! cell (wind-blown cavity) would be accelerated far beyond the wind speed and shock-heated to ~1e9 K (hu_lv15_nofb
    ! rerun). The momentum density of a cell is limited to (rho of the cell + wind mass density) * kick_vmax; the rest
    ! of the packet momentum of that cell is dropped (capped_kick in the log).
    real(dp), intent(in), optional :: kick_vmax(:)
    logical :: set_coolstop
    real(dp) :: weight, rnorm, dpcell, dpcap, fcap
    real(dp) :: origin(ndim), extent(ndim), scale, dx, width, volume
    real(dp) :: offset(ndim), lower(ndim), center(ndim), point(ndim), distance(ndim)
    integer :: lev, ind, idim, ig, cell, event
    logical :: periodic(ndim), selected, host !TO MODIFIED
    set_coolstop=.true.
    if(present(coolstop))set_coolstop=coolstop
    call init_sn_reservoir()
    if(.not.allocated(sn_pending))return
    if(size(positions,1)/=ndim.or.size(positions,2)/=size(energies).or.size(choices)/=size(energies)) &
      call fail('event array extent mismatch')
    if(any(energies>0.0_dp))pending_possible=.true. !TO ADDED: Same global events on every rank.
    if(present(kick))then
      if(.not.allocated(sn_pending_ej))call fail('kick given without wind_momentum')
      if(size(sn_pending_ej,2)<nej+ndim)call fail('kick given without wind_momentum')
      if(size(kick)/=size(energies))call fail('kick array extent mismatch')
      if(.not.all(ieee_is_finite(kick)).or.any(kick<0.0_dp))call fail('invalid wind momentum')
      if(any(kick>0.0_dp))pending_possible=.true.
      if(present(kick_vmax))then
        if(size(kick_vmax)/=size(kick))call fail('kick_vmax array extent mismatch')
        if(.not.all(ieee_is_finite(kick_vmax)).or.any(kick_vmax<0.0_dp))call fail('invalid wind velocity cap')
      endif
    endif
    if(present(ejecta))then
      if(.not.allocated(sn_pending_ej))call fail('ejecta given without SN_ejecta_sphere or wind_ejecta_sphere')
      if(size(ejecta,1)/=nej+1.or.size(ejecta,2)/=size(energies))call fail('ejecta array extent mismatch')
      if(.not.all(ieee_is_finite(ejecta)).or.any(ejecta(1:2,:)<0.0_dp).or.any(ejecta(nej+1,:)<0.0_dp)) &
        call fail('invalid SN ejecta')
    endif
    periodic=sn_radius_periodic_axes()
    origin=real([icoarse_min,jcoarse_min,kcoarse_min],dp)
    extent=real([icoarse_max-icoarse_min+1,jcoarse_max-jcoarse_min+1,kcoarse_max-kcoarse_min+1],dp)
    scale=boxlen/extent(1)
    extent=extent*scale
    do lev=levelmin,nlevelmax
      dx=0.5_dp**lev
      width=dx*scale
      volume=width**ndim
      do ind=1,twotondim
        do idim=1,ndim
          offset(idim)=(real(ibits(ind-1,idim-1,1),dp)-1.0_dp)*dx
        enddo
        do ig=1,active(lev)%ngrid
          cell=ncoarse+(ind-1)*ngridmax+active(lev)%igrid(ig)
          if(son(cell)/=0)cycle
          lower=(xg(active(lev)%igrid(ig),:)+offset-origin)*scale
          center=(xg(active(lev)%igrid(ig),:)+(offset+dx/2.0_dp)-origin)*scale !TO ADDED: Match sphere selection arithmetic.
          do event=1,size(energies)
            if(energies(event)==0.0_dp)then
              if(.not.present(kick))cycle
              if(kick(event)==0.0_dp)cycle   ! wind_momentum: a packet has no energy but a kick (and maybe ejecta)
            endif
            if(.not.ieee_is_finite(energies(event)).or.energies(event)<0.0_dp)call fail('invalid SN energy')
            point=positions(:,event)
            ! TO ADDED: The host is the leaf containing the event, including periodic wrapping.
            do idim=1,ndim
              if(periodic(idim))point(idim)=modulo(point(idim),extent(idim))
            enddo
            host=all(point>=lower).and.all(point<lower+width)
            if(choices(event)%single_cell)then
              selected=host !TO MODIFIED
              if(selected)sn_pending(cell)=sn_pending(cell)+energies(event)/volume
              weight=1.0_dp/volume
            else
              distance=center-positions(:,event) !TO MODIFIED: Keep sphere-statistics selection arithmetic.
              do idim=1,ndim
                if(periodic(idim))distance(idim)=distance(idim)-anint(distance(idim)/extent(idim))*extent(idim)
              enddo
              if(norm2(distance)>choices(event)%radius)cycle
              selected=.true.
              ! TO MODIFIED: E_cell = E_SN * V_cell / sum(V_cell), using selected leaf volumes.
              if(.not.ieee_is_finite(choices(event)%stats%volume).or.choices(event)%stats%volume<=0.0_dp) &
                call fail('sphere has invalid injection volume')
              sn_pending(cell)=sn_pending(cell)+energies(event)/choices(event)%stats%volume
              weight=1.0_dp/choices(event)%stats%volume
              if(present(kick))then
                ! 2026-12-21: momentum density proportional to the distance (zero at the event, largest at the edge),
                ! i.e. a uniform expansion. The same density in every cell (direction only) has div v ~ 2 sqrt(3) v/dx
                ! at the event: in cold gas the -P div v dt update of the dual energy changes sign within one Courant
                ! step ('invalid dual energy for pressure rescue', ks M5e10 job 365705). 0.75 R is the volume mean
                ! of the distance in a sphere, so the summed |dp| is the packet momentum up to the discreteness of
                ! the cells (see deposited_kick in the log).
                rnorm=norm2(distance)
                if(rnorm>0.0_dp.and.choices(event)%radius>0.0_dp)then
                  dpcell=kick(event)*weight*rnorm/(0.75_dp*choices(event)%radius) ! momentum density of this cell
                  fcap=1.0_dp
                  if(present(kick_vmax).and.dpcell>0.0_dp)then
                    dpcap=uold(cell,1)
                    if(present(ejecta))dpcap=dpcap+ejecta(1,event)*weight
                    dpcap=dpcap*kick_vmax(event)
                    if(dpcell>dpcap)fcap=dpcap/dpcell
                  endif
                  sn_pending_ej(cell,nej+1:nej+ndim)=sn_pending_ej(cell,nej+1:nej+ndim) &
                    +fcap*kick(event)*weight*distance/(0.75_dp*choices(event)%radius)
                  deposited_kick=deposited_kick+fcap*dpcell*volume ! diagnostics: sum of |dp| over the cells
                  capped_kick=capped_kick+(1.0_dp-fcap)*dpcell*volume
                endif
              endif
            endif
            if(present(ejecta).and.selected)then
              sn_pending(cell)=sn_pending(cell)+ejecta(nej+1,event)*weight
              sn_pending_ej(cell,1:nej)=sn_pending_ej(cell,1:nej)+ejecta(1:nej,event)*weight
            endif
            ! TO ADDED: Other heated cells retain any old timer but receive no new request.
            if(host.and.fcool_stop>0.0_dp.and.set_coolstop)sn_pending_coolstop(cell)=1.0_dp
          enddo
        enddo
      enddo
    enddo
  end subroutine deposit_sn_reservoir

  ! Consume owned leaves exactly once. Called before this level's dt/set_unew.
  subroutine apply_sn_reservoir(ilevel)
    integer, intent(in) :: ilevel
    integer :: ind, ig, cell
    real(dp) :: rho_cell, eth, cs, dx, sl, st, sd, sv, snh, st2, energy_unit, ekin0
    logical :: ej
    if(.not.allocated(sn_pending))return
    dx=0.5_dp**ilevel*boxlen/real(icoarse_max-icoarse_min+1,dp)
    call units(sl,st,sd,sv,snh,st2)
    energy_unit=sd*sl**3*sv**2
    do ind=1,twotondim
      do ig=1,active(ilevel)%ngrid
        cell=ncoarse+(ind-1)*ngridmax+active(ilevel)%igrid(ig)
        if(son(cell)/=0)cycle
        ej=.false.
        if(allocated(sn_pending_ej))ej=any(sn_pending_ej(cell,:)/=0.0_dp)
        if(sn_pending(cell)==0.0_dp.and..not.ej)cycle
        if(.not.ieee_is_finite(sn_pending(cell)).or.sn_pending(cell)<0.0_dp)call fail('invalid pending energy')
        if(ej)then ! SN_ejecta_sphere: mass, metals and momentum of the ejecta (their kinetic energy is in sn_pending)
          if(.not.all(ieee_is_finite(sn_pending_ej(cell,:))).or.any(sn_pending_ej(cell,1:2)<0.0_dp)) &
            call fail('invalid pending ejecta')
          uold(cell,1)=uold(cell,1)+sn_pending_ej(cell,1)
          if(metal)uold(cell,imetal)=uold(cell,imetal)+sn_pending_ej(cell,2)
          uold(cell,2:ndim+1)=uold(cell,2:ndim+1)+sn_pending_ej(cell,3:nej)
          released_ej=released_ej+sn_pending_ej(cell,1:2)*(dx**ndim)
          if(size(sn_pending_ej,2)>nej)then ! wind_momentum: radial kick; the total energy follows the kinetic energy
            rho_cell=max(uold(cell,1),smallr)
            ekin0=0.5_dp*sum(uold(cell,2:ndim+1)**2)/rho_cell
            uold(cell,2:ndim+1)=uold(cell,2:ndim+1)+sn_pending_ej(cell,nej+1:nej+ndim)
            uold(cell,ndim+2)=uold(cell,ndim+2)+0.5_dp*sum(uold(cell,2:ndim+1)**2)/rho_cell-ekin0
          endif
          sn_pending_ej(cell,:)=0.0_dp
        endif
        uold(cell,ndim+2)=uold(cell,ndim+2)+sn_pending(cell)/energy_unit
        released_erg=released_erg+sn_pending(cell)*(dx**ndim) !merge_ks: diagnostics (erg per code volume x cell volume)
        released_cells=released_cells+1
        sn_pending(cell)=0.0_dp
        if(fcool_stop>0.0_dp.and.sn_pending_coolstop(cell)>0.0_dp)then !TO MODIFIED: Host only.
          rho_cell=max(uold(cell,1),smallr)
          eth=uold(cell,ndim+2)-0.5_dp*sum(uold(cell,2:ndim+1)**2)/rho_cell
          eth=eth-sum(uold(cell,ndim+3:ndim+2+nener))
          cs=sqrt(max(gamma*(gamma-1.0_dp)*eth/rho_cell,smallc**2))
          uold(cell,ivar_coolstop)=max(uold(cell,ivar_coolstop),fcool_stop*dx/cs*st/3.15569e13_dp)
        endif
        sn_pending_coolstop(cell)=0.0_dp !TO ADDED: Consume the request exactly once.
      enddo
    enddo
  end subroutine apply_sn_reservoir

  ! The scheduled subtree is about to advance. Flush before refinement and dt,
  ! descending so restriction/ghosts include heated finer cells. Ancestors with
  ! an already fixed dt are left untouched (including their pending energy).
  subroutine prepare_sn_reservoir(ilevel)
    integer, intent(in) :: ilevel
    integer :: lev, ivar
    if(.not.SN_reservoir.or..not.hydro)return
    call init_sn_reservoir()
    if(.not.pending_possible)return !TO ADDED: No cell traversal or ghost communication between events.
    do lev=nlevelmax,ilevel,-1
      if(lev<nlevelmax)call upload_fine(lev)
      call apply_sn_reservoir(lev)
      call make_virtual_fine_dp(uold(1,ndim+2),lev)
      if(allocated(sn_pending_ej))then ! SN_ejecta_sphere: density, momentum and metals changed too
        do ivar=1,ndim+1
          call make_virtual_fine_dp(uold(1,ivar),lev)
        enddo
        if(metal)call make_virtual_fine_dp(uold(1,imetal),lev)
      endif
      if(fcool_stop>0.0_dp)call make_virtual_fine_dp(uold(1,ivar_coolstop),lev)
      if(simple_boundary)call make_boundary_hydro(lev)
    enddo
    if(ilevel==levelmin)then
      pending_possible=.false. !TO ADDED: All pending levels have been consumed.
      call report_sn_reservoir !merge_ks
    endif
  end subroutine prepare_sn_reservoir

  ! merge_ks: one line per coarse step on rank 1 (energy released into the gas since the last report)
  subroutine report_sn_reservoir
    use mpi_mod
    real(dp) :: buf(6), tot(6)
    real(dp) :: sl, st, sd, sv, snh, st2
    integer :: info
    buf(1)=released_erg; buf(2)=real(released_cells,dp); buf(3:4)=released_ej; buf(5)=deposited_kick; buf(6)=capped_kick
    tot=buf
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(buf,tot,6,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#endif
    if(myid==1.and.tot(5)>0.0_dp)then ! wind_momentum
      call units(sl,st,sd,sv,snh,st2)
      write(*,'(A,1PE16.8,A)')' SN reservoir: wind momentum deposited ',tot(5)*sd*sl**3*sv/1.989e33_dp/1e5_dp,' Msun km/s (sum of |dp| of the packets) since the last report'
      if(tot(6)>0.0_dp)write(*,'(A,1PE16.8,A)')' SN reservoir: wind momentum removed by the velocity cap ',tot(6)*sd*sl**3*sv/1.989e33_dp/1e5_dp,' Msun km/s since the last report'
    endif
    deposited_kick=0.0_dp; capped_kick=0.0_dp
    if(myid==1.and.tot(3)>0.0_dp)then
      call units(sl,st,sd,sv,snh,st2)
      write(*,'(A,1P2E16.8,A)')' SN reservoir: released ejecta ',tot(3:4)*sd*sl**3/1.989e33_dp,' Msun (mass, metals) this coarse step'
    endif
    released_ej=0.0_dp
    if(myid==1.and.tot(2)>0.0_dp)write(*,'(A,1PE12.4,A,I8,A)')' SN reservoir: released ',tot(1),' erg into ',nint(tot(2)),' cells this coarse step'
    released_erg=0.0_dp; released_cells=0
  end subroutine report_sn_reservoir

  ! Piecewise constant prolongation of energy density conserves sum(e*V).
  ! Refined parents are cleared: reservoir is a leaf field, not a second copy.
  subroutine refine_sn_reservoir(parents, grids)
    integer, intent(in) :: parents(:), grids(:)
    integer :: ind, k
    if(.not.allocated(sn_pending))return
    do ind=1,twotondim
      sn_pending(ncoarse+(ind-1)*ngridmax+grids)=sn_pending(parents)
      ! TO ADDED: If a pending host is refined, its children inherit that host region's request.
      sn_pending_coolstop(ncoarse+(ind-1)*ngridmax+grids)=sn_pending_coolstop(parents)
    enddo
    sn_pending(parents)=0.0_dp
    sn_pending_coolstop(parents)=0.0_dp !TO ADDED
    if(allocated(sn_pending_ej))then ! SN_ejecta_sphere: same prolongation as the energy density
      do k=1,size(sn_pending_ej,2)
        do ind=1,twotondim
          sn_pending_ej(ncoarse+(ind-1)*ngridmax+grids,k)=sn_pending_ej(parents,k)
        enddo
        sn_pending_ej(parents,k)=0.0_dp
      enddo
    endif
  end subroutine refine_sn_reservoir

  subroutine coarsen_sn_reservoir(parents, grids)
    integer, intent(in) :: parents(:), grids(:)
    integer :: ind, k
    if(.not.allocated(sn_pending))return
    sn_pending(parents)=0.0_dp
    sn_pending_coolstop(parents)=0.0_dp !TO ADDED
    do ind=1,twotondim
      sn_pending(parents)=sn_pending(parents)+sn_pending(ncoarse+(ind-1)*ngridmax+grids)/real(twotondim,dp)
      sn_pending(ncoarse+(ind-1)*ngridmax+grids)=0.0_dp
      ! TO ADDED: A merged cell retains a request from any of its children.
      sn_pending_coolstop(parents)=max(sn_pending_coolstop(parents), &
        sn_pending_coolstop(ncoarse+(ind-1)*ngridmax+grids))
      sn_pending_coolstop(ncoarse+(ind-1)*ngridmax+grids)=0.0_dp
    enddo
    if(allocated(sn_pending_ej))then ! SN_ejecta_sphere
      do k=1,size(sn_pending_ej,2)
        sn_pending_ej(parents,k)=0.0_dp
        do ind=1,twotondim
          sn_pending_ej(parents,k)=sn_pending_ej(parents,k)+sn_pending_ej(ncoarse+(ind-1)*ngridmax+grids,k)/real(twotondim,dp)
          sn_pending_ej(ncoarse+(ind-1)*ngridmax+grids,k)=0.0_dp
        enddo
      enddo
    endif
  end subroutine coarsen_sn_reservoir

  ! Same old-grid list/order as defrag; copy before any grid indices are reused.
  subroutine reorder_sn_reservoir(old_grids)
    integer, intent(in) :: old_grids(:)
    real(dp), allocatable :: values(:)
    integer :: ind, offset, k
    if(.not.allocated(sn_pending))return
    allocate(values(ngridmax))
    do ind=1,twotondim
      offset=ncoarse+(ind-1)*ngridmax
      values=0.0_dp
      values(:size(old_grids))=sn_pending(offset+old_grids)
      sn_pending(offset+1:offset+ngridmax)=values
      values=0.0_dp !TO ADDED: Reorder the request using the same old indices.
      values(:size(old_grids))=sn_pending_coolstop(offset+old_grids)
      sn_pending_coolstop(offset+1:offset+ngridmax)=values
      if(allocated(sn_pending_ej))then ! SN_ejecta_sphere
        do k=1,size(sn_pending_ej,2)
          values=0.0_dp
          values(:size(old_grids))=sn_pending_ej(offset+old_grids,k)
          sn_pending_ej(offset+1:offset+ngridmax,k)=values
        enddo
      endif
    enddo
  end subroutine reorder_sn_reservoir

  ! SN_ejecta_sphere: ghost update of the pending ejecta (called next to the updates of sn_pending)
  subroutine virtual_sn_ejecta(lev)
    integer, intent(in) :: lev
    integer :: k
    if(.not.allocated(sn_pending_ej))return
    do k=1,size(sn_pending_ej,2)
      call make_virtual_fine_dp(sn_pending_ej(1,k),lev)
    enddo
  end subroutine virtual_sn_ejecta

  ! Versioned trailer in the hydro checkpoint, after all legacy records.
  ! Grid traversal matches hydro I/O, so restart does not depend on old indices.
  subroutine write_sn_reservoir(unit)
    integer, intent(in) :: unit
    integer :: lev, ib, count, ind, k
    integer, allocatable :: grids(:)
    ! merge_ks: no trailer at all unless the reservoir is in use, so that the hydro files of
    ! runs without SN_reservoir stay identical to before (read_sn_reservoir treats a missing
    ! trailer as an old checkpoint)
    if(.not.allocated(sn_pending))return
    ! SN_ejecta_sphere: v3 = v2 + a record with the number of ejecta columns, and those columns after the timer
    ! requests. Runs without SN_ejecta_sphere keep writing v2, so their files do not change.
    if(allocated(sn_pending_ej))then
      write(unit)20260907,3,allocated(sn_pending)
      write(unit)size(sn_pending_ej,2)   ! nej, or nej+ndim with wind_momentum
    else
      write(unit)20260907,2,allocated(sn_pending) !TO MODIFIED: v2 adds pending host timer requests.
    endif
    do lev=1,nlevelmax
      do ib=1,ncpu+nboundary
        call grid_list(lev,ib,grids)
        count=size(grids)
        write(unit)lev,count
        do ind=1,twotondim
          if(count>0)write(unit)sn_pending(ncoarse+(ind-1)*ngridmax+grids)
          if(count>0)write(unit)sn_pending_coolstop(ncoarse+(ind-1)*ngridmax+grids) !TO ADDED
          if(count>0.and.allocated(sn_pending_ej))then
            do k=1,size(sn_pending_ej,2)
              write(unit)sn_pending_ej(ncoarse+(ind-1)*ngridmax+grids,k)
            enddo
          endif
        enddo
      enddo
    enddo
  end subroutine write_sn_reservoir

  subroutine read_sn_reservoir(unit, levels)
    integer, intent(in) :: unit, levels
    integer :: ios, magic, version, lev, ib, lev2, count, ind, k, nej_file
    integer, allocatable :: grids(:)
    real(dp), allocatable :: values(:)
    logical :: present_field
    call init_sn_reservoir()
    pending_possible=.true. !TO ADDED: Restart must recheck all levels even when reusing an allocation.
    if(allocated(sn_pending))sn_pending=0.0_dp
    if(allocated(sn_pending_coolstop))sn_pending_coolstop=0.0_dp !TO ADDED
    if(allocated(sn_pending_ej))sn_pending_ej=0.0_dp
    nej_file=0
    read(unit,iostat=ios)magic,version,present_field
    if(is_iostat_end(ios))return ! Old checkpoint: no pending energy field.
    if(ios/=0)call fail('cannot read reservoir checkpoint header')
    if(magic/=20260907.or.version<1.or.version>3)call fail('unknown reservoir checkpoint format') !TO MODIFIED
    if(version==3)then ! SN_ejecta_sphere
      read(unit,iostat=ios)nej_file
      if(ios/=0)call fail('cannot read the number of ejecta columns')
      if(nej_file/=nej.and.nej_file/=nej+ndim)call fail('reservoir checkpoint has a different number of ejecta columns')
    endif
    if(.not.present_field)return
    do lev=1,levels
      do ib=1,ncpu+nboundary
        call grid_list(lev,ib,grids)
        read(unit,iostat=ios)lev2,count
        if(ios/=0)call fail('truncated reservoir checkpoint')
        if(lev2/=lev.or.count/=size(grids))call fail('reservoir checkpoint grid mismatch')
        allocate(values(count))
        do ind=1,twotondim
          if(count==0)cycle
          read(unit,iostat=ios)values
          if(ios/=0)call fail('truncated reservoir checkpoint cells')
          if(.not.all(ieee_is_finite(values)).or.any(values<0.0_dp))call fail('invalid saved pending energy')
          if(.not.SN_reservoir.and.any(values/=0.0_dp))call fail('enable SN_reservoir to restore pending energy')
          if(allocated(sn_pending))sn_pending(ncoarse+(ind-1)*ngridmax+grids)=values
          if(version>=2)then !TO ADDED
            read(unit,iostat=ios)values
            if(ios/=0)call fail('truncated reservoir checkpoint timer requests')
            if(any(values/=0.0_dp.and.values/=1.0_dp))call fail('invalid saved timer request')
            if(.not.SN_reservoir.and.any(values/=0.0_dp))call fail('enable SN_reservoir to restore timer requests')
          else
            ! TO ADDED: v1 lacks host information. Preserve its original all-receiver timer semantics
            ! for already pending heat; events deposited after restart use host-only requests.
            values=merge(1.0_dp,0.0_dp,values>0.0_dp)
          endif
          if(allocated(sn_pending_coolstop))sn_pending_coolstop(ncoarse+(ind-1)*ngridmax+grids)=values
          do k=1,nej_file ! SN_ejecta_sphere
            read(unit,iostat=ios)values
            if(ios/=0)call fail('truncated reservoir checkpoint ejecta')
            if(.not.all(ieee_is_finite(values)))call fail('invalid saved pending ejecta')
            if(.not.allocated(sn_pending_ej))then
              if(any(values/=0.0_dp))call fail('enable SN_ejecta_sphere to restore pending ejecta')
            else if(k>size(sn_pending_ej,2))then
              if(any(values/=0.0_dp))call fail('enable wind_momentum to restore pending wind kicks')
            else
              sn_pending_ej(ncoarse+(ind-1)*ngridmax+grids,k)=values
            endif
          enddo
        enddo
        deallocate(values)
      enddo
    enddo
  end subroutine read_sn_reservoir

  subroutine grid_list(lev, ib, grids)
    integer, intent(in) :: lev, ib
    integer, allocatable, intent(out) :: grids(:)
    integer :: count, grid, j
    if(ib<=ncpu)then
      count=numbl(ib,lev); grid=headl(ib,lev)
    else
      count=numbb(ib-ncpu,lev); grid=headb(ib-ncpu,lev)
    endif
    allocate(grids(count))
    do j=1,count
      grids(j)=grid
      grid=next(grid)
    enddo
  end subroutine grid_list

  ! TO MODIFIED: A rank-local failure (e.g. invalid pending energy in apply) must
  ! abort every rank instead of waiting alone in clean_stop's MPI_FINALIZE.
  subroutine fail(message)
    use, intrinsic :: iso_fortran_env, only: error_unit
    use mpi_mod ! merge_ks
    character(len=*), intent(in) :: message
#ifndef WITHOUTMPI
    integer :: ierr
#endif
    write(error_unit,'(a)')'SN reservoir: '//message
    flush(error_unit)
#ifndef WITHOUTMPI
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
#endif
    error stop 1
  end subroutine fail
end module sn_energy_reservoir
