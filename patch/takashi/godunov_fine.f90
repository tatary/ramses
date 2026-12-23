!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine godunov_fine(ilevel)
  use amr_commons
  use hydro_commons
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine is a wrapper to the second order Godunov solver.
  ! Small grids (2x2x2) are gathered from level ilevel and sent to the
  ! hydro solver. On entry, hydro variables are gathered from array uold.
  ! On exit, unew has been updated.
  !--------------------------------------------------------------------------
  integer::i,igrid,ncache,ngrid
  integer,dimension(1:nvector)::ind_grid

  if(numbtot(1,ilevel)==0)return
  if(static)return
  if(verbose)write(*,111)ilevel

  ! Loop over active grids by vector sweeps. With OpenMP the sweeps are
  ! shared between threads: godfine1 only writes the cells of its own grids
  ! except for the flux correction of the coarser neighbour cells, which is
  ! done with atomic updates (several fine grids can touch one coarse cell).
  ! The work arrays of godfine1/unsplit/interpol_hydro/nbors_utils are
  ! therefore ordinary (non-save) locals: they need a large thread stack
  ! (OMP_STACKSIZE=64m or more, see TODO.md 2d).
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,i,ind_grid) schedule(dynamic,2) if(omp_hydro)
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    call godfine1(ind_grid,ngrid,ilevel)
  end do
!$omp end parallel do

111 format('   Entering godunov_fine for level ',i2)

end subroutine godunov_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine set_unew(ilevel)
  use amr_commons
  use hydro_commons
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine sets array unew to its initial value uold before calling
  ! the hydro scheme. unew is set to zero in virtual boundaries.
  !--------------------------------------------------------------------------
  integer::i,ivar,ind,icpu,iskip
  real(dp)::d,u,v,w,e
#if NENER>0
  integer::irad
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Set unew to uold for myid cells
  do ind=1,twotondim
    iskip=ncoarse+(ind-1)*ngridmax
    do ivar=1,nvar
      do i=1,active(ilevel)%ngrid
        unew(active(ilevel)%igrid(i)+iskip,ivar) = uold(active(ilevel)%igrid(i)+iskip,ivar)
      end do
    end do
    if(momentum_feedback>0)then
      do i=1,active(ilevel)%ngrid
        pstarnew(active(ilevel)%igrid(i)+iskip) = 0
      end do
    endif
    if(pressure_fix)then
      do i=1,active(ilevel)%ngrid
        divu(active(ilevel)%igrid(i)+iskip) = 0
      end do
      do i=1,active(ilevel)%ngrid
        d=max(uold(active(ilevel)%igrid(i)+iskip,1),smallr)
        u=0; v=0; w=0
        if(ndim>0)u=uold(active(ilevel)%igrid(i)+iskip,2)/d
        if(ndim>1)v=uold(active(ilevel)%igrid(i)+iskip,3)/d
        if(ndim>2)w=uold(active(ilevel)%igrid(i)+iskip,4)/d
        e=uold(active(ilevel)%igrid(i)+iskip,ndim+2)-0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=1,nener
          e=e-uold(active(ilevel)%igrid(i)+iskip,ndim+2+irad)
        end do
#endif
        enew(active(ilevel)%igrid(i)+iskip)=e
      end do
    end if
  end do

  ! Set unew to 0 for virtual boundary cells
  do icpu=1,ncpu
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do ivar=1,nvar
        do i=1,reception(icpu,ilevel)%ngrid
#ifdef LIGHT_MPI_COMM
          unew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip,ivar)=0
#else
          unew(reception(icpu,ilevel)%igrid(i)+iskip,ivar)=0
#endif
        end do
      end do
      if(momentum_feedback>0)then
        do i=1,reception(icpu,ilevel)%ngrid
#ifdef LIGHT_MPI_COMM
          pstarnew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip) = 0
#else
          pstarnew(reception(icpu,ilevel)%igrid(i)+iskip) = 0
#endif
        end do
      endif
      if(pressure_fix)then
        do i=1,reception(icpu,ilevel)%ngrid
#ifdef LIGHT_MPI_COMM
          divu(reception(icpu,ilevel)%pcomm%igrid(i)+iskip) = 0
          enew(reception(icpu,ilevel)%pcomm%igrid(i)+iskip) = 0
#else
          divu(reception(icpu,ilevel)%igrid(i)+iskip) = 0
          enew(reception(icpu,ilevel)%igrid(i)+iskip) = 0
#endif
        end do
      end if
    end do
  end do

111 format('   Entering set_unew for level ',i2)

end subroutine set_unew
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine set_uold(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
  use mpi_mod
  use cooling_module, only: T2_min_fix   ! same value as in rt_cooling_module (cooling_fine uses this one too)
  implicit none
  integer::ilevel
  !---------------------------------------------------------
  ! This routine sets array uold to its new value unew
  ! after the hydro step.
  !---------------------------------------------------------
  integer::i,ivar,ind,iskip,nx_loc,ind_cell
  real(dp)::scale,d,u,v,w
  real(dp)::e_kin,e_cons,e_prim,e_trunc,div,dx
  ! pressure_fix_cond=3 safety net (2026-12-21): cells whose conservative and dual thermal energies are both
  ! non-positive get the thermal energy of T/mu = T2_min_fix (the floor of the cooling routines) instead of stopping the run; counted and
  ! reported once per coarse step
  integer,save::nrescue_floor=0
  integer::nrescue_tot,info
  ! diagnostics of the pressure fix (2026-12-23): cell updates whose total energy was replaced (any
  ! pressure_fix_cond, the floor rescues included) and the thermal energy this added, since the last report
  real(dp),save::fix_stat(2)=0d0   ! number of cell updates, added energy [code energy]
  real(dp)::fix_tot(2),e_before
  real(dp)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,e_floor
#if NENER>0
  integer::irad
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5d0**ilevel*scale

  ! Add gravity source terms to unew
  if(poisson)then
    call add_gravity_source_terms(ilevel)
  end if

  ! Add non conservative pdV terms to unew
  ! for thermal and/or non-thermal energies
  if(pressure_fix.OR.nener>0)then
    call add_pdv_source_terms(ilevel)
  endif

  ! Set uold to unew for myid cells
  do ind=1,twotondim
    iskip=ncoarse+(ind-1)*ngridmax

    ! -------------------------------------------------------------------------------------------------------------------------------------------------------------
    ! L. Romano 13.06.2023 -- Catch advection errors due to smallr
#if NVAR > NDIM + 2 + NENER
    do i=1,active(ilevel)%ngrid
      if(uold(active(ilevel)%igrid(i)+iskip,1).lt.smallr.and.unew(active(ilevel)%igrid(i)+iskip,1).gt.uold(active(ilevel)%igrid(i)+iskip,1))then
        ! inflow into previously floored cell: fix concentrations
        do ivar = ndim+nener+3, nvar
          unew(active(ilevel)%igrid(i)+iskip,ivar) = uold(active(ilevel)%igrid(i)+iskip,ivar) * max(unew(active(ilevel)%igrid(i)+iskip, 1), smallr) / smallr
        end do
      else if(unew(active(ilevel)%igrid(i)+iskip,1).lt.smallr.and.uold(active(ilevel)%igrid(i)+iskip,1).gt.unew(active(ilevel)%igrid(i)+iskip,1))then
        ! outflow leading to density below floor: apply density floor to scalar density
        do ivar = ndim+nener+3, nvar
          unew(active(ilevel)%igrid(i)+iskip,ivar) = uold(active(ilevel)%igrid(i)+iskip,ivar) * smallr / max(uold(active(ilevel)%igrid(i)+iskip, 1), smallr)
        end do
      end if
    end do
#endif
    ! -------------------------------------------------------------------------------------------------------------------------------------------------------------

    do ivar=1,nvar
      do i=1,active(ilevel)%ngrid
        uold(active(ilevel)%igrid(i)+iskip,ivar) = unew(active(ilevel)%igrid(i)+iskip,ivar)
      end do
    end do
    if(momentum_feedback>0)then
      do i=1,active(ilevel)%ngrid
        pstarold(active(ilevel)%igrid(i)+iskip) = pstarnew(active(ilevel)%igrid(i)+iskip)
      end do
    endif
    if(pressure_fix)then
      ! Correct total energy if internal energy is too small
      do i=1,active(ilevel)%ngrid
        ind_cell=active(ilevel)%igrid(i)+iskip
        d=max(uold(ind_cell,1),smallr)
        u=0; v=0; w=0
        if(ndim>0)u=uold(ind_cell,2)/d
        if(ndim>1)v=uold(ind_cell,3)/d
        if(ndim>2)w=uold(ind_cell,4)/d
        e_kin=0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=1,nener
          e_kin=e_kin+uold(ind_cell,ndim+2+irad)
        end do
#endif
        e_cons=uold(ind_cell,ndim+2)-e_kin
        e_prim=enew(ind_cell)
        ! Note: here divu=-div.u*dt
        div=abs(divu(ind_cell))*dx/dtnew(ilevel)
        e_trunc=beta_fix*d*max(div,3.0d0*hexp*dx)**2

        e_before=uold(ind_cell,ndim+2)
        select case(pressure_fix_cond)
         case(0)
          ! Original RAMSES criterion
          if (e_cons < e_trunc) then
            uold(ind_cell,ndim+2) = e_prim + e_kin
          end if

         case(1)
          ! Apply only when the primitive update increases thermal energy
          if (e_cons < e_trunc .and. e_cons < e_prim) then
            uold(ind_cell,ndim+2) = e_prim + e_kin
          end if

         case(2)
          ! Apply only in high-Mach flows
          if (e_cons < e_trunc .and. &
            e_cons < 2d0 * e_kin / pressure_fix_maxMach**2) then
            uold(ind_cell,ndim+2) = e_prim + e_kin
          end if

         case(3)
          ! patch/ks: mode 1 plus a thermal-fraction gate (keeps thermally dominated gas);
          ! a non-positive conservative thermal energy is always replaced
          if (.not. (abs(e_cons) <= huge(1d0)) .or. .not. (abs(e_kin) <= huge(1d0))) then
            write(*,*) 'Error: nonfinite conservative energy in pressure_fix_cond=3', myid, ilevel, ind_cell
            call clean_stop
          end if
          if (e_cons <= 0d0) then
            if (e_prim > 0d0 .and. e_prim <= huge(1d0)) then
              uold(ind_cell,ndim+2) = e_prim + e_kin
            else if (abs(e_prim) <= huge(1d0)) then
              ! both thermal energies are non-positive (finite): temperature floor instead of stopping
              e_floor = d*T2_min_fix/scale_T2/(gamma-1d0)
              uold(ind_cell,ndim+2) = e_floor + e_kin
              nrescue_floor = nrescue_floor+1
            else
              write(*,*) 'Error: invalid dual energy for pressure rescue', myid, ilevel, ind_cell
              call clean_stop
            end if
          else if (abs(e_prim) <= huge(1d0)) then
            if (e_cons < e_trunc .and. e_cons < e_prim .and. &
              e_cons < pressure_fix_eta * uold(ind_cell,ndim+2)) then
              uold(ind_cell,ndim+2) = e_prim + e_kin
            end if
          end if
          if (abs(uold(ind_cell,ndim+2)) <= huge(1d0) .and. uold(ind_cell,ndim+2) - e_kin <= 0d0) then
            ! a positive dual energy too small to survive the sum with the kinetic energy: same temperature floor
            e_floor = d*T2_min_fix/scale_T2/(gamma-1d0)
            uold(ind_cell,ndim+2) = e_floor + e_kin
            nrescue_floor = nrescue_floor+1
          end if
          if (.not. (abs(uold(ind_cell,ndim+2)) <= huge(1d0)) .or. uold(ind_cell,ndim+2) - e_kin <= 0d0) then
            write(*,*) 'Error: pressure rescue cannot represent positive thermal energy', myid, ilevel, ind_cell
            call clean_stop
          end if
        end select
        if(uold(ind_cell,ndim+2)/=e_before)then
          fix_stat(1)=fix_stat(1)+1d0
          fix_stat(2)=fix_stat(2)+(uold(ind_cell,ndim+2)-e_before)*dx**ndim
        endif
      end do
    end if
  end do

  if(pressure_fix.and.ilevel==levelmin)then
    fix_tot=fix_stat
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(fix_stat,fix_tot,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#endif
    if(myid==1.and.fix_tot(1)>0d0)write(*,'(a,es12.5,a,es12.4,a)')' pressure fix: ',fix_tot(1), &
      & ' cell updates replaced, thermal energy added ',fix_tot(2)*scale_d*scale_l**3*scale_v**2,' erg since the last report'
    fix_stat=0d0
  endif
  if(pressure_fix.and.pressure_fix_cond==3.and.ilevel==levelmin)then
    nrescue_tot=nrescue_floor
#ifndef WITHOUTMPI
    call MPI_ALLREDUCE(nrescue_floor,nrescue_tot,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#endif
    if(myid==1.and.nrescue_tot>0)write(*,'(a,i0,a,es8.1,a)')' pressure rescue: ',nrescue_tot, &
      & ' cell updates with non-positive thermal energy set to T/mu = ',T2_min_fix,' K since the last report'
    nrescue_floor=0
  endif

111 format('   Entering set_uold for level ',i2)

end subroutine set_uold
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine add_gravity_source_terms(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine adds to unew the gravity source terms
  ! with only half a time step. Only the momentum and the
  ! total energy are modified in array unew.
  !--------------------------------------------------------------------------
  integer::i,ind,iskip,ind_cell
  real(dp)::d,u,v,w,e_kin,e_prim,d_old,fact
  real(dp)::req=0_dp

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Add gravity source term at time t with half time step
  do ind=1,twotondim
    iskip=ncoarse+(ind-1)*ngridmax
    do i=1,active(ilevel)%ngrid
      ind_cell=active(ilevel)%igrid(i)+iskip
      d=max(unew(ind_cell,1),smallr)
      u=0; v=0; w=0
      if(ndim>0)u=unew(ind_cell,2)/d
      if(ndim>1)v=unew(ind_cell,3)/d
      if(ndim>2)w=unew(ind_cell,4)/d
      e_kin=0.5d0*d*(u**2+v**2+w**2)
      e_prim=unew(ind_cell,ndim+2)-e_kin
      d_old=max(uold(ind_cell,1),smallr)
      if(strict_equilibrium>0)req=rho_eq(ind_cell)
      fact=(d_old-req)/d*0.5d0*dtnew(ilevel)
      if(ndim>0)then
        u=u+f(ind_cell,1)*fact
        unew(ind_cell,2)=d*u
      endif
      if(ndim>1)then
        v=v+f(ind_cell,2)*fact
        unew(ind_cell,3)=d*v
      end if
      if(ndim>2)then
        w=w+f(ind_cell,3)*fact
        unew(ind_cell,4)=d*w
      endif
      e_kin=0.5d0*d*(u**2+v**2+w**2)
      unew(ind_cell,ndim+2)=e_prim+e_kin
    end do
  end do

111 format('   Entering add_gravity_source_terms for level ',i2)

end subroutine add_gravity_source_terms
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine add_pdv_source_terms(ilevel)
  use amr_commons
  use hydro_commons
  implicit none
  integer::ilevel
  !---------------------------------------------------------
  ! This routine adds the pdV source term to the internal
  ! energy equation and to the non-thermal energy equations.
  !---------------------------------------------------------
  integer::i,ind,iskip,nx_loc,ind_cell1
  integer::ncache,igrid,ngrid,idim,id1,ig1,ih1,id2,ig2,ih2
  integer,dimension(1:3,1:2,1:8)::iii,jjj
  real(dp)::scale,dx,dx_loc,d,u,v,w,eold,pdv_a

  integer ,dimension(1:nvector)::ind_grid,ind_cell
  integer ,dimension(1:nvector,0:twondim)::igridn
  integer ,dimension(1:nvector,1:ndim)::ind_left,ind_right
  real(dp),dimension(1:nvector,1:ndim,1:ndim)::velg,veld
  real(dp),dimension(1:nvector,1:ndim)::dx_g,dx_d
  real(dp),dimension(1:nvector)::divu_loc
#if NENER>0
  integer::irad
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5d0**ilevel
  dx_loc=dx*scale

  iii(1,1,1:8)=(/1,0,1,0,1,0,1,0/); jjj(1,1,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(1,2,1:8)=(/0,2,0,2,0,2,0,2/); jjj(1,2,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(2,1,1:8)=(/3,3,0,0,3,3,0,0/); jjj(2,1,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(2,2,1:8)=(/0,0,4,4,0,0,4,4/); jjj(2,2,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(3,1,1:8)=(/5,5,5,5,0,0,0,0/); jjj(3,1,1:8)=(/5,6,7,8,1,2,3,4/)
  iii(3,2,1:8)=(/0,0,0,0,6,6,6,6/); jjj(3,2,1:8)=(/5,6,7,8,1,2,3,4/)

  ! Loop over myid grids by vector sweeps
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector

    ! Gather nvector grids
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do

    ! Gather neighboring grids
    do i=1,ngrid
      igridn(i,0)=ind_grid(i)
    end do
    do idim=1,ndim
      do i=1,ngrid
        ind_left (i,idim)=nbor(ind_grid(i),2*idim-1)
        ind_right(i,idim)=nbor(ind_grid(i),2*idim  )
        igridn(i,2*idim-1)=son(ind_left (i,idim))
        igridn(i,2*idim  )=son(ind_right(i,idim))
      end do
    end do

    ! Loop over cells
    do ind=1,twotondim

      ! Compute central cell index
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
      end do

      ! Gather all neighboring velocities
      do idim=1,ndim
        id1=jjj(idim,1,ind); ig1=iii(idim,1,ind)
        ih1=ncoarse+(id1-1)*ngridmax
        do i=1,ngrid
          if(igridn(i,ig1)>0)then
            velg(i,idim,1:ndim) = uold(igridn(i,ig1)+ih1,2:ndim+1)/max(uold(igridn(i,ig1)+ih1,1),smallr)
            dx_g(i,idim) = dx_loc
          else
            velg(i,idim,1:ndim) = uold(ind_left(i,idim),2:ndim+1)/max(uold(ind_left(i,idim),1),smallr)
            dx_g(i,idim) = dx_loc*1.5_dp
          end if
        enddo
        id2=jjj(idim,2,ind); ig2=iii(idim,2,ind)
        ih2=ncoarse+(id2-1)*ngridmax
        do i=1,ngrid
          if(igridn(i,ig2)>0)then
            veld(i,idim,1:ndim)= uold(igridn(i,ig2)+ih2,2:ndim+1)/max(uold(igridn(i,ig2)+ih2,1),smallr)
            dx_d(i,idim)=dx_loc
          else
            veld(i,idim,1:ndim)= uold(ind_right(i,idim),2:ndim+1)/max(uold(ind_right(i,idim),1),smallr)
            dx_d(i,idim)=dx_loc*1.5_dp
          end if
        enddo
      end do
      ! End loop over dimensions

      ! Compute divu = Trace G
      divu_loc(1:ngrid)=0.0d0
      do i=1,ngrid
        do idim=1,ndim
          divu_loc(i) = divu_loc(i) + (veld(i,idim,idim)-velg(i,idim,idim)) &
          &                    / (dx_g(i,idim)     +dx_d(i,idim))
        enddo
      end do

      ! Update thermal internal energy
      if(pressure_fix)then
        do i=1,ngrid
          ! Compute old thermal energy
          d=max(uold(ind_cell(i),1),smallr)
          u=0; v=0; w=0
          if(ndim>0)u=uold(ind_cell(i),2)/d
          if(ndim>1)v=uold(ind_cell(i),3)/d
          if(ndim>2)w=uold(ind_cell(i),4)/d
          eold=uold(ind_cell(i),ndim+2)-0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
          do irad=1,nener
            eold=eold-uold(ind_cell(i),ndim+2+irad)
          end do
#endif
          ! Add -pdV term
          ! 2026-12-23: for eold > 0 the change is eold*(exp(-a)-1), a = (gamma-1) div v dt, instead of -eold*a:
          ! the adiabatic solution of de/dt = -(gamma-1) e div v over the step. The same to first order, but the
          ! linear form changes the sign of the dual energy when a > 1 (cold gas in a strongly diverging flow;
          ! docs/wind_batch.md).
          pdv_a=(gamma-1.0d0)*divu_loc(i)*dtnew(ilevel)
          if(eold>0.0d0)then
            enew(ind_cell(i))=enew(ind_cell(i))+eold*(exp(-pdv_a)-1.0d0)
          else
            enew(ind_cell(i))=enew(ind_cell(i))-eold*pdv_a
          endif
        end do
      end if

#if NENER>0
      do irad=1,nener
        do i=1,ngrid
          ! Add -pdV term
          unew(ind_cell(i),ndim+2+irad)=unew(ind_cell(i),ndim+2+irad) &
          & -(gamma_rad(irad)-1.0d0)*uold(ind_cell(i),ndim+2+irad)*divu_loc(i)*dtnew(ilevel)
        end do
      end do
#endif

    enddo
    ! End loop over cells
  end do
  ! End loop over grids

  return

  ! This is the old technique based on the "pressure fix" option.

  ! Update thermal internal energy
  if(pressure_fix)then
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,active(ilevel)%ngrid
        ind_cell1=active(ilevel)%igrid(i)+iskip
        ! Compute old thermal energy
        d=max(uold(ind_cell1,1),smallr)
        u=0; v=0; w=0
        if(ndim>0)u=uold(ind_cell1,2)/d
        if(ndim>1)v=uold(ind_cell1,3)/d
        if(ndim>2)w=uold(ind_cell1,4)/d
        eold=uold(ind_cell1,ndim+2)-0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=1,nener
          eold=eold-uold(ind_cell1,ndim+2+irad)
        end do
#endif
        ! Add pdV term
        enew(ind_cell1)=enew(ind_cell1) &
        & +(gamma-1.0d0)*eold*divu(ind_cell1) ! Note: here divu=-div.u*dt
      end do
    end do
  end if

#if NENER>0
  do irad=1,nener
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,active(ilevel)%ngrid
        ind_cell1=active(ilevel)%igrid(i)+iskip
        unew(ind_cell1,ndim+2+irad)=unew(ind_cell1,ndim+2+irad) &
        & +(gamma_rad(irad)-1.0d0)*uold(ind_cell1,ndim+2+irad)*divu(ind_cell1) ! Note: here divu=-div.u*dt
      end do
    end do
  end do
#endif

111 format('   Entering add_pdv_source_terms for level ',i2)

end subroutine add_pdv_source_terms
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine godfine1(ind_grid,ncache,ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
  implicit none
  integer::ilevel,ncache
  integer,dimension(1:nvector)::ind_grid
  !-------------------------------------------------------------------
  ! This routine gathers first hydro variables from neighboring grids
  ! to set initial conditions in a 6x6x6 grid. It interpolate from
  ! coarser level missing grid variables. It then calls the
  ! Godunov solver that computes fluxes. These fluxes are zeroed at
  ! coarse-fine boundaries, since contribution from finer levels has
  ! already been taken into account. Conservative variables are updated
  ! and stored in array unew(:), both at the current level and at the
  ! coarser level if necessary.
  !-------------------------------------------------------------------
  integer ,dimension(1:nvector,1:threetondim     )::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim       )::nbors_father_grids
  integer ,dimension(1:nvector,0:twondim         )::ibuffer_father
  real(dp),dimension(1:nvector,0:twondim  ,1:nvar)::u1
  real(dp),dimension(1:nvector,1:twotondim,1:nvar)::u2
  real(dp),dimension(1:nvector,1:twotondim       )::req2
  real(dp),dimension(1:nvector,1:twotondim       )::peq2

  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::uloc
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gloc
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::ploc
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::req_loc
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::peq_loc
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)::flux
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2,1:ndim)::tmp
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::ok

  integer,dimension(1:nvector)::igrid_nbor,ind_cell,ind_buffer,ind_exist,ind_nexist

  integer::i,j,ivar,idim,ind_son,ind_father,iskip,nbuffer
  integer::i0,j0,k0,i1,j1,k1,i2,j2,k2,i3,j3,k3,nx_loc,nb_noneigh,nexist
  integer::i1min,i1max,j1min,j1max,k1min,k1max
  integer::i2min,i2max,j2min,j2max,k2min,k2max
  integer::i3min,i3max,j3min,j3max,k3min,k3max
  real(dp)::dx,scale,oneontwotondim,d

  oneontwotondim = 1d0/dble(twotondim)

  ! These used to be save arrays initialised to zero; without save they must be
  ! zeroed on every call (only partly filled when gravity / pressure_fix /
  ! strict_equilibrium are off)
  req2=0.0d0; peq2=0.0d0
  gloc=0.0d0; ploc=0.0d0; req_loc=0.0d0; peq_loc=0.0d0

  ! Mesh spacing in that level
  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5d0**ilevel*scale

  ! Integer constants
  i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
  j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
  k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
  if(ndim>0)then
    i1max=2; i2max=1; i3max=2
  end if
  if(ndim>1)then
    j1max=2; j2max=1; j3max=2
  end if
  if(ndim>2)then
    k1max=2; k2max=1; k3max=2
  end if

  !------------------------------------------
  ! Gather 3^ndim neighboring father cells
  !------------------------------------------
  do i=1,ncache
    ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ncache,ilevel)

  !---------------------------
  ! Gather 6x6x6 cells stencil
  !---------------------------
  ! Loop over 3x3x3 neighboring father cells
  do k1=k1min,k1max
    do j1=j1min,j1max
      do i1=i1min,i1max

        ! Check if neighboring grid exists
        nbuffer=0
        nexist=0
        ind_father=1+i1+3*j1+9*k1
        do i=1,ncache
          igrid_nbor(i)=son(nbors_father_cells(i,ind_father))
          if(igrid_nbor(i)>0) then
            nexist=nexist+1
            ind_exist(nexist)=i
          else
            nbuffer=nbuffer+1
            ind_nexist(nbuffer)=i
            ind_buffer(nbuffer)=nbors_father_cells(i,ind_father)
          end if
        end do

        ! If not, interpolate hydro variables from parent cells
        if(nbuffer>0)then
          call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
          do j=0,twondim
            do ivar=1,nvar
              do i=1,nbuffer
                u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
              end do
            end do
          end do
          call interpol_hydro(u1,u2,nbuffer)
        endif

        ! Loop over 2x2x2 cells
        do k2=k2min,k2max
          do j2=j2min,j2max
            do i2=i2min,i2max

              ind_son=1+i2+2*j2+4*k2
              iskip=ncoarse+(ind_son-1)*ngridmax
              do i=1,nexist
                ind_cell(i)=iskip+igrid_nbor(ind_exist(i))
              end do

              i3=1; j3=1; k3=1
              if(ndim>0)i3=1+2*(i1-1)+i2
              if(ndim>1)j3=1+2*(j1-1)+j2
              if(ndim>2)k3=1+2*(k1-1)+k2

              ! Gather hydro variables
              do ivar=1,nvar
                do i=1,nexist
                  uloc(ind_exist(i),i3,j3,k3,ivar)=uold(ind_cell(i),ivar)
                end do
                do i=1,nbuffer
                  uloc(ind_nexist(i),i3,j3,k3,ivar)=u2(i,ind_son,ivar)
                end do
              end do

              ! Gather equilibrium model
              if(strict_equilibrium>0)then
                do idim=1,ndim
                  do i=1,nexist
                    req_loc(ind_exist(i),i3,j3,k3)=rho_eq(ind_cell(i))
                    peq_loc(ind_exist(i),i3,j3,k3)=p_eq(ind_cell(i))
                  end do
                  ! Use straight injection for buffer cells
                  do i=1,nbuffer
                    req_loc(ind_nexist(i),i3,j3,k3)=req2(i,ind_son)
                    peq_loc(ind_nexist(i),i3,j3,k3)=peq2(i,ind_son)
                  end do
                end do
              end if

              ! Gather gravitational acceleration
              if(poisson)then
                do idim=1,ndim
                  do i=1,nexist
                    gloc(ind_exist(i),i3,j3,k3,idim)=f(ind_cell(i),idim)
                  end do
                  ! Use straight injection for buffer cells
                  do i=1,nbuffer
                    gloc(ind_nexist(i),i3,j3,k3,idim)=f(ibuffer_father(i,0),idim)
                  end do
                end do
              end if

              ! Gather stellar momentum
              if(momentum_feedback>0)then
                do i=1,nexist
                  ploc(ind_exist(i),i3,j3,k3)=pstarold(ind_cell(i))
                end do
                ! Use straight injection for buffer cells
                do i=1,nbuffer
                  ploc(ind_nexist(i),i3,j3,k3)=pstarold(ibuffer_father(i,0))
                end do
              end if

              ! Gather refinement flag
              do i=1,nexist
                ok(ind_exist(i),i3,j3,k3)=son(ind_cell(i))>0
              end do
              do i=1,nbuffer
                ok(ind_nexist(i),i3,j3,k3)=.false.
              end do

            end do
          end do
        end do
        ! End loop over cells

      end do
    end do
  end do
  ! End loop over neighboring grids

  !-----------------------------------------------
  ! Compute flux using second-order Godunov method
  !-----------------------------------------------
  call unsplit(uloc,gloc,ploc,flux,tmp,dx,dx,dx,dtnew(ilevel),ncache)
  !--------------------------------------
  ! Store the fluxes for later use
  !--------------------------------------
  if (MC_tracer) then
    do idim=1,ndim
      i0=0; j0=0; k0=0
      if(idim==1)i0=1
      if(idim==2)j0=1
      if(idim==3)k0=1
      do k2=k2min,k2max
        do j2=j2min,j2max
          do i2=i2min,i2max
            ind_son=1+i2+2*j2+4*k2
            iskip=ncoarse+(ind_son-1)*ngridmax
            do i=1,ncache
              ind_cell(i)=iskip+ind_grid(i)
            end do
            i3=1+i2
            j3=1+j2
            k3=1+k2
            do i=1,ncache
              d = max(uold(ind_cell(i),1), smallr)
              ! Copy left flux
              fluxes(ind_cell(i),(idim-1)*2+1)= flux(i,i3   ,j3   ,k3,   1,idim)&
                / d
              ! Copy right flux
              fluxes(ind_cell(i),(idim-1)*2+2)=-flux(i,i3+i0,j3+j0,k3+k0,1,idim)&
                / d
            end do
          end do
        end do
      end do
    end do
  end if

  !------------------------------------------------
  ! Reset flux along direction at refined interface
  !------------------------------------------------
  do idim=1,ndim
    i0=0; j0=0; k0=0
    if(idim==1)i0=1
    if(idim==2)j0=1
    if(idim==3)k0=1
    do k3=k3min,k3max+k0
      do j3=j3min,j3max+j0
        do i3=i3min,i3max+i0
          do ivar=1,nvar
            do i=1,ncache
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                flux(i,i3,j3,k3,ivar,idim)=0.0d0
              end if
            end do
          end do
          if(pressure_fix)then
            do ivar=1,2
              do i=1,ncache
                if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                  tmp (i,i3,j3,k3,ivar,idim)=0.0d0
                end if
              end do
            end do
          end if
        end do
      end do
    end do
  end do
  !--------------------------------------
  ! Conservative update at level ilevel
  !--------------------------------------
  do idim=1,ndim
    i0=0; j0=0; k0=0
    if(idim==1)i0=1
    if(idim==2)j0=1
    if(idim==3)k0=1
    do k2=k2min,k2max
      do j2=j2min,j2max
        do i2=i2min,i2max
          ind_son=1+i2+2*j2+4*k2
          iskip=ncoarse+(ind_son-1)*ngridmax
          do i=1,ncache
            ind_cell(i)=iskip+ind_grid(i)
          end do
          i3=1+i2
          j3=1+j2
          k3=1+k2
          ! Update conservative variables new state vector
          do ivar=1,nvar
            do i=1,ncache
              unew(ind_cell(i),ivar)=unew(ind_cell(i),ivar)+ &
              & (flux(i,i3   ,j3   ,k3   ,ivar,idim) &
              & -flux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
            end do
          end do
          if(pressure_fix)then
            ! Update velocity divergence
            do i=1,ncache
              divu(ind_cell(i))=divu(ind_cell(i))+ &
              & (tmp(i,i3   ,j3   ,k3   ,1,idim) &
              & -tmp(i,i3+i0,j3+j0,k3+k0,1,idim))
            end do
            ! Update internal energy
            do i=1,ncache
              enew(ind_cell(i))=enew(ind_cell(i))+ &
              & (tmp(i,i3   ,j3   ,k3   ,2,idim) &
              & -tmp(i,i3+i0,j3+j0,k3+k0,2,idim))
            end do
          end if
        end do
      end do
    end do
  end do

  !--------------------------------------
  ! Conservative update at level ilevel-1
  !--------------------------------------
  ! Loop over dimensions
  do idim=1,ndim
    i0=0; j0=0; k0=0
    if(idim==1)i0=1
    if(idim==2)j0=1
    if(idim==3)k0=1

    !----------------------
    ! Left flux at boundary
    !----------------------
    ! Check if grids sits near left boundary
    ! and gather neighbor father cells index
    nb_noneigh=0
    do i=1,ncache
      if (son(nbor(ind_grid(i),2*idim-1))==0) then
        nb_noneigh = nb_noneigh + 1
        ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim-1)
        ind_cell(nb_noneigh) = i
      end if
    end do
    ! Conservative update of new state variables
    do ivar=1,nvar
      ! Loop over boundary cells
      do k3=k3min,k3max-k0
        do j3=j3min,j3max-j0
          do i3=i3min,i3max-i0
            do i=1,nb_noneigh
!$omp atomic update
              unew(ind_buffer(i),ivar)=unew(ind_buffer(i),ivar) &
              & -flux(ind_cell(i),i3,j3,k3,ivar,idim)*oneontwotondim
            end do
          end do
        end do
      end do
    end do
    if(pressure_fix)then
      ! Update velocity divergence
      do k3=k3min,k3max-k0
        do j3=j3min,j3max-j0
          do i3=i3min,i3max-i0
            do i=1,nb_noneigh
!$omp atomic update
              divu(ind_buffer(i))=divu(ind_buffer(i)) &
              & -tmp(ind_cell(i),i3,j3,k3,1,idim)*oneontwotondim
            end do
          end do
        end do
      end do
      ! Update internal energy
      do k3=k3min,k3max-k0
        do j3=j3min,j3max-j0
          do i3=i3min,i3max-i0
            do i=1,nb_noneigh
!$omp atomic update
              enew(ind_buffer(i))=enew(ind_buffer(i)) &
              & -tmp(ind_cell(i),i3,j3,k3,2,idim)*oneontwotondim
            end do
          end do
        end do
      end do
    end if

    !-----------------------
    ! Right flux at boundary
    !-----------------------
    ! Check if grids sits near right boundary
    ! and gather neighbor father cells index
    nb_noneigh=0
    do i=1,ncache
      if (son(nbor(ind_grid(i),2*idim))==0) then
        nb_noneigh = nb_noneigh + 1
        ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim)
        ind_cell(nb_noneigh) = i
      end if
    end do
    ! Conservative update of new state variables
    do ivar=1,nvar
      ! Loop over boundary cells
      do k3=k3min+k0,k3max
        do j3=j3min+j0,j3max
          do i3=i3min+i0,i3max
            do i=1,nb_noneigh
!$omp atomic update
              unew(ind_buffer(i),ivar)=unew(ind_buffer(i),ivar) &
              & +flux(ind_cell(i),i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
            end do
          end do
        end do
      end do
    end do
    if(pressure_fix)then
      ! Update velocity divergence
      do k3=k3min+k0,k3max
        do j3=j3min+j0,j3max
          do i3=i3min+i0,i3max
            do i=1,nb_noneigh
!$omp atomic update
              divu(ind_buffer(i))=divu(ind_buffer(i)) &
              & +tmp(ind_cell(i),i3+i0,j3+j0,k3+k0,1,idim)*oneontwotondim
            end do
          end do
        end do
      end do
      ! Update internal energy
      do k3=k3min+k0,k3max
        do j3=j3min+j0,j3max
          do i3=i3min+i0,i3max
            do i=1,nb_noneigh
!$omp atomic update
              enew(ind_buffer(i))=enew(ind_buffer(i)) &
              & +tmp(ind_cell(i),i3+i0,j3+j0,k3+k0,2,idim)*oneontwotondim
            end do
          end do
        end do
      end do
    end if

  end do
  ! End loop over dimensions

end subroutine godfine1
