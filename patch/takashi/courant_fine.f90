subroutine courant_fine(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
  use mpi_mod
#if USE_TURB==1
  use turb_commons
#endif
  implicit none
#ifndef WITHOUTMPI
  integer::info
  real(kind=8),dimension(3)::comm_buffin,comm_buffout
#endif
  integer::ilevel
  !----------------------------------------------------------------------
  ! Using the Courant-Friedrich-Levy stability condition,               !
  ! this routine computes the maximum allowed time-step.                !
  !----------------------------------------------------------------------
  integer::i,ivar,idim,ind,ncache,igrid,iskip
  integer::nleaf,ngrid,nx_loc
  integer,dimension(1:nvector),save::ind_grid,ind_cell,ind_leaf

  real(dp)::dt_lev,dx,vol,scale
  real(kind=8)::mass_loc,ekin_loc,eint_loc,dt_loc
  real(kind=8)::mass_all,ekin_all,eint_all,dt_all
  real(dp),dimension(1:nvector,1:nvar),save::uu
  real(dp),dimension(1:nvector,1:ndim),save::gg
  ! TO ADDED 2027-01-02 (dt limit diagnostic, timer_sf_wait only; docs/dt_limit_diag.md): the vector that holds the
  ! shortest time step of this rank, as cmpdt leaves it (1: gravity ratio, 2..ndim+1: velocity, ndim+2: wave speed)
  real(dp),dimension(1:nvector,1:ndim+2),save::uu_best
  integer,dimension(1:nvector),save::leaf_best
  integer::nleaf_best,k,kbest,icell,jgrid,ix,iy,iz
  real(dp)::dtcell,dtbest,dxc
  real(kind=8),dimension(2)::loc_in,loc_out
  real(kind=8),dimension(12)::cellbuf

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  mass_all=0.0d0; mass_loc=0.0d0
  ekin_all=0.0d0; ekin_loc=0.0d0
  eint_all=0.0d0; eint_loc=0.0d0
  dt_all=dtnew(ilevel); dt_loc=dt_all
  nleaf_best=0

  ! Mesh spacing at that level
  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5D0**ilevel*scale
  vol=dx**ndim

  ! Loop over active grids by vector sweeps
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do

     ! Loop over cells
     do ind=1,twotondim
        iskip=ncoarse+(ind-1)*ngridmax
        do i=1,ngrid
           ind_cell(i)=ind_grid(i)+iskip
        end do

        ! Gather leaf cells
        nleaf=0
        do i=1,ngrid
           if(son(ind_cell(i))==0)then
              nleaf=nleaf+1
              ind_leaf(nleaf)=ind_cell(i)
           end if
        end do

        ! Gather hydro variables
        do ivar=1,nvar
           do i=1,nleaf
              uu(i,ivar)=uold(ind_leaf(i),ivar)
           end do
        end do

        ! Gather gravitational acceleration
        gg=0.0d0
        if(poisson)then
           do idim=1,ndim
              do i=1,nleaf
                 gg(i,idim)=f(ind_leaf(i),idim)
              end do
           end do
        end if

#if USE_TURB==1
        if (turb .AND. turb_type/=3) then
           do idim=1,ndim
              do i=1,nleaf
                 gg(i,idim)=gg(i,idim)+fturb(ind_leaf(i),idim)
              end do
           end do
        end if
#endif

        ! Compute total mass
        do i=1,nleaf
           mass_loc=mass_loc+uu(i,1)*vol
        end do

        ! Compute total energy
        do i=1,nleaf
           ekin_loc=ekin_loc+uu(i,ndim+2)*vol
        end do

        ! Compute total internal energy
        do i=1,nleaf
           eint_loc=eint_loc+uu(i,ndim+2)*vol
        end do
        do ivar=1,ndim
           do i=1,nleaf
              eint_loc=eint_loc-0.5d0*uu(i,1+ivar)**2/max(uu(i,1),smallr)*vol
           end do
        end do
#if NENER>0
        do ivar=1,nener
           do i=1,nleaf
              eint_loc=eint_loc-uu(i,ndim+2+ivar)*vol
           end do
        end do
#endif

        ! Compute CFL time-step
        if(nleaf>0)then
           call cmpdt(uu,gg,dx,dt_lev,nleaf)
           if(timer_sf_wait)then
              if(dt_lev<dt_loc)then
                 nleaf_best=nleaf
                 uu_best(1:nleaf,1:ndim+2)=uu(1:nleaf,1:ndim+2)
                 leaf_best(1:nleaf)=ind_leaf(1:nleaf)
              end if
           end if
           dt_loc=min(dt_loc,dt_lev)
        end if

     end do
     ! End loop over cells

  end do
  ! End loop over grids

  ! Compute global quantities
#ifndef WITHOUTMPI
  comm_buffin(1)=mass_loc
  comm_buffin(2)=ekin_loc
  comm_buffin(3)=eint_loc
  call MPI_ALLREDUCE(comm_buffin,comm_buffout,3,MPI_DOUBLE_PRECISION,MPI_SUM,&
       &MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(dt_loc,dt_all,1,MPI_DOUBLE_PRECISION,MPI_MIN,&
       &MPI_COMM_WORLD,info)
  mass_all=comm_buffout(1)
  ekin_all=comm_buffout(2)
  eint_all=comm_buffout(3)
#endif
#ifdef WITHOUTMPI
  mass_all=mass_loc
  ekin_all=ekin_loc
  eint_all=eint_loc
  dt_all=dt_loc
#endif
  mass_tot=mass_tot+mass_all
  ekin_tot=ekin_tot+ekin_all
  eint_tot=eint_tot+eint_all

  ! TO ADDED 2027-01-02 (dt limit diagnostic): when the hydro limit is the shortest of this level and shorter than
  ! the shortest recorded step of the level in this coarse step, the rank that holds it tells which cell it is.
  ! All ranks see the same dt_all, dtnew and dtd_min, so they take this branch together.
  dtd_cand_ok(ilevel)=.false.
  if(timer_sf_wait)then
     if(dt_all<dtnew(ilevel).and.dt_all<dtd_min(ilevel))then
        loc_in(1)=dt_loc; loc_in(2)=dble(myid)
#ifndef WITHOUTMPI
        call MPI_ALLREDUCE(loc_in,loc_out,1,MPI_2DOUBLE_PRECISION,MPI_MINLOC,MPI_COMM_WORLD,info)
#else
        loc_out=loc_in
#endif
        cellbuf=0d0
        if(nint(loc_out(2))==myid.and.nleaf_best>0)then
           kbest=1; dtbest=huge(1.0_dp)
           do k=1,nleaf_best
              dtcell=dx/uu_best(k,ndim+2)*(sqrt(1d0+2d0*courant_factor*uu_best(k,1))-1d0)/uu_best(k,1)
              if(dtcell<dtbest)then
                 dtbest=dtcell; kbest=k
              end if
           end do
           icell=leaf_best(kbest)
           ind=(icell-ncoarse-1)/ngridmax+1
           jgrid=icell-ncoarse-(ind-1)*ngridmax
           iz=(ind-1)/4; iy=(ind-1-4*iz)/2; ix=ind-1-2*iy-4*iz
           dxc=0.5d0**ilevel
           cellbuf(1)=(xg(jgrid,1)+(dble(ix)-0.5d0)*dxc-dble(icoarse_min))*scale
#if NDIM>1
           cellbuf(2)=(xg(jgrid,2)+(dble(iy)-0.5d0)*dxc-dble(jcoarse_min))*scale
#endif
#if NDIM>2
           cellbuf(3)=(xg(jgrid,3)+(dble(iz)-0.5d0)*dxc-dble(kcoarse_min))*scale
#endif
           cellbuf(4)=uold(icell,1)                       ! density
           cellbuf(8)=uu_best(kbest,ndim+2)               ! wave speed: ndim*cs + sum |v|
           do idim=1,ndim
              cellbuf(4+idim)=uu_best(kbest,idim+1)       ! velocity
              cellbuf(8)=cellbuf(8)-abs(uu_best(kbest,idim+1))
           end do
           cellbuf(8)=cellbuf(8)/dble(ndim)               ! sound speed
           cellbuf(9)=uu_best(kbest,1)                    ! gravity strength ratio
           cellbuf(10)=dtbest
           cellbuf(11)=dble(myid)
           if(metal)cellbuf(12)=uold(icell,imetal)/max(uold(icell,1),smallr)
        end if
#ifndef WITHOUTMPI
        call MPI_BCAST(cellbuf,12,MPI_DOUBLE_PRECISION,nint(loc_out(2))-1,MPI_COMM_WORLD,info)
#endif
        dtd_cand(1:12,ilevel)=cellbuf
        dtd_cand_ok(ilevel)=.true.
     end if
  end if

  dtnew(ilevel)=MIN(dtnew(ilevel),dt_all)

111 format('   Entering courant_fine for level ',I2)

end subroutine courant_fine

subroutine check_cons(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
  use mpi_mod
  implicit none
#ifndef WITHOUTMPI
  integer::info
  real(kind=8),dimension(3)::comm_buffin,comm_buffout
#endif
  integer::ilevel
  !----------------------------------------------------------------------
  ! Check mass and energy conservation
  !----------------------------------------------------------------------
  integer::i,ivar,ind,ncache,igrid,iskip
  integer::nleaf,ngrid
  integer,dimension(1:nvector),save::ind_grid,ind_cell,ind_leaf

  real(dp)::dx,vol
  real(kind=8)::mass_loc,ekin_loc,eint_loc
  real(kind=8)::mass_all,ekin_all,eint_all
  real(dp),dimension(1:nvector,1:nvar),save::uu

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  mass_all=0.0d0; mass_loc=0.0d0
  ekin_all=0.0d0; ekin_loc=0.0d0
  eint_all=0.0d0; eint_loc=0.0d0

  ! Mesh spacing at that level
  dx=0.5D0**ilevel*boxlen
  vol=dx**ndim

  ! Loop over active grids by vector sweeps
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do

     ! Loop over cells
     do ind=1,twotondim
        iskip=ncoarse+(ind-1)*ngridmax
        do i=1,ngrid
           ind_cell(i)=ind_grid(i)+iskip
        end do

        ! Gather leaf cells
        nleaf=0
        do i=1,ngrid
           if(son(ind_cell(i))==0)then
              nleaf=nleaf+1
              ind_leaf(nleaf)=ind_cell(i)
           end if
        end do

        ! Gather hydro variables
        do ivar=1,nvar
           do i=1,nleaf
              uu(i,ivar)=uold(ind_leaf(i),ivar)
           end do
        end do

        ! Compute total mass
        do i=1,nleaf
           mass_loc=mass_loc+uu(i,1)*vol
        end do

        ! Compute total energy
        do i=1,nleaf
           ekin_loc=ekin_loc+uu(i,ndim+2)*vol
        end do

        ! Compute total internal energy
        do i=1,nleaf
           eint_loc=eint_loc+uu(i,ndim+2)*vol
        end do
        do ivar=1,ndim
           do i=1,nleaf
              eint_loc=eint_loc-0.5d0*uu(i,1+ivar)**2/max(uu(i,1),smallr)*vol
           end do
        end do
#if NENER>0
        do ivar=1,nener
           do i=1,nleaf
              eint_loc=eint_loc-uu(i,ndim+2+ivar)*vol
           end do
        end do
#endif
     end do
     ! End loop over cells
  end do
  ! End loop over grids

  ! Compute global quantities
#ifndef WITHOUTMPI
  comm_buffin(1)=mass_loc
  comm_buffin(2)=ekin_loc
  comm_buffin(3)=eint_loc
  call MPI_ALLREDUCE(comm_buffin,comm_buffout,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  mass_all=comm_buffout(1)
  ekin_all=comm_buffout(2)
  eint_all=comm_buffout(3)
#endif
#ifdef WITHOUTMPI
  mass_all=mass_loc
  ekin_all=ekin_loc
  eint_all=eint_loc
#endif
  mass_tot=mass_tot+mass_all
  ekin_tot=ekin_tot+ekin_all
  eint_tot=eint_tot+eint_all

111 format('   Entering check_cons for level ',I2)

end subroutine check_cons
!###########################################################
!###########################################################
subroutine dt_diag_report
  ! TO ADDED 2027-01-02 (dt limit diagnostic, timer_sf_wait only; docs/dt_limit_diag.md): one line per level that
  ! stepped in this coarse step, then the counters are reset. Nothing here feeds back into the run.
  use amr_commons
  use hydro_commons
  implicit none
  integer::ilevel,nb
  real(dp)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,dx,vmag,csk,speed
  character(len=5),dimension(0:dtd_ncat),parameter::cname=['none ','tff  ','aexp ','vsink','acc  ','rt   ','part ','hydro']
  if(myid==1)then
    call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
    do ilevel=levelmin,nlevelmax
      if(dtd_n(ilevel)==0)cycle
      nb=sum(dtd_bind(:,ilevel))
      if(nb==0)then
        write(*,'(a,i0,a,i3,a,i0,a)')' DT diag: step ',nstep_coarse,' level',ilevel,' steps ',dtd_n(ilevel),' own 0'
        cycle
      end if
      dx=0.5d0**ilevel*boxlen/dble(icoarse_max-icoarse_min+1)
      speed=courant_factor*dx/dtd_min(ilevel)*scale_v/1d5   ! signal speed a Courant condition would need [km/s]
      if(dtd_mincat(ilevel)==dtd_ncat)then
        vmag=sqrt(sum(dtd_cell(5:7,ilevel)**2))*scale_v/1d5
        csk=dtd_cell(8,ilevel)*scale_v/1d5
        write(*,'(a,i0,a,i3,a,i0,a,i0,a,7(1x,i0),a,es10.3,1x,a,a,i0,a,es9.2,a,3(1x,f13.10),'// &
          'a,es9.2,a,es9.2,a,es9.2,a,es9.2,a,3(1x,es10.2),a,es8.1,a,es9.2,a,i0)') &
          ' DT diag: step ',nstep_coarse,' level',ilevel,' steps ',dtd_n(ilevel),' own ',nb, &
          ' by tff/aexp/vsink/acc/rt/part/hydro',dtd_bind(1:dtd_ncat,ilevel),' min dt',dtd_min(ilevel), &
          trim(cname(dtd_mincat(ilevel))),' fine ',dtd_minstep(ilevel),' C*dx/dt[km/s]',speed, &
          ' cell x',dtd_cell(1:3,ilevel),' nH',dtd_cell(4,ilevel)*scale_nH,' T2[K]',dtd_cell(8,ilevel)**2/gamma*scale_T2, &
          ' cs[km/s]',csk,' |v|',vmag,' v',dtd_cell(5:7,ilevel)*scale_v/1d5,' gratio',dtd_cell(9,ilevel), &
          ' Z',dtd_cell(12,ilevel),' rank ',nint(dtd_cell(11,ilevel))
      else
        write(*,'(a,i0,a,i3,a,i0,a,i0,a,7(1x,i0),a,es10.3,1x,a,a,i0,a,es9.2)') &
          ' DT diag: step ',nstep_coarse,' level',ilevel,' steps ',dtd_n(ilevel),' own ',nb, &
          ' by tff/aexp/vsink/acc/rt/part/hydro',dtd_bind(1:dtd_ncat,ilevel),' min dt',dtd_min(ilevel), &
          trim(cname(dtd_mincat(ilevel))),' fine ',dtd_minstep(ilevel),' C*dx/dt[km/s]',speed
      end if
    end do
  end if
  dtd_n=0; dtd_bind=0; dtd_min=huge(1.0_dp); dtd_mincat=0; dtd_minstep=0
end subroutine dt_diag_report
