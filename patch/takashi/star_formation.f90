#if NDIM==3
subroutine star_formation(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module, ONLY: XH=>X
  use constants, only: M_sun, Myr2sec, Gyr2sec, mH, pi, rhoc, twopi
  use random
  use mpi_mod
  use sf_log
  implicit none
#ifndef WITHOUTMPI
  integer::info,info2,dummy_io
  integer,parameter::tag=1120
#endif
  integer::ilevel
  !----------------------------------------------------------------------
  ! Description: This subroutine spawns star-particle of constant mass
  ! using a Poisson probability law if some gas condition are fulfilled.
  ! It modifies hydrodynamic variables according to mass conservation
  ! and assumes an isothermal transformation...
  ! On exit, the gas velocity and sound speed are unchanged.
  ! New star particles are synchronized with other collisionless particles.
  ! Array flag2 is used as temporary work space.
  ! Yann Rasera  10/2002-01/2003
  !----------------------------------------------------------------------
  ! local constants
  real(dp)::d0,mgas,mcell
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp):: scale_Msol, m_in_sol, scale_mcgs
  real(dp),dimension(1:twotondim,1:3)::xc
  ! other variables
  integer ::ncache,nnew,ivar,ngrid,icpu,index_star,ndebris_tot,ilun=10
  integer ::igrid,ix,iy,iz,ind,i,j,n,iskip,nx_loc,idim
  integer ::ntot,ntot_all,nstar_corrected,ncell
  logical ::ok_free
  real(dp)::d,x,y,z,u,v,w,e,tg,zg
  real(dp)::mstar,dstar,tstar,nISM,nCOM,phi_t,phi_x,theta,sigs,scrit,b_turb,zeta
  real(dp)::T2,nH,T_poly,cs2,cs2_poly,trel,t_dyn,t_ff,tdec,uvar
  real(dp)::RandNum
  real(dp)::ul,ur,fl,fr,trgv,alpha0, mach
  real(dp)::sigma2,sigma2_comp,sigma2_sole,lapld,flong,ftot,pcomp=0.3d0
  real(dp)::divv,divv2,curlv,curlva,curlvb,curlvc,curlv2
  real(dp)::d_alpha,xw2,vdotx,cnum,cden
  real(dp),dimension(1:3)::xoff,xbar
  real(dp)::birth_epoch,factG
  real(kind=8)::mlost_all,mtot_all
  real(kind=8)::sfw_t0   ! timer_sf_wait: time spent in the barrier
#ifndef WITHOUTMPI
  real(kind=8)::mlost,mtot
#endif
  real(kind=8)::PoissMean
  real(dp),dimension(1:3)::skip_loc
  real(dp)::dx,dx_loc,scale,vol_loc,dx_min,vol_min,d1,d2,d3,d4,d5,d6
  real(dp)::mdebris
  real(dp),dimension(1:nvector)::sfr_ff
  integer ,dimension(1:ncpu,1:IRandNumSize)::allseed
  integer ,dimension(1:nvector),save::ind_grid,ind_cell,ind_cell2,nstar
  integer ,dimension(1:nvector),save::ind_grid_new,ind_cell_new,ind_part
  integer ,dimension(1:nvector),save::ind_debris
  integer ,dimension(1:nvector,0:twondim)::ind_nbor
  integer ,dimension(threetondim)::ind_nborcube
  integer ,dimension(1:nvector,1:threetondim),save::nborcube
  ! TO ADDED 2026-11-22 (Ramses-FG 453a780): neighbour holds velocities (see get_27_neighbors); velocity of a neighbour
  logical ,dimension(threetondim)::nbor_prim
  logical ,dimension(1:nvector,1:threetondim)::nborcube_prim
  real(dp),dimension(1:3)::vnb
  logical ,dimension(1:nvector),save::ok,ok_new=.true.
  integer ,dimension(1:ncpu)::ntot_star_cpu,ntot_star_all
  character(LEN=80)::filename,filedir,fileloc,filedirini
  character(LEN=5)::nchar,ncharcpu
  logical::file_exist
#ifdef SOLVERmhd
  real(dp)::bx1,bx2,by1,by2,bz1,bz2,A,B,C,emag,beta,fbeta
#endif
#if NENER>0
  integer::irad
#endif
  real(kind=8)::vx, vy, vz, vx2, vy2, vz2, dtot
  ! omp_sf: star formation rate per free-fall time and the criterion of every cell of the level
  real(dp),allocatable,dimension(:)::sfr_cell
  logical ,allocatable,dimension(:)::ok_cell
  logical::thr,thr_sfr

  ! TODO: when f2008 is obligatory - remove this and replace erfc_pre_f08 below by
  ! the f2008 intrinsic erfc() function:
  real(dp) :: erfc_pre_f08
  if(numbtot(1,ilevel)==0) return
  if(.not. hydro)return
  if(ndim.ne.3)return
  if(static)return

  if(verbose)write(*,*)' Entering star_formation'

  call sf_log_open(ilun)

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_mcgs = scale_d * scale_l**3 ! get mass in units of g
  scale_Msol = scale_d * scale_l**3 / M_sun ! get mass in units of M_sun

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  dx_min=(0.5D0**nlevelmax)*scale
  vol_min=dx_min**ndim

  trel=sf_trelax*Myr2sec/scale_t ! relaxation timescale

  ! ISM density threshold from H/cc to code units
  nISM = n_star
  if(cosmo)then
    nCOM = del_star*omega_b*rhoc*(h0/100)**2/aexp**3*XH/mH
    nISM = MAX(nCOM,nISM)
  endif
  d0   = nISM/scale_nH

  ! Initial star particle mass
  if(m_star < 0d0)then
    mstar=n_star/(scale_nH*aexp**3)*vol_min
  else
    mstar=m_star*mass_sph
  endif
  dstar=mstar/vol_loc

  factG = 1d0
  if(cosmo) factG = 3d0/4d0/twopi*omega_m*aexp

  ! Birth epoch as proper time
  if(use_proper_time)then
    birth_epoch=texp
  else
    birth_epoch=t
  endif

  ! Cells center position relative to grid center position
  do ind=1,twotondim
    iz=(ind-1)/4
    iy=(ind-1-4*iz)/2
    ix=(ind-1-2*iy-4*iz)
    xc(ind,1)=(dble(ix)-0.5D0)*dx
    xc(ind,2)=(dble(iy)-0.5D0)*dx
    xc(ind,3)=(dble(iz)-0.5D0)*dx
  end do

  ! If necessary, initialize random number generator
  if(localseed(1)==-1)then
    call rans(ncpu,iseed,allseed)
    localseed=allseed(myid,1:IRandNumSize)
  end if

  !------------------------------------------------
  ! Convert hydro variables to primitive variables
  !------------------------------------------------
  ! patch/takashi (omp_sf): the conversion loops (here and at the end) work cell by cell
  ! and are threaded. The main loop is split in two: the star formation rate of every
  ! cell (the expensive part: 27 neighbours, velocity dispersion) is computed first, in
  ! parallel for sf_model 6 and 7 without sf_virial, and the Poisson draws follow serially in
  ! the original order, so the random number sequence and the result do not depend on
  ! the number of threads.
  ncache=active(ilevel)%ngrid
  thr=omp_sf.and.ncache>=omp_mg_mingrid
  thr_sfr=thr.and.(sf_model==6.or.sf_model==7).and.(.not.sf_virial)
!$omp parallel do private(igrid,ngrid,i,ind,iskip,ivar,d,u,v,w,e,ind_grid,ind_cell) &
#ifdef SOLVERmhd
!$omp & private(bx1,by1,bz1,bx2,by2,bz2) &
#endif
#if NENER>0
!$omp & private(irad) &
#endif
!$omp & schedule(static) if(thr)
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
      end do
      do i=1,ngrid
        d=uold(ind_cell(i),1)
        u=uold(ind_cell(i),2)/d
        v=uold(ind_cell(i),3)/d
        w=uold(ind_cell(i),4)/d
        e=uold(ind_cell(i),5)
#ifdef SOLVERmhd
        bx1=uold(ind_cell(i),6)
        by1=uold(ind_cell(i),7)
        bz1=uold(ind_cell(i),8)
        bx2=uold(ind_cell(i),nvar+1)
        by2=uold(ind_cell(i),nvar+2)
        bz2=uold(ind_cell(i),nvar+3)
        e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
        e=e-0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=0,nener-1
          e=e-uold(ind_cell(i),inener+irad)
        end do
#endif
        uold(ind_cell(i),1)=d
        uold(ind_cell(i),2)=u
        uold(ind_cell(i),3)=v
        uold(ind_cell(i),4)=w
        uold(ind_cell(i),5)=e/d
      end do
      do ivar=imetal,nvar
        do i=1,ngrid
          d=uold(ind_cell(i),1)
          w=uold(ind_cell(i),ivar)/d
          uold(ind_cell(i),ivar)=w
        end do
      end do
    end do
  end do
!$omp end parallel do

! get values of uold for density and velocities in virtual boundaries
#ifndef WITHOUTMPI
  ! separate timer labels for the two places where this routine waits for the other ranks
  ! (the exchange below and the collective sums after the main loop): TODO.md 2d-4
  call timer('sf - ghostzones','start')
  if(async_fwd(1)%active)then
    ! amr_step started the exchange (conservative variables) after the
    ! cooling of the emission grids: complete it and convert the virtual
    ! cells to velocities with the same operations as the active cells.
#ifdef SOLVERmhd
    call make_virtual_fine_dp_end(uold,nvar+3,1,4,ilevel,1)
#else
    call make_virtual_fine_dp_end(uold,nvar,1,4,ilevel,1)
#endif
    do icpu=1,ncpu
      do ind=1,twotondim
        iskip=ncoarse+(ind-1)*ngridmax
        do i=1,reception(icpu,ilevel)%ngrid
#ifdef LIGHT_MPI_COMM
          ncell=reception(icpu,ilevel)%pcomm%igrid(i)+iskip
#else
          ncell=reception(icpu,ilevel)%igrid(i)+iskip
#endif
          d=uold(ncell,1)
          uold(ncell,2)=uold(ncell,2)/d
          uold(ncell,3)=uold(ncell,3)/d
          uold(ncell,4)=uold(ncell,4)/d
        end do
      end do
    end do
  else
    ! density and velocities in one message per neighbour instead of four
#ifdef SOLVERmhd
    call make_virtual_fine_dp_nv(uold,nvar+3,1,4,ilevel)
#else
    call make_virtual_fine_dp_nv(uold,nvar,1,4,ilevel)
#endif
  end if
  call timer('star formation','start')
#endif

  !------------------------------------------------
  ! Compute number of new stars in each cell
  !------------------------------------------------
  ntot=0
  ndebris_tot=0
  ! Loop over grids
  ncache=active(ilevel)%ngrid
  allocate(sfr_cell(1:max(1,twotondim*ncache)),ok_cell(1:max(1,twotondim*ncache)))
!$omp parallel do schedule(static) if(thr_sfr) firstprivate(pcomp) &
!$omp & private(T2,T_poly,alpha0,b_turb,cs2,cs2_poly,curlv,curlv2,curlva,curlvb,curlvc,d,d1,d2,d3) &
!$omp & private(d4,d5,d6,divv,divv2,dtot,fl,flong,fr,ftot,i,ind,iskip,j,lapld,mach,nH,ncell,ngrid) &
!$omp & private(phi_t,phi_x,scrit,sigma2,sigma2_comp,sigma2_sole,sigs,t_dyn,t_ff,tdec,theta,trgv,ul) &
!$omp & private(ur,vx,vx2,vy,vy2,vz,vz2,zeta,d_alpha,xw2,vdotx,cnum,cden,xoff,xbar) &
#ifdef SOLVERmhd
!$omp & private(A,B,C,beta,emag,fbeta) &
#endif
!$omp & private(ind_grid,ind_cell,ind_cell2,ok,sfr_ff,nborcube,ind_nborcube,ind_nbor,nbor_prim,nborcube_prim,vnb)
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    ! Star formation criterion ---> logical array ok(i)
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
      end do
      ! Flag leaf cells
      do i=1,ngrid
        ok(i)=son(ind_cell(i))==0
      end do
      ! sf_model = 6: KM model with an instantaneous estimate
      if((sf_model==6 .or. sf_model==7) .and. (.not.sf_virial))then
        ! These models only need the 3x3x3 velocity dispersion for cells
        ! that pass the density criterion (no side effects on uold), so
        ! apply it first, and gather the 27 neighbours of all cells of the
        ! vector of grids at once (one get3cubefather per grid vector
        ! instead of two per cell; same neighbour mapping as get_27_neighbors).
        do i=1,ngrid
          if(ok(i) .and. uold(ind_cell(i),1)<=d0)ok(i)=.false.
        end do
        if(any(ok(1:ngrid)))call get_27_neighbors_grid(ind_grid,ngrid,ind,nborcube,nborcube_prim,ilevel)
      endif
      if(sf_virial .or. (sf_model .gt. 5))then
        do i=1,ngrid
          ! if cell is a leaf cell
          if (ok(i)) then
            ! Subgrid turbulence decay
            if (sf_model .lt. 6) then
              if(sf_tdiss.gt.0d0) then
                if(sf_compressive) then
                  tdec = sf_tdiss*dx_loc/sqrt(uold(ind_cell(i),ivirial1)+uold(ind_cell(i),ivirial2))
                  if(uold(ind_cell(i),ivirial1).gt.0d0) uold(ind_cell(i),ivirial1) = uold(ind_cell(i),ivirial1)*exp(-dtold(ilevel)/tdec)
                  if(uold(ind_cell(i),ivirial2).gt.0d0) uold(ind_cell(i),ivirial2) = uold(ind_cell(i),ivirial2)*exp(-dtold(ilevel)/tdec)
                else
                  tdec = sf_tdiss*dx_loc/sqrt(uold(ind_cell(i),ivirial1))
                  if(uold(ind_cell(i),ivirial1).gt.0d0) uold(ind_cell(i),ivirial1) = uold(ind_cell(i),ivirial1)*exp(-dtold(ilevel)/tdec)
                endif
              endif
            endif
            d         = uold(ind_cell(i),1)
            ! Compute temperature in K/mu
            T2        = (gamma-1.0d0)*uold(ind_cell(i),5)*scale_T2
            ! Correct from polytrope
            T_poly    = T2_star*(uold(ind_cell(i),1)*scale_nH/nISM)**(g_star-1.0d0)
            T2        = T2-T_poly
            ! Compute sound speed squared
            cs2       = (gamma-1.0d0)*uold(ind_cell(i),5)
            ! prevent numerical crash due to negative temperature
            cs2       = max(cs2,smallc**2)
            ! Correct from polytrope
            cs2_poly  = (T2_star/scale_T2)*(uold(ind_cell(i),1)*scale_nH/nISM)**(g_star-1.0d0)
            cs2       = cs2-cs2_poly
            ! We need to estimate the norm of the gradient of the velocity field in the cell (tensor of 2nd rank)
            ! i.e. || A ||^2 = trace( A A^T) where A = grad vec(v) is the tensor.
            ! So construct values of velocity field on the 6 faces of the cell using simple linear interpolation
            ! from neighbouring cell values and differentiate.
            ! Get neighbor cells if they exist, otherwise use straight injection from local cell
            ncell = 1 ! we just want the neighbors of that cell
            ind_cell2(1) = ind_cell(i)
            if (.not.(sf_model == 6 .or. sf_model == 7)) then
              ! The 6 face neighbours are not used by models 6 and 7
              call getnbor(ind_cell2,ind_nbor,ncell,ilevel)
              d1           = uold(ind_nbor(1,1),1) ; d2 = uold(ind_nbor(1,2),1) ; d3 = uold(ind_nbor(1,3),1)
              d4           = uold(ind_nbor(1,4),1) ; d5 = uold(ind_nbor(1,5),1) ; d6 = uold(ind_nbor(1,6),1)
            endif
            sigma2       = 0d0 ; sigma2_comp = 0d0 ; sigma2_sole = 0d0
            trgv         = 0d0 ; divv = 0d0 ; curlva = 0d0 ; curlvb = 0d0 ; curlvc = 0d0
            flong        = 0d0

            vx = 0 ; vy = 0 ; vz = 0 ; vx2 = 0 ; vy2 = 0 ; vz2 = 0
            dtot = 0
            d_alpha = d
            if (sf_model == 6 .or. sf_model == 7) then
              ! Mass-weighted velocity dispersion over the 3x3x3 cell cube.
              ! get_27_neighbors returns the coarser cell (one level down) that
              ! covers the region when a same-level neighbor does not exist,
              ! instead of falling back to the central cell itself.
              if (sf_virial) then
                call get_27_neighbors(ind_cell2,ind_nborcube,nbor_prim,ilevel)
              else
                ind_nborcube(1:threetondim) = nborcube(i,1:threetondim)
                nbor_prim(1:threetondim) = nborcube_prim(i,1:threetondim)
              endif
              do j=1,threetondim
                d1  = uold(ind_nborcube(j),1)
                ! TO MODIFIED 2026-11-22: uold holds velocities only in the level-ilevel cells this routine
                ! converted (active grids and the virtual grids of the level); a father cell (coarser level,
                ! returned where the neighbouring grid does not exist) still holds the momentum, which was
                ! summed as if it were a velocity.
                if (nbor_prim(j)) then
                  vnb(1:3) = uold(ind_nborcube(j),2:4)
                else
                  vnb(1:3) = uold(ind_nborcube(j),2:4)/d1
                end if
                vx  = vx  + d1*vnb(1)
                vy  = vy  + d1*vnb(2)
                vz  = vz  + d1*vnb(3)
                vx2 = vx2 + d1*vnb(1)**2
                vy2 = vy2 + d1*vnb(2)**2
                vz2 = vz2 + d1*vnb(3)**2
                dtot = dtot + d1
              end do
              vx = vx/dtot
              vy = vy/dtot
              vz = vz/dtot
              vx2 = vx2/dtot
              vy2 = vy2/dtot
              vz2 = vz2/dtot
              ! 1D velocity dispersion (sigma_1d^2 = sigma_3d^2/3), as in Kretschmer & Teyssier 2020:
              ! their alpha_vir and Mach number (M = sigma_1d/c_s) are both defined with sigma_1d.
              sigma2 = (vx2 + vy2 + vz2 - vx**2 - vy**2 - vz**2)/3d0
              ! sf_alpha_meandens: the virial parameter uses the mean density of the cube (the region over
              ! which sigma is measured) instead of the density of the central cell.
              if (sf_alpha_meandens) d_alpha = dtot/threetondim
              ! sf_sigma_noconv: remove the isotropic converging flow from the dispersion. A radial flow
              ! v - <v> = c (x - <x>) about the centre of mass of the cube is fitted by mass-weighted least
              ! squares; if c < 0 (convergence) the variance it explains, c^2 <|x-<x>|^2>, is subtracted (the
              ! residual of a one-parameter fit, so it is never negative). Expansion is kept.
              ! A father cell standing in for missing neighbours is placed at the nominal offset.
              if (sf_sigma_noconv) then
                xbar = 0 ; xw2 = 0 ; vdotx = 0
                do j=1,threetondim
                  d1 = uold(ind_nborcube(j),1)
                  if (nbor_prim(j)) then
                    vnb(1:3) = uold(ind_nborcube(j),2:4)
                  else
                    vnb(1:3) = uold(ind_nborcube(j),2:4)/d1
                  end if
                  xoff(1) = mod(j-1,3)-1 ; xoff(2) = mod((j-1)/3,3)-1 ; xoff(3) = (j-1)/9-1
                  xbar  = xbar  + d1*xoff
                  xw2   = xw2   + d1*sum(xoff**2)
                  vdotx = vdotx + d1*sum(vnb*xoff)
                end do
                xbar = xbar/dtot
                cnum = vdotx/dtot - (vx*xbar(1) + vy*xbar(2) + vz*xbar(3))
                cden = xw2/dtot - sum(xbar**2)
                if (cnum < 0d0 .and. cden > 0d0) sigma2 = max(sigma2 - cnum**2/cden/3d0, 0d0)
              end if
            else
              !!!!!!!!!!!!!!!!!!
              ! Divergence terms
              !!!!!!!!!!!!!!!!!!
              ul        = (d2*uold(ind_nbor(1,2),2) + d*uold(ind_cell(i),2))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),2) + d*uold(ind_cell(i),2))/(d1+d)
              if(sf_model.le.2) then
                fl     = (d2*f(ind_nbor(1,2),1)    + d*f(ind_cell(i),1))/(d2+d)
                fr     = (d1*f(ind_nbor(1,1),1)    + d*f(ind_cell(i),1))/(d1+d)
                flong  = flong+max((d2+d)/2*ul*fl-(d1+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ul        = (d4*uold(ind_nbor(1,4),3) + d*uold(ind_cell(i),3))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),3) + d*uold(ind_cell(i),3))/(d3+d)
              if(sf_model.le.2) then
                fl     = (d4*f(ind_nbor(1,4),2)    + d*f(ind_cell(i),2))/(d4+d)
                fr     = (d3*f(ind_nbor(1,3),2)    + d*f(ind_cell(i),2))/(d3+d)
                flong  = flong+max((d4+d)/2*ul*fl-(d3+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ul        = (d6*uold(ind_nbor(1,6),4) + d*uold(ind_cell(i),4))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),4) + d*uold(ind_cell(i),4))/(d5+d)
              if(sf_model.le.2) then
                fl     = (d6*f(ind_nbor(1,6),3)    + d*f(ind_cell(i),3))/(d6+d)
                fr     = (d5*f(ind_nbor(1,5),3)    + d*f(ind_cell(i),3))/(d5+d)
                flong  = flong+max((d6+d)/2*ul*fl-(d5+d)/2*ur*fr,0d0)
              endif
              sigma2_comp = sigma2_comp + (ur-ul)**2
              divv      = divv + (ur-ul)
              ftot      = flong
              !!!!!!!!!!!!
              ! Curl terms
              !!!!!!!!!!!!
              ul        = (d6*uold(ind_nbor(1,6),3) + d*uold(ind_cell(i),3))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),3) + d*uold(ind_cell(i),3))/(d5+d)
              if(sf_model.le.2) then
                fl     = (d6*f(ind_nbor(1,6),2)    + d*f(ind_cell(i),2))/(d6+d)
                fr     = (d5*f(ind_nbor(1,5),2)    + d*f(ind_cell(i),2))/(d5+d)
                ftot   = ftot+abs((d6+d)/2*ul*fl-(d5+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlva    = curlva-(ur-ul)
              ul        = (d4*uold(ind_nbor(1,4),4) + d*uold(ind_cell(i),4))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),4) + d*uold(ind_cell(i),4))/(d3+d)
              if(sf_model.le.2) then
                fl     = (d4*f(ind_nbor(1,4),3)    + d*f(ind_cell(i),3))/(d4+d)
                fr     = (d3*f(ind_nbor(1,3),3)    + d*f(ind_cell(i),3))/(d3+d)
                ftot   = ftot+abs((d4+d)/2*ul*fl-(d3+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlva    = (curlva + (ur-ul))
              ul        = (d6*uold(ind_nbor(1,6),2) + d*uold(ind_cell(i),2))/(d6+d)
              ur        = (d5*uold(ind_nbor(1,5),2) + d*uold(ind_cell(i),2))/(d5+d)
              if(sf_model.le.2) then
                fl     = (d6*f(ind_nbor(1,6),1)    + d*f(ind_cell(i),1))/(d6+d)
                fr     = (d5*f(ind_nbor(1,5),1)    + d*f(ind_cell(i),1))/(d5+d)
                ftot   = ftot+abs((d6+d)/2*ul*fl-(d5+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvb    = curlvb+(ur-ul)
              ul        = (d2*uold(ind_nbor(1,2),4) + d*uold(ind_cell(i),4))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),4) + d*uold(ind_cell(i),4))/(d1+d)
              if(sf_model.le.2) then
                fl     = (d2*f(ind_nbor(1,2),3)    + d*f(ind_cell(i),3))/(d2+d)
                fr     = (d1*f(ind_nbor(1,1),3)    + d*f(ind_cell(i),3))/(d1+d)
                ftot   = ftot+abs((d2+d)/2*ul*fl-(d1+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvb    = (curlvb - (ur-ul))
              ul        = (d4*uold(ind_nbor(1,4),2) + d*uold(ind_cell(i),2))/(d4+d)
              ur        = (d3*uold(ind_nbor(1,3),2) + d*uold(ind_cell(i),2))/(d3+d)
              if(sf_model.le.2) then
                fl     = (d4*f(ind_nbor(1,4),1)    + d*f(ind_cell(i),1))/(d4+d)
                fr     = (d3*f(ind_nbor(1,3),1)    + d*f(ind_cell(i),1))/(d3+d)
                ftot   = ftot+abs((d4+d)/2*ul*fl-(d3+d)/2*ur*fr)
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvc    = curlvc-(ur-ul)
              ul        = (d2*uold(ind_nbor(1,2),3) + d*uold(ind_cell(i),3))/(d2+d)
              ur        = (d1*uold(ind_nbor(1,1),3) + d*uold(ind_cell(i),3))/(d1+d)
              if(sf_model.le.2) then
                fl     = (d2*f(ind_nbor(1,2),2)    + d*f(ind_cell(i),2))/(d2+d)
                fr     = (d1*f(ind_nbor(1,1),2)    + d*f(ind_cell(i),2))/(d1+d)
                ftot   = ftot+abs((d2+d)/2*ul*fl-(d1+d)/2*ur*fr)
                pcomp  = flong/ftot
              endif
              sigma2_sole = sigma2_sole + (ur-ul)**2
              curlvc    = (curlvc + (ur-ul))
              sigma2    = sigma2_comp+sigma2_sole
              ! Trace of gradient velocity tensor
              trgv      = sigma2/dx_loc**2
              ! Velocity vector divergence
              divv      = divv/dx_loc
              ! Velocity vector curl
              curlv     = (curlva+curlvb+curlvc)/dx_loc
              divv2     = divv**2
              curlv2    = curlv**2
              ! Advect unresolved turbulence if a decay time is defined
              if(sf_tdiss.gt.0d0) then
                if(sf_compressive)then
                  uold(ind_cell(i),ivirial1) = max(uold(ind_cell(i),ivirial1),0d0)+sigma2_comp
                  uold(ind_cell(i),ivirial2) = max(uold(ind_cell(i),ivirial2),0d0)+sigma2_sole
                  sigma2_comp = uold(ind_cell(i),ivirial1)
                  sigma2_sole = uold(ind_cell(i),ivirial2)
                  sigma2      = sigma2_sole+sigma2_comp
                else
                  uold(ind_cell(i),ivirial1) = max(uold(ind_cell(i),ivirial1),0d0)+sigma2
                  sigma2 = uold(ind_cell(i),ivirial1)
                endif
              else
                if(sf_compressive)then
                  uold(ind_cell(i),ivirial1) = sigma2_comp
                  uold(ind_cell(i),ivirial2) = sigma2_sole
                else
                  uold(ind_cell(i),ivirial1) = sigma2
                endif
              endif
            endif
            ! Density criterion
            if(d<=d0) ok(i)=.false.
            if(ok(i)) then
              SELECT CASE (sf_model)
                ! Classical density threshold
               CASE (0)
                sfr_ff(i) = eps_star
                ! Multi-ff KM model
               CASE (1)
                ! Virial parameter
                alpha0    = (5.0d0*sigma2)/(pi*factG*d*dx_loc**2)
                ! Turbulent forcing parameter (Federrath 2008 & 2010)
                if(pcomp*ndim-1.0d0 == 0d0) then
                  zeta   = 0.5d0
                else
                  zeta   = ((pcomp-1.0d0)+sqrt((pcomp**2-pcomp)*(1.0d0-ndim)))/(pcomp*ndim-1.0d0)
                endif
                b_turb    = 1.0d0+(1.0d0/ndim-1.0d0)*zeta
#ifdef SOLVERmhd
                ! Best fit values to the Multi-ff KM model (MHD)
                phi_t     = 0.46d0
                phi_x     = 0.17d0
                A         = 0.5d0*(uold(ind_cell(i),6)+uold(ind_cell(i),nvar+1))
                B         = 0.5d0*(uold(ind_cell(i),7)+uold(ind_cell(i),nvar+2))
                C         = 0.5d0*(uold(ind_cell(i),8)+uold(ind_cell(i),nvar+3))
                emag      = 0.5d0*(A**2+B**2+C**2)
                beta      = uold(ind_cell(i),5)*d/max(emag,smallc**2*smallr)
                sigs      = log(1.0d0+(b_turb**2)*(sigma2/cs2)*beta/(beta+1.0d0))
                scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2)/(1.0d0+1.0d0/beta))
#else
                ! Best fit values to the Multi-ff KM model (Hydro)
                phi_t     = 0.49d0
                phi_x     = 0.19d0
                sigs      = log(1.0d0+(b_turb**2)*(sigma2/cs2))
                scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2))
#endif
                sfr_ff(i) = (eps_star*phi_t/2.0d0)*exp(3.0d0/8.0d0*sigs)*(2.0d0-erfc((sigs-scrit)/sqrt(2.0d0*sigs)))
                ! Multi-ff PN model
               CASE (2)
                ! Virial parameter
                alpha0    = (5.0d0*sigma2)/(pi*factG*d*dx_loc**2)
                ! Turbulent forcing parameter (Federrath 2008 & 2010)
                if(pcomp*ndim-1.0d0 == 0d0) then
                  zeta   = 0.5d0
                else
                  zeta   = ((pcomp-1.0d0)+sqrt((pcomp**2-pcomp)*(1.0d0-ndim)))/(pcomp*ndim-1.0d0)
                endif
                b_turb    = 1.0d0+(1.0d0/ndim-1.0d0)*zeta
#ifdef SOLVERmhd
                ! Best fit values to the Multi-ff PN model (MHD)
                phi_t     = 0.47d0
                theta     = 1.00d0
                A         = (uold(ind_cell(i),6)+uold(ind_cell(i),nvar+1))/2
                B         = (uold(ind_cell(i),7)+uold(ind_cell(i),nvar+2))/2
                C         = (uold(ind_cell(i),8)+uold(ind_cell(i),nvar+3))/2
                emag      = (A**2+B**2+C**2)/2
                beta      = uold(ind_cell(i),5)*d/max(emag,smallc**2*smallr)
                fbeta     = ((1+0.925d0*beta**(-3.0d0/2.0d0))**(2.0d0/3.0d0))/((1.0d0+1.0d0/beta)**2)
                sigs      = log(1.0d0+(b_turb**2)*(sigma2/cs2)*beta/(beta+1.0d0))
                scrit     = log(0.067d0/(theta**2)*alpha0*(sigma2/cs2)*fbeta)
#else
                ! Best fit values to the Multi-ff PN model (Hydro)
                phi_t     = 0.49d0
                theta     = 0.97d0
                sigs      = log(1.0d0+(b_turb**2)*(sigma2/cs2))
                scrit     = log(0.067d0/(theta**2)*alpha0*(sigma2/cs2))
#endif
                sfr_ff(i) = (eps_star*phi_t/2)*exp(3.0d0/8.0d0*sigs)*(2.0d0-erfc((sigs-scrit)/sqrt(2.0d0*sigs)))
                ! Virial criterion simple model
               CASE (3)
                ! Laplacian rho
                lapld     =       ((d1+d)/2)-2*d+((d2+d)/2)
                lapld     = lapld+((d3+d)/2)-2*d+((d4+d)/2)
                lapld     = lapld+((d5+d)/2)-2*d+((d6+d)/2)
                lapld     = lapld/(dx_loc/2)**2
                alpha0    = (trgv-cs2*lapld/d)/(4*pi*factG*d)
                if(alpha0<1.0.and.lapld<0.0) then
                  sfr_ff(i) = eps_star
                else
                  sfr_ff(i) = 0
                  ok(i)     = .false.
                endif
                ! Padoan 2012 "a simple SF law"
               CASE (4)
                ! Feedback efficiency
                t_dyn     = dx_loc/(2*sqrt(sigma2+cs2))
                t_ff      = 0.5427d0*sqrt(1/(factG*max(d,smallr)))
                sfr_ff(i) = eps_star*exp(-1.6d0*t_ff/t_dyn)
                ! Hopkins 2013
               CASE (5)
                alpha0    = 0.5d0*(divv2+curlv2)/(factG*d)
                if(alpha0<1.0) then
                  sfr_ff(i) = eps_star
                else
                  sfr_ff(i) = 0
                  ok(i)     = .false.
                endif
                ! instantaneous Kretshmer & Teyssier 2020
               CASE (6)
                ! Virial parameter
                !alpha0    = (5.0d0*sigma2)/(pi*factG*d*dx_loc**2)
                alpha0    = (1.1937*(sigma2+cs2))/(factG*d_alpha*dx_loc**2) ! 5/(4 pi/3)
                ! Turbulent forcing parameter (Federrath 2008 & 2010): &SF_PARAMS sf_b_turb (default 0.4*sqrt(3) = 0.69).
                ! Kretschmer & Teyssier 2020 give no value. Federrath's b is calibrated for the 3D rms Mach number;
                ! for the 1D Mach number used here the natural (mixed) forcing b_3d = 0.4 corresponds to 0.4*sqrt(3).
                ! (The default was 0.4 until 2026-11-24.)
                b_turb    = sf_b_turb
#ifdef SOLVERmhd
                ! Best fit values to the Multi-ff KM model (MHD)
                A         = 0.5d0*(uold(ind_cell(i),6)+uold(ind_cell(i),nvar+1))
                B         = 0.5d0*(uold(ind_cell(i),7)+uold(ind_cell(i),nvar+2))
                C         = 0.5d0*(uold(ind_cell(i),8)+uold(ind_cell(i),nvar+3))
                emag      = 0.5d0*(A**2+B**2+C**2)
                mach = sqrt(sigma2/cs2)
                beta      = uold(ind_cell(i),5)*d/max(emag,smallc**2*smallr)
                mach = mach/sqrt(1d0 + 1d0/beta)
                !sigs      = log(1.0d0+(b_turb**2)*(sigma2/cs2)*beta/(beta+1.0d0))
                sigs      = log(1.0d0+(b_turb**2)*mach**2)
                !scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2)/(1.0d0+1.0d0/beta))
                scrit = log(alpha0*(1 + 2*(mach**4)/(1 + mach**2)))
#else
                ! Best fit values to the Multi-ff KM model (Hydro)
                ! sigma2 is the 1D dispersion: M = sigma_1d/c_s (Kretschmer & Teyssier 2020), not the 3D rms Mach number
                mach = sqrt(sigma2/cs2)
                sigs      = log(1.0d0+(b_turb**2)*mach**2)
                !scrit     = log(((pi**2)/5)*(phi_x**2)*alpha0*(sigma2/cs2))
                scrit = log(alpha0*(1 + 2*(mach**4)/(1 + mach**2)))
#endif
                sfr_ff(i) = (eps_star/2.0d0)*exp(3.0d0/8.0d0*sigs)*(2.0d0-erfc((sigs-scrit)/sqrt(2.0d0*sigs)))
               CASE (7) ! Hopkins 2013
                alpha0    = (1.1937*(sigma2+cs2))/(factG*d_alpha*dx_loc**2) ! 5/(4 pi/3)
                if (d*scale_nH > 500) then
                  write(*,*) 'alpha0 = ', alpha0, ' sigma2 = ', sigma2, ' cs2 = ', cs2, 'nH = ', d*scale_nH
                endif
                if (alpha0<1.0) then
                  sfr_ff(i) = eps_star
                else
                  sfr_ff(i) = 0
                  ok(i)     = .false.
                endif
               CASE (8)
                alpha0    = (1.1937*(sigma2+cs2))/(factG*d*dx_loc**2) ! 5/(4 pi/3)
                sfr_ff(i) = eps_star * exp(-0.79*sqrt(alpha0))
              END SELECT
            endif
          endif
        end do
      else
        ! Density criterion
        do i=1,ngrid
          d=uold(ind_cell(i),1)
          if(d<=d0)ok(i)=.false.
        end do
        ! Temperature criterion
        do i=1,ngrid
          T2=uold(ind_cell(i),5)*scale_T2*(gamma-1.0d0)
          nH=max(uold(ind_cell(i),1),smallr)*scale_nH
          T_poly=T2_star*(nH/nISM)**(g_star-1.0d0)
          T2=T2-T_poly
          if(T2>2d4)ok(i)=.false.
        end do
      endif
      ! Geometrical criterion
      if(ivar_refine>0)then
        do i=1,ngrid
          d=uold(ind_cell(i),ivar_refine)
          if(d<=var_cut_refine)ok(i)=.false.
        end do
      endif
      ! Keep the result for the serial loop below
      do i=1,ngrid
        ok_cell((ind-1)*ncache+igrid+i-1)=ok(i)
        if(ok(i).and.(sf_virial.or.(sf_model.gt.5)))then
          sfr_cell((ind-1)*ncache+igrid+i-1)=sfr_ff(i)
        else
          sfr_cell((ind-1)*ncache+igrid+i-1)=eps_star
        end if
      end do
    end do
  end do
!$omp end parallel do

  ! Poisson draws, serial and in the original order
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
      end do
      do i=1,ngrid
        ok(i)=ok_cell((ind-1)*ncache+igrid+i-1)
        sfr_ff(i)=sfr_cell((ind-1)*ncache+igrid+i-1)
      end do
      ! Calculate number of new stars in each cell using Poisson statistics
      do i=1,ngrid
        nstar(i)=0
        if(ok(i))then
          ! Compute mean number of events
          d=uold(ind_cell(i),1)
          mcell=d*vol_loc
          ! Free fall time of an homogeneous sphere
          tstar= .5427d0*sqrt(1.0d0/(factG*max(d,smallr)))
          if((.not.sf_virial).and.(sf_model.lt.6)) sfr_ff(i) = eps_star
          ! Gas mass to be converted into stars
          mgas=dtnew(ilevel)*(sfr_ff(i)/tstar)*mcell
          ! Poisson mean
          PoissMean=mgas/mstar
          ! if((trel>0.).and.(.not.cosmo)) PoissMean = PoissMean*min((t/trel), 1.0d0)
          ! Compute Poisson realisation
          call poissdev(localseed,PoissMean,nstar(i))
          ! Compute depleted gas mass
          if((trel>0.).and.(.not.cosmo).and.(t<trel).and.(nstar(i) > 0)) then
            if (nstar(i)*mstar*scale_Msol > 1d2) then
              uold(ind_cell(i),5) = uold(ind_cell(i),5)  &
                + 1d-2*nstar(i)*mstar*scale_Msol*1d51/ &
                (scale_mcgs*scale_v**2)/mcell
            else
              call ranf(localseed, RandNum)
              if (RandNum < nstar(i)*mstar*scale_Msol*1d-2) then
                uold(ind_cell(i),5) = uold(ind_cell(i),5)  &
                  + 1d51/(scale_mcgs*scale_v**2)/mcell
              end if
            endif
            nstar(i) = 0 ! no star formation
          endif
          mgas=nstar(i)*mstar
          ! Security to prevent more than 90% of gas depletion
          if (mgas > 0.9d0*mcell) then
            nstar_corrected=int(0.9d0*mcell/mstar)
            mstar_lost=mstar_lost+(nstar(i)-nstar_corrected)*mstar
            nstar(i)=nstar_corrected
          endif
          ! Compute new stars local statistics
          mstar_tot=mstar_tot+nstar(i)*mstar
          if(nstar(i)>0)then
            ntot=ntot+1
            if(f_w>0)ndebris_tot=ndebris_tot+1
          endif
        endif
      enddo
      ! Store nstar in array flag2
      do i=1,ngrid
        flag2(ind_cell(i))=nstar(i)
      end do
    end do
  end do

  deallocate(sfr_cell,ok_cell)

  !---------------------------------
  ! Check for free particle memory
  !---------------------------------
#ifndef WITHOUTMPI
  ! patch/takashi (timer_sf_wait): the first reduction below absorbs the waiting for the slowest rank.
  ! A barrier with its own label separates that waiting from the cost of the reductions themselves.
  if(timer_sf_wait)then
    call timer('sf - wait','start')
    sfw_t0=MPI_WTIME()
    call MPI_BARRIER(MPI_COMM_WORLD,info)
    sfw_t0=MPI_WTIME()-sfw_t0
    ! per-step record of what the ranks were waiting for (update_time.f90)
    call timer('sf - diag','start')
    call sf_wait_diag(ilevel,sfw_t0)
  end if
#endif
  call timer('sf - reduce','start')
  ok_free=(numbp_free-ntot-ndebris_tot)>=0
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(numbp_free,numbp_free_tot,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  numbp_free_tot=numbp_free
#endif
  if(.not. ok_free)then
    write(*,*)'No more free memory for particles'
    write(*,*)'Increase npartmax'
#ifndef WITHOUTMPI
    call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
    stop
#endif
  end if

  !---------------------------------
  ! Compute global stars statistics
  !---------------------------------
#ifndef WITHOUTMPI
  mlost=mstar_lost; mtot=mstar_tot
  call MPI_ALLREDUCE(ntot,ntot_all,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(mtot,mtot_all,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(mlost,mlost_all,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  ntot_all=ntot
  mtot_all=mstar_tot
  mlost_all=mstar_lost
#endif
  ntot_star_cpu=0; ntot_star_all=0
  ntot_star_cpu(myid)=ntot
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(ntot_star_cpu,ntot_star_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  ntot_star_cpu(1)=ntot_star_all(1)
#endif
  do icpu=2,ncpu
    ntot_star_cpu(icpu)=ntot_star_cpu(icpu-1)+ntot_star_all(icpu)
  end do
  nstar_tot=nstar_tot+ntot_all
  if(myid==1)then
    if(ntot_all.gt.0)then
      write(*,'(" Level=",I6," New star=",I6," Tot=",I10," Mass=",1PE10.3," Lost=",0PF5.1,"%")')&
      & ilevel,ntot_all,nstar_tot,mtot_all,mlost_all/(mlost_all+mtot_all)*100.
    endif
  end if

  call timer('star formation','start')

  !------------------------------
  ! Create new star particles
  !------------------------------
  ! Starting identity number
  if(myid==1)then
    index_star=nstar_tot-ntot_all
  else
    index_star=nstar_tot-ntot_all+ntot_star_cpu(myid-1)
  end if

  ! Loop over grids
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
        ind_cell(i)=iskip+ind_grid(i)
      end do

      ! Flag cells with at least one new star
      do i=1,ngrid
        ok(i)=flag2(ind_cell(i))>0
      end do

      ! Gather new star arrays
      nnew=0
      do i=1,ngrid
        if (ok(i))then
          nnew=nnew+1
          ind_grid_new(nnew)=ind_grid(i)
          ind_cell_new(nnew)=ind_cell(i)
        end if
      end do

      ! Update linked list for stars
      call remove_free(ind_part,nnew)
      call add_list(ind_part,ind_grid_new,ok_new,nnew)

      ! Update linked list for debris
      if(f_w>0)then
        call remove_free(ind_debris,nnew)
        call add_list(ind_debris,ind_grid_new,ok_new,nnew)
      endif

      ! Calculate new star particle and modify gas density
      do i=1,nnew
        index_star=index_star+1

        ! Get gas variables
        n=flag2(ind_cell_new(i))
        d=uold(ind_cell_new(i),1)
        u=uold(ind_cell_new(i),2)
        v=uold(ind_cell_new(i),3)
        w=uold(ind_cell_new(i),4)
        x=(xg(ind_grid_new(i),1)+xc(ind,1)-skip_loc(1))*scale
        y=(xg(ind_grid_new(i),2)+xc(ind,2)-skip_loc(2))*scale
        z=(xg(ind_grid_new(i),3)+xc(ind,3)-skip_loc(3))*scale
        tg=uold(ind_cell_new(i),5)*(gamma-1)*scale_T2
        if(metal)zg=uold(ind_cell_new(i),imetal)

        ! Set star particle variables
        tp(ind_part(i)) = birth_epoch  ! Birth epoch
        mp(ind_part(i)) = n*mstar      ! Mass
        levelp(ind_part(i)) = ilevel   ! Level
        idp(ind_part(i)) = index_star  ! Star identity
        typep(ind_part(i))%family = FAM_STAR
        typep(ind_part(i))%tag = 0
        xp(ind_part(i),1) = x
        xp(ind_part(i),2) = y
        xp(ind_part(i),3) = z
        vp(ind_part(i),1) = u
        vp(ind_part(i),2) = v
        vp(ind_part(i),3) = w
        if(metal)zp(ind_part(i)) = zg  ! Initial star metallicity
#ifdef INIT_STELLAR_MASS
        mp0(ind_part(i)) = mp(ind_part(i)) ! Initial star particle mass
#endif
#ifdef STELLAR_POPULATION_MASS
        if (mp(ind_part(i))*scale_Msol > 1d2) then
          msp0(ind_part(i)) = mp(ind_part(i)) ! Initial mass of the stellar population
        else
          call ranf(localseed, RandNum)
          if (RandNum < mp(ind_part(i))*scale_Msol*1d-2) then
            msp0(ind_part(i)) = 1d2/scale_Msol ! 100 Msun
          else
            msp0(ind_part(i)) = 0 ! no energetic feedback from this particle
          endif
        endif
#endif

        ! Set GMC particle variables
        if(f_w>0)then
          ! Compute GMC mass without more than 50% of gas depletion
          mdebris=min(f_w*n*mstar,0.5d0*(d*vol_loc-n*mstar))
          ! Add supernova ejecta
          mdebris=mdebris+eta_sn*n*mstar
          ! Remove ejecta from the long lived star mass
          mp(ind_part(i))=n*mstar-eta_sn*n*mstar
          ! Set GMC particle variables
          tp(ind_debris(i))=birth_epoch  ! Birth epoch
          mp(ind_debris(i))=mdebris      ! Mass
          levelp(ind_debris(i))=ilevel   ! Level
          idp(ind_debris(i))=-n          ! Number of individual stars
          typep(ind_debris(i))%family = FAM_DEBRIS
          typep(ind_debris(i))%tag = 0
          xp(ind_debris(i),1)=x
          xp(ind_debris(i),2)=y
          xp(ind_debris(i),3)=z
          vp(ind_debris(i),1)=u
          vp(ind_debris(i),2)=v
          vp(ind_debris(i),3)=w
          ! GMC metallicity + yield from ejecta
          if(metal)zp(ind_debris(i))=zg+eta_sn*yield*(1-zg)*n*mstar/mdebris
        endif

        if(sf_log_properties) call sf_log_write_star(ilun,ind_part(i),ind_cell_new(i),ilevel,.true.)


      end do
      ! End loop over new star particles

      ! Modify gas density according to mass depletion
      do i=1,ngrid
        if(flag2(ind_cell(i))>0)then
          n=flag2(ind_cell(i))
          d=uold(ind_cell(i),1)
          uold(ind_cell(i),1)=max(d-n*dstar*(1.0d0+f_w),0.5d0*(d-n*dstar))
        endif
      end do

    end do
    ! End loop over cells
  end do
  ! End loop over grids

  !---------------------------------------------------------
  ! Convert hydro variables back to conservative variables
  !---------------------------------------------------------
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,i,ind,iskip,ivar,d,u,v,w,e,ind_grid,ind_cell) &
#ifdef SOLVERmhd
!$omp & private(bx1,by1,bz1,bx2,by2,bz2) &
#endif
#if NENER>0
!$omp & private(irad) &
#endif
!$omp & schedule(static) if(thr)
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    do ind=1,twotondim
      iskip=ncoarse+(ind-1)*ngridmax
      do i=1,ngrid
        ind_cell(i)=iskip+ind_grid(i)
      end do
      do i=1,ngrid
        d=uold(ind_cell(i),1)
        u=uold(ind_cell(i),2)
        v=uold(ind_cell(i),3)
        w=uold(ind_cell(i),4)
        e=uold(ind_cell(i),5)*d
#ifdef SOLVERmhd
        bx1=uold(ind_cell(i),6)
        by1=uold(ind_cell(i),7)
        bz1=uold(ind_cell(i),8)
        bx2=uold(ind_cell(i),nvar+1)
        by2=uold(ind_cell(i),nvar+2)
        bz2=uold(ind_cell(i),nvar+3)
        e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
        e=e+0.5d0*d*(u**2+v**2+w**2)
#if NENER>0
        do irad=0,nener-1
          e=e+uold(ind_cell(i),inener+irad)
        end do
#endif
        uold(ind_cell(i),1)=d
        uold(ind_cell(i),2)=d*u
        uold(ind_cell(i),3)=d*v
        uold(ind_cell(i),4)=d*w
        uold(ind_cell(i),5)=e
      end do
      do ivar=imetal,nvar
        do i=1,ngrid
          d=uold(ind_cell(i),1)
          w=uold(ind_cell(i),ivar)
          uold(ind_cell(i),ivar)=d*w
        end do
      end do
    end do
  end do
!$omp end parallel do

  call sf_log_close(ilun)

end subroutine star_formation
#endif
!################################################################
!################################################################
!################################################################
!################################################################
subroutine getnbor(ind_cell,ind_father,ncell,ilevel)
  use amr_commons
  implicit none
  integer::ncell,ilevel
  integer,dimension(1:nvector)::ind_cell
  integer,dimension(1:nvector,0:twondim)::ind_father
  !-----------------------------------------------------------------
  ! This subroutine determines the 2*ndim neighboring cells
  ! cells of the input cell (ind_cell).
  ! If for some reasons they don't exist, the routine returns
  ! the input cell.
  !-----------------------------------------------------------------
  integer::i,j,iok,ind
  integer,dimension(1:nvector),save::ind_grid_father,pos
  integer,dimension(1:nvector,0:twondim),save::igridn,igridn_ok
  integer,dimension(1:nvector,1:twondim),save::icelln_ok


  if(ilevel==1)then
    write(*,*) 'Warning: attempting to form stars on level 1 --> this is not allowed ...'
    return
  endif

  ! Get father cell
  do i=1,ncell
    ind_father(i,0)=ind_cell(i)
  end do

  ! Get father cell position in the grid
  do i=1,ncell
    pos(i)=(ind_father(i,0)-ncoarse-1)/ngridmax+1
  end do

  ! Get father grid
  do i=1,ncell
    ind_grid_father(i)=ind_father(i,0)-ncoarse-(pos(i)-1)*ngridmax
  end do

  ! Get neighboring father grids
  call getnborgrids(ind_grid_father,igridn,ncell)

  ! Loop over position
  do ind=1,twotondim

    ! Select father cells that sit at position ind
    do j=0,twondim
      iok=0
      do i=1,ncell
        if(pos(i)==ind)then
          iok=iok+1
          igridn_ok(iok,j)=igridn(i,j)
        end if
      end do
    end do

    ! Get neighboring cells for selected cells
    if(iok>0)call getnborcells(igridn_ok,ind,icelln_ok,iok)

    ! Update neighboring father cells for selected cells
    do j=1,twondim
      iok=0
      do i=1,ncell
        if(pos(i)==ind)then
          iok=iok+1
          if(icelln_ok(iok,j)>0)then
            ind_father(i,j)=icelln_ok(iok,j)
          else
            ind_father(i,j)=ind_cell(i)
          end if
        end if
      end do
    end do

  end do


end subroutine getnbor

!##### TO ADDED ###############################################
! To get 27 neighboring cell indeces. When a neighboring cell
! does not exist at the same level, it returns the index of a
! lower level cell that covers that region
!##############################################################
subroutine get_27_neighbors(ind_cell, neighbors, is_prim, ilevel)
  use amr_commons
  implicit none
  integer, dimension(1:nvector), intent(IN) ::ind_cell
  integer, intent(IN) :: ilevel
  integer, dimension(threetondim), intent(OUT) :: neighbors
  ! TO ADDED 2026-11-22 (Ramses-FG 453a780): is_prim(j) = .true. if neighbour j is a level-ilevel cell whose uold(2:4)
  ! star_formation has converted to velocities: here the active grids AND the virtual grids of other ranks
  ! (star_formation / star_formation_fg convert those too; ks converts the active grids only, so its is_prim is
  ! .false. for ghost grids). .false. for father cells (coarser level, used where the neighbouring grid does not
  ! exist) and for grids of the physical boundary regions (cpu_map = 0): their uold(2:4) is still the momentum,
  ! so the caller must divide by the density.
  logical, dimension(threetondim), intent(OUT) :: is_prim
  !logical, dimension(threetondim), intent(OUT) :: is_father
  integer :: ind_grid
  ! Working arrays
  integer, dimension(1:nvector) :: ind_father
  integer ,dimension(1:nvector,1:threetondim):: nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim) ::nbors_father_grids
  integer :: i, j, k, idx
  integer :: pos, iskip
  integer :: my_i, my_j, my_k ! cell coordinates in the grid (0 or 1)
  integer :: ni, nj, nk ! neighbor indices in each direction (-1, 0, 1)
  integer :: target_i, target_j, target_k ! target neighbor location
  integer :: father_idx, child_pos, child_grid

  pos = (ind_cell(1) - ncoarse - 1)/ngridmax + 1
  ind_grid = ind_cell(1) - ncoarse - (pos - 1)*ngridmax
  ind_father(1) = father(ind_grid)
  !is_father = .false.

  ! get 27 neighboring father cells
  call get3cubefather(ind_father, nbors_father_cells, &
    nbors_father_grids, 1, ilevel)

  ! find current location of the cell in its grid (1-8 -> 0-1, 0-1, 0-1)
  pos = (ind_cell(1) - ncoarse - 1) / ngridmax + 1
  my_k = (pos - 1) / 4
  my_j = ((pos - 1) - my_k * 4) / 2
  my_i = (pos - 1) - my_j * 2 - my_k * 4

  ! loop over all 27 neighbors
  idx = 0
  do k = -1, 1
    do j = -1, 1
      do i = -1, 1
        idx = idx + 1

        ! target neighbor location
        target_i = my_i + i
        target_j = my_j + j
        target_k = my_k + k

        ! check if the target neighbor is within the same grid (0 or 1 in each direction)
        if (target_i >= 0 .and. target_i <= 1 .and. &
          target_j >= 0 .and. target_j <= 1 .and. &
          target_k >= 0 .and. target_k <= 1) then
          ! neighbor is within the same grid
          child_pos = target_i + target_j * 2 + target_k * 4 + 1 ! back to (1-8)
          iskip = ncoarse + (child_pos - 1) * ngridmax
          neighbors(idx) = iskip + son(ind_father(1))
          is_prim(idx) = .true.
        else
          ! neighbor is outside the current grid, need to find the appropriate father cell
          ! determine which father cell contains the target neighbor
          ni = 1; nj = 1; nk = 1 ! default to (1,1,1)

          if (target_i < 0) ni = 0
          if (target_i > 1) ni = 2
          if (target_j < 0) nj = 0
          if (target_j > 1) nj = 2
          if (target_k < 0) nk = 0
          if (target_k > 1) nk = 2

          father_idx = 1 + ni + 3*nj + 9*nk

          child_grid = son(nbors_father_cells(1, father_idx))

          ni = 1; nj = 1; nk = 1 ! default to (1,1,1)

          if (target_i < 0) ni = 0
          if (target_i > 1) ni = 2
          if (target_j < 0) nj = 0
          if (target_j > 1) nj = 2
          if (target_k < 0) nk = 0
          if (target_k > 1) nk = 2

          father_idx = 1 + ni + 3*nj + 9*nk

          child_grid = son(nbors_father_cells(1, father_idx))

          if (child_grid > 0) then
            ! get the child position within that father cell's grid
            ! TO MODIFIED 2026-11-22 (from Ramses-FG 56e45b5): modulo (non-negative) instead of mod + "adjustment".
            ! mod(-1,2) = -1 in Fortran and the adjustment added only +1 (+2, +4) instead of +2 (+4, +8), so a
            ! target at -1 got the child index 0 of the neighbouring grid, i.e. the cell at -2 dx instead of -1 dx:
            ! for cells with ix (iy, iz) = 0 in their grid the 27-cell cube skipped the adjacent low-side cells.
            child_pos = 1 + modulo(target_i, 2) + 2*modulo(target_j, 2) + 4*modulo(target_k, 2)
            iskip = ncoarse + (child_pos - 1) * ngridmax
            neighbors(idx) = iskip + child_grid
            is_prim(idx) = (cpu_map(nbors_father_cells(1, father_idx)) > 0)
          else
            neighbors(idx) = nbors_father_cells(1, father_idx) ! use the father cell if no child exists
            is_prim(idx) = .false.
            !is_father(idx) = .true.
          endif
        endif
      end do
    end do
  end do
end subroutine get_27_neighbors

!##############################################################
! Vector version of get_27_neighbors for the cells at position
! ind (1..8) of a vector of grids: same neighbour mapping, but
! the 3x3x3 father cells are gathered once per grid vector.
!##############################################################
subroutine get_27_neighbors_grid(ind_grid, ngrid, ind, neighbors, is_prim, ilevel)
  use amr_commons
  implicit none
  integer, dimension(1:nvector), intent(IN) :: ind_grid
  integer, intent(IN) :: ngrid, ind, ilevel
  integer, dimension(1:nvector,1:threetondim), intent(OUT) :: neighbors
  logical, dimension(1:nvector,1:threetondim), intent(OUT) :: is_prim   ! as in get_27_neighbors
  integer, dimension(1:nvector) :: ind_father
  integer, dimension(1:nvector,1:threetondim) :: nbors_father_cells
  integer, dimension(1:nvector,1:twotondim) :: nbors_father_grids
  integer :: i, j, k, n, idx, iskip
  integer :: my_i, my_j, my_k, ni, nj, nk
  integer :: target_i, target_j, target_k
  integer :: father_idx, child_pos, child_grid

  do n = 1, ngrid
    ind_father(n) = father(ind_grid(n))
  end do
  call get3cubefather(ind_father, nbors_father_cells, nbors_father_grids, ngrid, ilevel)

  my_k = (ind - 1) / 4
  my_j = ((ind - 1) - my_k * 4) / 2
  my_i = (ind - 1) - my_j * 2 - my_k * 4

  idx = 0
  do k = -1, 1
    do j = -1, 1
      do i = -1, 1
        idx = idx + 1
        target_i = my_i + i
        target_j = my_j + j
        target_k = my_k + k
        if (target_i >= 0 .and. target_i <= 1 .and. &
          target_j >= 0 .and. target_j <= 1 .and. &
          target_k >= 0 .and. target_k <= 1) then
          child_pos = target_i + target_j * 2 + target_k * 4 + 1
          iskip = ncoarse + (child_pos - 1) * ngridmax
          do n = 1, ngrid
            neighbors(n, idx) = iskip + ind_grid(n)
            is_prim(n, idx) = .true.
          end do
        else
          ni = 1; nj = 1; nk = 1
          if (target_i < 0) ni = 0
          if (target_i > 1) ni = 2
          if (target_j < 0) nj = 0
          if (target_j > 1) nj = 2
          if (target_k < 0) nk = 0
          if (target_k > 1) nk = 2
          father_idx = 1 + ni + 3*nj + 9*nk
          ! TO MODIFIED 2026-11-22: modulo, as in get_27_neighbors (the low-side neighbour was the cell at -2 dx)
          child_pos = 1 + modulo(target_i, 2) + 2*modulo(target_j, 2) + 4*modulo(target_k, 2)
          iskip = ncoarse + (child_pos - 1) * ngridmax
          do n = 1, ngrid
            child_grid = son(nbors_father_cells(n, father_idx))
            if (child_grid > 0) then
              neighbors(n, idx) = iskip + child_grid
              is_prim(n, idx) = (cpu_map(nbors_father_cells(n, father_idx)) > 0)
            else
              neighbors(n, idx) = nbors_father_cells(n, father_idx)
              is_prim(n, idx) = .false.
            endif
          end do
        endif
      end do
    end do
  end do
end subroutine get_27_neighbors_grid
!##############################################################
!##############################################################
