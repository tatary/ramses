subroutine cooling_fine(ilevel)
  use amr_commons
  use hydro_commons
  use cooling_module
#ifdef grackle
  use grackle_parameters
#endif
#ifdef RT
  use rt_cooling_module, only: cool_diag_init
#endif
  use mpi_mod
  implicit none
  integer::ilevel
  !-------------------------------------------------------------------
  ! Compute cooling for fine levels
  !-------------------------------------------------------------------
  integer::ncache,i,igrid,ngrid
  integer,dimension(1:nvector)::ind_grid

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Operator splitting step for cooling source term
  ! by vector sweeps
  ncache=active(ilevel)%ngrid
#ifdef RT
  if(timer_sf_wait)call cool_diag_init   ! counters of the stiff cells (rt_cooling_module.f90)
#endif
!$omp parallel do private(igrid,ngrid,i,ind_grid) schedule(dynamic,1) if(omp_cooling)
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    call coolfine1(ind_grid,ngrid,ilevel)
  end do
!$omp end parallel do

  if((cooling.and..not.neq_chem.and..not.cooling_ism).and.ilevel==levelmin.and.cosmo)then
#ifdef grackle
    if(use_grackle==0)then
      if(myid==1)write(*,*)'Computing new cooling table'
      call set_table(dble(aexp))
    endif
#else
    if(myid==1)write(*,*)'Computing new cooling table'
    call set_table(dble(aexp))
#endif
  endif

111 format('   Entering cooling_fine for level',i2)

end subroutine cooling_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cooling_fine_part(ilevel,ipart)
  use amr_commons
  use hydro_commons
  use cooling_module
#ifdef grackle
  use grackle_parameters
#endif
#ifdef RT
  use rt_cooling_module, only: cool_diag_init
#endif
  use mpi_mod
  implicit none
  integer::ilevel,ipart
  !-------------------------------------------------------------------
  ! Same as cooling_fine, done in two calls so that the owner -> virtual
  ! exchange of the result can overlap with the second one:
  !   ipart=1: the active grids that other cpus hold as virtual copies
  !            (the emission grids); after this call their values can be
  !            sent (make_virtual_fine_dp_start).
  !   ipart=2: the remaining active grids (and the cooling-table update
  !            that cooling_fine does after the sweep).
  ! Every cell is treated exactly as in cooling_fine (coolfine1 works
  ! cell by cell), only the order of the grids differs. The two lists
  ! are built in ipart=1 and reused in ipart=2.
  !-------------------------------------------------------------------
  integer::ncache,i,igrid,ngrid,icpu,nfirst,nlast,nlist
  integer,dimension(1:nvector)::ind_grid
  integer::igrid0
  logical,allocatable,dimension(:),save::is_emitted
  integer,allocatable,dimension(:),save::list
  integer,save::nemit=0,nrest=0,list_level=0
#ifdef LIGHT_MPI_COMM
  integer::idx,offset
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel,ipart

  if(ipart==1)then
     ! Build the ordered list: emission grids first, then the others
     ncache=active(ilevel)%ngrid
     if(.not.allocated(is_emitted))then
        allocate(is_emitted(1:ngridmax))
        is_emitted=.false.
     end if
     if(allocated(list))then
        if(size(list)<ncache)deallocate(list)
     end if
     if(.not.allocated(list))allocate(list(1:max(ncache,1)))
#ifndef WITHOUTMPI
#ifdef LIGHT_MPI_COMM
     do i=1,emission(ilevel)%ngrids_tot
        is_emitted(emission(ilevel)%igrid(i))=.true.
     end do
#else
     do icpu=1,ncpu
        do i=1,emission(icpu,ilevel)%ngrid
           is_emitted(emission(icpu,ilevel)%igrid(i))=.true.
        end do
     end do
#endif
#endif
     nfirst=0
     do i=1,ncache
        if(is_emitted(active(ilevel)%igrid(i)))then
           nfirst=nfirst+1
           list(nfirst)=active(ilevel)%igrid(i)
        end if
     end do
     nlast=nfirst
     do i=1,ncache
        if(.not.is_emitted(active(ilevel)%igrid(i)))then
           nlast=nlast+1
           list(nlast)=active(ilevel)%igrid(i)
        end if
     end do
     do i=1,nfirst
        is_emitted(list(i))=.false.
     end do
     nemit=nfirst
     nrest=nlast-nfirst
     list_level=ilevel
     igrid=1
     nlist=nemit
  else
     if(list_level/=ilevel.or.nemit+nrest/=active(ilevel)%ngrid)then
        write(*,*)'cooling_fine_part: part 2 without part 1',ilevel,list_level
        call clean_stop
     end if
     igrid=nemit+1
     nlist=nemit+nrest
  end if

  ! Operator splitting step for cooling source term by vector sweeps
  ! (OpenMP: coolfine1 is cell-local, so the sweeps are independent)
  igrid0=igrid
#ifdef RT
  if(timer_sf_wait)call cool_diag_init
#endif
!$omp parallel do private(igrid,ngrid,i,ind_grid) schedule(dynamic,1) if(omp_cooling)
  do igrid=igrid0,nlist,nvector
    ngrid=MIN(nvector,nlist-igrid+1)
    do i=1,ngrid
      ind_grid(i)=list(igrid+i-1)
    end do
    call coolfine1(ind_grid,ngrid,ilevel)
  end do
!$omp end parallel do

  if(ipart==2)then
     if((cooling.and..not.neq_chem.and..not.cooling_ism).and.ilevel==levelmin.and.cosmo)then
#ifdef grackle
        if(use_grackle==0)then
           if(myid==1)write(*,*)'Computing new cooling table'
           call set_table(dble(aexp))
        endif
#else
        if(myid==1)write(*,*)'Computing new cooling table'
        call set_table(dble(aexp))
#endif
     endif
  end if

111 format('   Entering cooling_fine_part for level',i2,' part',i2)

end subroutine cooling_fine_part
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine coolfine1(ind_grid,ngrid,ilevel)
  use amr_commons
  use hydro_commons
  use cooling_module
#ifdef grackle
  use grackle_parameters
#endif
#ifdef ATON
  use radiation_commons, ONLY: Erad
#endif
#ifdef RT
  use rt_parameters, only: nGroups, iGroups
  use rt_hydro_commons
  use rt_cooling_module, only: rt_solve_cooling,iIR,rt_isIRtrap &
    ,rt_pressBoost,iIRtrapVar,kappaSc,kappaAbs,is_kIR_T,rt_vc &
    ,cool_diag_new,cool_diag_where
  use constants, only: a_r, Myr2sec
#endif
  use mpi_mod
  implicit none
#if defined(grackle) && !defined(WITHOUTMPI)
  integer::info
#endif
  integer::ilevel,ngrid
  integer,dimension(1:nvector)::ind_grid
  !-------------------------------------------------------------------
  !-------------------------------------------------------------------
  integer::i,ind,iskip,idim,nleaf,nx_loc
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8)::dtcool,nISM,nCOM,damp_factor,cooling_switch,t_blast
  real(dp)::polytropic_constant
  integer,dimension(1:nvector)::ind_cell,ind_leaf
  real(kind=8),dimension(1:nvector)::nH,T2,delta_T2,ekk,err,emag
  real(kind=8),dimension(1:nvector)::T2min,Zsolar,boost
  real(dp),dimension(1:3)::skip_loc
  real(kind=8)::dx,dx_loc,scale,vol_loc
  logical,dimension(1:nvector)::cooling_on   ! (also used outside the RT block; was declared inside -> RT=0 build failed)
#ifdef RT
  integer::ii,ig,iNp,il
  integer::icdg                      ! cool_diag
  real(dp),dimension(1:3)::xcdg
  real(kind=8),dimension(1:nvector):: ekk_new,T2_new
  real(dp)::scale_Np,scale_Fp,work,Npc,Npnew, kIR, E_rad, TR
  real(dp),dimension(1:ndim)::Fpnew
  real(dp),dimension(nIons, 1:nvector):: xion
  real(dp),dimension(nGroups, 1:nvector):: Np, Np_boost, dNpdt
  real(dp),dimension(ndim, nGroups, 1:nvector):: Fp, Fp_boost, dFpdt
  real(dp),dimension(ndim, 1:nvector):: p_gas, u_gas
  real(kind=8)::f_trap, NIRtot, EIR_trapped, unit_tau, tau, Np2Ep
  real(kind=8)::aexp_loc, f_dust, xHII
  real(dp),dimension(nDim, nDim):: tEdd ! Eddington tensor
  real(dp),dimension(nDim):: flux
#endif
#ifdef grackle
  real(kind=8),dimension(1:nvector):: T2_new
#endif
#ifdef SOLVERmhd
  integer::neul=5
#else
  integer::neul=ndim+2
#endif
#if NENER>0
  integer::irad
#endif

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

  ! These were save arrays with initialisers; without save they must be set
  ! on every call (only partly assigned when rt_smooth / rt_vc /
  ! delayed_cooling are off)
  polytropic_constant=1
  cooling_on=.true.
  ! err/emag are only assigned with NENER>0 / MHD, delta_T2 only when cooling is on
  err=0d0; emag=0d0
#ifdef RT
  Np_boost=0d0; dNpdt=0d0; Fp_boost=0d0; dFpdt=0d0
#endif

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
#ifdef RT
  call rt_units(scale_Np, scale_Fp)
#endif

  ! Typical ISM density in H/cc
  nISM = n_star; nCOM=0
  if(cosmo)then
#ifdef grackle
    nCOM = del_star*omega_b*rhoc*(h0/100)**2/aexp**3*grackle_HydrogenFractionByMass/mH
#else
    nCOM = del_star*omega_b*rhoc*(h0/100)**2/aexp**3*X/mH
#endif
  endif
  nISM = MAX(nCOM,nISM)
  polytrope_rho_cu = polytrope_rho/scale_d

  ! Polytropic constant for Jeans length related polytropic EOS
  if(jeans_ncells>0)then
    polytropic_constant=2d0*(boxlen*jeans_ncells*0.5d0**dble(nlevelmax)*scale_l/aexp)**2/ &
    & twopi*6.67d-8*scale_d*(scale_t/scale_l)**2
  endif

#ifdef RT
#if NGROUPS>0
  if(rt_isIRtrap) then
    ! For conversion from photon number density to photon energy density:
    Np2Ep = scale_Np * group_egy(iIR) * eV2erg                       &
      * rt_pressBoost / scale_d / scale_v**2
  endif
#endif
  aexp_loc=aexp
  ! Allow for high-z UV background in noncosmo sims:
  if(.not. cosmo .and. haardt_madau .and. aexp_ini .le. 1.)              &
    aexp_loc = aexp_ini
#endif

  ! Loop over cells
  do ind=1,twotondim
    iskip=ncoarse+(ind-1)*ngridmax
    do i=1,ngrid
      ind_cell(i)=iskip+ind_grid(i)
    end do

    ! Gather leaf cells
    nleaf=0
    do i=1,ngrid
      if(son(ind_cell(i))==0)then
        nleaf=nleaf+1
        ind_leaf(nleaf)=ind_cell(i)
      end if
    end do
    if(nleaf.eq.0)cycle

    ! Compute rho
    do i=1,nleaf
      nH(i)=MAX(uold(ind_leaf(i),1),smallr)
    end do

    ! Compute metallicity in solar units
    if(metal)then
#ifdef grackle
      do i=1,nleaf
        Zsolar(i)=uold(ind_leaf(i),imetal)/nH(i)/grackle_SolarMetalFractionByMass
      end do
#else
      if (Zsolar_Asplund) then
        do i=1,nleaf
          Zsolar(i)=uold(ind_leaf(i),imetal)/nH(i)/0.0142d0
        end do
      else
        do i=1,nleaf
          Zsolar(i)=uold(ind_leaf(i),imetal)/nH(i)/0.02d0
        end do
      endif
#endif
    else
      do i=1,nleaf
        Zsolar(i)=z_ave
      end do
    endif

#ifdef RT
    ! Floor density (prone to go negative with strong rad. pressure):
    do i=1,nleaf
      uold(ind_leaf(i),1) = max(uold(ind_leaf(i),1),smallr)
    end do
    ! Initialise gas momentum and velocity for photon momentum abs.:
    do i=1,nleaf
      p_gas(:,i) = uold(ind_leaf(i),2:ndim+1) * scale_d * scale_v
      u_gas(:,i) = uold(ind_leaf(i),2:ndim+1) &
        /uold(ind_leaf(i),1) * scale_v
    end do

#if NGROUPS>0
    if(rt_isIRtrap) then  ! Gather also trapped photons for solve_cooling
      iNp=iGroups(iIR)
      do i=1,nleaf
        il=ind_leaf(i)
        rtuold(il,iNp) = rtuold(il,iNp) + uold(il,iIRtrapVar)/Np2Ep
        if(rt_smooth) &
          rtunew(il,iNp)= rtunew(il,iNp) + uold(il,iIRtrapVar)/Np2Ep
      end do
    endif

    if(rt_vc) then      ! Add/remove radiation work on gas. Eq A6 in RT15
      iNp=iGroups(iIR)
      do i=1,nleaf
        il=ind_leaf(i)
        NIRtot = rtuold(il,iNp)
        kIR  = kappaSc(iIR)
        if(is_kIR_T) then                        ! kIR depends on T_rad
          ! For rad. temperature,  weigh the energy in each group by
          ! its opacity over IR opacity (derived from IR temperature)
          E_rad = group_egy(iIR) * eV2erg * NIRtot * scale_Np
          TR = max(0d0, (E_rad*rt_c_fraction/a_r)**0.25d0)     ! IR temp.
          kIR = kappaAbs(iIR) * (TR/10d0)**2
          do ig=1,nGroups
            if(ig .ne. iIR)                                         &
              E_rad = E_rad + kappaAbs(ig) / kIR                 &
              * max(rtuold(il,iGroups(ig)),smallNp)        &
              * eV2erg * scale_Np
          end do
          TR = max(0d0,(E_rad*rt_c_fraction/a_r)**0.25d0)   ! Rad. temp.
          ! Set the IR opacity according to the rad. temperature:
          kIR  = kappaSc(iIR)  * (TR/10d0)**2 * exp(-TR/1d3)
        endif
        kIR = kIR*scale_d*scale_l           !  Convert to code units
        flux = rtuold(il,iNp+1:iNp+ndim)
        xHII = uold(il,iIons-1+ixHII)/uold(il,1)
        f_dust = (1d0-xHII)                     ! No dust in ionised gas
        work = scale_v/c_cgs * kIR * sum(uold(il,2:ndim+1)*flux) &
          * Zsolar(i) * f_dust * dtnew(ilevel) !               Eq A6

        uold(il,neul) = uold(il,neul) &    ! Add work to gas energy
          + work * group_egy(iIR) &
          * eV2erg / scale_d / scale_v**2 / scale_l**3

        rtuold(il,iNp) = rtuold(il,iNp) - work !Remove from rad density
        rtuold(il,iNp) = max(rtuold(il,iNp),smallnp)
        call reduce_flux(rtuold(il,iNp+1:iNp+ndim),rtuold(il,iNp)*rt_c)
      enddo
    endif
#endif
#endif

    ! Compute thermal pressure
    do i=1,nleaf
      T2(i)=uold(ind_leaf(i),neul)
    end do
    do i=1,nleaf
      ekk(i)=0.0d0
    end do
    do idim=2,neul-1
      do i=1,nleaf
        ekk(i)=ekk(i)+0.5d0*uold(ind_leaf(i),idim)**2/nH(i)
      end do
    end do
    do i=1,nleaf
      err(i)=0.0d0
    end do
#if NENER>0
    do irad=0,nener-1
      do i=1,nleaf
        err(i)=err(i)+uold(ind_leaf(i),inener+irad)
      end do
    end do
#endif
    do i=1,nleaf
      emag(i)=0.0d0
    end do
#ifdef SOLVERmhd
    do idim=1,3
      do i=1,nleaf
        emag(i)=emag(i)+0.125d0*(uold(ind_leaf(i),idim+5)+uold(ind_leaf(i),idim+nvar))**2
      end do
    end do
#endif
    do i=1,nleaf
      T2(i)=(gamma-1.0d0)*(T2(i)-ekk(i)-err(i)-emag(i))
    end do

    ! Compute T2=T/mu in Kelvin
    do i=1,nleaf
      T2(i)=T2(i)/nH(i)*scale_T2
    end do

    ! Compute nH in H/cc
    do i=1,nleaf
      nH(i)=nH(i)*scale_nH
    end do

    ! Compute radiation boost factor
    if(self_shielding)then
      do i=1,nleaf
        boost(i)=MAX(exp(-nH(i)/0.01d0),1.0D-20)
      end do
#ifdef ATON
    else if (aton) then
      do i=1,nleaf
        boost(i)=MAX(Erad(ind_leaf(i))/J0simple(aexp), &
        &                   J0min/J0simple(aexp) )
      end do
#endif
    else
      do i=1,nleaf
        boost(i)=1
      end do
    endif

    !==========================================
    ! Compute temperature from polytrope EOS
    !==========================================
    if(barotropic_eos.and.(barotropic_eos_form.ne.'legacy'))then
      do i=1,nleaf
        ! analytic EOS
        call barotropic_eos_temperature(nH(i), T2min(i))
      enddo
    else
      ! cooling floor
      if(jeans_ncells>0)then
        do i=1,nleaf
          T2min(i) = nH(i)*polytropic_constant*scale_T2
        end do
      else
        do i=1,nleaf
          T2min(i) = T2_star*(nH(i)/nISM)**(g_star-1.0d0)
        end do
      endif
    endif
    !==========================================
    ! You can put your own polytrope EOS here
    !==========================================

    if(cooling)then
      ! Compute thermal temperature by subtracting polytrope
      do i=1,nleaf
        T2(i) = min(max(T2(i)-T2min(i),T2_min_fix),T2max)
      end do
    endif

    ! Compute cooling time step in second
    dtcool = dtnew(ilevel)*scale_t

#ifdef RT
    if(neq_chem) then
      ! Get the ionization fractions
      do ii=0,nIons-1
        do i=1,nleaf
          xion(1+ii,i) = uold(ind_leaf(i),iIons+ii)/uold(ind_leaf(i),1)
        end do
      end do

      ! Get photon densities and flux magnitudes
      do ig=1,nGroups
        iNp=iGroups(ig)
        do i=1,nleaf
          il=ind_leaf(i)
          Np(ig,i)        = scale_Np * rtuold(il,iNp)
          Fp(1:ndim, ig, i) = scale_Fp * rtuold(il,iNp+1:iNp+ndim)
        enddo
        if(rt_smooth) then                           ! Smooth RT update
          do i=1,nleaf !Calc addition per sec to Np, Fp for current dt
            il=ind_leaf(i)
            Npnew = scale_Np * rtunew(il,iNp)
            Fpnew = scale_Fp * rtunew(il,iNp+1:iNp+ndim)
            dNpdt(ig,i)   = (Npnew - Np(ig,i)) / dtcool
            dFpdt(:,ig,i) = (Fpnew - Fp(:,ig,i)) / dtcool
          end do
        end if
      end do

      if(cooling .and. delayed_cooling .and. .not. cooling_ism) then
        cooling_on(1:nleaf)=.true.
        do i=1,nleaf
          if(uold(ind_leaf(i),idelay)/uold(ind_leaf(i),1) .gt. 1d-3) &
            cooling_on(i)=.false.
        end do
      end if
      if(barotropic_eos)cooling_on(1:nleaf)=.false.
      if(fcool_stop>0d0) then !FG feedback (merge_ks): cooling-stop timer [Myr] set by SNe (ivar_coolstop)
        do i=1,nleaf
          if(uold(ind_leaf(i),ivar_coolstop) .gt. 0d0) then
            cooling_on(i)=.false.
            uold(ind_leaf(i),ivar_coolstop) = MAX(uold(ind_leaf(i),ivar_coolstop) - dtnew(ilevel)*scale_t/Myr2sec, 0d0)
          endif
        end do
      end if
    endif

    if(rt_vc) then ! Do the Lorentz boost. Eqs A4 and A5. in RT15
      do i=1,nleaf
        do ig=1,nGroups
          Npc=Np(ig,i)*rt_c_cgs
          call cmp_Eddington_tensor(Npc,Fp(:,ig,i),tEdd)
          Np_boost(ig,i) = - 2d0/c_cgs/rt_c_cgs * sum(u_gas(:,i)*Fp(:,ig,i))
          do idim=1,ndim
            Fp_boost(idim,ig,i) =  &
              -u_gas(idim,i)*Np(ig,i) * rt_c_cgs/c_cgs &
              -sum(u_gas(:,i)*tEdd(idim,:))*Np(ig,i)*rt_c_cgs/c_cgs
          end do
        end do
        Np(:,i)   = Np(:,i) + Np_boost(:,i)
        Fp(:,:,i) = Fp(:,:,i) + Fp_boost(:,:,i)
      end do
    endif
#endif

    ! grackle tabular cooling
#ifdef grackle
    if(use_grackle==1)then
      gr_rank = 3
      do i = 1, gr_rank
        gr_dimension(i) = 1
        gr_start(i) = 0
        gr_end(i) = 0
      enddo
      gr_dimension(1) = nvector
      gr_end(1) = nleaf - 1

      if(cosmo)then
        my_grackle_units%a_value = aexp
        my_grackle_units%density_units = scale_d
        my_grackle_units%length_units = scale_l
        my_grackle_units%time_units = scale_t
        my_grackle_units%velocity_units = scale_v
      endif

      do i = 1, nleaf
        gr_density(i) = uold(ind_leaf(i),1)
        if(metal)then
          gr_metal_density(i) = uold(ind_leaf(i),imetal)
        else
          gr_metal_density(i) = uold(ind_leaf(i),1)*grackle_SolarMetalFractionByMass*z_ave
        endif
        gr_energy(i) = T2(i)/(scale_T2*(gamma-1.0d0))
        gr_HI_density(i) = grackle_HydrogenFractionByMass*gr_density(i)
        gr_HeI_density(i) = (1.0d0-grackle_HydrogenFractionByMass)*gr_density(i)
        gr_DI_density(i) = grackle_DeuteriumToHydrogenRatio*gr_density(i)
      enddo
      ! Update grid properties
      my_grackle_fields%grid_rank = gr_rank
      my_grackle_fields%grid_dx = dx_loc

      iresult = solve_chemistry(my_grackle_units, my_grackle_fields, %VAL(dtnew(ilevel)))
      if(iresult.eq.0)then
        write(*,*) 'Grackle: error in solve_chemistry'
#ifndef WITHOUTMPI
        call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
        stop
#endif
      endif

      do i = 1, nleaf
        T2_new(i) = gr_energy(i)*scale_T2*(gamma-1.0d0)
      end do
      delta_T2(1:nleaf) = T2_new(1:nleaf) - T2(1:nleaf)
    else
      ! Compute net cooling at constant nH
      if(cooling.and..not.neq_chem)then
        if(cooling_ism) then
          ! Use cooling from cooling_module_frig described in Audit & Hennebelle 2005
          call solve_cooling_ism(nH,T2,dtcool,delta_T2,nleaf)
        else
          ! Use classical ramses cooling
          call solve_cooling(nH,T2,Zsolar,boost,dtcool,delta_T2,nleaf)
        endif
      endif
    endif
#else
    ! Compute net cooling at constant nH
    if(cooling.and..not.neq_chem)then
      if(cooling_ism) then
        ! Use cooling from cooling_module_frig described in Audit & Hennebelle 2005
        call solve_cooling_ism(nH,T2,dtcool,delta_T2,nleaf)
      else
        ! Use classical ramses cooling
        call solve_cooling(nH,T2,Zsolar,boost,dtcool,delta_T2,nleaf)
      endif
    endif
#endif
#ifdef RT
    if(neq_chem) then
      T2_new(1:nleaf) = T2(1:nleaf)
      call rt_solve_cooling(T2_new, xion, Np, Fp, p_gas, dNpdt, dFpdt  &
        , nH, cooling_on, Zsolar, dtcool, aexp_loc,nleaf                   &
        , dx_SS=scale_l*dx_loc)   ! shielding length [cm] = cell size (LW self-shielding)
      ! cool_diag (timer_sf_wait): level and position of the cell recorded by this call, if any
      icdg=cool_diag_new()
      if(icdg>0)then
        xcdg=0d0
        do idim=1,ndim
          xcdg(idim)=(xg(ind_leaf(icdg)-iskip,idim) &
            +(dble(iand(ishft(ind-1,1-idim),1))-0.5d0)*dx-skip_loc(idim))*scale
        end do
        call cool_diag_where(ilevel,xcdg)
      end if
      delta_T2(1:nleaf) = T2_new(1:nleaf) - T2(1:nleaf)
    endif
#endif

#ifdef RT
    if(.not. static) then
      ! Update gas momentum and kinetic energy:
      do i=1,nleaf
        uold(ind_leaf(i),2:neul-1) = p_gas(:,i) /scale_d /scale_v
      end do
      ! Energy update ==================================================
      ! Calculate NEW pressure from updated momentum
      ekk_new(1:nleaf) = 0d0
      do i=1,nleaf
        do idim=2,neul-1
          ekk_new(i) = ekk_new(i) &
            + 0.5*uold(ind_leaf(i),idim)**2 / uold(ind_leaf(i),1)
        end do
      end do
      do i=1,nleaf
        ! Update the pressure variable with the new kinetic energy:
        uold(ind_leaf(i),neul) = uold(ind_leaf(i),neul)           &
          - ekk(i) + ekk_new(i)
      end do
      do i=1,nleaf
        ekk(i)=ekk_new(i)
      end do

#if NGROUPS>0
      if(rt_vc) then ! Photon work: subtract from the IR ONLY radiation
        do i=1,nleaf
          Np(iIR,i) = Np(iIR,i) + (ekk(i) - ekk_new(i))              &
            /scale_d/scale_v**2 / group_egy(iIR) / eV2erg
        end do
      endif
#endif
      ! End energy update ==============================================
    endif ! if(.not. static)
#endif

    ! Compute rho
    do i=1,nleaf
      nH(i) = nH(i)/scale_nH
    end do

    ! Deal with cooling
    if(cooling.or.neq_chem)then
      ! Compute net energy sink
      do i=1,nleaf
        delta_T2(i) = delta_T2(i)*nH(i)/scale_T2/(gamma-1.0d0)
      end do
      ! Compute initial fluid internal energy
      do i=1,nleaf
        T2(i) = T2(i)*nH(i)/scale_T2/(gamma-1.0d0)
      end do
      ! Turn off cooling in blast wave regions
      if(delayed_cooling)then
        do i=1,nleaf
          cooling_switch = uold(ind_leaf(i),idelay)/max(uold(ind_leaf(i),1),smallr)
          if(cooling_switch > 1d-3)then
            delta_T2(i) = MAX(delta_T2(i),real(0,kind=dp))
          endif
        end do
      endif
    endif

    ! Compute polytrope internal energy
    do i=1,nleaf
      T2min(i) = T2min(i)*nH(i)/scale_T2/(gamma-1.0d0)
    end do

    ! Update fluid internal energy
    if(cooling.or.neq_chem)then
      do i=1,nleaf
        T2(i) = T2(i) + delta_T2(i)
      end do
    endif

    ! Update total fluid energy
    if(barotropic_eos)then
      do i=1,nleaf
        uold(ind_leaf(i),neul) = T2min(i) + ekk(i) + err(i) + emag(i)
      end do
    else if(cooling .or. neq_chem)then
      do i=1,nleaf
        uold(ind_leaf(i),neul) = T2(i) + T2min(i) + ekk(i) + err(i) + emag(i)
      end do
    endif

    ! Update delayed cooling switch
    if(delayed_cooling)then
      t_blast=t_diss*Myr2sec
      damp_factor=exp(-dtcool/t_blast)
      do i=1,nleaf
        uold(ind_leaf(i),idelay)=max(uold(ind_leaf(i),idelay)*damp_factor,0d0)
      end do
    endif

#ifdef RT
    if(neq_chem) then
      ! Update ionization fraction
      do ii=0,nIons-1
        do i=1,nleaf
          uold(ind_leaf(i),iIons+ii) = xion(1+ii,i)*nH(i)
        end do
      end do
    endif
#if NGROUPS>0
    if(rt) then
      ! Update photon densities and flux magnitudes
      do ig=1,nGroups
        do i=1,nleaf
          rtuold(ind_leaf(i),iGroups(ig)) = (Np(ig,i)-Np_boost(ig,i)) /scale_Np
          rtuold(ind_leaf(i),iGroups(ig)) = &
            max(rtuold(ind_leaf(i),iGroups(ig)),smallNp)
          rtuold(ind_leaf(i),iGroups(ig)+1:iGroups(ig)+ndim)         &
            = (Fp(1:ndim,ig,i)-Fp_boost(1:ndim,ig,i)) /scale_Fp
        enddo
      end do
    endif

    ! Split IR photons into trapped and freeflowing
    if(rt_isIRtrap) then
      if(nener .le. 0) then
        print*,'Trying to store E_trapped pressure, but NERAD too small!!'
        STOP
      endif
      iNp=iGroups(iIR)
      unit_tau = 1.5d0 * dx_loc * scale_d * scale_l
      do i=1,nleaf
        il=ind_leaf(i)
        NIRtot =max(rtuold(il,iNp),smallNp)      ! Total photon density
        kIR  = kappaSc(iIR)
        if(is_kIR_T) then                        ! kIR depends on T_rad
          ! For rad. temperature,  weigh the energy in each group by
          ! its opacity over IR opacity (derived from IR temperature)
          E_rad = group_egy(iIR) * eV2erg * NIRtot * scale_Np
          TR = max(0d0,(E_rad*rt_c_fraction/a_r)**0.25d0)     ! IR temp.
          kIR = kappaAbs(iIR) * (TR/10d0)**2
          do ig=1,nGroups
            if(ig .ne. iIR)                                         &
              E_rad = E_rad + kappaAbs(ig) / kIR                 &
              * max(rtuold(il,iGroups(ig)),smallNp)        &
              * eV2erg * scale_Np
          end do
          TR = max(0d0,(E_rad*rt_c_fraction/a_r)**0.25d0)   ! Rad. temp.
          ! Set the IR opacity according to the rad. temperature:
          kIR  = kappaSc(iIR)  * (TR/10d0)**2 * exp(-TR/1d3)
        endif
        f_dust = 1d0-xion(ixHII,i)              ! No dust in ionised gas
        tau = nH(i) * Zsolar(i) * f_dust * unit_tau * kIR
        f_trap = 0d0             ! Fraction IR photons that are trapped
        if(tau .gt. 0d0) f_trap = min(max(exp(-1d0/tau), 0d0), 1d0)
        ! Update streaming photons, trapped photons, and tot energy:
        rtuold(il,iNp) = max(smallnp,(1d0-f_trap) * NIRtot) ! Streaming
        rtuold(il,iNp+1:iNp+ndim) = &            ! Limit streaming flux
          rtuold(il,iNp+1:iNp+ndim) * (1d0-f_trap)
        EIR_trapped = max(0d0, NIRtot-rtuold(il,iNp)) * Np2Ep ! Trapped
        ! Update tot energy due to change in trapped radiation energy:
        uold(il,neul)=uold(il,neul)-uold(il,iIRtrapVar)+EIR_trapped
        ! Update the trapped photon energy:
        uold(il,iIRtrapVar) = EIR_trapped

        call reduce_flux(rtuold(il,iNp+1:iNp+ndim),rtuold(il,iNp)*rt_c)
      end do ! i=1,nleaf

    endif  !rt_isIRtrap
#endif
#endif

  end do
  ! End loop over cells

end subroutine coolfine1

#ifdef RT
!************************************************************************
subroutine cmp_Eddington_tensor(Npc,Fp,T_Edd)

! Compute Eddington tensor for given radiation variables
! Npc     => Photon number density times light speed
! Fp     => Photon number flux
! T_Edd  <= Returned Eddington tensor
!------------------------------------------------------------------------
  use amr_commons
  implicit none
  real(dp)::Npc
  real(dp),dimension(1:ndim)::Fp ,u
  real(dp),dimension(1:ndim,1:ndim)::T_Edd
  real(dp)::iterm,oterm,Np_c_sq,Fp_sq,fred_sq,chi
  integer::p,q
!------------------------------------------------------------------------
  if(Npc .le. 0d0) then
    write(*,*)'negative photon density in cmp_Eddington_tensor. -EXITING-'
    call clean_stop
  endif
  T_Edd(:,:) = 0d0
  Np_c_sq = Npc**2
  Fp_sq = sum(Fp**2)              !  Sq. photon flux magnitude
  u(:) = 0d0                           !           Flux unit vector
  if(Fp_sq .gt. 0d0) u(:) = Fp/sqrt(Fp_sq)
  fred_sq = Fp_sq/Np_c_sq           !      Reduced flux, squared
  chi = max(4d0-3d0*fred_sq, 0d0)   !           Eddington factor
  chi = (3d0+ 4d0*fred_sq)/(5d0 + 2d0*sqrt(chi))
  iterm = (1d0-chi)/2d0               !    Identity term in tensor
  oterm = (3d0*chi-1d0)/2d0          !         Outer product term
  do p = 1, ndim
    do q = 1, ndim
      T_Edd(p,q) = oterm * u(p) * u(q)
    enddo
    T_Edd(p,p) = T_Edd(p,p) + iterm
  enddo

end subroutine cmp_Eddington_tensor
#endif
