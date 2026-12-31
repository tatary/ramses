! Non-equlibrium (in H2, HI, HII, HeI, HeII, HeIII)
! cooling module for radiation-hydrodynamics.
! For details, see Rosdahl et al. (2013), Rosdahl & Teyssier (2015),
! and Nickerson, Teyssier, & Rosdahl (2018).
! Joki Rosdahl, Sarah Nickerson, Andreas Bleuler, and Romain Teyssier.

module rt_cooling_module
  use cooling_module,only:X, Y
  use amr_parameters,only:fclump_H2dust
  use rt_parameters
  use coolrates_module
  use constants
  implicit none

  private   ! default

  public rt_set_model, rt_solve_cooling, update_UVrates, cmp_chem_eq     &
    , getMu, is_mu_H2, X, Y, T2_min_fix                             &
    , signc, sigec, PHrate, Eprim_avg, UVrates, rt_isIR, kappaAbs, kappaSc &
    , is_kIR_T, iIR, rt_isIRtrap, iIRtrapVar, rt_pressBoost         &
    , rt_isoPress, rt_T_rad, rt_vc, iPEH_group                     &
    , init_cloudy_metal_cooling, Zsol_cloudy_factor, rt_isIR_alt     &
    , cool_diag_init, cool_diag_new, cool_diag_where, cool_diag_report

  ! NOTE: T2=T/mu
  ! Np = photon density, Fp = photon flux,

  real(dp),parameter::T2_min_fix=1d-2           !     Min temperature [K]

  ! cosmic ray ionisation rates, primary and secondary
  ! for HeI ionisation, use Glover 2010 cosray_HeI = 1.1 * cosray_HI
  ! see Nickerson, Teyssier, & Rosdahl (2018)
  real(dp),parameter::cosray_H2 = 7.525d-16 !Indriolo 2012, Gong 2017[s-1]
  real(dp),parameter::cosray_HI = 4.45d-16  !Indriolo 2015, Gong 2017[s-1]

  real(dp)::T_min, T_frac, x_min, x_fm, x_frac

  ! (TO ADDED) relax_x_by_ne relaxes the per-species subcycle constraints
  ! (code=6 hydrogen, code=7 helium) by also accepting the step when the
  ! ELECTRON budget barely moves. See the hydrogen block in cool_step for the
  ! full reasoning. It is a &RT_PARAMS namelist variable declared in
  ! rt_parameters.f90 (default .false. = previous behaviour), so switching it
  ! needs no rebuild.
  real(dp)::Np_min, Np_frac, Fp_min, Fp_frac

  integer,parameter::iIR=1             !                    IR group index
  integer::iPEH_group=0                ! Photoelectric heating group index
  integer::iIRtrapVar=1                !  Trapped IR energy variable index
  ! Namelist parameters:
  logical::is_mu_H2=.false.
  logical::rt_isoPress=.false.         ! Use cE, not F, for rad. pressure
  real(dp)::rt_pressBoost=1d0          ! Boost on RT pressure
  logical::rt_isIR=.false.             ! Using IR scattering on dust?
  logical::rt_isIR_alt=.false.         ! Althernative of rt_isIR. LTE is not assumed
  logical::rt_isIRtrap=.false.         ! IR trapping in NENER variable?
  logical::is_kIR_T=.false.            ! k_IR propto T^2?
  logical::rt_T_rad=.false.            ! Use T_gas = T_rad
  logical::rt_vc=.false.               ! (semi-) relativistic RT
  real(dp)::Tmu_dissoc=1d3             ! Dissociation temperature [K]
  real(dp),dimension(nGroups)::kappaAbs=0! Dust absorption opacity
  real(dp),dimension(nGroups)::kappaSc=0 ! Dust scattering opacity
  ! Note to users: if photoelectric heating is activated with iPEH_group,
  !                the value or expression used for kappaAbs should
  !                not include PEH absorption, as this is done separately.

  ! Cooling constants, updated on SED and c-change [cm3 s-1],[erg cm3 s-1]
  real(dp),dimension(nGroups,nIons)::signc,sigec,PHrate
  real(dp),dimension(nGroups,nIons)::Eprim_avg   ! mean photo-electron energy [eV] per group and ion (sec_ion)

  real(dp),dimension(nIons, 2)::UVrates     !UV backgr. heating/ion. rates
  ! Takashi input for metal cooling from Cloudy
  !real(kind=8) :: Zsol_cloudy_factor = 2.0d-02/1.3370436579391961d-02
  real(kind=8) :: Zsol_cloudy_factor
  integer(kind=4) :: nbin_T_cloudy, nbin_n_cloudy, nbin_z_cloudy
  ! zred_uv_max is the maximum redshift for which we have UV background
  real(kind=8) :: zred_uv_max, log_1pzmin, log_1pzmax, dlogz, dlogT, dlogN
  real(kind=8), allocatable, dimension(:) :: log_T_cloudy
  real(kind=8), allocatable, dimension(:) :: log_nH_cloudy
  real(kind=8), allocatable, dimension(:) :: zred_cloudy
  real(kind=8), allocatable, dimension(:, :, :) :: met_cool_tab
  real(kind=8), allocatable, dimension(:, :, :) :: met_heat_tab
  real(kind=8), allocatable, dimension(:, :, :) :: met_cool_prime_tab
  real(kind=8), allocatable, dimension(:, :, :) :: met_heat_prime_tab

CONTAINS

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE rt_set_model(h,omegab, omega0, omegaL, astart_sim, T2_sim)
! Initialize cooling. All these parameters are unused at the moment and
! are only there for the original cooling-module.
! h (dble)            => H0/100
! omegab (dble)       => Omega baryons
! omega0 (dble)       => Omega materal total
! omegaL (dble)       => Omega Lambda
! astart_sim (dble)   => Redshift at which we start the simulation
! T2_sim (dble)      <=  Starting temperature in simulation?
!-------------------------------------------------------------------------
    use amr_commons, ONLY: myid
    use UV_module
    use coolrates_module,only: init_coolrates_tables
    real(kind=8) :: astart_sim, T2_sim, h, omegab, omega0, omegaL
    real(kind=8) :: astart=0.0001, aend, dasura, T2end=T2_min_fix, mu=1., ne
!-------------------------------------------------------------------------
    if(myid==1) write(*,*) &
      '==================RT momentum pressure is turned ON=============='
    if(myid==1 .and. (rt_isIR.or.rt_isIR_alt)) &
      write(*,*) 'There is an IR group, with index ',iIR
    if(myid==1 .and. rt_isIRtrap) write(*,*) &
      '=========IR trapping is turned ON=============='
    ! do initialization
    isHe=.true. ; if(Y .le. 0.) isHe=.false.
    T_MIN           = 0.1                  !                      Minimum T2
    T_FRAC          = 0.1

    x_FRAC          = 0.1
    x_MIN           = 1d-20               !    Minimum ionization fractions
    x_FM            = 1d-6                !  Min at which to consider frac.

    Np_MIN = 1d-13                        !            Photon density floor
    Np_FRAC = 0.2

    Fp_MIN  = 1D-13*rt_c_cgs               !           Minimum photon fluxes
    Fp_FRAC = 0.5

    ! Calculate initial temperature
    if (astart_sim < astart) then
      write(*,*) 'ERROR in set_model : astart_sim is too small.'
      write(*,*) 'astart     =',astart
      write(*,*) 'astart_sim =',astart_sim
      STOP
    endif
    aend=astart_sim
    dasura=0.02d0

    call update_rt_c
    call init_UV_background
    if(cosmo) then
      call update_UVrates(aexp)
      call init_coolrates_tables(aexp)
      if (cloudy_metal_cooling) then
        call init_cloudy_metal_cooling
      end if
    else
      call update_UVrates(astart_sim)
      call init_coolrates_tables(astart_sim)
      if (cloudy_metal_cooling) then
        call init_cloudy_metal_cooling
      end if
    end if

    if(nrestart==0 .and. cosmo)                                            &
      call rt_evol_single_cell(astart,aend,dasura,h,omegab,omega0       &
      ,omegaL,T2end,mu,ne,.false.)
    T2_sim=T2end

  end subroutine rt_set_model

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE update_UVrates(aexp)
! Set the UV ionization and heating rates according to the given a_exp.
!-------------------------------------------------------------------------
    use UV_module
    use amr_parameters,only:haardt_madau
    !use amr_commons, ONLY: myid
    !integer::i
    real(dp)::aexp
!------------------------------------------------------------------------
    UVrates=0.
    if(.not. haardt_madau) RETURN

    call inp_UV_rates_table(1./aexp - 1., UVrates, .false.)  ! no damping near z_reion, as the cloudy table and inp_UV_groups_table

    !if(myid==1) then
    !   write(*,*) 'The UV rates have changed to:'
    !   do i=1,nIons
    !      write(*,910) UVrates(i,:)
    !   enddo
    !endif
!910 format (1pe21.6, ' s-1', 1pe21.6,' erg s-1')

  end subroutine update_UVrates

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE rt_solve_cooling(T2, xion, Np, Fp, p_gas, dNpdt, dFpdt        &
    ,nH, c_switch, Zsolar, dt, a_exp, nCell, dx_SS)
! Semi-implicitly solve for new temperature, ionization states,
! photon density/flux, and gas velocity in a number of cells.
! Parameters:
! T2     <=> T/mu [K]
! xion   <=> NION ionization fractions
! Np     <=> NGROUPS photon number densities [cm-3]
! Fp     <=> NGROUPS * ndim photon number fluxes [cm-2 s-1]
! p_gas  <=> ndim gas momentum densities [cm s-1 g cm-3]
! dNpdt   =>  Op split increment in photon densities during dt
! dFpdt   =>  Op split increment in photon flux magnitudes during dt
! nH      =>  Hydrogen number densities [cm-3]
! c_switch=>  Cooling switch (1 for cool/heat, 0 for no cool/heat)
! Zsolar  =>  Cell metallicities [solar fraction]
! dt      =>  Timestep size             [s]
! a_exp   =>  Cosmic expansion
! nCell   =>  Number of cells (length of all the above vectors)
!
! We use a slightly modified method of Anninos et al. (1997).
!-------------------------------------------------------------------------
    use amr_commons
!$  use omp_lib
    implicit none
    real(dp),dimension(1:nvector):: T2
    real(dp),dimension(1:nIons, 1:nvector):: xion
    real(dp),dimension(1:nGroups, 1:nvector):: Np, dNpdt
    real(dp),dimension(1:ndim, 1:nGroups, 1:nvector):: Fp, dFpdt
    real(dp),dimension(1:ndim, 1:nvector):: p_gas
    real(dp),dimension(1:nvector):: nH, Zsolar
    logical,dimension(1:nvector):: c_switch
    real(dp)::dt, a_exp
    integer::ncell
    real(dp),optional::dx_SS   ! shielding length [cm] for the LW self-shielding (cell size); absent: no shielding
    real(dp)::dx_SS_loc
    logical::LW_on             ! LW self-shielding active in this call (docs/merge_ks.md 方針 3)
    !--------------------------------------------------------------------------
    real(dp),dimension(1:nvector):: tLeft, ddt
    logical:: dt_ok
    real(dp)::dt_rec
    real(dp):: dT2
    real(dp),dimension(nIons):: dXion
    real(dp),dimension(nGroups):: dNp
    real(dp),dimension(nGroups):: dNp_save !TO: to update photon number density and chemistry simulataneously
    real(dp),dimension(nGroups):: dNp_noabs !TO: to keep original photon number befor absorption
    real(dp),dimension(nGroups):: phAbs_gas0, phAbs_gas1, attn_corr ! attn_new_abund: gas absorption before/after chemistry
    real(dp),dimension(nIons):: nN1
    real(dp),dimension(1:ndim, 1:nGroups):: dFp
    real(dp),dimension(1:ndim, 1:nGroups):: dFp_save
    real(dp),dimension(1:ndim, 1:nGroups):: dFp_noabs
    real(dp),dimension(1:ndim):: dp_gas
    integer::i, ia, ig, nAct, nAct_next, loopcnt, code
    integer,dimension(1:nvector):: indAct              ! Active cell indexes
    real(dp)::one_over_rt_c_cgs, one_over_egy_IR_erg, one_over_x_FRAC
    real(dp)::one_over_Np_FRAC, one_over_Fp_FRAC, one_over_T_FRAC
    real(dp),dimension(1:nGroups) :: group_egy_ratio, group_egy_erg

    integer,save :: ifirst = 0 !TO ADDED (for prcedures at first call)
    ! cool_diag (timer_sf_wait; rt_parameters.f90): per cell of this call
    logical::ldiag
    integer::klim, kc_H, tid, ib, imx
    integer,dimension(1:nvector):: cd_nsub, cd_ndbl
    integer,dimension(1:cdg_ncat,1:nvector):: cd_lim, cd_rej
    real(dp),dimension(1:nvector):: cd_ddtmin, cd_T20
    real(dp),dimension(1:nIons,1:nvector):: cd_x0
    real(dp),dimension(1:nGroups,1:nvector):: cd_Np0, cd_f0
    integer,parameter::kc_T=2*nGroups+1, kc_H2=2*nGroups+2, kc_HI=2*nGroups+3, kc_HII=2*nGroups+4 &
      , kc_He=2*nGroups+5, kc_ne=2*nGroups+6
    !------------------------------------------------
    ! print info at first call (KS ADDED)
    !------------------------------------------------
!$omp critical(rt_cool_first)
    if (ifirst == 0) then
      if(myid==1)then
        write(*,'(A)') '##################################################################'
        write(*,'(A)') 'Info about chemistry model (first call of rt_solve_cooling by myid = 1)'
        write(*,'(A)') '##################################################################'
        !write(*,'(A)') "** WARNING ** clumping factor for H2 formation on dust is
        !set to unity"
        !write(*,'(A, 1PE10.2)') "** WARNING ** clumping factor for H2 formation on dust is set to ", fclump_H2dust
        if (attn_after_chem) then
          write(*,'(A)') "** WARNING ** the order of updating radiation field and chemistry changed"
          if (rt_skip_convergence) then
            write(*,'(A)') "** WARNING ** not impose convergence condition for radiation fields"
          end if
        end if
        !if (SS_LVG) then !  large-velocity gradient approximation
        !write(*,'(A)') "** WARNING ** use the large-velocity gradient approximation (dx_SS = rho/|nabla rho|) to estimate the length scale for the H2 self-shielding"
        !end if
      end if
      ifirst = 1
    end if
!$omp end critical(rt_cool_first)

    ! Store some temporary variables reduce computations
    one_over_rt_c_cgs = 1d0 / rt_c_cgs
    one_over_Np_FRAC = 1d0 / Np_FRAC
    one_over_Fp_FRAC = 1d0 / Fp_FRAC
    one_over_T_FRAC = 1d0 / T_FRAC
    one_over_x_FRAC = 1d0 / x_FRAC
    dx_SS_loc = 0d0
    if(present(dx_SS)) dx_SS_loc = dx_SS
    LW_on = trim(LW_ss_model).ne.'none' .and. LWgroup.ge.1 .and. LWgroup.le.nGroups &
      & .and. isH2 .and. dx_SS_loc.gt.0d0
#if NGROUPS>0
    if(rt .and. nGroups .gt. 0) then
      group_egy_erg(1:nGroups) = group_egy(1:nGroups) * eV2erg
      if(rt_isIR.or.rt_isIRtrap.or.rt_isIR_alt) then
        group_egy_ratio(1:nGroups) = group_egy(1:nGroups) / group_egy(iIR)
        one_over_egy_IR_erg = 1d0 / group_egy_erg(iIR)
      endif
    endif
#endif
    !-----------------------------------------------------------------------
    tleft(1:ncell) = dt                !       Time left in dt for each cell
    ddt(1:ncell) = dt                  ! First guess at sub-timestep lengths

    do i=1,ncell
      indact(i) = i                   !      Set up indexes of active cells
      ! Ensure all state vars are legal:
      T2(i) = MAX(T2(i), T2_min_fix)
      xion(1:nIons,i) = MIN(MAX(xion(1:nIons,i), x_MIN),1d0)
      if(isH2) then
        ! Ensure the total hydrogen fraction is 1:
        if(xion(ixHI,i)+xion(ixHII,i) .gt. 1d0) then
          if(xion(ixHI,i) .gt. xion(ixHII,i)) then
            xion(ixHI,i)=1d0-xion(ixHII,i)
          else
            xion(ixHII,i)=1d0-xion(ixHI,i)
          endif
        endif ! total hydrogen fraction
      endif ! isH2
      if(isHe) then                                        ! Helium species
        ! Ensure the total helium fraction is 1:
        if(xion(ixHeII,i)+xion(ixHeIII,i) .gt. 1d0) then
          if(xion(ixHeII,i) .gt. xion(ixHeIII,i)) then
            xion(ixHeII,i)=1d0-xion(ixHeIII,i)
          else
            xion(ixHeIII,i)=1d0-xion(ixHeII,i)
          endif
        endif
      endif ! isHe
      if(rt) then
        do ig=1,ngroups
          Np(ig,i) = MAX(smallNp, Np(ig,i))
          call reduce_flux(Fp(:,ig,i),Np(ig,i)*rt_c_cgs)
        end do
      endif
    end do

    ldiag = allocated(cdg_rec)
    klim = 0 ; kc_H = kc_HI
    if(ldiag) then           ! state at the start of the call (after the legalisation above)
      do i=1,ncell
        cd_nsub(i)=0 ; cd_ndbl(i)=0 ; cd_lim(:,i)=0 ; cd_rej(:,i)=0
        cd_ddtmin(i)=dt ; cd_T20(i)=T2(i) ; cd_x0(:,i)=xion(:,i)
        cd_Np0(:,i)=Np(:,i)
        do ig=1,nGroups
          cd_f0(ig,i)=sqrt(sum(Fp(:,ig,i)**2))/(rt_c_cgs*Np(ig,i))
        end do
      end do
    endif

    ! Loop until all cells have tleft=0
    ! **********************************************
    nAct=nCell                                      ! Currently active cells
    loopcnt=0
!$omp atomic update
    n_cool_cells=n_cool_cells+nCell                 !             Statistics
    do while (nAct .gt. 0)      ! Iterate while there are still active cells
      loopcnt=loopcnt+1
!$omp atomic update
      tot_cool_loopcnt=tot_cool_loopcnt+nAct
      nAct_next=0                     ! Active cells for the next iteration
      do ia=1,nAct                             ! Loop over the active cells
        i = indAct(ia)                        !                 Cell index
        call cool_step(i)
        if(loopcnt .gt. 100000) then
          call display_coolinfo(.true., loopcnt, i, dt-tleft(i), dt     &
            ,ddt(i), nH(i), T2(i),  xion(:,i),  Np(:,i)  &
            ,Fp(:,:,i),  p_gas(:,i)                      &
            ,dT2, dXion, dNp, dFp, dp_gas, code)
        endif
        if(ldiag) then
          cd_nsub(i)=cd_nsub(i)+1
          if(.not. dt_ok) then
            if(klim.gt.0) cd_rej(klim,i)=cd_rej(klim,i)+1
          else
            cd_ddtmin(i)=min(cd_ddtmin(i),ddt(i))
            if(dt_rec.gt.ddt(i)) then
              cd_ndbl(i)=cd_ndbl(i)+1
            else if(klim.gt.0) then
              cd_lim(klim,i)=cd_lim(klim,i)+1
            endif
          endif
        endif
        if(.not. dt_ok) then
          ddt(i)=ddt(i)/2.                    ! Try again with smaller dt
          nAct_next=nAct_next+1 ; indAct(nAct_next) = i
!$omp atomic update
          loopCodes(code) = loopCodes(code)+1
          cycle
        endif
        ! Update the cell state (advance the time by ddt):
        T2(i)     = T2(i) + dT2
        xion(:,i) = xion(:,i) + dXion(:)
        if(nGroups .gt. 0) then
          Np(:,i)   = Np(:,i) + dNp(:)
          Fp(:,:,i) = Fp(:,:,i) + dFp(:,:)
        endif
        p_gas(:,i)   = p_gas(:,i) + dp_gas(:)

        tleft(i)=tleft(i)-ddt(i)
        if(tleft(i) .gt. 0.) then           ! Not finished with this cell
          nAct_next=nAct_next+1 ; indAct(nAct_next) = i
        else if(tleft(i) .lt. 0.) then        ! Overshot by abs(tleft(i))
          print*,'In rt_solve_cooling: tleft < 0  !!'
          stop
        endif
        ddt(i)=min(dt_rec,tleft(i))    ! Use recommended dt from cool_step
      end do ! end loop over active cells
      nAct=nAct_next
    end do ! end iterative loop
    ! loop statistics
!$omp atomic update
    max_cool_loopcnt=max(max_cool_loopcnt,loopcnt)
!$omp atomic update
    sfw_cool_loopmax=max(sfw_cool_loopmax,loopcnt)
!$omp atomic update
    sfw_cool_loopsum=sfw_cool_loopsum+loopcnt
    if(ldiag) then
      tid=0
!$    tid=omp_get_thread_num()
      imx=1
      do i=1,ncell
        ib=min(bit_size(cd_nsub(i))-leadz(cd_nsub(i)),cdg_nbin)
        cdg_hist_n(ib,tid)=cdg_hist_n(ib,tid)+1
        cdg_hist_s(ib,tid)=cdg_hist_s(ib,tid)+cd_nsub(i)
        if(cd_nsub(i).ge.cdg_nstiff) then
          cdg_cnt(1,tid)=cdg_cnt(1,tid)+1
          cdg_cnt(2,tid)=cdg_cnt(2,tid)+cd_nsub(i)
          cdg_cnt(3,tid)=cdg_cnt(3,tid)+cd_ndbl(i)
          cdg_lim(:,tid)=cdg_lim(:,tid)+cd_lim(:,i)
          cdg_rej(:,tid)=cdg_rej(:,tid)+cd_rej(:,i)
        endif
        if(cd_nsub(i).gt.cd_nsub(imx)) imx=i
      end do
      cdg_new(tid)=0
      if(dble(cd_nsub(imx)).gt.cdg_rec(1,tid)) then
        cdg_new(tid)=imx
        i=imx
        cdg_rec(1,tid)=dble(cd_nsub(i)) ; cdg_rec(2,tid)=dble(cd_ndbl(i))
        cdg_rec(3,tid)=dt ; cdg_rec(4,tid)=cd_ddtmin(i)
        cdg_rec(5,tid)=nH(i) ; cdg_rec(6,tid)=Zsolar(i)
        cdg_rec(7,tid)=cd_T20(i) ; cdg_rec(8,tid)=T2(i)
        cdg_rec(9,tid)=merge(1d0,0d0,c_switch(i)) ; cdg_rec(10,tid)=dx_SS_loc
        ib=10
        cdg_rec(ib+1:ib+nIons,tid)=cd_x0(:,i)       ; ib=ib+nIons
        cdg_rec(ib+1:ib+nIons,tid)=xion(:,i)        ; ib=ib+nIons
        cdg_rec(ib+1:ib+nGroups,tid)=cd_Np0(:,i)    ; ib=ib+nGroups
        cdg_rec(ib+1:ib+nGroups,tid)=Np(:,i)        ; ib=ib+nGroups
        cdg_rec(ib+1:ib+nGroups,tid)=cd_f0(:,i)     ; ib=ib+nGroups
        cdg_rec(ib+1:ib+nGroups,tid)=dNpdt(:,i)     ; ib=ib+nGroups
        cdg_rec(ib+1:ib+cdg_ncat,tid)=dble(cd_lim(:,i)) ; ib=ib+cdg_ncat
        cdg_rec(ib+1:ib+cdg_ncat,tid)=dble(cd_rej(:,i)) ; ib=ib+cdg_ncat
        cdg_rec(ib+1:ib+4,tid)=0d0                  ! level, x, y, z: cool_diag_where
        cdg_rec(ib+5,tid)=dble(nstep) ; cdg_rec(ib+6,tid)=dble(myid)
      endif
    endif
  contains

    !XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
    SUBROUTINE cool_step(icell)
      ! Compute change in cell state in timestep ddt(icell), or set in dt_rec
      ! a recommendation for new timestep if ddt(icell) proves too large.
      ! T2      => T/mu [K]                                -- dT2 is new value
      ! xion    => NION ionization fractions               --     dXion is new
      ! Np      => NGROUPS photon number densities [cm-3]  -- dNp is new value
      ! Fp      => NGROUPS * ndim photon fluxes [cm-2 s-1] -- dFp is new value
      ! p_gas   => ndim gas momenta [cm s-1 g cm-3]        --    dp_gas is new
      ! dNpdt   =>  Op split increment in photon densities during dt
      ! dFpdt   =>  Op split increment in photon flux magnitudes during dt
      ! nH      =>  Hydrogen number densities [cm-3]
      ! c_switch=>  Cooling switch (1 for cool/heat, 0 for no cool/heat)
      ! Zsolar  =>  Cell metallicities [solar fraction]
      ! dt      =>  Timestep size [s]
      ! a_exp   =>  Cosmic expansion
      ! dt_ok   <=  .f. if timestep constraints were broken, .t. otherwise
      ! dt_rec  <=  Recommended timesteps for next iteration
      ! code    <= Error code in cool step, if dt_ok=.f.
      !
      ! The timestep constraints below are written as .not.(dUU .le. 1) rather
      ! than (dUU .gt. 1), so that a NaN in dUU rejects the substep (and halves
      ! ddt) instead of silently passing the test: every comparison with a NaN
      ! is false, so the (dUU .gt. 1) form accepts NaN as a valid solution.
      !
      ! The original values, T2, xion etc, must stay unchanged, while dT2,
      ! dxion etc contain the new values (the difference at the end of the
      ! routine).
      !-----------------------------------------------------------------------
      use amr_commons
      use const
      implicit none
      integer, intent(in)::icell
      real(dp),dimension(nDim):: dmom
      real(dp),dimension(nIons):: alpha, beta, nN, nI
      real(dp):: dUU, fracMax, x_tot
      real(dp):: Np_fl   ! floor of the photon density in the subcycle test (Np_MIN, + rt_Np_floor*nH for EUV)
      real(dp):: mu, TK, nHe, ne, neInit, Hrate
      real(dp):: f_ne_H, f_ne_He   ! |dx| -> |dne|/ne conversion (TO ADDED)
      real(dp),dimension(3):: dg   ! cool_diag: the H2, HI, HII timestep tests separately
      real(dp):: xHI,dxHI, xH2,dXH2, xHeI,dxHeI
      real(dp):: Crate, dCdT2, X_nHkb, rate, dRate, cr, de
      real(dp):: photoRate, metal_tot, metal_prime, ss_factor, f_dust
      real(dp):: metal_cool_tot, metal_cool_prime, metal_heat_tot &
        , metal_heat_prime
      integer:: iion,igroup,idim
      real(dp),dimension(nGroups):: recRad, phAbs, phSc, dustAbs
      real(dp),dimension(nGroups):: dustSc, kAbs_loc,kSc_loc
      real(dp):: rho, TR, one_over_C_v, E_rad, dE_T, fluxMag, mom_fact
      real(dp):: S_dust, T_lo, T_hi, T_new, kT, gT, dgT, dNp_IRadd   ! dust temperature balance, net IR change (TO ADDED 2026-11-24)
      integer:: itTR
      real(dp):: G0, eff_peh, cdex, ncr
      logical::newAtomicCons=.true.
      real(dp):: f_shd, xH2_tmp, de_thin          ! LW self-shielding (ks)
      real(dp):: xe                               ! electron fraction per H (isH2Katz)
      real(dp):: nHeI_k, xHeI_k                   ! He I for comp_Beta_H2coll (0 without He)
      real(dp):: secion_xe, Eh_HI, Eh_HeI, PhiHI_HI, PhiHI_HeI, PhiHeI_HI, PhiHeI_HeI ! sec_ion
      logical:: H2chem_hot                        ! isH2Katz: T >= T_H2chem_max, H2 chemistry skipped
      real(dp),dimension(nGroups):: fshg          ! per-group factor on the H2 dissociation cross-section
      !---------------------------------------------------------------------
      ! were save locals (static storage, i.e. zero when never assigned):
      ! zero the ones that are only assigned when their physics is on
      xH2=0d0; dXH2=0d0; de=0d0; dmom=0d0
      metal_tot=0d0; metal_prime=0d0; metal_cool_tot=0d0; metal_cool_prime=0d0
      metal_heat_tot=0d0; metal_heat_prime=0d0; ss_factor=0d0; f_dust=0d0
      recRad=0d0; phAbs=0d0; phSc=0d0; dustAbs=0d0; dustSc=0d0; kAbs_loc=0d0; kSc_loc=0d0
      rho=0d0; TR=0d0; one_over_C_v=0d0; E_rad=0d0; dE_T=0d0; fluxMag=0d0; mom_fact=0d0
      G0=0d0; eff_peh=0d0; cdex=0d0; ncr=0d0; photoRate=0d0; Hrate=0d0; cr=0d0
      f_shd=1d0; fshg=1d0; xH2_tmp=0d0; de_thin=0d0; xe=0d0; H2chem_hot=.false.
      secion_xe=0d0; Eh_HI=0d0; Eh_HeI=0d0; PhiHI_HI=0d0; PhiHI_HeI=0d0; PhiHeI_HI=0d0; PhiHeI_HeI=0d0
      dt_ok=.false.
      klim=0
      nHe=0.25*nH(icell)*Y/X  !         Helium number density
      ! U contains the original values, dU the updated ones:
      dT2=T2(icell) ; dXion(:)=xion(:,icell) ; dNp(:)=Np(:,icell)
      dFp(:,:)=Fp(:,:,icell) ; dp_gas(:)=p_gas(:,icell)
      ! nN='neutral' species (pre-ionized), nI=their ionized counterparts
      ! nN(1) == nN(ixHI)    == nH2         ! nI(1) == nI(ixHI)    == nHI
      ! nN(2) == nN(ixHII)   == nHI         ! nI(2) == nI(ixHII)   == nHII
      ! nN(3) == nN(ixHeII)  == nHeI        ! nI(3) == nI(ixHeII)  == nHeII
      ! nN(4) == nN(ixHeIII) == nHeII       ! nI(4) == nI(ixHeIII) == nHeIII
      ! Hydrogen chemistry
      xHI = MAX(1d0-dxion(ixHII),x_min)       ! need in case of .not. isH2
      if(isH2) xHI = MAX(dxion(ixHI),x_min)
      if(isH2) xH2 = MAX((1.-dxion(ixHI)-dxion(ixHII))/2.,x_min)
      ! Helium chemistry
      if(isHe) xHeI = MAX(1.-dxion(ixHeII)-dxion(ixHeIII),x_min)
      ! nN='neutral' species (pre-ionized)
      nN=0d0
      if(isH2) nN(ixHI) = nH(icell) * xH2                          !     nH2
      nN(ixHII) = nH(icell) * xHI                                  !     nHI
      if(isHe) nN(ixHeII)  = nHe*xHeI                              !    nHeI
      if(isHe) nN(ixHeIII) = nHe*dxion(ixHeII)                     !   nHeII
      ! nI=ionized counterparts of the neutral species
      nI=0d0
      if(isH2) nI(ixHI)  = nN(ixHII)                               !     nHI
      nI(ixHII) = nH(icell) * dxion(ixHII)                         !    nHII
      if(isHe) nI(ixHeII)  = nN(ixHeIII)                           !   nHeII
      if(isHe) nI(ixHeIII) = nHe*dxion(ixHeIII)                    !  nHeIII
      f_dust = (1.-dxion(ixHII))                    ! No dust in ionised gas

      mu = getMu(dxion, dT2)
      TK = dT2 * mu                                           !  Temperature
      if(rt_isTconst) TK=rt_Tconst                       !  Force constant T
      ne= nH(icell)*dxion(ixHII)
      if(isHe) ne=ne+nHe*(dxion(ixHeII)+2.*dxion(ixHeIII))! Electron density
      neInit=ne
      fracMax=0d0   ! Max fractional update, to check if dt can be increased
      ss_factor=1d0                    ! UV background self_shielding factor
      if(self_shielding .and. .not. cloudy_metal_cooling) then
        ss_factor = exp(-nH(icell)/1d-2)
      else if (self_shielding .and. cloudy_metal_cooling) then
        ss_factor = ss_factor_rahmati(nH(icell), 1.d0/aexp - 1.d0)
      end if
      ! LW self-shielding factor of the H2 photodissociation (ported from
      ! patch/ks): dust x H2 self-shielding from the column over dx_SS with the
      ! current xH2. Applied to the dissociation rate, the LW pumping heating
      ! and (LW_abs_thin=.false.) the LW photon absorption of group LWgroup.
      if(LW_on) then
        f_shd = LW_shield_factor(nN(ixHII), nN(ixHI), nH(icell), TK, Zsolar(icell), dx_SS_loc)
        fshg(LWgroup) = f_shd
      endif

      rho = nH(icell) / X * mH
#if NGROUPS>0
      ! Set dust opacities--------------------------------------------------
      if(rt .and. nGroups .gt. 0) then
        kAbs_loc = kappaAbs
        kSc_loc  = kappaSc
        if(is_kIR_T) then                           ! k_IR depends on T_rad
          ! For the radiation temperature,  weigh the energy in each group
          ! by its opacity over IR opacity (derived from IR temperature)
          ! TO MODIFIED 2026-11-24: radiation (dust) temperature from the balance between the dust emission
          ! and the absorption of all groups, with the IR opacity at that same temperature:
          !   a T^4 kIR(T) = c_frac ( E_IR kIR(T) + sum_{i/=IR} k_i E_i ),  kIR(T) = kappaAbs(iIR) (T/10)^2 exp(-T/1e3)
          ! The upstream one-step estimate (kIR at the temperature of the IR group alone, then
          ! E_rad = E_IR + sum k_i/kIR E_i) is replaced: where the IR is not trapped (UV / optical heating
          ! dominates) that kIR is too small and TR came out too high (production DICE run: median 10 K instead
          ! of 4 K, kIR about 6 times too large). Where E_IR dominates the two agree.
          ! g(T) = a T^4 - c_frac (E_IR + S/kIR(T)) increases with T up to 2000 K (maximum of kIR): safeguarded
          ! Newton from the lower bound max(T_IR, UV-dominated solution without the exponential), which is the
          ! root itself when T << 1000 K and E_IR is negligible (usually 2 evaluations). Without a root below
          ! 2000 K (dust cannot balance the heating) the one-step form with kIR(2000 K) is used.
          E_rad = group_egy_erg(iIR) * dNp(iIR)
          S_dust = 0d0
          do iGroup=1,nGroups
            if(iGroup .ne. iIR) S_dust = S_dust + kAbs_loc(iGroup) * group_egy_erg(iGroup) * dNp(iGroup)
          end do
          TR = max(0d0,(E_rad*rt_c_fraction/a_r)**0.25)   ! IR temperature
          if(S_dust .gt. 0d0 .and. kappaAbs(iIR) .gt. 0d0) then
            T_lo = max(TR, (1d2*rt_c_fraction*S_dust/(kappaAbs(iIR)*a_r))**(1d0/6d0))
            T_hi = 2d3
            kT = kappaAbs(iIR) * (T_hi/10d0)**2 * exp(-T_hi/1d3)
            if(T_lo .ge. T_hi .or. a_r*T_hi**4 - rt_c_fraction*(E_rad + S_dust/kT) .le. 0d0) then
              TR = max(T_lo, (rt_c_fraction*(E_rad + S_dust/kT)/a_r)**0.25)
            else
              TR = T_lo
              do itTR=1,60
                kT  = kappaAbs(iIR) * (TR/10d0)**2 * exp(-TR/1d3)
                gT  = a_r*TR**4 - rt_c_fraction*(E_rad + S_dust/kT)
                dgT = 4d0*a_r*TR**3 + rt_c_fraction*S_dust/kT*(2d0/TR - 1d-3)
                if(gT .lt. 0d0) then
                  T_lo = TR
                else
                  T_hi = TR
                endif
                T_new = TR - gT/dgT
                if(.not.(T_new .gt. T_lo .and. T_new .lt. T_hi)) T_new = 0.5d0*(T_lo+T_hi)
                if(abs(T_new-TR) .le. 1d-6*TR) then
                  TR = T_new
                  exit
                endif
                TR = T_new
              end do
            endif
          endif
          if(rt_T_rad) then ! Use radiation temperature for everything
            dT2 = TR/mu ;   TK = TR
          endif
          ! Set the IR opacities according to the rad. temperature:
          kAbs_loc(iIR) = kappaAbs(iIR) * (TR/10d0)**2 * exp(-TR/1d3)
          kSc_loc(iIR)  = kappaSc(iIR)  * (TR/10d0)**2 * exp(-TR/1d3)
        endif ! if(is_kIR_T)
        ! Set dust absorption and scattering rates [s-1]:
        dustAbs(:)  = kAbs_loc(:) *rho*Zsolar(icell)*f_dust*rt_c_cgs
        dustSc(iIR) = kSc_loc(iIR)*rho*Zsolar(icell)*f_dust*rt_c_cgs

      endif

      ! UPDATE PHOTON DENSITY AND FLUX *************************************
      if(rt .and. rt_advect) then
        recRad(1:nGroups)=0. ; phAbs(1:nGroups)=0.
        ! Scattering rate; reduce the photon flux, but not photon density:
        phSc(1:nGroups)=0.
        if (attn_after_chem) then
          dNp_save = dNp ! backup
          dNp_noabs = dNp ! backup
          dFp_save = dFp ! backup
          dFp_noabs = dFp ! backup
          ! EMISSION FROM GAS
          if(.not. rt_OTSA .and. rt_advect) then ! ----------- Rec. radiation
            if(isH2) alpha(ixHI) = 0d0 ! H2 emits no rec. radiation
            alpha(ixHII) = inp_coolrates_table(tbl_alphaA_HII, TK,.false.) &
              - inp_coolrates_table(tbl_alphaB_HII, TK,.false.)
            if(isHe) then
              ! alpha(2) A-B becomes negative around 1K, hence the max
              alpha(ixHeII) = &
                MAX(0d0,inp_coolrates_table(tbl_alphaA_HeII,TK,.false.) &
                -inp_coolrates_table(tbl_alphaB_HeII, TK,.false.))
              alpha(ixHeIII) = inp_coolrates_table(tbl_alphaA_HeIII, TK,.false.) &
                - inp_coolrates_table(tbl_alphaB_HeIII, TK,.false.)
            endif
            do iion=1,nIonsUsed
              if(spec2group(iion) .gt. 0) &  ! Contribution of ion -> group
                recRad(spec2group(iion)) = &
                recRad(spec2group(iion)) + alpha(iion) * nI(iion) * ne
            enddo
          endif
          ! ABSORPTION/SCATTERING OF PHOTONS BY GAS
          do igroup=1,nGroups      ! -------------------Ionization absorbtion
            phAbs(igroup) = SUM(nN(:)*signc(igroup,:)*ssh2(igroup)) ! s-1
          end do
          if(LW_on) then   ! LW group: shielded H2 absorption (LW_abs_thin=.false.), absorption by HI
            if(.not.LW_abs_thin) phAbs(LWgroup) = phAbs(LWgroup)             &
              - nN(ixHI)*signc(LWgroup,ixHI)*ssh2(LWgroup)*(1d0-f_shd)
            if(LW_abs_atom) phAbs(LWgroup) = phAbs(LWgroup) + nN(ixHII)*5.23d-25*rt_c_cgs
          endif
          phAbs_gas0 = phAbs   ! gas absorption with the abundances before the chemistry update (attn_new_abund)
          ! IR, optical and UV depletion by dust absorption: ----------------
          phSc(iIR)  = phSc(iIR) + dustSc(iIR)
          do igroup=1,nGroups        ! Deplete photons, since they go into IR
            phAbs(igroup) = phAbs(igroup) + dustAbs(igroup)
          end do

          do igroup=1,nGroups  ! ------------------- Do the update of N by without and only considering dust absorption
            dNp_noabs(igroup)= MAX(smallNp,                                      &
              (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell)) &
              +dNp(igroup)))
            dNp(igroup)= MAX(smallNp,                                      &
              (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell)) &
              +dNp(igroup))                        &
              / (1d0+ddt(icell)*dustAbs(igroup)))
          enddo

          ! Now OK to use dNp
          if(iPEH_group .gt. 0) then
            ! Photoelectric absorption: the effective PEH cross section
            ! is photoelectric heating rate / habing flux
            ! Note: as this absorption is done separately, kappaAbs
            !       should not include PEH absorption when PEH is included.
            ! from Bakes and Tielens 1994 and Wolfire 2003
            if(PEH_all_FUV) then
              ! G0 from every FUV group (5.4 < egy <= 13.6 eV, incl. the LW band)
              G0 = 0d0
              do igroup=1,nGroups
                if(group_egy(igroup).gt.5.4d0 .and. group_egy(igroup).le.13.6d0) &
                  G0 = G0 + group_egy_erg(igroup) * dNp(igroup) * rt_c_cgs / 1.6d-3
              end do
            else
              G0  = group_egy_erg(iPEH_group)                              &
                * dNp(iPEH_group) * rt_c_cgs / 1.6d-3
            endif
            eff_peh = 4.87d-2                                              &
              / (1d0 + 4d-3 * (G0*sqrt(TK)/ne*2.)**0.73)      &
              + 3.65d-2 * (TK/1d4)**0.7                       &
              / (1d0 + 2d-4 * (G0 * sqrt(TK) / ne*2. ))
            if(PEH_all_FUV) then
              ! the same absorption rate per photon in every FUV group
              do igroup=1,nGroups
                if(group_egy(igroup).gt.5.4d0 .and. group_egy(igroup).le.13.6d0) &
                  phAbs(igroup) = phAbs(igroup)                              &
                  + 8.125d-22 * eff_peh * rt_c_cgs * nH(icell)              &
                  * Zsolar(icell) * f_dust
              end do
            else
              phAbs(iPEH_group) = phAbs(iPEH_group)                        &
                + 8.125d-22 * eff_peh * rt_c_cgs * nH(icell) &
                * Zsolar(icell) * f_dust
            endif
          endif

          ! TO MODIFIED 2026-11-24: with rt_isIR_alt the IR absorbed by dust is re-emitted in the same step and
          ! the dust-absorbed UV / optical energy is moved to IR. dNp_IRadd is that amount [IR photons cm-3]:
          !   sum_i dustAbs(i) ddt N_new(i) E_i/E_IR  (i = all groups, the IR group itself = re-emission),
          ! with N_new the photon density after the implicit update below (same expression). The implicit update
          ! N_new = (N + ddt S)/(1 + ddt phAbs) removes ddt phAbs N_new, of which ddt dustAbs N_new goes to dust,
          ! so gas and dust share the absorbed photons in proportion to their rates and the IR group is
          ! conserved exactly under absorption + re-emission. Formerly the density BEFORE absorption (dNp_noabs)
          ! was used: photons absorbed by the gas were also counted as absorbed by dust (ionising photons in
          ! neutral gas: up to ddt*dustAbs of their energy went to IR in addition to the ionisation), and the
          ! re-emitted IR exceeded the absorbed IR by a factor 1 + ddt*phAbs.
          ! dNp_IRadd is also used in the subcycle test of the IR group (net change; the test was made on the
          ! absorption alone before).
          dNp_IRadd = 0d0
          if(rt_isIR_alt) then
            do igroup=1,nGroups
              dNp_IRadd = dNp_IRadd + dustAbs(igroup) * ddt(icell)               &
                * MAX(smallNp,                                                   &
                (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell))                 &
                +dNp_save(igroup))                                               &
                / (1d0+ddt(icell)*phAbs(igroup))) * group_egy_ratio(igroup)
            end do
          endif

          dmom(1:nDim)=0d0
          do igroup=1,nGroups  ! ------------------- Do the update of N and F
            dNp_save(igroup)= MAX(smallNp,                                      &
              (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell)) &
              +dNp_save(igroup))                        &
              / (1d0+ddt(icell)*phAbs(igroup)))

            ! TO MODIFIED 2026-12-16: + rt_Np_floor*nH for the EUV groups (0 by default; rt_parameters.f90)
            Np_fl = Np_MIN
            if(groupL0(igroup) .ge. 13.6d0) Np_fl = Np_MIN + rt_Np_floor*nH(icell)
            dUU = ABS(dNp_save(igroup)-Np(igroup,icell))                        &
              /(Np(igroup,icell)+Np_fl) * one_over_Np_FRAC
            if(igroup .eq. iIR .and. rt_isIR_alt)                               &
              dUU = ABS(dNp_save(igroup)+dNp_IRadd-Np(igroup,icell))            &
              /(Np(igroup,icell)+Np_fl) * one_over_Np_FRAC
            if(.not.rt_skip_convergence) then
              if(.not. (dUU .le. 1d0)) then
                code=1 ; klim=igroup ;   RETURN          ! ddt(icell) too big
              endif
            endif
            if(dUU .gt. fracMax) klim=igroup
            fracMax=MAX(fracMax,dUU)      ! To check if ddt can be increased

            ! Flux update without absorption
            do idim=1,nDim
              dFp(idim,igroup) = &
                (ddt(icell)*dFpdt(idim,igroup,icell)+dFp(idim,igroup))
            end do
            call reduce_flux(dFp(:,igroup),dNp(igroup)*rt_c_cgs)

            ! Flux update with absorption
            do idim=1,nDim
              dFp_save(idim,igroup) = &
                (ddt(icell)*dFpdt(idim,igroup,icell)+dFp_save(idim,igroup)) &
                /(1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup)))
            end do
            call reduce_flux(dFp_save(:,igroup),dNp_save(igroup)*rt_c_cgs)

            do idim=1,nDim
              ! TO MODIFIED 2026-12-10: + rt_Fp_floor*c*Np (0 by default; rt_parameters.f90)
              ! TO MODIFIED 2026-12-31: + c*rt_Np_floor*nH for the EUV groups (Np_fl-Np_MIN; 0 by default). The floor
              ! rt_Fp_floor*c*Np vanishes with Np: while a net sink (dNpdt < 0) emptied a cell, the flux test took
              ! over from the photon density test and halved the step down to 1d-11 s (docs/rt_np_floor.md)
              dUU = ABS(dFp_save(idim,igroup)-Fp(idim,igroup,icell))           &
                / (ABS(Fp(idim,igroup,icell))+(Fp_MIN+rt_Fp_floor*rt_c_cgs*Np(igroup,icell)+rt_c_cgs*(Np_fl-Np_MIN))) * one_over_Fp_FRAC
              if(.not.rt_skip_convergence) then
                if(.not. (dUU .le. 1d0)) then
                  code=2 ; klim=nGroups+igroup ;   RETURN ! ddt(icell) too big
                endif
              endif
              if(dUU .gt. fracMax) klim=nGroups+igroup
              fracMax=MAX(fracMax,dUU)   ! To check if ddt can be increased
            end do

          end do

          do igroup=1,nGroups ! -------Momentum transfer from photons to gas:
            mom_fact = ddt(icell) * (phAbs(igroup) + phSc(igroup)) &
              * group_egy_erg(igroup) * one_over_c_cgs

            if(rt_isoPress .and. .not. (rt_isIR .and. igroup==iIR)) then
              ! rt_isoPress: assume f=1, where f is reduced flux.
              fluxMag=sqrt(sum((dFp_noabs(:,igroup))**2))
              if(fluxMag .gt. 0d0) then
                mom_fact = mom_fact * dNp_noabs(igroup) / fluxMag
              else
                mom_fact = 0d0
              endif
            else
              mom_fact = mom_fact * one_over_rt_c_cgs
            end if

            do idim = 1, nDim
              dmom(idim) = dmom(idim) + dFp(idim,igroup) * mom_fact
            end do
          end do
          dp_gas = dp_gas + dmom * rt_pressBoost        ! update gas momentum

          ! Add absorbed UV/optical energy to IR:----------------------------
          ! TO MODIFIED 2026-11-24: dNp_IRadd (computed above from the photon densities after absorption)
          ! = dust-absorbed UV / optical energy + dust re-emission of the absorbed IR
          if(rt_isIR_alt) dNp_save(iIR) = dNp_save(iIR) + dNp_IRadd
          ! -----------------------------------------------------------------

        else !=========================== default mode =======================
          ! EMISSION FROM GAS
          if(.not. rt_OTSA .and. rt_advect) then ! ----------- Rec. radiation
            if(isH2) alpha(ixHI) = 0d0 ! H2 emits no rec. radiation
            alpha(ixHII) = inp_coolrates_table(tbl_alphaA_HII, TK,.false.) &
              - inp_coolrates_table(tbl_alphaB_HII, TK,.false.)
            if(isHe) then
              ! alpha(2) A-B becomes negative around 1K, hence the max
              alpha(ixHeII) = &
                MAX(0d0,inp_coolrates_table(tbl_alphaA_HeII,TK,.false.) &
                -inp_coolrates_table(tbl_alphaB_HeII, TK,.false.))
              alpha(ixHeIII) = inp_coolrates_table(tbl_alphaA_HeIII, TK,.false.) &
                - inp_coolrates_table(tbl_alphaB_HeIII, TK,.false.)
            endif
            do iion=1,nIonsUsed
              if(spec2group(iion) .gt. 0) &  ! Contribution of ion -> group
                recRad(spec2group(iion)) = &
                recRad(spec2group(iion)) + alpha(iion) * nI(iion) * ne
            enddo
          endif

          ! ABSORPTION/SCATTERING OF PHOTONS BY GAS
          do igroup=1,nGroups      ! -------------------Ionization absorbtion
            phAbs(igroup) = SUM(nN(:)*signc(igroup,:)*ssh2(igroup)) ! s-1
          end do
          if(LW_on) then   ! LW group: shielded H2 absorption (LW_abs_thin=.false.), absorption by HI
            if(.not.LW_abs_thin) phAbs(LWgroup) = phAbs(LWgroup)             &
              - nN(ixHI)*signc(LWgroup,ixHI)*ssh2(LWgroup)*(1d0-f_shd)
            if(LW_abs_atom) phAbs(LWgroup) = phAbs(LWgroup) + nN(ixHII)*5.23d-25*rt_c_cgs
          endif
          ! IR, optical and UV depletion by dust absorption: ----------------
          ! TO MODIFIED 2026-12-25: rt_isIR_alt in the default mode too (it existed only in the attn_after_chem
          ! branch, so that with attn_after_chem=.false. dust absorbed all groups and nothing went to IR)
          if(rt_isIR .or. rt_isIR_alt) & !IR scattering/abs on dust (abs after T update)
            phSc(iIR)  = phSc(iIR) + dustSc(iIR)
          do igroup=1,nGroups        ! Deplete photons, since they go into IR
            if( .not. (rt_isIR .and. igroup.eq.iIR) ) &  ! IR done elsewhere
              phAbs(igroup) = phAbs(igroup) + dustAbs(igroup)
          end do

          if(iPEH_group .gt. 0) then
            ! Photoelectric absorption: the effective PEH cross section
            ! is photoelectric heating rate / habing flux
            ! Note: as this absorption is done separately, kappaAbs
            !       should not include PEH absorption when PEH is included.
            ! from Bakes and Tielens 1994 and Wolfire 2003
            if(PEH_all_FUV) then
              ! G0 from every FUV group (5.4 < egy <= 13.6 eV, incl. the LW band)
              G0 = 0d0
              do igroup=1,nGroups
                if(group_egy(igroup).gt.5.4d0 .and. group_egy(igroup).le.13.6d0) &
                  G0 = G0 + group_egy_erg(igroup) * dNp(igroup) * rt_c_cgs / 1.6d-3
              end do
            else
              G0  = group_egy_erg(iPEH_group)                              &
                * dNp(iPEH_group) * rt_c_cgs / 1.6d-3
            endif
            eff_peh = 4.87d-2                                              &
              / (1d0 + 4d-3 * (G0*sqrt(TK)/ne*2.)**0.73)      &
              + 3.65d-2 * (TK/1d4)**0.7                       &
              / (1d0 + 2d-4 * (G0 * sqrt(TK) / ne*2. ))
            if(PEH_all_FUV) then
              ! the same absorption rate per photon in every FUV group
              do igroup=1,nGroups
                if(group_egy(igroup).gt.5.4d0 .and. group_egy(igroup).le.13.6d0) &
                  phAbs(igroup) = phAbs(igroup)                              &
                  + 8.125d-22 * eff_peh * rt_c_cgs * nH(icell)              &
                  * Zsolar(icell) * f_dust
              end do
            else
              phAbs(iPEH_group) = phAbs(iPEH_group)                        &
                + 8.125d-22 * eff_peh * rt_c_cgs * nH(icell) &
                * Zsolar(icell) * f_dust
            endif
          endif

          ! rt_isIR_alt: dust-absorbed UV / optical energy + dust re-emission of the absorbed IR, from the
          ! photon densities after the implicit update below (same expression); see the attn_after_chem branch
          dNp_IRadd = 0d0
          if(rt_isIR_alt) then
            do igroup=1,nGroups
              dNp_IRadd = dNp_IRadd + dustAbs(igroup) * ddt(icell)               &
                * MAX(smallNp,                                                   &
                (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell))                 &
                +dNp(igroup))                                                    &
                / (1d0+ddt(icell)*phAbs(igroup))) * group_egy_ratio(igroup)
            end do
          endif

          dmom(1:nDim)=0d0
          do igroup=1,nGroups  ! ------------------- Do the update of N and F
            dNp(igroup)= MAX(smallNp,                                      &
              (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell)) &
              +dNp(igroup))                        &
              / (1d0+ddt(icell)*phAbs(igroup)))

            ! TO MODIFIED 2026-12-16: + rt_Np_floor*nH for the EUV groups (0 by default; rt_parameters.f90)
            Np_fl = Np_MIN
            if(groupL0(igroup) .ge. 13.6d0) Np_fl = Np_MIN + rt_Np_floor*nH(icell)
            dUU = ABS(dNp(igroup)-Np(igroup,icell))                        &
              /(Np(igroup,icell)+Np_fl) * one_over_Np_FRAC
            if(igroup .eq. iIR .and. rt_isIR_alt)                               &
              dUU = ABS(dNp(igroup)+dNp_IRadd-Np(igroup,icell))                 &
              /(Np(igroup,icell)+Np_fl) * one_over_Np_FRAC
            if(.not.rt_skip_convergence) then   ! TO MODIFIED 2026-12-25: rt_skip_convergence here too
              if(.not. (dUU .le. 1d0)) then
                code=1 ; klim=igroup ;   RETURN          ! ddt(icell) too big
              endif
            endif
            if(dUU .gt. fracMax) klim=igroup
            fracMax=MAX(fracMax,dUU)      ! To check if ddt can be increased

            do idim=1,nDim
              dFp(idim,igroup) = &
                (ddt(icell)*dFpdt(idim,igroup,icell)+dFp(idim,igroup)) &
                /(1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup)))
            end do
            call reduce_flux(dFp(:,igroup),dNp(igroup)*rt_c_cgs)

            do idim=1,nDim
              ! TO MODIFIED 2026-12-10: + rt_Fp_floor*c*Np (0 by default; rt_parameters.f90)
              ! TO MODIFIED 2026-12-31: + c*rt_Np_floor*nH for the EUV groups (Np_fl-Np_MIN; 0 by default). The floor
              ! rt_Fp_floor*c*Np vanishes with Np: while a net sink (dNpdt < 0) emptied a cell, the flux test took
              ! over from the photon density test and halved the step down to 1d-11 s (docs/rt_np_floor.md)
              dUU = ABS(dFp(idim,igroup)-Fp(idim,igroup,icell))           &
                / (ABS(Fp(idim,igroup,icell))+(Fp_MIN+rt_Fp_floor*rt_c_cgs*Np(igroup,icell)+rt_c_cgs*(Np_fl-Np_MIN))) * one_over_Fp_FRAC
              if(.not.rt_skip_convergence) then
                if(.not. (dUU .le. 1d0)) then
                  code=2 ; klim=nGroups+igroup ;   RETURN ! ddt(icell) too big
                endif
              endif
              if(dUU .gt. fracMax) klim=nGroups+igroup
              fracMax=MAX(fracMax,dUU)   ! To check if ddt can be increased
            end do

          end do

          do igroup=1,nGroups ! -------Momentum transfer from photons to gas:
            mom_fact = ddt(icell) * (phAbs(igroup) + phSc(igroup)) &
              * group_egy_erg(igroup) * one_over_c_cgs

            if(rt_isoPress .and. .not. (rt_isIR .and. igroup==iIR)) then
              ! rt_isoPress: assume f=1, where f is reduced flux.
              fluxMag=sqrt(sum((dFp(:,igroup))**2))
              if(fluxMag .gt. 0d0) then
                mom_fact = mom_fact * dNp(igroup) / fluxMag
              else
                mom_fact = 0d0
              endif
            else
              mom_fact = mom_fact * one_over_rt_c_cgs
            end if

            do idim = 1, nDim
              dmom(idim) = dmom(idim) + dFp(idim,igroup) * mom_fact
            end do
          end do
          dp_gas = dp_gas + dmom * rt_pressBoost        ! update gas momentum

          ! Add absorbed UV/optical energy to IR:----------------------------
          ! TO MODIFIED 2026-12-25: dNp(iIR) as upstream (was dNp_save(iIR), which is not used in this mode)
          if(rt_isIR) then
            do igroup=iIR+1,nGroups
              dNp(iIR) = dNp(iIR) + dustAbs(igroup) * ddt(icell)          &
                * dNp(igroup) * group_egy_ratio(igroup)
            end do
          endif
          if(rt_isIR_alt) dNp(iIR) = dNp(iIR) + dNp_IRadd
          ! -----------------------------------------------------------------
        endif
      endif !if(rt)
#endif
      ! UPDATE TEMPERATURE *************************************************
      if(c_switch(icell) .and. cooling .and. .not. rt_T_rad) then
        Hrate=0.                             !  Heating rate [erg cm-3 s-1]
        if(rt .and. rt_advect) then
          if(sec_ion) then
            ! Photoheating with the fraction of the photo-electron energy that
            ! goes into heat (Ricotti+2002); the rest ionises and excites.
            ! HI and HeI photo-electrons only; H2 and HeII keep PHrate.
            secion_xe = min(ne/(nH(icell)+nHe),1d0)   ! n_e/(n_H+n_He), <= 1
            do igroup=1,nGroups
              do iion=1,nIons          ! H2, HeII (and anything else) keep PHrate
                if(iion==ixHII) cycle
                if(isHe .and. iion==ixHeII) cycle
                Hrate = Hrate + dNp(igroup) * nN(iion) * PHrate(igroup,iion)
              end do
              Eh_HI = secion_heat(Eprim_avg(igroup,ixHII), secion_xe)
              Hrate = Hrate + dNp(igroup) * nN(ixHII) * signc(igroup,ixHII) * Eh_HI * eV2erg
              if(isHe) then
                Eh_HeI = secion_heat(Eprim_avg(igroup,ixHeII), secion_xe)
                Hrate = Hrate + dNp(igroup) * nN(ixHeII) * signc(igroup,ixHeII) * Eh_HeI * eV2erg
              endif
            end do
          else
            do igroup=1,nGroups                              !  Photoheating
              Hrate = Hrate + dNp(igroup) * SUM(nN(:) * PHrate(igroup,:))
            end do
          endif
        endif
        if(haardt_madau) Hrate= Hrate + SUM(nN(:)*UVrates(:,2)) * ss_factor
        if(iPEH_group .gt. 0 .and. rt_advect) then
          ! Photoelectric heating Bakes & Tielens 1994
          ! and Wolfire 2003, [erg cm-3 s-1]
          Hrate = Hrate + 1.3d-24 * eff_peh * G0 * nH(icell)             &
            * Zsolar(icell) * f_dust
        endif
        if(isH2) then
          !UV pumping, Baczynski 2015
          cdex  = 1d-12 * (1.4 * exp(-18100. / (TK + 1200.)) * xH2       &
            + exp(-1000. / TK) * dxion(ixHI))                        &
            * sqrt(TK) * nH(icell) ![s-1]
          if(LW_on) then   ! LW pumping from the shielded dissociation rate
            Hrate = Hrate + 6.94 * SUM(dNp(:) * signc(:,ixHI) * isLW(:) * fshg(:)) &
              * 2. * eV2erg * cdex / (cdex + 2d-7) * nH(icell) * xH2
          else
            Hrate = Hrate + 6.94 * SUM(dNp(:) * signc(:,ixHI) * isLW(:))   &
              * 2. * eV2erg * cdex / (cdex + 2d-7) * nH(icell) * xH2
          endif
          !H2 formation heating, Omukai 2000
          ! and Hollenbach and McKee 1976, [erg cm-3 s-1]
          ncr   = 1d6 * TK**(-0.5)                                       &
            / (1.6 * dxion(ixHI) * exp(-(400. / TK)**2)              &
            + 1.4 * xH2 * exp(-12000. / (TK + 1200.))) ![cm-3]
          Hrate = Hrate + eV2erg                                         &
            * ((0.2 + 4.2 / (1. + ncr / nH(icell)))                  &
            * inp_coolrates_table(tbl_AlphaZ_H2,TK,.false.)          &
            * Zsolar(icell) * f_dust                                 &
            * nH(icell)**2 * dxion(ixHI)                             &
            + 3.53 / (1. + ncr/nH(icell))                            &
            * inp_coolrates_table(tbl_AlphaGP_H2,TK,.false.)         &
            * nH(icell) * dxion(ixHI) * ne                           &
            + 4.48 / (1.+ncr / nH(icell))                            &
            * inp_coolrates_table(tbl_Beta_H3B,TK,.false.)           &
            * nH(icell)**3 * dxion(ixHI)**2 * (dxion(ixHI) + xH2/8.))
        endif
        if (cosmic_rays) then !CR heating [erg cm-3 s-1]
          !Glassgold 2012, ~10 ev/ionisation
          Hrate = Hrate + 10. * eV2erg                                   &
            * nH(icell) * xHI * cosray_HI
          if (isH2) Hrate = Hrate + 10. * eV2erg                      &
            * nH(icell) * xH2 * cosray_H2
          if (isHe) Hrate = Hrate + 10. * eV2erg                      &
            * nHe * xHeI * 1.1 * cosray_HI
        endif
        Crate = compCoolrate(TK,ne,nH(icell),mu,nN,nI,dCdT2)   ! Cooling
        dCdT2 = dCdT2 * mu                            ! dC/dT2 = mu * dC/dT
        metal_tot=0d0 ; metal_prime=0d0             ! Metal cooling
        if (cloudy_metal_cooling) then
          metal_cool_tot = 0d0
          metal_cool_prime = 0d0
          metal_heat_tot = 0d0
          metal_heat_prime = 0d0
        endif
        if (Zsolar(icell) .gt. 0d0) then
          if (cloudy_metal_cooling) then
            call rt_cmp_cloudy_metals(T2(icell), nH(icell), mu &
              , metal_cool_tot, metal_cool_prime           &
              , metal_heat_tot, metal_heat_prime, a_exp)
          else
            call rt_cmp_metals(T2(icell),nH(icell),mu,metal_tot          &
              ,metal_prime,a_exp)
          endif
        endif
        X_nHkb= X/(1.5 * nH(icell) * kB)            ! Multiplication factor
        if (cloudy_metal_cooling) then
          rate = X_nHkb*(Hrate - Crate - &
            Zsol_cloudy_factor*Zsolar(icell)*(metal_cool_tot - metal_heat_tot))
          dRate = -X_nHkb*(dCdT2 + &
            Zsol_cloudy_factor*Zsolar(icell)*(metal_cool_prime - metal_heat_prime)) ! dRate/dT2
        else
          rate  = X_nHkb*(Hrate - Crate - Zsolar(icell)*metal_tot)
          dRate = -X_nHkb*(dCdT2 + Zsolar(icell)*metal_prime)     ! dRate/dT2
        endif
        ! 1st order dt constr
        dUU   = ABS(MAX(T2_min_fix, T2(icell)+rate*ddt(icell))-T2(icell))
        ! New T2 value
        dT2   = MAX(T2_min_fix &
          ,T2(icell)+rate*ddt(icell)/(1.-dRate*ddt(icell)))
        dUU   = MAX(dUU, ABS(dT2-T2(icell))) / (T2(icell)+T_MIN) &
          *one_over_T_FRAC
        if(.not. (dUU .le. 1.)) then                                     ! 10% rule
          code=3 ; klim=kc_T ; RETURN
        endif
        if(dUU .gt. fracMax) klim=kc_T
        fracMax=MAX(fracMax,dUU)
        TK=dT2*mu
      endif

#if 0
#if NGROUPS>0
      if(rt_isIR) then
        if(kAbs_loc(iIR) .gt. 0d0 .and. .not. rt_T_rad) then
          ! Evolve IR-Dust equilibrium temperature------------------------
          ! Delta (Cv T)= ( c_red/lambda E - c/lambda a T^4)
          !           / ( 1/Delta t + 4 c/lambda/C_v a T^3 + c_red/lambda)
          one_over_C_v = mh*mu*(gamma-1d0) / (rho*kb)
          E_rad = group_egy_erg(iIR) * dNp(iIR)
          dE_T = (rt_c_cgs * E_rad - c_cgs*a_r*TK**4)                    &
            /(1d0/(kAbs_loc(iIR) * Zsolar(icell) * rho * ddt(icell))  &
            +4d0*c_cgs * one_over_C_v *a_r*TK**3+rt_c_cgs)
          dT2 = dT2 + 1d0/mu * one_over_C_v * dE_T
          dNp(iIR) = dNp(iIR) - dE_T * one_over_egy_IR_erg

          dT2 = max(T2_min_fix,dT2)
          dNp(iIR) = max(dNp(iIR), smallNp)
          ! 10% rule for photon density:
          dUU = ABS(dNp(iIR)-Np(iIR,icell)) / (Np(iIR,icell)+Np_MIN)     &
            * one_over_Np_FRAC
          if(.not. (dUU .le. 1.)) then
            code=4 ;   RETURN
          endif
          fracMax=MAX(fracMax,dUU)

          dUU   = ABS(dT2-T2(icell)) / (T2(icell)+T_MIN) * one_over_T_FRAC
          if(.not. (dUU .le. 1.)) then                           ! 10% rule for T2
            code=5 ; RETURN
          endif
          fracMax=MAX(fracMax,dUU)
          TK=dT2*mu ! why do we update GAS TEMPERATURE?
          call reduce_flux(dFp(:,iIR),dNp(iIR)*rt_c_cgs)
        endif
      endif
#endif
#endif

      ! HYDROGEN UPDATE*****************************************************
      ! Update xH2**********************************************************
      dxH2=xH2
      if(isH2) then
        if(isH2Katz) then
          ! ks/Katz+2017 H2 chemistry (docs/merge_ks.md). Above T_H2chem_max the
          ! rates are the cheap high-T limits and photodissociation is skipped
          ! (H2 is destroyed by collisions far faster there).
          H2chem_hot = (TK .ge. T_H2chem_max)
          xe = ne/nH(icell)
          if(H2chem_hot) then
            alpha(ixHI) = 0d0
            beta(ixHI) = xe * 3.73d-9 * TK**0.1121 * exp(-99430d0/TK)      &
              + dxion(ixHI) * 3.52d-9 * exp(-43900d0/TK)                   &
              + xH2 * 1.30d-9 * exp(-53300d0/TK)                           &
              + dxion(ixHII) * 4.38d-9
            beta(ixHI) = MAX(beta(ixHI), 1d-40)
          else
            ! [cm3 s-1] x nH, so that cr = alpha * xHI below as in the upstream form
            alpha(ixHI) = comp_Alpha_H2_Katz(TK, Zsolar(icell), xe, dxion(ixHII)  &
              , nN(ixHII), nN(ixHI), dxion(ixHI), fclump_H2dust) * nH(icell)
            nHeI_k = 0d0 ; xHeI_k = 0d0
            if(isHe) then ; nHeI_k = nN(ixHeII) ; xHeI_k = xHeI ; endif
            beta(ixHI) = comp_Beta_H2coll(TK, nH(icell), dxion(ixHI), xH2, xHeI_k &
              , ne, nN(ixHII), nN(ixHI), nHeI_k)
          endif
        else
          alpha(ixHI) = inp_coolrates_table(tbl_AlphaZ_H2, TK,.false.)      &
            * Zsolar(icell) * f_dust * nH(icell)                  &
            + inp_coolrates_table(tbl_AlphaGP_H2,TK,.false.) * ne &
            + inp_coolrates_table(tbl_Beta_H3B,TK,.false.)        &
            * nH(icell)**2 * dxion(ixHI) * (dxion(ixHI) + xH2/ 8.)
          beta(ixHI)  = inp_coolrates_table(tbl_Beta_H2HI, TK,.false.)      &
            * dxion(ixHI)                                         &
            + inp_coolrates_table(tbl_Beta_H2H2, TK,.false.) * xH2
        endif
        cr = alpha(ixHI) * dxion(ixHI)                        ! H2 Creation
        photoRate=0.
        if(rt .and. .not.H2chem_hot) then
          if(LW_on) then
            if(LW_ss_from_incident_surface_yH2) then
              ! ks option: shielding from the equilibrium xH2 of the unshielded
              ! rates ("xH2 at the incident surface") instead of the current xH2
              de_thin = beta(ixHI) * nH(icell) + SUM(signc(:,ixHI)*dNp)
              if(haardt_madau) de_thin = de_thin + UVrates(ixHI,1)*ss_factor
              if(cosmic_rays) de_thin = de_thin + cosray_H2
              xH2_tmp = MIN(MAX(cr/de_thin, x_MIN), 0.5d0)
              f_shd = LW_shield_factor(nN(ixHII), nH(icell)*xH2_tmp, nH(icell), TK, Zsolar(icell), dx_SS_loc)
              fshg(LWgroup) = f_shd
            endif
            photoRate = SUM(signc(:,ixHI)*dNp*fshg(:))
          else
            photoRate = SUM(signc(:,ixHI)*dNp)
          endif
        endif
        if(haardt_madau) photoRate = photoRate + UVrates(ixHI,1)*ss_factor
        de = beta(ixHI) * nH(icell) + photoRate           ! H2 Destruction
        if(cosmic_rays) de = de + cosray_H2
        dxH2 = (cr*ddt(icell)+xH2)/(1.+de*ddt(icell))
        dxH2 = MIN(MAX(dxH2, x_min), 0.5)
      endif !if(isH2)
      ! Update xHI (also if .not. isH2, for stability)**********************
      if(rt_OTSA .or. .not. rt_advect) then         !    Recombination rates
        alpha(ixHII) = inp_coolrates_table(tbl_AlphaB_HII, TK,.false.)
      else
        alpha(ixHII) = inp_coolrates_table(tbl_AlphaA_HII, TK,.false.)
      endif
      beta(ixHII) = inp_coolrates_table(tbl_Beta_HI, TK,.false.)! Coll.ion.rate
      cr = alpha(ixHII) * ne * dxion(ixHII) + 2. * de * dxH2 !   HI creation
      photoRate=0.
      if(rt) photoRate = SUM(signc(:,ixHII)*dNp)    !                  [s-1]
      if(rt .and. sec_ion) then
        ! secondary ionisations of HI by the photo-electrons of HI and HeI
        secion_xe = min(ne/(nH(icell)+nHe),1d0)
        do igroup=1,nGroups
          photoRate = photoRate + signc(igroup,ixHII)*dNp(igroup)              &
            * secion_HI2nd(Eprim_avg(igroup,ixHII), secion_xe)
          if(isHe) photoRate = photoRate + signc(igroup,ixHeII)*dNp(igroup)    &
            * secion_HI2nd(Eprim_avg(igroup,ixHeII), secion_xe)                &
            * nN(ixHeII) / max(nN(ixHII), x_MIN*nH(icell))   ! per HI atom
        end do
      endif
      if(haardt_madau) photoRate = photoRate + UVrates(ixHII,1)*ss_factor
      de = beta(ixHII) * ne + photoRate             !         HI destruction
      if(cosmic_rays) de = de + cosray_HI
      if(isH2) de = de + 2. * alpha(ixHI)
      dxHI = (cr*ddt(icell)+xHI)/(1.+de*ddt(icell))
      dxHI = MIN(MAX(dxHI, x_min),1.)
      if(isH2) dxion(ixHI)=dxHI
      ! Update xHII*********************************************************
      cr = (beta(ixHII)*ne+photoRate)*dxHI            !             Creation
      if(cosmic_rays) cr = cr + cosray_HI * dxHI
      de = alpha(ixHII) * ne                          !          Destruction
      dxion(ixHII) = (cr*ddt(icell)+dxion(ixHII))/(1.+de*ddt(icell))
      dxion(ixHII) = MIN(MAX(dxion(ixHII), x_MIN),1d0)
      ! Atomic conservation of H *******************************************
      if(newAtomicCons) then
        x_tot = 2.*dxH2 + dxHI + dxion(ixHII)
        dxH2 = dxH2/x_tot
        dxHI = dxHI/x_tot
        if(isH2) dxion(ixHI) = dxHI
        dxion(ixHII)=dxion(ixHII)/x_tot
      else
        if(isH2) then
          if(dxH2.ge.dxion(ixHII)) then      !   H2 or HI is most abundant
            if(dxH2.le.dxion(ixHI)) &       !    -> HI
              dxion(ixHI)=1.-2.*dxH2-dxion(ixHII)
          else                               !  HI or HII is most abundant
            if(dxion(ixHI).le.dxion(ixHII)) then
              dxion(ixHII) = 1.-2.*dxH2-dxion(ixHI)             ! -> HII
            else
              dxion(ixHI) = 1.-2.*dxH2-dxion(ixHII)             ! ->  HI
            endif
          endif
        else
          if(dxHI.le.dxion(ixHII)) dxion(ixHII) = 1.-dxHI         ! -> HII
        endif ! if(isH2)
      endif ! if(newAtomicCons)
      ! Timestep ok for hydrogen update? ***********************************
      !--------------------------------------------------------------- TO ADDED
      ! The bare |dx_i|/(x_i + x_FM) tests degrade in highly ionised gas: the
      ! denominator is the species abundance itself, so a physically irrelevant
      ! absolute change in a species that has almost vanished counts as a large
      ! relative change. The x_FM = 1d-6 floor already caps the worst of this
      ! (a companion code with a 1d-12 floor stalled completely on exactly this,
      ! with x_HI ~ 1d-8 cells taking >13000 subcycles), but the 1d-6 to 1d-3
      ! band is still purely relative, and that is the band an ionisation front
      ! sweeps through.
      !
      ! Accept the step if EITHER relative change is small:
      !   |dx_i| / x_i        - meaningful while species i is abundant
      !   |dne|  / ne         - meaningful once it is not
      ! One of the two is always well conditioned, so they cannot both be
      ! pathological. MIN (not MAX) is what loosens: dUU large = reject.
      ! The outer MAX over species is kept, so no species loses its guard.
      !
      ! dne is bounded from the atomic conservation of each element:
      !   H : 2*dxH2 + dxHI + dxHII = 0, so |dne| = nH*|dx| for HI/HII -> use nH
      !   xH2 is deliberately LEFT ALONE: H2 carries no electrons, so tying its
      !   tolerance to the electron budget would only be an indirect argument
      !   via conservation. Its own relative test is kept unchanged.
      !   He: dxHeI + dxHeII + dxHeIII = 0 and HeIII carries two electrons,
      !       so |dne| <= 2*nHe*|dx| for every He species -> use 2*nHe
      ! The larger factor is the conservative (stricter) choice.
      ! ne itself is guarded independently by code=8 further down, so relaxing
      ! these tests does not lose control of the electron density.
      !
      ! Set relax_x_by_ne = .false. to restore the old behaviour.
      dUU = 0d0
      if(isH2) dUU = MAX(dUU,ABS((dxH2-xH2)/(xH2+x_FM)))   ! xH2 は従来のまま
      if (relax_x_by_ne) then
        f_ne_H = nH(icell)/(neInit+x_FM*nH(icell))
        dUU = MAX(dUU, MIN(ABS(dxHI-xHI)/(xHI+x_FM)                        &
        &               ,ABS(dxHI-xHI)*f_ne_H))
        dUU = MAX(dUU, MIN(ABS(dXion(ixHII)-xion(ixHII,icell))             &
        &                 /(xion(ixHII,icell)+x_FM)                      &
        &               ,ABS(dXion(ixHII)-xion(ixHII,icell))*f_ne_H))    &
          * one_over_x_FRAC
      else
        dUU = MAX(dUU,ABS((dxHI-xHI)/(xHI+x_FM)))
        dUU = MAX(dUU &
          ,ABS(dXion(ixHII)-xion(ixHII,icell))/(xion(ixHII,icell)+x_FM))  &
          * one_over_x_FRAC
      end if
      !----------------------------------------------------------------------
      if(ldiag) then
        ! cool_diag: which of the three tests above is the largest (kc_H; dUU itself is not touched)
        if(.not. (dUU .le. 1.) .or. dUU .gt. fracMax) then
          if (relax_x_by_ne) then
            dg(2) = MIN(ABS(dxHI-xHI)/(xHI+x_FM), ABS(dxHI-xHI)*f_ne_H)
            dg(3) = MIN(ABS(dXion(ixHII)-xion(ixHII,icell))/(xion(ixHII,icell)+x_FM) &
              , ABS(dXion(ixHII)-xion(ixHII,icell))*f_ne_H)
          else
            dg(2) = ABS((dxHI-xHI)/(xHI+x_FM))
            dg(3) = ABS(dXion(ixHII)-xion(ixHII,icell))/(xion(ixHII,icell)+x_FM)
          endif
          dg(1) = 0d0
          if(isH2) dg(1) = ABS((dxH2-xH2)/(xH2+x_FM))
          kc_H = kc_HI
          if(dg(3) .gt. dg(2)) kc_H = kc_HII
          if(dg(1) .gt. max(dg(2),dg(3))) kc_H = kc_H2
        endif
      endif
      if(.not. (dUU .le. 1.)) then
        code=6 ; klim=kc_H ; RETURN
      endif
      if(dUU .gt. fracMax) klim=kc_H
      fracMax=MAX(fracMax,dUU)

      ! HELIUM UPDATE*******************************************************
      if(isHe) then
        ! Update ne because of changed hydrogen ionisation:
        ne= nH(icell)*dXion(ixHII)+nHE*(dXion(ixHeII)+2.*dXion(ixHeIII))
        mu = getMu(dXion, dT2)
        if(.not. rt_isTconst) TK=dT2*mu !  Update TK because of changed  mu
        ! Update xHeI *****************************************************
        if(rt_OTSA .or. .not. rt_advect) then
          alpha(ixHeII)  = inp_coolrates_table(tbl_alphaB_HeII, TK,.false.)
          alpha(ixHeIII) = inp_coolrates_table(tbl_alphaB_HeIII, TK,.false.)
        else
          alpha(ixHeII)  = inp_coolrates_table(tbl_alphaA_HeII, TK,.false.)
          alpha(ixHeIII) = inp_coolrates_table(tbl_alphaA_HeIII, TK,.false.)
        endif
        beta(ixHeII)  =  inp_coolrates_table(tbl_beta_HeI, TK,.false.)
        beta(ixHeIII) = inp_coolrates_table(tbl_beta_HeII, TK,.false.)
        ! Creation = recombination of HeII and electrons
        cr = alpha(ixHeII) * ne * dXion(ixHeII)
        ! Destruction = collisional ionization+photoionization of HeI
        de = beta(ixHeII) * ne
        if(cosmic_rays) de = de + 1.1 * cosray_HI
        if(rt) de = de + SUM(signc(:,ixHeII)*dNp)
        if(rt .and. sec_ion) then
          ! secondary ionisations of HeI by the photo-electrons of HI and HeI
          secion_xe = min(ne/(nH(icell)+nHe),1d0)
          do igroup=1,nGroups
            de = de + signc(igroup,ixHeII)*dNp(igroup)                         &
              * secion_HeI2nd(Eprim_avg(igroup,ixHeII), secion_xe)
            de = de + signc(igroup,ixHII)*dNp(igroup)                          &
              * secion_HeI2nd(Eprim_avg(igroup,ixHII), secion_xe)              &
              * nN(ixHII) / max(nN(ixHeII), x_MIN*nHe)        ! per HeI atom
          end do
        endif
        if(haardt_madau) de = de + UVrates(ixHeII,1) * ss_factor
        dxHeI = (cr*ddt(icell)+xHeI)/(1.+de*ddt(icell))         ! The update
        dxHeI = MIN(MAX(dxHeI, x_min),1.)
        ! Update xHeII ****************************************************
        ! Creation = coll.- and photo-ionization of HI + rec. of HeIII
        cr = de * xHeI + alpha(ixHeIII) * ne * dXion(ixHeIII)
        ! Destruction = rec. of HeII + coll.- and photo-ionization of HeII
        photoRate=0.
        if(rt) photoRate = SUM(signc(:,ixHeIII)*dNp)
        if(haardt_madau) &
          photoRate = photoRate + UVrates(ixHeIII,1) * ss_factor
        de = (alpha(ixHeII) + beta(ixHeIII)) * ne + photoRate
        dXion(ixHeII) = (cr*ddt(icell)+dXion(ixHeII))/(1.+de*ddt(icell))
        dXion(ixHeII) = MIN(MAX(dXion(ixHeII), x_MIN),1.)
        ! Update xHeIII ***************************************************
        ! Creation = coll.- and photo-ionization of HeII
        cr = (beta(ixHeIII) * ne + photoRate) * dXion(ixHeII)   ! new xHeII
        ! Destruction = rec. of HeIII and e
        de = alpha(ixHeIII) * ne
        dXion(ixHeIII) = (cr*ddt(icell)+dXion(ixHeIII))/(1.+de*ddt(icell))
        dXion(ixHeIII) = MIN(MAX(dXion(ixHeIII), x_MIN),1.)
        ! Atomic conservation of He ***************************************
        if(newAtomicCons) then
          x_tot = dxHeI + dXion(ixHeII) + dxion(ixHeIII)
          dxHeI          = dxHeI / x_tot
          dxion(ixHeII)  = dxion(ixHeII)/x_tot
          dxion(ixHeIII) = dxion(ixHeIII)/x_tot
        else
          if(dxHeI .ge. dXion(ixHeIII)) then! Either HeI or HeII most abundant
            if(dxHeI.le.dXion(ixHeII)) dXion(ixHeII) = 1.-dxHeI-dXion(ixHeIII)
          else                        ! Either HeII or HeIII is most abundant
            if(dxion(ixHeII) .le. dxion(ixHeIII)) then
              dxion(ixHeIII) = 1. - dxHeI-dxion(ixHeII)
            else
              dxion(ixHeII) = 1. - dxHeI-dxion(ixHeIII)              !  HeII
            endif
          endif
        endif
        ! Timestep ok for helium update?
        ! (TO ADDED) same MIN-with-the-electron-budget treatment as the hydrogen
        ! block above; see the comment there. 2*nHe because HeIII carries two
        ! electrons and He conservation can route any change into it.
        if (relax_x_by_ne) then
          f_ne_He = 2d0*nHe/(neInit+x_FM*nH(icell))
          dUU = MIN(ABS(dxHeI-xHeI)/(xHeI+x_FM), ABS(dxHeI-xHeI)*f_ne_He)
          dUU = MAX(dUU, MIN(ABS(dxion(ixHeII)-xion(ixHeII,icell))          &
          &                  /(xion(ixHeII,icell)+x_FM)                   &
          &               ,ABS(dxion(ixHeII)-xion(ixHeII,icell))*f_ne_He))
          dUU = MAX(dUU, MIN(ABS(dxion(ixHeIII)-xion(ixHeIII,icell))        &
          &                  /(xion(ixHeIII,icell)+x_FM)                  &
          &               ,ABS(dxion(ixHeIII)-xion(ixHeIII,icell))*f_ne_He)) &
            * one_over_x_FRAC
        else
          dUU = ABS(dxHeI-xHeI)/(xHeI+x_FM)
          dUU = MAX(dUU, ABS(dxion(ixHeII)-xion(ixHeII,icell)) &
            /(xion(ixHeII,icell)+x_FM))
          dUU = MAX(dUU, ABS(dxion(ixHeIII)-xion(ixHeIII,icell)) &
            /(xion(ixHeIII,icell)+x_FM)) &
            * one_over_x_FRAC
        end if
        if(.not. (dUU .le. 1.)) then
          code=7 ; klim=kc_He ; RETURN
        endif
        if(dUU .gt. fracMax) klim=kc_He
        fracMax=MAX(fracMax,dUU)
      endif !if(isHe) ! END HELIUM UPDATE***********************************

      ! CHECK FRACTIONAL CHANGE IN ELECTRON ABUNDANCE **********************
      ne = nH(icell)*dxion(ixHII)
      if(isHe) ne = ne + nHe*(dxion(ixHeII)+2.*dxion(ixHeIII))
      ! ne is a number density [cm-3], so the x_FM floor (an ionisation
      ! fraction) must be scaled by nH to be dimensionally consistent:
      dUU=ABS((ne-neInit)) / (neInit+x_FM*nH(icell)) * one_over_x_FRAC
      if(.not. (dUU .le. 1.)) then
        code=8 ; klim=kc_ne ; RETURN
      endif
      if(dUU .gt. fracMax) klim=kc_ne
      fracMax=MAX(fracMax,dUU)

      if(rt_isTconst)then
        mu = getMu(dXion, dT2)
        dT2=rt_Tconst/mu
      endif

      if (rt .and. rt_advect .and. attn_after_chem) then
        if (attn_new_abund) then
          ! As ks: the chemistry above used the unattenuated field; attenuate with the abundances after
          ! the chemistry update. dNp_save/dFp_save were attenuated with the old abundances (phAbs), so
          ! replace the gas part of the absorption rate (dust/PEH absorption and the LW shielding factor
          ! are kept as computed before the chemistry).
          nN1=0d0
          if(isH2) then
            nN1(ixHI)  = nH(icell)*MAX((1.-dxion(ixHI)-dxion(ixHII))/2.,x_min)   ! nH2
            nN1(ixHII) = nH(icell)*MAX(dxion(ixHI),x_min)                        ! nHI
          else
            nN1(ixHII) = nH(icell)*MAX(1d0-dxion(ixHII),x_min)
          endif
          if(isHe) then
            nN1(ixHeII)  = nHe*MAX(1.-dxion(ixHeII)-dxion(ixHeIII),x_min)        ! nHeI
            nN1(ixHeIII) = nHe*dxion(ixHeII)                                     ! nHeII
          endif
          do igroup=1,nGroups
            phAbs_gas1(igroup) = SUM(nN1(:)*signc(igroup,:)*ssh2(igroup))
          end do
          if(LW_on) then
            if(.not.LW_abs_thin) phAbs_gas1(LWgroup) = phAbs_gas1(LWgroup)           &
              - nN1(ixHI)*signc(LWgroup,ixHI)*ssh2(LWgroup)*(1d0-f_shd)
            if(LW_abs_atom) phAbs_gas1(LWgroup) = phAbs_gas1(LWgroup) + nN1(ixHII)*5.23d-25*rt_c_cgs
          endif
          do igroup=1,nGroups
            attn_corr(igroup) = (1d0+ddt(icell)*phAbs(igroup))                      &
              / (1d0+ddt(icell)*(phAbs(igroup)-phAbs_gas0(igroup)+phAbs_gas1(igroup)))
            dNp_save(igroup) = MAX(smallNp, dNp_save(igroup)*attn_corr(igroup))
            attn_corr(igroup) = (1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup)))       &
              / (1d0+ddt(icell)*(phAbs(igroup)-phAbs_gas0(igroup)+phAbs_gas1(igroup)+phSc(igroup)))
            dFp_save(:,igroup) = dFp_save(:,igroup)*attn_corr(igroup)
            call reduce_flux(dFp_save(:,igroup),dNp_save(igroup)*rt_c_cgs)
          end do
        endif
        ! Update the values for which absorption is considered
        dNp = dNp_save
        dFp = dFp_save
      endif

      ! CLEAN UP AND RETURN ************************************************
      dT2 = dT2-T2(icell) ; dXion(:) = dXion(:)-xion(:,icell)
      dNp(:) = dNp(:)-Np(:,icell) ; dFp(:,:) = dFp(:,:)-Fp(:,:,icell)
      dp_gas(:)= dp_gas(:)-p_gas(:,icell)
      ! Now the dUs are really changes, not new values
      ! Check if we are safe to use a bigger timestep in next iteration:
      if(fracMax .lt. 0.5) then
        dt_rec=ddt(icell)*2.
      else
        dt_rec=ddt(icell)
      endif
      dt_ok=.true.
      code=0

    end subroutine cool_step

  end subroutine rt_solve_cooling

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE display_coolinfo(stopRun, loopcnt, i, dtDone, dt, ddt, nH    &
    ,T2,  xion,  Np,  Fp,  p_gas                &
    ,dT2, dXion, dNp, dFp, dp_gas, code)
! Print cooling information to standard output, and maybe stop execution.
!------------------------------------------------------------------------
    use amr_commons
    use rt_parameters
    real(dp),dimension(nIons):: xion, dXion
    real(dp),dimension(nGroups):: Np, dNp
    real(dp),dimension(nDim, nGroups):: Fp, dFp
    real(dp),dimension(nDim):: p_gas, dp_gas
    real(dp)::T2, dT2, dtDone, dt, ddt, nH
    logical::stopRun
    integer::loopcnt,i, code
!------------------------------------------------------------------------
    if(stopRun) write(*, 111) loopcnt
    if(.true.) then
      write(*,900) loopcnt, myid, code, i, dtDone, dt, ddt, rt_c_cgs, nH
      write(*,901) T2,      xion,      Np,      Fp,      p_gas
      write(*,902) dT2,     dXion,     dNp,     dFp,     dp_gas
      write(*,903) dT2/ddt, dXion/ddt, dNp/ddt, dFp/ddt, dp_gas/ddt
      write(*,904) abs(dT2)/(T2+T_MIN), abs(dxion)/(xion+x_FM),          &
        abs(dNp)/(Np+Np_MIN), abs(dFp)/(Fp+Fp_MIN)
    endif
    print*,loopcodes
    print*,group_egy(:)
    if(stopRun) then
      print *,'XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX'
      STOP
    endif

111 format(' Stopping because of large number of timestesps in', &
      ' rt_solve_cooling (', I6, ')')
900 format (I3, '  myid=', I2, ' code=', I2, ' i=', I5, ' t=', 1pe12.3,xs&
      '/', 1pe12.3, ' ddt=', 1pe12.3, ' c=', 1pe12.3, &
      ' nH=', 1pe12.3)
901 format ('  U      =', 20(1pe12.3))
902 format ('  dU     =', 20(1pe12.3))
903 format ('  dU/dt  =', 20(1pe12.3))
904 format ('  dU/U % =', 20(1pe12.3))
  end subroutine display_coolinfo

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE cmp_chem_eq(TK, nH, t_rad_spec, nSpec, nTot, mu, Zsol)

! Compute chemical equilibrium abundances of e,H2,HI,HII,HeI,HeII,HeIII.
! TK         => Temperature in Kelvin
! nH         => Hydrogen density in cm^-3
! r_rad_spec => Photoionization rates [s-1] for H2, HI, HeI, HeII
! nSpec      <= Resulting species number densities
! nTot       <= Resulting total number density (=sum of nSpec)
! mu         <= Resulting average particle mass in units of proton mass
! Zsol       => Metallicity in Solar units
!------------------------------------------------------------------------
    implicit none
    real(dp),intent(in)::TK, nH, Zsol
    real(dp),intent(out)::nTot, mu
    real(dp),dimension(nIons),intent(in)::t_rad_spec
    real(dp),dimension(1:7),intent(out)::nSpec!------------------------
    real(dp)::nHe
    real(dp)::n_H2, n_HI, n_HII, n_HEI, n_HEII, n_HEIII, n_E, n_E_min
    real(dp)::g_H2,   g_HI,    g_HEI, g_HEII   ! Photoion/dissoc
    real(dp)::aZ_H2,  aGP_H2,    a_HI,  a_HEI,   a_HEII  ! Formation
    real(dp)::b_H2HI, b_H2H2,  b_H3B,   b_HI,    b_HEI, b_HEII!Col
    real(dp)::C_HII,  C_H2,    D_H2,  f_HII,   f_H2  ! Cre & destr
    real(dp)::D_HEI,  C_HEIII, f_HeI, f_HeIII, f_dust! Cre & destr
    real(dp)::err_nE, err_nH2, n_H2_old
!-------------------------------------------------------------------------
    ! (were initialised locals = implicitly saved = shared between OpenMP threads)
    g_H2=0; g_HI=0; g_HEI=0; g_HEII=0; aZ_H2=0; a_HI=0; a_HEI=0; a_HEII=0
    b_H2HI=0; b_H2H2=0; b_HI=0; b_HEI=0; b_HEII=0; C_HII=0; C_H2=0; D_H2=0; f_HII=0; f_H2=0
    D_HEI=0; C_HEIII=0; f_HeI=0; f_HeIII=0; f_dust=0

    g_HI   = t_rad_spec(ixHII)                  !      Photoionization [s-1]
    if(isH2) then
      g_H2   = t_rad_spec(ixHI)                !    Photodissociation [s-1]
      aZ_H2  = inp_coolrates_table(tbl_AlphaZ_H2, TK,.false.) ! Dust form [cm3 s-1]
      aGP_H2 = inp_coolrates_table(tbl_AlphaGP_H2, TK,.false.)! Gas phase [cm3 s-1]
      b_H3B  = inp_coolrates_table(tbl_Beta_H3B,TK,.false.)   ! 3 body H2 [cm3 s-1]
      b_H2HI = inp_coolrates_table(tbl_Beta_H2HI, TK,.false.) !     Cdiss [cm3 s-1]
      b_H2H2 = inp_coolrates_table(tbl_Beta_H2H2, TK,.false.) !     Cdiss [cm3 s-1]
    endif
    if(rt_OTSA) then                             !   Recombination [cm3 s-1]
      a_HI   = inp_coolrates_table(tbl_AlphaB_HII, TK,.false.)
      a_HEI  = inp_coolrates_table(tbl_AlphaB_HeII, TK,.false.)
      a_HEII = inp_coolrates_table(tbl_AlphaB_HeIII, TK,.false.)
    else
      a_HI   = inp_coolrates_table(tbl_AlphaA_HII, TK,.false.)
      a_HEI  = inp_coolrates_table(tbl_AlphaA_HeII, TK,.false.)
      a_HEII = inp_coolrates_table(tbl_AlphaA_HeIII, TK,.false.)
    endif
    b_HI   = inp_coolrates_table(tbl_Beta_HI, TK,.false.)  !  Cion [cm3 s-1]
    if(isHe) then
      nHe = Y/(1.-Y)/4.*nH
      g_HEI  = t_rad_spec(ixHeII)
      g_HEII = t_rad_spec(ixHeIII)
      b_HEI  = inp_coolrates_table(tbl_Beta_HeI, TK,.false.)
      b_HEII = inp_coolrates_table(tbl_Beta_HeII, TK,.false.)
    endif

    n_E = nH     ; n_H2 = 0d0    ; n_H2_old = nH/2d0
    n_HeI=0d0    ; n_HeII=0d0    ; n_HeIII=0d0
    err_nE = 1d0 ; err_nH2=0d0   ! err_nH2 initialisation in case of no H2
    n_HI = 0.0d0 ; n_HII=nH

    do while(err_nE > 1d-8 .or. err_nH2 > 1d-8)
      n_E_min = MAX(n_E,1e-15*nH)
      C_HII = b_HI * n_E_min + g_HI                   !  HII creation (s-1)
      if(cosmic_rays) C_HII = C_HII + cosray_HI
      f_HII = max(C_HII / a_HI / n_E_min, 1d-20)     ! Cre/Destr [unitless]
      f_H2 = 0d0
      if(isH2) then
        f_dust = 1d0-n_HII/nH
        C_H2   = aZ_H2 * nH * Zsol * f_dust                              &
          + aGP_H2 * n_E_min                                        &
          + b_H3B * n_HI * (n_HI + n_H2/ 8.)
        D_H2   = b_H2HI * n_HI + b_H2H2 * n_H2 + g_H2 ! H2 destr. (s-1)
        if(cosmic_rays) D_H2 = D_H2 + cosray_H2
        f_H2   = C_H2 / max(D_H2,1d-50)         ! Cre/Destr [unitless]
        n_H2   = nH / (2d0 + 1d0/f_H2 + f_HII/f_H2)
      endif ! if(isH2)
      n_HI  = nH / (1d0 + f_HII + 2d0*f_H2)
      n_HII = nH / (1d0 + 1d0/f_HII + 2d0*f_H2/f_HII)

      if(isHe) then
        D_HeI   = b_HEI*n_E_min  + g_HEI           !  HeI destr. (s-1)
        if(cosmic_rays) D_HeI = D_HeI + 1.1 * cosray_HI
        C_HeIII = b_HEII*n_E_min + g_HEII          !  HeIII cre. (s-1)
        f_HeI   = D_HeI / a_HeI / n_E_min          !  Destr/Cre [unitless]
        f_HeIII = a_HeII * n_E_min / C_HeIII       !  Destr/Cre [unitless]

        n_HEI   = nHe / (1d0 + f_HeI + f_HeI/f_HeIII)
        n_HEII  = nHe / (1d0 + 1d0/f_HeI + 1d0/f_HeIII)
        n_HEIII = nHe / (1d0 + f_HeIII + f_HeIII/f_HeI)
      endif ! if(isHe)

      err_nE = ABS((n_E - (n_HII + n_HEII + 2.*n_HEIII))/nH)
      n_E = 0.5*n_E+0.5*(n_HII + n_HEII + 2.*n_HEIII)

      if(isH2) then
        err_nH2 = ABS((n_H2_old - n_H2)/nH)
        n_H2_old = n_H2
      endif

    end do

    nTOT     = n_E+n_H2+n_HI+n_HII+n_HEI+n_HEII+n_HEIII
    mu       = nH/(1.-Y)/nTOT
    nSpec(1) = n_E
    nSpec(2) = n_H2
    nSpec(3) = n_HI
    nSpec(4) = n_HII
    nSpec(5) = n_HEI
    nSpec(6) = n_HEII
    nSpec(7) = n_HEIII

  end subroutine cmp_chem_eq

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  SUBROUTINE rt_evol_single_cell(astart,aend,dasura,h,omegab,omega0,omegaL &
    ,T2end,mu,ne,if_write_result)
!-------------------------------------------------------------------------
! Used for initialization of thermal state in cosmological simulations.
!
! astart : valeur du facteur d'expansion au debut du calcul
! aend   : valeur du facteur d'expansion a la fin du calcul
! dasura : la valeur de da/a entre 2 pas de temps
! h      : la valeur de H0/100
! omegab : la valeur de Omega baryons
! omega0 : la valeur de Omega matiere (total)
! omegaL : la valeur de Omega Lambda
! T2end  : Le T/mu en output
! mu     : le poids moleculaire en output
! ne     : le ne en output
! if_write_result : .true. pour ecrire l'evolution de la temperature
!          et de n_e sur l'ecran.
!-------------------------------------------------------------------------
    use UV_module
    implicit none
    real(kind=8)::astart,aend,T2end,h,omegab,omega0,omegaL,ne,dasura
    logical :: if_write_result
    real(dp):: aexp,daexp=0.,dt_cool,T2_com, nH_com
    real(dp),dimension(nIons)::pHI_rates=0.
    real(kind=8) :: mu
    real(dp) :: mu_dp
    real(dp) :: n_spec(1:7)
    real(dp),dimension(1:nvector):: T2
    real(dp),dimension(1:nIons, 1:nvector):: xion
    real(dp),dimension(1:nGroups, 1:nvector):: Np, dNpdt
    real(dp),dimension(1:ndim, 1:nGroups, 1:nvector):: Fp, dFpdt
    real(dp),dimension(1:ndim, 1:nvector):: p_gas
    real(dp),dimension(1:nvector)::nH=0., Zsolar=0.
    logical,dimension(1:nvector)::c_switch=.true.
!-------------------------------------------------------------------------
    aexp = astart
    T2_com = 2.726d0 / aexp * aexp**2 / mu_mol
    nH_com = omegab*rhoc*h**2*X/mH

    mu_dp = mu
    call cmp_Equilibrium_Abundances(                                       &
      T2_com/aexp**2, nH_com/aexp**3, pHI_rates, mu_dp, n_Spec, z_ave)
    ! Initialize cell state
    T2(1)=T2_com                                          !      Temperature
    if(isH2) xion(ixHI,1)=n_Spec(3)/(nH_com/aexp**3)      !   HI frac
    xion(ixHII,1)=n_Spec(4)/(nH_com/aexp**3)              !   HII   fraction
    if(isHe) xion(ixHeII,1)=n_Spec(6)/(nH_com/aexp**3)    !   HeII  fraction
    if(isHe) xion(ixHeIII,1)=n_Spec(7)/(nH_com/aexp**3)   !   HeIII fraction
    p_gas(:,1)=0.
    Np(:,1)=0. ; Fp(:,:,1)=0.                  ! Photon densities and fluxes
    dNpdt(:,1)=0. ; dFpdt(:,:,1)=0.
    do while (aexp < aend)
      call update_UVrates(aexp)
      call update_coolrates_tables(aexp)

      daexp = dasura*aexp
      dt_cool = daexp                                                     &
        / (aexp*100.*h*3.2408608e-20)                               &
        / HsurH0(1.0/dble(aexp)-1.,omega0,omegaL,1.-omega0-omegaL)

      nH(1) = nH_com/aexp**3
      T2(1) = T2(1)/aexp**2
      call rt_solve_cooling(T2,xion,Np,Fp,p_gas,dNpdt,dFpdt,nH,c_switch   &
        ,Zsolar,dt_cool,aexp,1)
      T2(1)=T2(1)*aexp**2
      aexp = aexp + daexp
      if (if_write_result) write(*,'(4(1pe10.3))')                        &
        aexp,nH(1),T2_com*mu/aexp**2,n_spec(1)/nH(1)
    end do
    T2end=T2(1)/(aexp-daexp)**2
    ne=(n_spec(3)+(n_spec(5)+2.*n_spec(6))*0.25*Y/X)
  end subroutine rt_evol_single_cell

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
  FUNCTION HsurH0(z,omega0,omegaL,OmegaR)
!-------------------------------------------------------------------------
    implicit none
    real(kind=8) :: HsurH0,z,omega0,omegaL,omegaR
!-------------------------------------------------------------------------
    HsurH0=sqrt(Omega0*(1d0+z)**3+OmegaR*(1d0+z)**2+OmegaL)
  end function HsurH0

!=========================================================================
  subroutine rt_cmp_metals(T2,nH,mu,metal_tot,metal_prime,aexp)
! Taken from the equilibrium cooling_module of RAMSES
! Compute cooling enhancement due to metals
! T2           => Temperature in Kelvin, divided by mu
! nH           => Hydrogen number density (H/cc)
! mu           => Average mass per particle in terms of mH
! metal_tot   <=  Metal cooling contribution to de/dt [erg s-1 cm-3]
! metal_prime <=  d(metal_tot)/dT2 [erg s-1 cm-3 K-1]
!=========================================================================
    implicit none
    real(dp) ::T2,nH,mu,metal_tot,metal_prime,aexp
    ! Cloudy at solar metalicity
    real(dp),dimension(1:91),parameter :: temperature_cc07 = (/ &
    & 3.9684,4.0187,4.0690,4.1194,4.1697,4.2200,4.2703, &
    & 4.3206,4.3709,4.4212,4.4716,4.5219,4.5722,4.6225, &
    & 4.6728,4.7231,4.7734,4.8238,4.8741,4.9244,4.9747, &
    & 5.0250,5.0753,5.1256,5.1760,5.2263,5.2766,5.3269, &
    & 5.3772,5.4275,5.4778,5.5282,5.5785,5.6288,5.6791, &
    & 5.7294,5.7797,5.8300,5.8804,5.9307,5.9810,6.0313, &
    & 6.0816,6.1319,6.1822,6.2326,6.2829,6.3332,6.3835, &
    & 6.4338,6.4841,6.5345,6.5848,6.6351,6.6854,6.7357, &
    & 6.7860,6.8363,6.8867,6.9370,6.9873,7.0376,7.0879, &
    & 7.1382,7.1885,7.2388,7.2892,7.3395,7.3898,7.4401, &
    & 7.4904,7.5407,7.5911,7.6414,7.6917,7.7420,7.7923, &
    & 7.8426,7.8929,7.9433,7.9936,8.0439,8.0942,8.1445, &
    & 8.1948,8.2451,8.2955,8.3458,8.3961,8.4464,8.4967 /)
    ! Cooling from metals only (without the contribution of H and He)
    ! log cooling rate in [erg s-1 cm3]
    ! S. Ploeckinger 06/2015
    real(kind=8),dimension(1:91) :: excess_cooling_cc07 = (/ &
    &  -24.9082, -24.9082, -24.5503, -24.0898, -23.5328, -23.0696, -22.7758, &
    &  -22.6175, -22.5266, -22.4379, -22.3371, -22.2289, -22.1181, -22.0078, &
    &  -21.8992, -21.7937, -21.6921, -21.5961, -21.5089, -21.4343, -21.3765, &
    &  -21.3431, -21.3274, -21.3205, -21.3142, -21.3040, -21.2900, -21.2773, &
    &  -21.2791, -21.3181, -21.4006, -21.5045, -21.6059, -21.6676, -21.6877, &
    &  -21.6934, -21.7089, -21.7307, -21.7511, -21.7618, -21.7572, -21.7532, &
    &  -21.7668, -21.7860, -21.8129, -21.8497, -21.9035, -21.9697, -22.0497, &
    &  -22.1327, -22.2220, -22.3057, -22.3850, -22.4467, -22.4939, -22.5205, &
    &  -22.5358, -22.5391, -22.5408, -22.5408, -22.5475, -22.5589, -22.5813, &
    &  -22.6122, -22.6576, -22.7137, -22.7838, -22.8583, -22.9348, -23.0006, &
    &  -23.0547, -23.0886, -23.1101, -23.1139, -23.1147, -23.1048, -23.1017, &
    &  -23.0928, -23.0969, -23.0968, -23.1105, -23.1191, -23.1388, -23.1517, &
    &  -23.1717, -23.1837, -23.1986, -23.2058, -23.2134, -23.2139, -23.2107 /)
    real(dp),dimension(1:91),parameter :: excess_prime_cc07 = (/           &
    &   2.0037,  4.7267, 12.2283, 13.5820,  9.8755,  4.8379,  1.8046, &
    &   1.4574,  1.8086,  2.0685,  2.2012,  2.2250,  2.2060,  2.1605, &
    &   2.1121,  2.0335,  1.9254,  1.7861,  1.5357,  1.1784,  0.7628, &
    &   0.1500, -0.1401,  0.1272,  0.3884,  0.2761,  0.1707,  0.2279, &
    &  -0.2417, -1.7802, -3.0381, -2.3511, -0.9864, -0.0989,  0.1854, &
    &  -0.1282, -0.8028, -0.7363, -0.0093,  0.3132,  0.1894, -0.1526, &
    &  -0.3663, -0.3873, -0.3993, -0.6790, -1.0615, -1.4633, -1.5687, &
    &  -1.7183, -1.7313, -1.8324, -1.5909, -1.3199, -0.8634, -0.5542, &
    &  -0.1961, -0.0552,  0.0646, -0.0109, -0.0662, -0.2539, -0.3869, &
    &  -0.6379, -0.8404, -1.1662, -1.3930, -1.6136, -1.5706, -1.4266, &
    &  -1.0460, -0.7244, -0.3006, -0.1300,  0.1491,  0.0972,  0.2463, &
    &   0.0252,  0.1079, -0.1893, -0.1033, -0.3547, -0.2393, -0.4280, &
    &  -0.2735, -0.3670, -0.2033, -0.2261, -0.0821, -0.0754,  0.0634 /)
    real(dp),dimension(1:50),parameter::z_courty=(/                         &
    & 0.00000,0.04912,0.10060,0.15470,0.21140,0.27090,0.33330,0.39880, &
    & 0.46750,0.53960,0.61520,0.69450,0.77780,0.86510,0.95670,1.05300, &
    & 1.15400,1.25900,1.37000,1.48700,1.60900,1.73700,1.87100,2.01300, &
    & 2.16000,2.31600,2.47900,2.64900,2.82900,3.01700,3.21400,3.42100, &
    & 3.63800,3.86600,4.10500,4.35600,4.61900,4.89500,5.18400,5.48800, &
    & 5.80700,6.14100,6.49200,6.85900,7.24600,7.65000,8.07500,8.52100, &
    & 8.98900,9.50000 /)
    real(dp),dimension(1:50),parameter::phi_courty=(/                             &
    & 0.0499886,0.0582622,0.0678333,0.0788739,0.0915889,0.1061913,0.1229119, &
    & 0.1419961,0.1637082,0.1883230,0.2161014,0.2473183,0.2822266,0.3210551, &
    & 0.3639784,0.4111301,0.4623273,0.5172858,0.5752659,0.6351540,0.6950232, &
    & 0.7529284,0.8063160,0.8520859,0.8920522,0.9305764,0.9682031,1.0058810, &
    & 1.0444020,1.0848160,1.1282190,1.1745120,1.2226670,1.2723200,1.3231350, &
    & 1.3743020,1.4247480,1.4730590,1.5174060,1.5552610,1.5833640,1.5976390, &
    & 1.5925270,1.5613110,1.4949610,1.3813710,1.2041510,0.9403100,0.5555344, &
    & 0.0000000 /)
    real(dp)::TT,lTT,deltaT,lcool1,lcool2,lcool1_prime,lcool2_prime
    real(dp)::ZZ,deltaZ
    real(dp)::c1=0.4,c2=10.0,TT0=1d5,TTC=1d6,alpha1=0.15
    real(dp)::ux,g_courty,f_courty,g_courty_prime,f_courty_prime
    integer::iT,iZ
!-------------------------------------------------------------------------
    f_courty=1d0   ! was an initialised (implicitly saved) local
    ZZ=1d0/aexp-1d0
    TT=T2*mu
    lTT=log10(TT)
    ! This is a simple model to take into account the ionization background
    ! on metal cooling (calibrated using CLOUDY).
    iZ=1+int(ZZ/z_courty(50)*49.)
    iZ=min(iZ,49)
    iZ=max(iZ,1)
    deltaZ=z_courty(iZ+1)-z_courty(iZ)
    ZZ=min(ZZ,z_courty(50))
    ux=1d-4*(phi_courty(iZ+1)*(ZZ-z_courty(iZ))/deltaZ &
    & + phi_courty(iZ)*(z_courty(iZ+1)-ZZ)/deltaZ )/nH
    g_courty=c1*(TT/TT0)**alpha1+c2*exp(-TTC/TT)
    g_courty_prime=(c1*alpha1*(TT/TT0)**alpha1+c2*exp(-TTC/TT)*TTC/TT)/TT
    f_courty=1d0/(1d0+ux/g_courty)
    f_courty_prime=ux/g_courty/(1d0+ux/g_courty)**2*g_courty_prime/g_courty

    if(lTT.ge.temperature_cc07(91))then
      metal_tot=0d0 !1d-100
      metal_prime=0d0
    else if(lTT.ge.1.0)then
      lcool1=-100d0
      lcool1_prime=0d0
      if(lTT.ge.temperature_cc07(1))then
        iT=1+int((lTT-temperature_cc07(1)) /                             &
          (temperature_cc07(91)-temperature_cc07(1))*90.0)
        iT=min(iT,90)
        iT=max(iT,1)
        deltaT = temperature_cc07(iT+1) - temperature_cc07(iT)
        lcool1 = &
          excess_cooling_cc07(iT+1)*(lTT-temperature_cc07(iT))/deltaT &
          + excess_cooling_cc07(iT)*(temperature_cc07(iT+1)-lTT)/deltaT
        lcool1_prime  =                                                  &
          excess_prime_cc07(iT+1)*(lTT-temperature_cc07(iT))/deltaT   &
          + excess_prime_cc07(iT)*(temperature_cc07(iT+1)-lTT)/deltaT
      endif
      ! Fine structure cooling from infrared lines
      lcool2=-31.522879+2.0*lTT-20.0/TT-TT*4.342944d-5
      lcool2_prime=2d0+(20d0/TT-TT*4.342944d-5)*log(10d0)
      ! Total metal cooling and temperature derivative
      metal_tot=10d0**lcool1+10d0**lcool2
      metal_prime=(10d0**lcool1*lcool1_prime+10d0**lcool2*lcool2_prime)/metal_tot
      metal_prime=metal_prime*f_courty+metal_tot*f_courty_prime
      metal_tot=metal_tot*f_courty
    else
      metal_tot=0d0 !1d-100
      metal_prime=0d0
    endif

    metal_tot=metal_tot*nH**2
    metal_prime=           &   ! Convert from DlogLambda/DlogT to DLambda/DT
      metal_prime * metal_tot/TT * mu

  end subroutine rt_cmp_metals

!*************************************************************************
  FUNCTION getMu(xion, Tmu)
! Returns the mean particle mass, in units of the proton mass.
! xion => Hydrogen and helium ionisation fractions
! Tmu => T/mu in Kelvin
!-------------------------------------------------------------------------
    implicit none
    real(kind=8),intent(in) :: Tmu
    real(kind=8),intent(in),dimension(nIons) :: xion
    real(kind=8) :: xHI, xHII, xHeII, xHeIII
    real(kind=8)::getMu
!-------------------------------------------------------------------------
    xHII=0d0 ; xHeII=0d0 ; xHeIII=0d0
    if(isH2) then
      xHI=xion(ixHI)
    else
      xHI=1.-xion(ixHII)
    endif
    xHII=xion(ixHII)
    if(isHe) xHeII=xion(ixHeII)
    if(isHe) xHeIII=xion(ixHeIII)
    getMu = 1./(X*(0.5+0.5*xHI+1.5*xHII) + 0.25*Y*(1.+xHeII+2.*xHeIII))
    ! TO MODIFIED 2026-12-21: with isH2 the formula above already contains the H2 fraction, and is_kIR_T
    ! no longer overrides it with mu = 2.33 below Tmu_dissoc (cold atomic gas was treated as molecular:
    ! T = 2.33 T2 instead of 1.27 T2; docs/h2_cooling_derivative.md). is_mu_H2 still forces the override.
    if((is_kIR_T .and. .not. isH2) .or. is_mu_H2) &
      getMu = getMu + exp(-1d0*(Tmu/Tmu_dissoc)**2) * (2.33-getMu)
  end function getMu

!************************************************************************
!=======================================================================
  SUBROUTINE init_cloudy_metal_cooling
!=======================================================================
    ! This subroutine is written by Takashi Okamoto (t.t.okamoto@gmail)
    ! It reads in the metal contributions to the coolgin and heating rates
    ! calculated by CLOUDY (Ferland et al. 2013) and stores them in the
    ! arrays.
    ! Note that the UV background is available for z < 10.0 only.
    !-------------------------------------------------------------
    use amr_commons, only: myid
#ifndef WITHOUTMPI
    use amr_commons, only: IOGROUPSIZE, ncpu
    use mpi_mod
#endif
    implicit none
#ifndef WITHOUTMPI
    integer::dummy_io, info2, ierr
    integer, parameter :: tag = 1192
#endif
    logical::ok
    integer::i, j, k
    real(kind=8), allocatable :: table_to_read(:)

    if (Zsolar_Asplund) then
      Zsol_cloudy_factor = 0.0142d0/1.3370436579391961d-02
    else
      Zsol_cloudy_factor = 0.02d0/1.3370436579391961d-02
    end if
    !-------------------------------------------------------------
    inquire (FILE=TRIM(cloudy_metal_file), exist=ok)
    if (.not. ok) then
      write (*, *) 'WARNING: CLOUDY metal cooling file '// &
      & TRIM(cloudy_metal_file)//' not found.'
      call clean_stop
    end if

    ! Wait for the token
#ifndef WITHOUTMPI
    if (IOGROUPSIZE > 0) then
      if (mod(myid - 1, IOGROUPSIZE) /= 0) then
        call MPI_RECV(dummy_io, 1, MPI_INTEGER, myid - 1 - 1, tag, &
          MPI_COMM_WORLD, MPI_STATUS_IGNORE, info2)
      end if
    end if
#endif

    open (unit=880, file=TRIM(cloudy_metal_file), form='unformatted')
    ! read the number of elements in each array
    read (880) nbin_T_cloudy
    read (880) nbin_n_cloudy
    read (880) nbin_z_cloudy

    allocate (table_to_read(1:nbin_T_cloudy))
    allocate (log_T_cloudy(1:nbin_T_cloudy))
    allocate (log_nH_cloudy(1:nbin_n_cloudy))
    allocate (zred_cloudy(1:nbin_z_cloudy))

    allocate (met_cool_tab(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy))
    allocate (met_heat_tab(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy))
    allocate (met_cool_prime_tab(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy))
    allocate (met_heat_prime_tab(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy))

    read (880) log_T_cloudy
    read (880) log_nH_cloudy
    read (880) zred_cloudy

    ! read the cooling and heating rates
    do j = 1, nbin_z_cloudy
      do i = 1, nbin_n_cloudy
        read (880) table_to_read
        met_cool_tab(:, i, j) = table_to_read
        read (880) table_to_read
        met_cool_prime_tab(:, i, j) = table_to_read
        read (880) table_to_read
        met_heat_tab(:, i, j) = table_to_read
        read (880) table_to_read
        met_heat_prime_tab(:, i, j) = table_to_read
      end do
    end do

    zred_uv_max = zred_cloudy(nbin_z_cloudy-1)
    log_1pzmin = 0.0d0
    log_1pzmax = log10(1.0d0 + zred_uv_max)
    dlogz = (log_1pzmax - log_1pzmin)/(nbin_z_cloudy - 2); ! nbin_z_cloudy for z > z_reion
    dlogT = log_T_cloudy(2) - log_T_cloudy(1)
    dlogN = log_nH_cloudy(2) - log_nH_cloudy(1)
    deallocate (table_to_read)
    ! Send the token
#ifndef WITHOUTMPI
    if (IOGROUPSIZE > 0) then
      if (mod(myid, IOGROUPSIZE) /= 0 .and. (myid .lt. ncpu)) then
        dummy_io = 1
        call MPI_SEND(dummy_io, 1, MPI_INTEGER, myid - 1 + 1, tag, &
          MPI_COMM_WORLD, info2)
      end if
    end if
#endif

  end subroutine init_cloudy_metal_cooling

!************************************************************************
  !=========================================================================
  function bilinear_interpolation(inH, iT, lnH, Temp, table) &
    result(value)
    ! This subroutine is written by Takashi Okamoto (t.t.okamoto@gmail)
    ! This applies bi-linear interpolation to the cooling/heating tables
    !-------------------------------------------------------------------------
    ! x: Temp, y: zred
    implicit none
    integer::inH, iT
    real(dp)::lnH, Temp
    real(kind=8), dimension(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy) &
      ::table
    real(dp)::T0, T1, dT
    real(dp)::xd, yd
    real(dp)::c00, c10, c01, c11
    real(dp)::c0, c1
    real(dp)::value

    T0 = 10**log_T_cloudy(iT)
    T1 = 10**log_T_cloudy(iT + 1)
    xd = (Temp - T0)/(T1 - T0)
    yd = (lnH - log_nH_cloudy(inH))/(log_nH_cloudy(inH + 1) - log_nH_cloudy(inH))

    c00 = table(iT, inH, nbin_z_cloudy)
    c01 = table(iT, inH + 1, nbin_z_cloudy)
    c10 = table(iT + 1, inH, nbin_z_cloudy)
    c11 = table(iT + 1, inH + 1, nbin_z_cloudy)

    c0 = c00*(1d0 - xd) + c10*xd
    c1 = c01*(1d0 - xd) + c11*xd

    value = c0*(1d0 - yd) + c1*yd
  end function bilinear_interpolation

  !=========================================================================
  function trilinear_interpolation(iZ, inH, iT, zred, lnH, Temp, table) &
    result(value)
    ! This subroutine is written by Takashi Okamoto (t.t.okamoto@gmail)
    ! This applies tri-linear interpolation to the cooling/heating tables
    !-------------------------------------------------------------------------
    ! x: Temp, y: lnH, z: zred
    implicit none
    integer::iZ, inH, iT
    real(dp)::zred, lnH, Temp
    real(kind=8), dimension(1:nbin_T_cloudy, 1:nbin_n_cloudy, 1:nbin_z_cloudy) &
      ::table
    real(dp)::T0, T1, dT
    real(dp)::xd, yd, zd
    real(dp)::c000, c100, c001, c101, c010, c110, c011, c111
    real(dp)::c00, c10, c01, c11, c0, c1
    real(dp)::value

    T0 = 10**log_T_cloudy(iT)
    T1 = 10**log_T_cloudy(iT + 1)

    xd = (Temp - T0)/(T1 - T0)
    yd = (lnH - log_nH_cloudy(inH))/(log_nH_cloudy(inH + 1) - log_nH_cloudy(inH))
    zd = (zred - zred_cloudy(iZ))/(zred_cloudy(iZ + 1) - zred_cloudy(iZ))

    c000 = table(iT, inH, iZ)
    c100 = table(iT + 1, inH, iZ)
    c001 = table(iT, inH, iZ + 1)
    c101 = table(iT + 1, inH, iZ + 1)
    c010 = table(iT, inH + 1, iZ)
    c110 = table(iT + 1, inH + 1, iZ)
    c011 = table(iT, inH + 1, iZ + 1)
    c111 = table(iT + 1, inH + 1, iZ + 1)

    c00 = c000*(1d0 - xd) + c100*xd
    c01 = c001*(1d0 - xd) + c101*xd
    c10 = c010*(1d0 - xd) + c110*xd
    c11 = c011*(1d0 - xd) + c111*xd
    c0 = c00*(1d0 - yd) + c10*yd
    c1 = c01*(1d0 - yd) + c11*yd
    value = c0*(1d0 - zd) + c1*zd
  end function trilinear_interpolation
  !=========================================================================
  ! This function is written by Takashi Okamoto (t.t.okamoto@gmail)
  ! It returns the self-shielding factor for the UV background
  ! for given set of parameters
  function rahmati_fitting_func(nH, nH0, f, alpha1, alpha2, beta) &
    result(value)
    real(dp)::nH, nH0, f, alpha1, alpha2, beta
    real(dp)::value
    value = (1.0 - f)*((1.0 + (nH/nH0)**beta)**alpha1) &
      + f*(1.0 + nH/nH0)** alpha2
  end function rahmati_fitting_func
  !=========================================================================
  ! This function is written by Takashi Okamoto (t.t.okamoto@gmail)
  ! This applies linear interpolation in log space
  !-------------------------------------------------------------------------
  function linear_interpolation_in_log(x, a, b, fa, fb) result(value)
    implicit none
    real(dp)::x, a, b, fa, fb
    real(dp)::value
    real(dp)::logfa, logfb, grad
    value = 10.d0**(log10(fa) + (log10(fb) - log10(fa))/(b - a)*(x - a))
  end function linear_interpolation_in_log
  !=========================================================================
  ! Linear interpolation (for parameters that can be negative)
  !-------------------------------------------------------------------------
  function linear_interpolation(x, a, b, fa, fb) result(value)
    implicit none
    real(dp)::x, a, b, fa, fb
    real(dp)::value
    value = fa + (fb - fa)/(b - a)*(x - a)
  end function linear_interpolation
  !=========================================================================
  ! This function is written by Takashi Okamoto (t.t.okamoto@gmail)
  ! It returns self-shielding factor for the UV background
  ! The function is based on Rahmati et al. 2013
  function ss_factor_rahmati(nH, zred) result(value)
    integer::i
    real(dp)::nH, zred
    real(dp)::value
    real(dp)::nH0, f, alpha1, alpha2, beta
    ! Fitting parameters by Chardin et al. 2018
    integer, parameter::n_bin_rahmati=8
    real(dp), parameter::rahmati_redshift(n_bin_rahmati)=(/ &
    & 3.0d0, 4.0d0, 5.0d0, 6.0d0, 7.0d0, 8.0d0, 9.0d0, 10.0d0 /)
    real(dp), parameter::rahmati_n0(n_bin_rahmati)=(/ &
    & 0.0090, 0.0093, 0.0103, 0.0070, 0.0027, 0.0040, 0.0046, 0.0047/)
    real(dp), parameter::rahmati_alpha1(n_bin_rahmati)=(/ &
    & -1.12, -0.95, -1.29, -0.94, -0.86, -0.74, -0.64, -0.39 /)
    real(dp), parameter::rahmati_alpha2(n_bin_rahmati)=(/ &
    & -1.65, -1.50, -1.60, -1.51, -1.27, -1.40, -1.21, -0.86 /)
    real(dp), parameter::rahmati_beta(n_bin_rahmati)=(/ &
    & 5.32, 5.87, 5.06, 6.11, 7.08, 7.12, 9.99, 12.94 /)
    real(dp), parameter::rahmati_f(n_bin_rahmati)=(/ &
    & 0.018, 0.015, 0.024, 0.029, 0.041, 0.041, 0.029, 0.006 /)

    if (zred <= rahmati_redshift(1)) then
      value = rahmati_fitting_func(nH, rahmati_n0(1), rahmati_f(1), &
        rahmati_alpha1(1), rahmati_alpha2(1), &
        rahmati_beta(1))
    else if (zred >= rahmati_redshift(n_bin_rahmati)) then
      value = rahmati_fitting_func(nH, rahmati_n0(n_bin_rahmati), &
        rahmati_f(n_bin_rahmati), &
        rahmati_alpha1(n_bin_rahmati), &
        rahmati_alpha2(n_bin_rahmati), &
        rahmati_beta(n_bin_rahmati))
    else
      if (zred < rahmati_redshift(2)) then
        i = 1
      else if (zred < rahmati_redshift(3)) then
        i = 2
      else if (zred < rahmati_redshift(4)) then
        i = 3
      else if (zred < rahmati_redshift(5)) then
        i = 4
      else if (zred < rahmati_redshift(6)) then
        i = 5
      else if (zred < rahmati_redshift(7)) then
        i = 6
      else
        i = 7
      end if
      nH0 = linear_interpolation_in_log(zred, rahmati_redshift(i), &
        rahmati_redshift(i + 1), &
        rahmati_n0(i), rahmati_n0(i + 1))
      f = linear_interpolation_in_log(zred, rahmati_redshift(i), &
        rahmati_redshift(i + 1), &
        rahmati_f(i), rahmati_f(i + 1))
      ! alpha1, alpha2 and beta are interpolated linearly (alpha < 0, so
      ! a log interpolation gives NaN for 3 < z < 10). Same as maincl.cpp
      ! that generated the cloudy table.
      alpha1 = linear_interpolation(zred, rahmati_redshift(i), &
        rahmati_redshift(i + 1), &
        rahmati_alpha1(i), rahmati_alpha1(i + 1))
      alpha2 = linear_interpolation(zred, rahmati_redshift(i), &
        rahmati_redshift(i + 1), &
        rahmati_alpha2(i), rahmati_alpha2(i + 1))
      beta = linear_interpolation(zred, rahmati_redshift(i), &
        rahmati_redshift(i + 1), &
        rahmati_beta(i), rahmati_beta(i + 1))
      value = rahmati_fitting_func(nH, nH0, f, alpha1, alpha2, beta)
    end if

  end function ss_factor_rahmati

  !=========================================================================
  subroutine rt_cmp_cloudy_metals(T2, nH, mu, metal_cool_tot, metal_cool_prime &
    , metal_heat_tot, metal_heat_prime, aexp)
    ! This subroutine is written by Takashi Okamoto (t.t.okamoto@gmail)
    ! It computes the contribution of metals to the cooling and heating rates
    ! T2                 => Temperature in Kelvin, divided by mu
    ! nH                 => Hydrogen number density (H/cc)
    ! mu                 => Average mass per particle in terms of mH
    ! metal_cool_tot     <= Metal cooling contribution to de/dt [erg s-1 cm-3]
    ! metal_cool_prime   <=  d(metal_tot)/dT2 [erg s-1 cm-3 K-1]
    ! metal_heae_tot     <= Metal heating contribution to de/dt [erg s-1 cm-3]
    ! metal_heat_prime   <=  d(metal_heat)/dT2 [erg s-1 cm-3 K-1]
    !=========================================================================
    implicit none
    real(dp) ::T2, nH, mu, metal_cool_tot, metal_cool_prime
    real(dp) :: metal_heat_tot, metal_heat_prime, aexp
    real(dp) :: log_1pz, TT, lTT, lnH
    real(dp) :: var0, var1, T0, T1
    real(dp) :: zred
    integer ::iTemp, izred, inH

    zred = max(0.0d0, 1.0d0/aexp - 1.0d0)
    TT = T2*mu
    lTT = log10(TT)
    lnH = log10(nH)
    ! The UV-background tables cover z <= zred_uv_max (10) only; above
    ! that (or above z_reion) use the CIE table (last redshift bin).
    if (zred .ge. min(z_reion, zred_uv_max)) then
      izred = nbin_z_cloudy
    else
      log_1pz = log10(zred + 1.0d0)
      izred = (log_1pz - log_1pzmin)/(dlogz) + 1
    end if

    if (zred .ge. min(z_reion, zred_uv_max)) then
      if (lTT .ge. log_T_cloudy(nbin_T_cloudy)) then
        metal_cool_tot = 0d0
        metal_cool_prime = 0d0
        metal_heat_tot = 0d0
        metal_heat_prime = 0d0
      else if (lTT .ge. log_T_cloudy(1)) then
        iTemp = (lTT - log_T_cloudy(1))/dlogT + 1
        T0 = 10d0**log_T_cloudy(iTemp)
        T1 = 10d0**log_T_cloudy(iTemp + 1)
        if ((lnH .lt. log_nH_cloudy(1)) .or. &
          lnH .ge. log_nH_cloudy(nbin_n_cloudy)) then
          if (lnH .lt. log_nH_cloudy(1)) then
            inH = 1
          else
            inH = nbin_n_cloudy
          end if
          var0 = met_cool_tab(iTemp, inH, izred)
          var1 = met_cool_tab(iTemp + 1, inH, izred)
          metal_cool_tot = var0 + (var1 - var0)*(TT - T0) &
            /(T1 - T0)
          var0 = met_cool_prime_tab(iTemp, inH, izred)
          var1 = met_cool_prime_tab(iTemp + 1, inH, izred)
          metal_cool_prime = var0 + (var1 - var0)*(TT - T0) &
            /(T1 - T0)
          var0 = met_heat_tab(iTemp, inH, izred)
          var1 = met_heat_tab(iTemp + 1, inH, izred)
          metal_heat_tot = var0 + (var1 - var0)*(TT - T0) &
            /(T1 - T0)
          var0 = met_heat_prime_tab(iTemp, inH, izred)
          var1 = met_heat_prime_tab(iTemp + 1, inH, izred)
          metal_heat_prime = var0 + (var1 - var0)*(TT - T0) &
            /(T1 - T0)
        else
          inH = (lnH - log_nH_cloudy(1))/dlogN + 1
          metal_cool_tot = bilinear_interpolation(inH, iTemp, lnH, TT, met_cool_tab)
          metal_cool_prime = bilinear_interpolation(inH, iTemp, lnH, TT, &
            met_cool_prime_tab)
          metal_heat_tot = bilinear_interpolation(inH, iTemp, lnH, TT, met_heat_tab)
          metal_heat_prime = bilinear_interpolation(inH, iTemp, lnH, TT, &
            met_heat_prime_tab)
        end if
      else
        metal_cool_tot = 0d0
        metal_cool_prime = 0d0
        metal_heat_tot = 0d0
        metal_heat_prime = 0d0
      end if
    else ! table with a UV-background
      if (lTT .ge. log_T_cloudy(nbin_T_cloudy)) then
        metal_cool_tot = 0d0
        metal_cool_prime = 0d0
        metal_heat_tot = 0d0
        metal_heat_prime = 0d0
      else if (lTT .ge. log_T_cloudy(1)) then
        iTemp = (lTT - log_T_cloudy(1))/dlogT + 1
        ! Outside the density range of the table, use the edge values
        ! (constant extrapolation, as in the z >= z_reion branch)
        lnH = min(max(lnH, log_nH_cloudy(1)), log_nH_cloudy(nbin_n_cloudy))
        inH = (lnH - log_nH_cloudy(1))/dlogN + 1
        inH = max(1, min(inH, nbin_n_cloudy - 1))
        metal_cool_tot = trilinear_interpolation(izred, inH, iTemp, zred, lnH, &
          TT, met_cool_tab)
        metal_cool_prime = trilinear_interpolation(izred, inH, iTemp, zred, lnH, &
          TT, met_cool_prime_tab)
        metal_heat_tot = trilinear_interpolation(izred, inH, iTemp, zred, lnH, &
          TT, met_heat_tab)
        metal_heat_prime = trilinear_interpolation(izred, inH, iTemp, zred, lnH, &
          TT, met_heat_prime_tab)
      else
        metal_cool_tot = 0d0
        metal_cool_prime = 0d0
        metal_heat_tot = 0d0
        metal_heat_prime = 0d0
      end if
    end if
    metal_cool_tot = metal_cool_tot*nH**2
    metal_cool_prime = metal_cool_prime*nH**2*mu
    metal_heat_tot = metal_heat_tot*nH
    metal_heat_prime = metal_heat_prime*nH*mu
  end subroutine rt_cmp_cloudy_metals
!=========================================================================
! Secondary ionisation by photo-electrons (ported from patch/ks): fits of
! Ricotti, Gnedin & Shull 2002 to the fraction of the primary electron
! energy E0 [eV] that goes into HI / HeI ionisations and into heat, as a
! function of the ionisation degree xe = n_e/(n_H+n_He). No secondaries
! below E0 = 28 eV; all of E0 heats below 11 eV.
!-------------------------------------------------------------------------
  pure function secion_HI2nd(E0, xe) result(PhiHI)
! number of secondary HI ionisations per primary electron
    implicit none
    real(dp),intent(in)::E0, xe
    real(dp)::PhiHI, C, a, b, Efrac, x
    real(dp),parameter::C1=-0.5517, C2=0.9904, C3=-0.006490
    real(dp),parameter::a1=0.3692, a2=-0.1220, a3=-0.9775
    real(dp),parameter::b1=1.476, b2=2.787, b3=-0.6476
    real(dp),parameter::Eion_HI=13.60d0
    PhiHI = 0d0
    if(E0 < 28d0) return
    x = min(max(xe,0d0),1d0)
    C = C1 + C2*(E0/28d0)**C3
    a = a1 + a2*(E0/28d0)**a3
    b = b1 + b2*(E0/28d0)**b3
    Efrac = C*(1d0-x**a)**b
    PhiHI = Efrac*E0/Eion_HI
  end function secion_HI2nd

  pure function secion_HeI2nd(E0, xe) result(PhiHeI)
! number of secondary HeI ionisations per primary electron
    implicit none
    real(dp),intent(in)::E0, xe
    real(dp)::PhiHeI, C, a, b, Efrac, x
    real(dp),parameter::C1=-0.8986, C2=0.9904, C3=-0.006490
    real(dp),parameter::a1=0.3692, a2=-0.1220, a3=-0.9775
    real(dp),parameter::b1=1.476, b2=2.787, b3=-0.6476
    real(dp),parameter::Eion_HeI=24.59d0
    PhiHeI = 0d0
    if(E0 < 28d0) return
    x = min(max(xe,0d0),1d0)
    C = C1 + C2*(E0/28d0)**C3
    a = a1 + a2*(E0/28d0)**a3
    b = b1 + b2*(E0/28d0)**b3
    Efrac = C*(1d0-x**a)**b
    PhiHeI = Efrac*E0/Eion_HeI
  end function secion_HeI2nd

  pure function secion_heat(E0, xe) result(Eh)
! energy deposited as heat per primary electron [eV]
    implicit none
    real(dp),intent(in)::E0, xe
    real(dp)::Eh, a, b, Efrac, x
    real(dp),parameter::a1=0.2364, a2=0.07122, a3=-0.3183
    real(dp),parameter::b1=1.091, b2=3.320, b3=-0.7662
    Eh = E0
    if(E0 < 11d0) return
    x = min(max(xe,0d0),1d0)
    a = a1 + a2*(E0/11d0)**a3
    b = b1 + b2*(E0/11d0)**b3
    Efrac = 1d0 - (1d0-x**a)**b
    Eh = Efrac*E0
  end function secion_heat

!=========================================================================
  function LW_shield_factor(nHI, nH2, nHtot, TK, Z, dx) result(f)
! LW shielding factor (ported from patch/ks): H2 self-shielding of the
! chosen model times, with LW_ss_dust, the dust shielding of Gnedin+2009.
! nHI, nH2 [cm-3], nHtot: hydrogen number density, TK [K], Z [Zsun], dx [cm].
    implicit none
    real(dp),intent(in)::nHI, nH2, nHtot, TK, Z, dx
    real(dp)::f
    select case (trim(LW_ss_model))
    case ('WGH19')
      f = comp_SH2_WGH(nH2, dx, nHtot, TK)
    case ('DB96')
      f = comp_SH2_DB96(nH2, dx)
    case ('G09')
      f = comp_SH2_G09(nH2, dx)
    case default
      f = 1d0
    end select
    if(LW_ss_dust) f = f * comp_Sd(nHI, nH2, dx, Z)
  end function LW_shield_factor
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! cool_diag (timer_sf_wait, 2026-12-27; docs/cool_stiff_diag.md): cells that need many substeps in rt_solve_cooling.
! The counters are declared in rt_parameters.f90 and filled at the end of rt_solve_cooling.
  subroutine cool_diag_init
    ! allocate the counters, one column per thread; call outside parallel regions (cooling_fine)
!$  use omp_lib
    implicit none
    integer::nthr
    if(allocated(cdg_rec)) return
    nthr=1
!$  nthr=omp_get_max_threads()
    allocate(cdg_hist_n(cdg_nbin,0:nthr-1),cdg_hist_s(cdg_nbin,0:nthr-1))
    allocate(cdg_lim(cdg_ncat,0:nthr-1),cdg_rej(cdg_ncat,0:nthr-1),cdg_cnt(3,0:nthr-1))
    allocate(cdg_rec(cdg_nrec,0:nthr-1),cdg_new(0:nthr-1))
    cdg_hist_n=0 ; cdg_hist_s=0 ; cdg_lim=0 ; cdg_rej=0 ; cdg_cnt=0 ; cdg_rec=0d0 ; cdg_new=0
  end subroutine cool_diag_init

  integer function cool_diag_new()
    ! index in the vector of the cell that the last rt_solve_cooling of this thread recorded (0: none)
!$  use omp_lib
    implicit none
    integer::tid
    cool_diag_new=0
    if(.not.allocated(cdg_new)) return
    tid=0
!$  tid=omp_get_thread_num()
    cool_diag_new=cdg_new(tid)
  end function cool_diag_new

  subroutine cool_diag_where(ilevel,x)
    ! level and position (code units) of the cell recorded by the last rt_solve_cooling of this thread
!$  use omp_lib
    implicit none
    integer::ilevel,tid,ib
    real(dp),dimension(1:3)::x
    tid=0
!$  tid=omp_get_thread_num()
    ib=10+2*nIons+4*nGroups+2*cdg_ncat
    cdg_rec(ib+1,tid)=dble(ilevel)
    cdg_rec(ib+2:ib+4,tid)=x(1:3)
  end subroutine cool_diag_where

  subroutine cool_diag_report
    ! Once per coarse step (adaptive_loop), on all ranks: sum the counters over threads and ranks, collect the
    ! worst cell of every rank, write cool_stiff_<job>.dat (rank 1) and one line to the standard output; reset.
    use amr_commons, only: myid, ncpu, nstep, nstep_coarse, aexp
    use mpi_mod
    implicit none
    integer,parameter::ntop=8                       ! cells written per coarse step (worst cell of the ntop worst ranks)
    integer,parameter::nsum=2*cdg_nbin+2*cdg_ncat+3
    integer*8,dimension(nsum)::isum,isum_all
    real(dp),dimension(cdg_nrec)::rec
    real(dp),dimension(:,:),allocatable::rec_all
    logical,dimension(:),allocatable::used
    integer::it,nthr,ib,i,j,k,irank,ktop,lenv,idot,info
    integer*8::ncell_all,nsub_all,rank_stiff_max
    real(dp)::fmax
    character(len=32)::jobid
    character(len=80)::fname
    character(len=6),dimension(6),parameter::cname=(/'T     ','xH2   ','xHI   ','xHII  ','He    ','ne    '/)
    character(len=8)::kname
    logical,save::opened=.false.
    integer,save::ilun=-1

    if(.not.allocated(cdg_rec)) return
    nthr=size(cdg_new)
    ! threads in order
    isum=0 ; rec=0d0
    do it=0,nthr-1
      isum(1:cdg_nbin)=isum(1:cdg_nbin)+cdg_hist_n(:,it)
      isum(cdg_nbin+1:2*cdg_nbin)=isum(cdg_nbin+1:2*cdg_nbin)+cdg_hist_s(:,it)
      ib=2*cdg_nbin
      isum(ib+1:ib+cdg_ncat)=isum(ib+1:ib+cdg_ncat)+cdg_lim(:,it)
      isum(ib+cdg_ncat+1:ib+2*cdg_ncat)=isum(ib+cdg_ncat+1:ib+2*cdg_ncat)+cdg_rej(:,it)
      isum(ib+2*cdg_ncat+1:ib+2*cdg_ncat+3)=isum(ib+2*cdg_ncat+1:ib+2*cdg_ncat+3)+cdg_cnt(:,it)
      if(cdg_rec(1,it).gt.rec(1)) rec=cdg_rec(:,it)
    end do
    ib=10+2*nIons+4*nGroups+2*cdg_ncat
    rec(ib+6)=dble(myid)
    rec(ib+7)=dble(isum(2*cdg_nbin+2*cdg_ncat+2))             ! substeps of the stiff cells of this rank
    rec(ib+8)=dble(sum(isum(cdg_nbin+1:2*cdg_nbin)))          ! all substeps of this rank
    cdg_hist_n=0 ; cdg_hist_s=0 ; cdg_lim=0 ; cdg_rej=0 ; cdg_cnt=0 ; cdg_rec=0d0 ; cdg_new=0

    allocate(rec_all(cdg_nrec,ncpu))
#ifndef WITHOUTMPI
    call MPI_REDUCE(isum,isum_all,nsum,MPI_INTEGER8,MPI_SUM,0,MPI_COMM_WORLD,info)
    call MPI_GATHER(rec,cdg_nrec,MPI_DOUBLE_PRECISION,rec_all,cdg_nrec,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
#else
    isum_all=isum ; rec_all(:,1)=rec
#endif
    if(myid/=1)then
      deallocate(rec_all)
      return
    end if

    if(.not.opened)then
      call get_environment_variable('PBS_JOBID',jobid,lenv)
      if(lenv<=0)call get_environment_variable('SLURM_JOB_ID',jobid,lenv)
      if(lenv>0)then
        idot=index(jobid,'.')
        if(idot>1)jobid=jobid(1:idot-1)
        fname='cool_stiff_'//trim(jobid)//'.dat'
      else
        fname='cool_stiff.dat'
      end if
      open(newunit=ilun,file=fname,form='formatted',position='append')
      write(ilun,'(a,i0,a,i0,a,i0,a,i0,a,i0)')'# cool_diag: nGroups ',nGroups,' nIons ',nIons,' ncat ',cdg_ncat, &
        ' nbin ',cdg_nbin,' nstiff ',cdg_nstiff
      write(ilun,'(a)')'# categories: 1..nGroups Np of the group, nGroups+1..2nGroups Fp of the group, then T xH2 xHI xHII He ne'
      write(ilun,'(a)')'# S nstep_coarse nstep aexp cells substeps stiff_cells stiff_substeps stiff_doubled'// &
        ' max_rank_stiff_substeps rank | cells(nbin) | substeps(nbin) | held(ncat) | rejected(ncat)'
      write(ilun,'(a)')'#   (one cell = one cell in one call; bin b = [2^(b-1),2^b) substeps; stiff = nstiff or more substeps;'
      write(ilun,'(a)')'#    held / rejected: substeps of the stiff cells accepted without doubling / rejected, by the test)'
      write(ilun,'(a)')'# C nstep_coarse rank level x y z(code units) nstep substeps doubled dt[s] ddt_min[s] nH[cm-3]'// &
        ' Zsolar T2_start T2_end[K] cooling_on dx_SS[cm] xion_start(nIons) xion_end(nIons) Np_start(nGroups)'// &
        ' Np_end(nGroups)[cm-3] reduced_flux_start(nGroups) dNpdt(nGroups)[cm-3 s-1] held(ncat) rejected(ncat)'// &
        ' rank_stiff_substeps rank_substeps'
      write(ilun,'(a)')'#   (the cell with the most substeps of the rank in this coarse step; the worst ranks only)'
      opened=.true.
    end if

    ib=10+2*nIons+4*nGroups+2*cdg_ncat
    ncell_all=sum(isum_all(1:cdg_nbin))
    nsub_all=sum(isum_all(cdg_nbin+1:2*cdg_nbin))
    irank=1
    do i=2,ncpu
      if(rec_all(ib+7,i).gt.rec_all(ib+7,irank)) irank=i
    end do
    rank_stiff_max=nint(rec_all(ib+7,irank),kind=8)
    k=2*cdg_nbin+2*cdg_ncat
    write(ilun,'(a,2(1x,i0),1x,es14.7,7(1x,i0))',advance='no')'S',nstep_coarse,nstep,aexp,ncell_all,nsub_all, &
      isum_all(k+1),isum_all(k+2),isum_all(k+3),rank_stiff_max,irank
    write(ilun,'(a,*(1x,i0))',advance='no')' |',isum_all(1:cdg_nbin)
    write(ilun,'(a,*(1x,i0))',advance='no')' |',isum_all(cdg_nbin+1:2*cdg_nbin)
    write(ilun,'(a,*(1x,i0))',advance='no')' |',isum_all(2*cdg_nbin+1:2*cdg_nbin+cdg_ncat)
    write(ilun,'(a,*(1x,i0))')' |',isum_all(2*cdg_nbin+cdg_ncat+1:2*cdg_nbin+2*cdg_ncat)
    allocate(used(ncpu))
    used=.false.
    ktop=0
    do j=1,min(ntop,ncpu)
      i=0 ; fmax=0d0
      do k=1,ncpu
        if(.not.used(k) .and. rec_all(1,k).gt.fmax)then
          fmax=rec_all(1,k) ; i=k
        end if
      end do
      if(i==0)exit
      used(i)=.true.
      if(j==1)ktop=i
      write(ilun,'(a,3(1x,i0),3(1x,es17.10),3(1x,i0),*(1x,es11.4))')'C',nstep_coarse,i,nint(rec_all(ib+1,i)), &
        rec_all(ib+2:ib+4,i),nint(rec_all(ib+5,i)),nint(rec_all(1,i)),nint(rec_all(2,i)), &
        rec_all(3:ib,i),rec_all(ib+7:ib+8,i)
    end do
    flush(ilun)

    ! one line to the standard output: the test that holds or rejects most substeps of the stiff cells
    k=1 ; ib=2*cdg_nbin
    do i=2,cdg_ncat
      if(isum_all(ib+i)+isum_all(ib+cdg_ncat+i).gt.isum_all(ib+k)+isum_all(ib+cdg_ncat+k)) k=i
    end do
    if(k.le.nGroups)then
      write(kname,'(a,i0)')'Np',k
    else if(k.le.2*nGroups)then
      write(kname,'(a,i0)')'Fp',k-nGroups
    else
      kname=cname(k-2*nGroups)
    end if
    i=2*cdg_nbin+2*cdg_ncat
    if(ktop>0)then
      write(*,'(a,i0,a,i0,a,f5.1,a,i0,a,i0,a,a,a,f5.1,a)')' Cool diag: cells with >= ',cdg_nstiff,' substeps: ', &
        isum_all(i+1),', ',100d0*dble(isum_all(i+2))/dble(max(nsub_all,1_8)),' % of all substeps, max ', &
        nint(rec_all(1,ktop)),' (rank ',ktop,'), main test ',trim(kname),' (', &
        100d0*dble(isum_all(ib+k)+isum_all(ib+cdg_ncat+k))/dble(max(isum_all(i+2),1_8)),' % of their substeps)'
    end if
    deallocate(rec_all,used)
  end subroutine cool_diag_report

end module rt_cooling_module

!************************************************************************
SUBROUTINE updateRTGroups_CoolConstants()
! Update photon group cooling and heating constants, to reflect an update
! in rt_c_cgs and in the cross-sections and energies in the groups.
!------------------------------------------------------------------------
  use rt_cooling_module
  use rt_parameters
  implicit none
  integer::iP, iI
!------------------------------------------------------------------------
  signc=group_csn*rt_c_cgs                                    ! [cm3 s-1]
  sigec=group_cse*rt_c_cgs                                    ! [cm3 s-1]
  do iP=1,nGroups
    do iI=1,nIons               ! Photoheating rates for photons on ions
      PHrate(iP,iI) =  eV2erg * &        ! See eq (19) in Aubert(08)
        (sigec(iP,iI) * group_egy(iP) - signc(iP,iI)*ionEvs(iI))
      PHrate(iP,iI) = max(PHrate(iP,iI),0d0) !      No negative heating
      ! mean photo-electron energy [eV] (sec_ion); c cancels in the ratio
      if(signc(iP,iI) > 0d0) then
        Eprim_avg(iP,iI) = sigec(iP,iI) * group_egy(iP) / signc(iP,iI) - ionEvs(iI)
      else
        Eprim_avg(iP,iI) = -1d0
      endif
    end do
  end do
end subroutine updateRTGroups_CoolConstants

!************************************************************************
SUBROUTINE reduce_flux(Fp, cNp)
! Make sure the reduced photon flux is less than one
!------------------------------------------------------------------------
  use rt_parameters
  implicit none
  real(dp),dimension(ndim):: Fp
  real(dp):: cNp, fred
!------------------------------------------------------------------------
  fred = sqrt(sum(Fp**2))/cNp
  if(fred .gt. 1d0) Fp = Fp/fred
end subroutine reduce_flux


!************************************************************************
SUBROUTINE heat_unresolved_HII_regions(ilevel)
! Heat unresolved HII regions in leaf cells.
! Heat a cell containing an emitting stellar particle to 2d4 K if its
! stagnation radius (see e.g. Bisbas et al 2015, eq 17) is larger than
! half the cell width.
!------------------------------------------------------------------------
  use amr_commons
  use hydro_commons
  use cooling_module
  use mpi_mod
  implicit none
  integer::ilevel
  integer::ncache,i,igrid,ngrid
  integer,dimension(1:nvector),save::ind_grid
!------------------------------------------------------------------------

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,112)ilevel

  ! Vector sweeps
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector
    ngrid=MIN(nvector,ncache-igrid+1)
    do i=1,ngrid
      ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
    end do
    call heat_unresolved_HII_regions_vsweep(ind_grid,ngrid,ilevel)
  end do

112 format('   Entering heat_unresolved_HII_regions for level',i2)

end subroutine heat_unresolved_HII_regions

!************************************************************************
SUBROUTINE heat_unresolved_HII_regions_vsweep(ind_grid,ngrid,ilevel)
! Vector sweep for above routine.
!------------------------------------------------------------------------
  use amr_commons
  use hydro_commons
#if NENER > 0
  use rt_parameters, only: nGroups,iGroups,heat_unresolved_HII,iHIIheat
#else
  use rt_parameters, only: nGroups,iGroups,heat_unresolved_HII
#endif
  use rt_hydro_commons
  use rt_cooling_module, only:T2_min_fix, X
  use cooling_module,only:X
  use constants,only:pi, twopi, factG_in_cgs,  mH, rhoc
  use mpi_mod
  implicit none
  integer::ilevel,ngrid
  integer,dimension(1:nvector)::ind_grid
!------------------------------------------------------------------------
  integer::i,ind,iskip,idim,nleaf,nx_loc
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::scale_Np,scale_Fp,scale_lum
  real(kind=8)::dtcool,nISM,nCOM
  real(dp)::polytropic_constant,stromgren_const
  integer,dimension(1:nvector),save::ind_cell,ind_leaf
  real(kind=8),dimension(1:nvector),save::nH,T2,ekk,err,emag,lum
  real(kind=8),dimension(1:nvector),save::T2min,r_strom,r_stag
  real(kind=8)::dx,dx_cgs,scale,dx_half_cgs,vol_cgs
  integer::ig,iNp,il
#if NENER > 0
  integer::irad
#endif
  real(dp),parameter::alphab = 2.6d-13 ! ~recombination rate in HII region
  real(dp),parameter::Tmu_ionised= 1.8d4  !      temperature in HII region

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  call rt_units(scale_Np, scale_Fp)

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_cgs=dx*scale*scale_l
  dx_half_cgs = dx_cgs / 2d0
  vol_cgs = dx_cgs**3

  ! Typical ISM density in H/cc
  nISM = n_star; nCOM=0d0
  if(cosmo)then
    nCOM = del_star*omega_b*rhoc*(h0/100.)**2/aexp**3*X/mH
  endif
  nISM = MAX(nCOM,nISM)

  ! Polytropic constant for Jeans length related polytropic EOS
  if(jeans_ncells>0)then
    polytropic_constant=2d0*(boxlen*jeans_ncells*0.5d0**dble(nlevelmax)*scale_l/aexp)**2/ &
    & twopi*factG_in_cgs*scale_d*(scale_t/scale_l)**2
  endif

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

    ! 1: COMPUTE LOCAL TEMPERATURE AND DENSITY ==========================
    do i=1,nleaf ! Compute rho
      nH(i)=MAX(uold(ind_leaf(i),1),smallr)
    end do

    ! Compute thermal pressure
    do i=1,nleaf
      T2(i)=uold(ind_leaf(i),ndim+2)
    end do
    do i=1,nleaf
      ekk(i)=0.0d0 ! Kinetic energy
    end do
    do idim=1,ndim
      do i=1,nleaf
        ekk(i)=ekk(i)+0.5*uold(ind_leaf(i),idim+1)**2/nH(i)
      end do
    end do
    do i=1,nleaf ! Other non-thermal energies
      err(i)=0.0d0
    end do
#if NENER>0
    do irad=0,nener-1
      do i=1,nleaf
        uold(ind_leaf(i),inener+irad)=max(uold(ind_leaf(i),inener+irad),0d0)
        err(i)=err(i)+uold(ind_leaf(i),inener+irad)
      end do
    end do
#endif
    do i=1,nleaf ! Magnetic energy
      emag(i)=0.0d0
    end do
#ifdef SOLVERmhd
    do idim=1,ndim
      do i=1,nleaf
        emag(i)=emag(i)+0.125d0* &
          (uold(ind_leaf(i),idim+ndim+2)+uold(ind_leaf(i),idim+nvar))**2
      end do
    end do
#endif
    do i=1,nleaf
      T2(i)=(gamma-1.0)*(T2(i)-ekk(i)-err(i)-emag(i))
    end do

    ! Compute T2=T/mu in Kelvin
    do i=1,nleaf
      T2(i)=T2(i)/nH(i)*scale_T2
    end do

    ! Compute nH in H/cc
    do i=1,nleaf
      nH(i)=nH(i)*scale_nH
    end do

    ! Subtract polytropic temperature
    if(jeans_ncells>0)then
      do i=1,nleaf
        T2min(i) = nH(i)*polytropic_constant*scale_T2
      end do
    else
      do i=1,nleaf
        T2min(i) = T2_star*(nH(i)/nISM)**(g_star-1.0)
      end do
    endif
    do i=1,nleaf
      T2(i) = min(max(T2(i)-T2min(i),T2_min_fix),T2max)
    end do

    ! 2: COMPUTE LOCAL STELLAR LUMINOSITY FROM UNEW AND UOLD ============
    dtcool = dtnew(ilevel)*scale_t !cooling time step in seconds
    scale_lum = scale_Np / dtcool * vol_cgs
    do i=1,nleaf
      lum = 0d0           ! Local luminosity (ioninsing photons per sec)
    end do
    do ig=1,nGroups
      ! Non-ionising photons don't count:
      if(group_csn(ig,ixHII).le.0d0) cycle
      iNp=iGroups(ig)
      do i=1,nleaf
        il=ind_leaf(i)
        lum(i) = lum(i) &
          + max(0d0,(rtunew(il,iNp) - rtuold(il,iNp))) * scale_lum
      enddo
    end do

    ! 3: COMPUTE LOCAL STROMGREN RADIUS =================================
    stromgren_const = 3d0/4d0/pi/alphab
    do i=1,nleaf
      r_strom(i) = (stromgren_const * lum(i) / nH(i)**2)**0.3333333334
    end do
    do i=1,nleaf
      r_stag(i) = r_strom(i) * (Tmu_ionised/T2(i))**1.3333333334
    end do

    ! 4: COMPARE R_STAGNATION TO CELL WIDTH AND HEAT IF BIGGER ==========
    if(heat_unresolved_HII.eq.1) then
      ! Heat the gas thermally
      do i=1,nleaf
        !if(lum(i).gt.1d-30) &
        !     print*,'Trying to inject HII region ' &
        !           ,r_strom(i),r_stag(i),dx_half_cgs,T2(i),nh(i),lum(i)
        if(r_strom(i).lt. dx_half_cgs .and. r_stag(i) .ge. dx_half_cgs &
          .and. T2(i) .lt. Tmu_ionised) then

          !print*,'HIT! ' &
          !      ,r_stag(i),dx_half_cgs,T2(i),nh(i),lum(i)
          uold(ind_leaf(i),ndim+2) =                  &
            (Tmu_ionised + T2min(i))               &
            * nH(i)/scale_nH/scale_T2/(gamma-1.0)  &
            + ekk(i) + err(i) + emag(i)
          ! Set ionised fraction to 1:
          if(isH2) uold(ind_leaf(i),iIons-1+ixHI) = 1d-3 * nH(i) ! Need to find eq. value
          uold(ind_leaf(i),iIons-1+ixHII) = (1d0 - 1d-3) * nH(i)
        endif
      end do
    endif

    ! The above method, heating the cell is not ideal, because the
    ! heating quickly reduces r_stag, and the gas then cools.
    ! This results in an 'equilibrium' temperature for the unresolved
    ! HII region which is under 10^4 K.

#if NENER>0
    ! Probably the better way to go here is to use a nonthermal energy.
    if(heat_unresolved_HII.eq.2 .and. nener.gt.0) then
      do irad=0,nener-1
        do i=1,nleaf
          uold(ind_leaf(i),ndim+2) = &
            uold(ind_leaf(i),ndim+2)-uold(ind_leaf(i),inener+irad)
        end do
      end do

      do i=1,nleaf
        uold(ind_leaf(i),iHIIheat)=0d0
        !if(lum(i).gt.1d-30) &
        !     print*,'Trying to inject HII region ' &
        !           ,r_strom(i),r_stag(i),dx_half_cgs,T2(i),nh(i),lum(i)
        if(r_strom(i).lt. dx_half_cgs .and. r_stag(i) .ge. dx_half_cgs &
          .and. T2(i) .lt. Tmu_ionised) then

          !print*,'HIT! ' &
          !     ,r_strom(i),r_stag(i),dx_half_cgs,T2(i),nh(i),lum(i)
          uold(ind_leaf(i),iHIIheat) = &
            Tmu_ionised * nH(i)/scale_nH/scale_T2 &
            / (gamma_rad(iHIIheat-inener+1)-1.)
        endif
      end do

      do irad=0,nener-1
        do i=1,nleaf
          uold(ind_leaf(i),ndim+2) = &
            uold(ind_leaf(i),ndim+2)+uold(ind_leaf(i),inener+irad)
        end do
      end do
    endif
#endif

  end do
  ! End loop over cells

end subroutine heat_unresolved_HII_regions_vsweep
