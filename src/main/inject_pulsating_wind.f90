!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module inject
!
! Handles pulsating AGB stars
!
! :References: Bowen (1988), ApJ 329, 299
!
! :Owner: Owen Vermeulen
!
! :Runtime parameters:
!   - dumps_p_period    : *number of dumps per period (if save_period = 1)*
!   - iboundary_spheres : *number of boundary spheres (piston layers)*
!   - iwind             : *wind type: 1=prescribed, 2=period from mass-radius relation*
!   - mass_loss_end     : *end time for mass-loss calculation (periods)*
!   - mass_loss_start   : *start time for mass-loss calculation (periods)*
!   - min_mass_fraction : *minimum mass fraction per shell*
!   - mode_file         : *file with the non-radial modes (columns: l m amplitude period phase [tau])*
!   - mode_normalisation : *mode amplitude normalisation (0=orthonormal Ylm, 1=rms: A=1 has the rms of the radial term)*
!   - mode_seed         : *random seed for the stochastic mode amplitudes*
!   - mode_tau_periods  : *mode coherence time (mode periods) if not in mode_file (0=coherent)*
!   - n_inject_period   : *period between reinjections (periods)*
!   - n_profile_points  : *number of points in stellar profile*
!   - nonradial_modes   : *non-radial pulsation modes from mode_file (0=off, 1=on)*
!   - phi0              : *initial phase offset (radians)*
!   - piston_velocity   : *piston velocity amplitude (km/s)*
!   - pulsation_period  : *pulsation period (days)*
!   - r_min_on_rstar    : *gas atmosphere inner radius as fraction of R_star*
!   - ramp_periods      : *periods to ramp up the pulsation amplitude (0=off)*
!   - reinject_enabled  : *enable dynamic reinjection (0=off, 1=on)*
!   - rho_inner         : *inner boundary density at r_min (cgs)*
!   - rho_power         : *density profile exponent: rho ~ r^(-rho_power)*
!   - save_period       : *wether to save dumps as fraction of period (0=off, 1=on)*
!   - update_L          : *update luminosity with pulsation (0=off, 1=on)*
!   - use_file_mdot     : *skip measurement phase (0=off, 1=on)*
!   - verbose           : *enable verbose output (0=off, 1=on)*
!   - wss               : *radial/tangential spacing ratio*
!
! :Dependencies: cooling_functions, cooling_solver, dim, dust_formation, eos,
!   infile_utils, injectutils, io, part, physcon, ptmass_radiation, random,
!   timestep, units, wind_pulsating
!
 use io,      only:fatal
 use physcon, only:pi
 implicit none
 character(len=*), parameter, public :: inject_type = 'atmosphere'

 public :: init_inject, inject_particles, write_options_inject, read_options_inject, &
           set_default_options_inject, update_injected_par
 private

 integer :: iboundary_spheres     = 5
 real    :: min_mass_fraction     = 0.01
 real    :: rho_power_in          = 6.0
 real    :: r_min_on_rstar        = 1.0
 real    :: rho_inner             = 1.0e-12
 integer :: iwind                 = 1
 real    :: pulsation_period_days = 300.0
 real    :: piston_velocity_km_s  = 4.0
 real    :: phi0                  = -0.5*pi
 real    :: ramp_periods          = 0.0
 real    :: wss                   = 1.0
 integer :: save_period           = 0
 integer :: dumps_p_period        = 10
 integer :: reinject_enabled      = 1
 integer :: n_inject_period       = 40
 real    :: mass_loss_start       = 6.0
 real    :: mass_loss_end         = 8.0
 integer :: update_L              = 0
 integer :: verbose               = 1
 integer :: use_file_mdot         = 0

 integer            :: nonradial_modes = 0
 character(len=120) :: mode_file       = 'modes.dat'
 integer            :: mode_normalisation = 0
 real               :: mode_tau_periods   = 0.
 integer            :: mode_seed          = 1

 integer, parameter :: max_modes = 100
 integer :: n_modes                     = 0
 integer :: l_modes(max_modes)          = 0
 integer :: m_modes(max_modes)          = 0
 real    :: mode_amplitudes(max_modes)  = 0.   ! amplitudes relative to the radial pulsation
 real    :: mode_period_days(max_modes) = 0.
 real    :: mode_phases(max_modes)      = 0.
 real    :: mode_tau_days(max_modes)    = 0.
 logical :: mode_tau_set(max_modes)     = .false.

 integer,          parameter :: wind_emitting_sink = 1
 real,             parameter :: pulsation_timestep = 0.02
 character(len=*), parameter :: label = 'inject_atmosphere'

 real    :: omega_pulsation, deltaR_osc, pulsation_period, piston_velocity
 real    :: shortest_period   ! shortest of the radial and (non-zero) mode periods, sets dtinject
 real    :: ramp_time         
 real    :: r_min, r_max, Mtotal, mass_of_gas_particle
 integer :: n_shells_total, n_shells_bnd
 integer, allocatable :: npart_per_shell(:), npart_per_boundary_shell(:)
 real,    allocatable :: shell_radii_gas(:), shell_radii_bnd(:), delta_r_radial(:)

 logical :: atmosphere_setup_complete = .false.
 logical :: boundary_info_ready       = .false.
 integer :: n_boundary_particles      = 0
 real, allocatable :: r_boundary_equilibrium(:)
 real    :: mode_omega(max_modes), mode_deltaR(max_modes), mode_velocity(max_modes)
 real, allocatable :: ylm_boundary(:,:)   ! Y_k(theta_i,phi_i) for each mode k and boundary particle i

 ! stochastic modes: mode signal x_k and its derivative on a fixed time grid from t=0
 real    :: mode_tau(max_modes)               ! coherence time (code units), <= 0 for coherent modes
 integer :: istoch(max_modes)                 ! index of mode k in coh_xv, 0 for coherent modes
 integer :: n_stoch = 0, n_coh = 0, seed1_coh, seed2_coh
 real    :: dt_coh
 real, allocatable :: coh_xv(:,:,:)            ! (x or xdot, stochastic mode, grid point 0:n_coh)

 real    :: reinject_period
 real    :: time_last_reinject  = 0.
 integer :: n_reinjections      = 0
 integer :: particles_to_inject = 0

 real    :: mass_loss_start_time, mass_loss_end_time
 real    :: time_measure_start        = 0.   ! time of the first count
 real    :: time_measure_end          = 0.   ! time of the second count
 real    :: mean_mass_loss_rate       = 0.
 integer :: n_escaping_start          = 0    ! escaped particles at the first count
 integer :: n_alive_base              = 0    ! live gas particles at the first count
 real    :: macc_base                 = 0.   ! mass accreted by the sinks at the first count
 logical :: mass_loss_rate_calculated = .false.
 logical :: measurement_active        = .false.

contains

subroutine set_default_options_inject(flag)
 integer, optional, intent(in) :: flag

 iboundary_spheres     = 5
 min_mass_fraction     = 0.01
 rho_power_in          = 6.0
 r_min_on_rstar        = 1.0
 rho_inner             = 1.0e-12
 iwind                 = 1
 pulsation_period_days = 300.0
 piston_velocity_km_s  = 4.0
 phi0                  = -0.5*pi
 ramp_periods          = 0.0
 wss                   = 1.0
 save_period           = 0
 dumps_p_period        = 10
 reinject_enabled      = 1
 n_inject_period       = 40
 mass_loss_start       = 6.0
 mass_loss_end         = 8.0
 update_L              = 0
 verbose               = 1
 use_file_mdot         = 0
 nonradial_modes       = 0
 mode_file             = 'modes.dat'
 mode_normalisation    = 0
 mode_tau_periods      = 0.
 mode_seed             = 1
 n_modes               = 0

end subroutine set_default_options_inject

!----------------------------------------------------------------
!+
!  Initialize everything
!+
!----------------------------------------------------------------
subroutine init_inject(ierr)
 use physcon,        only:days,km
 use eos,            only:gmw,gamma,icooling
 use cooling_solver, only:heat_inner
 use units,          only:utime,umass,udist,unit_velocity,unit_luminosity
 use part,           only:xyzmh_ptmass,massoftype,igas,iboundary,nptmass,iTeff,iReff,iLum,npartoftype
 use injectutils,    only:get_neighb_distance,seed_random
 use wind_pulsating, only:setup_star,calc_stellar_profile,region_mass
 use dust_formation, only:calc_kappa_max
 use timestep,       only:dtmax,tmax
 integer, intent(out) :: ierr
 integer, parameter :: max_shells_tmp = 2000
 real    :: tmp_dr(max_shells_tmp), tmp_r(max_shells_tmp)
 integer :: tmp_n(max_shells_tmp)
 real    :: Mstar, Rstar, Tstar, Lstar, current_radius, dr
 integer :: nshells, n_shell, n_tot, i, k, iunit
 integer :: n_particles_first              ! derived locally — no longer a module parameter
 logical :: file_exists
 integer :: n_profile_points      = 10000

 ierr = 0
 seed_random = -1  ! reset seed_random so the shell rotations are reproducible
 if (nptmass < 1) call fatal(label,'need at least one sink particle for central star')

 Mstar = xyzmh_ptmass(4,wind_emitting_sink)
 Rstar = xyzmh_ptmass(iReff,wind_emitting_sink)
 Tstar = xyzmh_ptmass(iTeff,wind_emitting_sink)
 ! with update_L the dump holds the instantaneous (pulsating) luminosity
 if (update_L == 1) then
    call get_lum(Lstar, Tstar, Rstar)
 else
    Lstar = xyzmh_ptmass(iLum,wind_emitting_sink)
 endif
 call calc_kappa_max(Mstar*umass, Lstar*unit_luminosity)

 inquire(file='mass_loss_rate.dat', exist=file_exists)
 if (npartoftype(igas) < 100 .and. file_exists .and. use_file_mdot == 0) then
    print*,'Existing mass loss data file found, but this is a fresh start, so delete'
    open(newunit=iunit,file='mass_loss_rate.dat',status='old',iostat=ierr)
    close(iunit,status='delete')
    file_exists = .false.
 endif

 if (iwind == 2 .and. .not. file_exists) call calculate_period(Mstar, Rstar, pulsation_period_days)

 pulsation_period = pulsation_period_days*days/utime
 omega_pulsation  = 2.*pi/pulsation_period
 piston_velocity  = piston_velocity_km_s*km/unit_velocity
 deltaR_osc       = piston_velocity/omega_pulsation
 ramp_time        = ramp_periods*pulsation_period

 do k = 1,n_modes
    if (mode_period_days(k) > 0.) then
       mode_omega(k) = 2.*pi/(mode_period_days(k)*days/utime)
    else
       mode_omega(k) = omega_pulsation
    endif
    if (mode_normalisation == 1) then
       mode_deltaR(k) = sqrt(4.*pi)*mode_amplitudes(k)*deltaR_osc
    else
       mode_deltaR(k) = mode_amplitudes(k)*deltaR_osc
    endif
    mode_velocity(k) = mode_omega(k)*mode_deltaR(k)
 enddo
 shortest_period = pulsation_period
 do k = 1,n_modes
    if (mode_velocity(k) > 0.) shortest_period = min(shortest_period,2.*pi/mode_omega(k))
 enddo
 call init_coherence(tmax)

 r_min = r_min_on_rstar*Rstar + deltaR_osc*sin(phi0)
 if (r_min <= 0.) call fatal(label,'r_min must be > 0')

 if (save_period == 1) then
    dtmax = pulsation_period/dumps_p_period
    print*,'dtmax: ',dtmax
 endif

 mass_of_gas_particle  = massoftype(igas)          ! code units (Msun when G=1, dist=au)
 massoftype(iboundary) = mass_of_gas_particle

 call derive_n_particles_first(r_min*udist, rho_inner, rho_power_in, wss, &
                               mass_of_gas_particle*umass, n_particles_first)

 current_radius = r_min
 nshells = 0
 n_tot   = 0
 do
    nshells = nshells + 1
    if (nshells > max_shells_tmp) call fatal(label,'max_shells_tmp exceeded; increase max_shells_tmp')
    if (nshells == 1) then
       n_shell = n_particles_first
    else
       n_shell = max(1, nint(tmp_n(nshells-1)*(current_radius/tmp_r(nshells-1))**(2.*(3.-rho_power_in)/3.)))
    endif
    dr = wss*current_radius*get_neighb_distance(n_shell)
    if (nshells > 2 .and. real(n_shell) < min_mass_fraction*real(n_tot)) then
       nshells = nshells - 1
       r_max   = tmp_r(nshells)   ! last accepted shell 
       exit
    endif
    tmp_dr(nshells) = dr
    tmp_r(nshells)  = current_radius
    tmp_n(nshells)  = n_shell
    current_radius  = current_radius + dr
    n_tot           = n_tot + n_shell
 enddo

 call setup_star(Mstar*umass, Tstar, r_max*udist, r_min*udist, gmw, gamma, rho_inner, rho_power_in)
 call calc_stellar_profile(n_profile_points)
 if (heat_inner == 1 .and. icooling > 0) call build_inner_heating()

 n_shells_bnd   = min(iboundary_spheres, nshells)
 n_shells_total = nshells - n_shells_bnd
 allocate(npart_per_boundary_shell(n_shells_bnd), shell_radii_bnd(n_shells_bnd))
 allocate(npart_per_shell(n_shells_total), shell_radii_gas(n_shells_total))
 allocate(delta_r_radial(nshells))
 npart_per_boundary_shell = tmp_n(1:n_shells_bnd)
 shell_radii_bnd          = tmp_r(1:n_shells_bnd)
 npart_per_shell          = tmp_n(n_shells_bnd+1:nshells)
 shell_radii_gas          = tmp_r(n_shells_bnd+1:nshells)
 delta_r_radial           = tmp_dr(1:nshells)

 Mtotal = Mstar + sum(tmp_n(1:n_shells_total))*mass_of_gas_particle

 reinject_period      = pulsation_period/n_inject_period
 mass_loss_start_time = mass_loss_start*pulsation_period
 mass_loss_end_time   = mass_loss_end*pulsation_period

 if (verbose == 1) then
    print *, ''
    print *, 'Calculated reinject period:', reinject_period
    print *, 'Mass loss measurement start time:', mass_loss_start_time
    print *, 'Mass loss measurement end time  :', mass_loss_end_time
    print *, 'Rmax                            :', r_max
    print *, ''
 endif

 ! If use_file_mdot=1, read mass_loss_rate.dat now and mark measurement as done,
 ! so the simulation goes straight to reinjection without any measurement phase.
 ! A hard error is raised if the file is absent, since the user explicitly asked for it.
 if (use_file_mdot == 1 .and. .not. file_exists) &
    call fatal(label,'use_file_mdot=1 but mass_loss_rate.dat not found')
 if (file_exists) then
    call read_mass_loss_data()
    if (use_file_mdot == 1) mass_loss_rate_calculated = .true.
    if (use_file_mdot == 1 .and. verbose == 1) then
       print *, ''
       print *, 'use_file_mdot=1: skipping measurement phase.'
       print *, 'particles_to_inject read from file:', particles_to_inject
       print *, ''
    endif
 endif

 if (verbose == 1) then
    print *, ''
    print *, ' rho_power                        :', rho_power_in
    print *, ' rho_inner (cgs)                  :', rho_inner
    print *, ' Particle mass from setup (Msun)  :', massoftype(igas)
    print *, ' n_particles_first (derived)       :', n_particles_first
    print *, ' Atmosphere [r_min, r_max] Rstar  :', r_min, r_max
    print *, ' M_atmos / M_total                :', region_mass(r_min, r_max) / Mtotal
    print *, ' M_atmos (Msun)                   :', region_mass(r_min, r_max)
    print *, ' Boundary shells                  :', n_shells_bnd
    print *, ' Gas shells                       :', n_shells_total
    print *, ' Total boundary particles         :', sum(npart_per_boundary_shell)
    print *, ' Total gas particles              :', sum(npart_per_shell)
    print *, ' Innermost boundary N_per_shell   :', npart_per_boundary_shell(1)
    print *, ' Outermost boundary N_per_shell   :', npart_per_boundary_shell(n_shells_bnd)
    print *, ' Innermost gas      N_per_shell   :', npart_per_shell(1)
    print *, ' Outermost gas      N_per_shell   :', npart_per_shell(n_shells_total)
    print *, ' Particle mass (Msun)             :', mass_of_gas_particle
    print *, ''
 endif

 if (verbose == 1) then
    do i = 1, n_shells_bnd
       print *, 'Boundary shell ', i, ': r=', shell_radii_bnd(i)/Rstar, ' Rstar, dr=', delta_r_radial(i)/Rstar, &
                ' Rstar, N_particles=', npart_per_boundary_shell(i)
    enddo
    do i = 1, n_shells_total
       print *, 'Gas shell      ', i, ': r=', shell_radii_gas(i)/Rstar, ' Rstar, dr=', delta_r_radial(n_shells_bnd+i)/Rstar, &
                ' Rstar, N_particles=', npart_per_shell(i)
    enddo
 endif

 if (n_modes > 0) then
    print *, ''
    print *, 'Non-radial pulsation modes: ', n_modes, ' read from ', trim(mode_file)
    if (mode_normalisation == 1) then
       print *, ' Mode normalisation: rms (sqrt(4 pi) Y_lm, A=1 has the rms of the radial term)'
    else
       print *, ' Mode normalisation: orthonormal Y_lm'
    endif
    if (piston_velocity <= 0.) print *, ' WARNING: piston_velocity = 0, so all non-radial modes have zero amplitude'
    do k = 1,n_modes
       if (mode_tau(k) > 0.) then
          print "(a,i3,a,es10.3,a,es10.3,a)", '  mode ',k,': coherence time tau = ',mode_tau(k)*utime/days, &
                ' d = ',mode_tau(k)*mode_omega(k)/(2.*pi),' periods'
       else
          print "(a,i3,a)", '  mode ',k,': coherent'
       endif
    enddo
    if (n_stoch > 0) print "(a,i0,a,es10.3,a)", '  stochastic modes: seed = ',mode_seed, &
                           ', grid spacing = ',dt_coh*utime/days,' d, x_k written to modes_coherence.dat'
    print *, ''
 endif

 if (ramp_periods > 0.) then
    print *, 'Pulsation amplitude ramps up from zero over ', ramp_periods, ' periods'
    if (reinject_enabled == 1 .and. use_file_mdot == 0 .and. mass_loss_start < ramp_periods) &
       print *, ' WARNING: mass_loss_start < ramp_periods, so the mass-loss rate is measured during the ramp-up'
 elseif (ramp_periods == 0. .and. nonradial_modes > 0) then
    print *, 'WARNING: there is no ramp-up period even though non-radial modes are used, this might allow particle penetration'
 endif

end subroutine init_inject

!----------------------------------------------------------------
!+
!  Table for heating_inner (cooling_functions): constant heating that
!  cancels the cooling of the initial hydrostatic atmosphere, stored
!  as a function of Tdust
!+
!----------------------------------------------------------------
subroutine build_inner_heating()
 use wind_pulsating,   only:interp_stellar_profile,stellar_1D
 use cooling_functions,only:set_inner_heating,clear_inner_heating
 use cooling_solver,   only:calc_cooling_rate
 use dim,              only:store_dust_temperature
 use part,             only:xyzmh_ptmass,nptmass,maxeosvars,itemp
 use physcon,          only:au
 use units,            only:udist,unit_ergg,utime
 use ptmass_radiation, only:iget_tdust,get_dust_temperature_from_ptmass,get_stellar_radius
 use io,               only:warning,fatal
 integer, parameter :: ngrid = 4000
 real    :: r_tab(ngrid),rate_tab(ngrid),T_tab(ngrid),mu_tab(ngrid),u_tab(ngrid)
 real    :: rho_tab(ngrid),gam_tab(ngrid),Td_tab(ngrid)
 real, allocatable :: xyzh_tab(:,:),eos_tab(:,:),tau_tab(:),taul_tab(:)
 real    :: r_lo,r_hi,P,Q,dlnQ_dlnT
 integer :: j,k,nlist
 integer, parameter :: nprint = 8

 if (.not.store_dust_temperature) call fatal(label,'heat_inner requires the dust temperature to be stored (e.g. ieos=5)')
 r_lo = stellar_1D(1,1)/udist
 r_lo = max(r_lo,get_stellar_radius(xyzmh_ptmass(:,wind_emitting_sink)))
 r_hi = stellar_1D(1,size(stellar_1D,2))/udist
 if (iget_tdust == 3 .or. iget_tdust == 4) call warning(label, &
    'inner heating: optical depth taken as zero when evaluating Tdust (iget_tdust=3,4)')

 do j = 1,ngrid
    r_tab(j) = r_lo + (r_hi - r_lo)*real(j-1)/real(ngrid-1)
    call interp_stellar_profile(r_tab(j),rho_tab(j),P,u_tab(j),T_tab(j),mu=mu_tab(j),gamma=gam_tab(j))
 enddo

 allocate(xyzh_tab(4,ngrid),eos_tab(maxeosvars,ngrid),tau_tab(ngrid),taul_tab(ngrid))
 xyzh_tab(1,:) = xyzmh_ptmass(1,wind_emitting_sink) + r_tab
 xyzh_tab(2,:) = xyzmh_ptmass(2,wind_emitting_sink)
 xyzh_tab(3,:) = xyzmh_ptmass(3,wind_emitting_sink)
 xyzh_tab(4,:) = 1.          
 eos_tab       = 0.
 eos_tab(itemp,:) = T_tab    
 tau_tab  = 0.
 taul_tab = 0.
 Td_tab   = T_tab           
 call get_dust_temperature_from_ptmass(ngrid,xyzh_tab,eos_tab,nptmass,xyzmh_ptmass,Td_tab,tau=tau_tab,tau_lucy=taul_tab)
 deallocate(xyzh_tab,eos_tab,tau_tab,taul_tab)

 ! the heating is a function of Tdust, so Tdust must decrease monotonically with r
 if (any(Td_tab(2:ngrid) >= Td_tab(1:ngrid-1))) call fatal(label, &
    'heat_inner needs a dust temperature that decreases monotonically with r (e.g. iget_tdust=1)')

 ! Gamma = -(net rate of all other active terms) [erg/g/s]; any previous table is
 ! cleared first so that heating_inner itself does not contribute
 call clear_inner_heating()
 do j = 1,ngrid
    call calc_cooling_rate(Q,dlnQ_dlnT,rho_tab(j),T_tab(j),Td_tab(j),mu_tab(j),gam_tab(j),0.,0.,divv=0.)
    rate_tab(j) = -Q*unit_ergg/utime
 enddo
 ! stored vs Tdust in ascending order (outermost radius first)
 call set_inner_heating(Td_tab(ngrid:1:-1),rate_tab(ngrid:1:-1),T_tab(ngrid:1:-1))

 if (verbose == 1) then
    print "(/,a)",' Inner heating Gamma = -cooling of the initial hydrostatic atmosphere:'
    print "(a)",  '     r [au]   Tdust [K]       T [K]       mu      Gamma [erg/g/s]   u/Gamma [Ppuls]'
    nlist = nprint
    do k = 1,nlist
       j = 1 + (ngrid-1)*(k-1)/(nlist-1)
       if (abs(rate_tab(j)) > 0.) then
          print "(1x,f10.4,2x,f10.2,2x,es11.4,2x,f7.4,4x,es11.4,6x,es11.4)",r_tab(j)*udist/au,Td_tab(j),T_tab(j), &
                mu_tab(j),rate_tab(j),u_tab(j)*unit_ergg/abs(rate_tab(j))/(pulsation_period*utime)
       else
          print "(1x,f10.4,2x,f10.2,2x,es11.4,2x,f7.4,4x,es11.4,6x,a)",r_tab(j)*udist/au,Td_tab(j),T_tab(j), &
                mu_tab(j),rate_tab(j),'   -'
       endif
    enddo
 endif

end subroutine build_inner_heating

!----------------------------------------------------------------
!+
!  Derive n_particles_first from the target particle mass and the
!  power-law density profile at r_min.
!+
!----------------------------------------------------------------
subroutine derive_n_particles_first(r_min_cgs,rho_inner_cgs,rho_power,wss_in,m_particle_cgs,n_first)
 use injectutils, only:get_neighb_distance
 real,    intent(in)  :: r_min_cgs,rho_inner_cgs,rho_power,wss_in,m_particle_cgs
 integer, intent(out) :: n_first
 integer, parameter :: max_iter = 100
 integer :: iter,n_old
 real    :: C_rho,exponent,dr_cgs

 C_rho    = rho_inner_cgs*r_min_cgs**rho_power
 exponent = 3. - rho_power
 n_old    = 1000
 do iter = 1,max_iter
    dr_cgs  = wss_in*r_min_cgs*get_neighb_distance(n_old)
    n_first = max(1, nint(4.*pi*C_rho*((r_min_cgs + dr_cgs)**exponent - r_min_cgs**exponent) &
                          /exponent/m_particle_cgs))
    if (n_first == n_old) exit
    n_old = (n_old + n_first)/2
 enddo

 if (verbose == 1) then
    print *, ''
    print *, ' derive_n_particles_first: converged in ', iter, ' iterations'
    print *, ' Target particle mass (cgs)    :', m_particle_cgs
    print *, ' First-shell particle count    :', n_first
    print *, ' First-shell dr / r_min        :', dr_cgs / r_min_cgs
    print *, ''
 endif

end subroutine derive_n_particles_first

!----------------------------------------------------------------
!+
!  The actual function that is called by phantom
!+
!----------------------------------------------------------------
subroutine inject_particles(time,dtlast,xyzh,vxyzu,rho,xyzmh_ptmass,vxyz_ptmass,npart,npart_old,npartoftype,dtinject)
 real,    intent(in)    :: time,dtlast
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 real,    intent(in)    :: rho(:)
 integer, intent(inout) :: npart,npart_old
 integer, intent(inout) :: npartoftype(:)
 real,    intent(out)   :: dtinject

 dtinject = pulsation_timestep*shortest_period
 ! a step longer than reinject_period would skip a scheduled reinjection
 if (reinject_enabled == 1) dtinject = min(dtinject, reinject_period)

 if (.not. atmosphere_setup_complete) then
    atmosphere_setup_complete = .true.
    if (npart == 0) then
       print *, ''
       print *, 'Setting up stellar atmosphere with ', n_shells_total, ' shells.'
       call setup_initial_atmosphere(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype)
       print *, 'Stellar atmosphere setup complete.'
       return
    endif
 endif

 if (.not. boundary_info_ready) then
    call reconstruct_boundary_info(time,xyzh,xyzmh_ptmass,npart)
    time_last_reinject = time - mod(time,reinject_period)
 endif

 if (reinject_enabled == 1) then
    if (.not. mass_loss_rate_calculated) &
       call take_mass_loss_measurement(time,xyzh,vxyzu,npart,xyzmh_ptmass,vxyz_ptmass)
    if (mass_loss_rate_calculated .and. time >= mass_loss_start_time) then
       if (time - time_last_reinject >= 2.*reinject_period) time_last_reinject = time - mod(time,reinject_period)
       if (time - time_last_reinject >= reinject_period) then
          call perform_reinjection(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype)
          ! fixed schedule: a late reinjection does not delay the next one
          time_last_reinject = time_last_reinject + reinject_period
       endif
    endif
 endif

 call apply_pulsation(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass)

end subroutine inject_particles

!----------------------------------------------------------------
!+
!  Counts live gas particles that are unbound from the AGB star (n)
!+
!----------------------------------------------------------------
subroutine count_unbound(xyzh,vxyzu,npart,xyzmh_ptmass,vxyz_ptmass,n,n_alive)
 use part, only:iphase,iamtype,igas,isdead_or_accreted
 real,    intent(in)  :: xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(in)  :: npart
 integer, intent(out) :: n,n_alive
 integer :: i
 real    :: x0(3),v0(3),m,r

 x0 = xyzmh_ptmass(1:3,wind_emitting_sink)
 v0 = vxyz_ptmass(1:3,wind_emitting_sink)
 m  = xyzmh_ptmass(4,wind_emitting_sink)
 n       = 0
 n_alive = 0
 do i = 1,npart
    if (isdead_or_accreted(xyzh(4,i)) .or. iamtype(iphase(i)) /= igas) cycle
    n_alive = n_alive + 1
    r = norm2(xyzh(1:3,i) - x0)
    if (r <= 0.) cycle
    if (0.5*sum((vxyzu(1:3,i) - v0)**2) + vxyzu(4,i) - m/r > 0.) n = n + 1
 enddo

end subroutine count_unbound

!----------------------------------------------------------------
!+
!  Mass-loss rate from two counts of the escaped particles: one at
!  the first call after mass_loss_start, one a window
!  (mass_loss_end - mass_loss_start) later. The rate uses the time
!  actually elapsed between the two counts. After a restart the
!  first count is redone, so the window starts at the restart time.
!+
!----------------------------------------------------------------
subroutine take_mass_loss_measurement(time,xyzh,vxyzu,npart,xyzmh_ptmass,vxyz_ptmass)
 use part, only:imacc,nptmass
 real,    intent(in) :: time,xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(in) :: npart
 integer :: n_escaped,n_unbound,n_alive,n_accreted

 if (.not. measurement_active) then
    if (time < mass_loss_start_time) return
    measurement_active = .true.
    time_measure_start = time
    time_measure_end   = time + (mass_loss_end_time - mass_loss_start_time)
    call count_unbound(xyzh,vxyzu,npart,xyzmh_ptmass,vxyz_ptmass,n_escaping_start,n_alive_base)
    macc_base          = sum(xyzmh_ptmass(imacc,1:nptmass))
    if (verbose == 1) print*,' Unbound particles at measurement start:',n_escaping_start
    return
 endif
 if (time < time_measure_end) return

 call count_unbound(xyzh,vxyzu,npart,xyzmh_ptmass,vxyz_ptmass,n_unbound,n_alive)
 ! gas removed since the first count (e.g. by rkill) and not accreted by a sink has escaped
 n_accreted = nint((sum(xyzmh_ptmass(imacc,1:nptmass)) - macc_base)/mass_of_gas_particle)
 n_escaped  = max(0, n_unbound + max(0, n_alive_base - n_alive - n_accreted) - n_escaping_start)

 mean_mass_loss_rate       = n_escaped*mass_of_gas_particle/(time - time_measure_start)
 particles_to_inject       = max(1, nint(mean_mass_loss_rate*reinject_period/mass_of_gas_particle))
 mass_loss_rate_calculated = .true.
 if (verbose == 1) then
    print*,' Particles escaped during measurement:',n_escaped
    print*,' Measurement duration (code units)   :',time - time_measure_start
    print*,' Mean mass-loss rate (code units)    :',mean_mass_loss_rate
 endif
 call write_mass_loss_data()

end subroutine take_mass_loss_measurement

!----------------------------------------------------------------
!+
!  Inject particles throughout the simulation
!+
!----------------------------------------------------------------
subroutine perform_reinjection(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype)
 use part,           only:igas
 use injectutils,    only:inject_geodesic_sphere
 use wind_pulsating, only:interp_stellar_profile
 real,    intent(in)    :: time
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:),vxyz_ptmass(:,:)
 integer, intent(inout) :: npart,npartoftype(:)
 integer :: old_npart
 real    :: r_inject,osc,r_dot,rho,u,T,P,mu,gam,x0(3),v0(3)

 x0 = xyzmh_ptmass(1:3,wind_emitting_sink)
 v0 = vxyz_ptmass(1:3,wind_emitting_sink)
 call get_radial_terms(time,osc,r_dot)

 if (n_boundary_particles > 0) then
    r_inject = r_boundary_equilibrium(n_boundary_particles) + delta_r_radial(iboundary_spheres+1)
 else
    r_inject = r_min + sum(delta_r_radial(1:iboundary_spheres+1))
 endif
 r_inject = r_inject + osc
 call interp_stellar_profile(r_inject,rho,P,u,T,mu=mu,gamma=gam)

 old_npart      = npart
 n_reinjections = n_reinjections + 1
 call inject_geodesic_sphere(n_shells_total + n_reinjections, npart+1, particles_to_inject, r_inject, &
                             r_dot, u, npart, npartoftype, xyzh, vxyzu, rho, igas, x0, v0, &
                             wind_emitting_sink)
 ! follow the boundary deformation below the new shell, in position and velocity
 if (n_modes > 0) call displace_nonradial(time,x0,old_npart+1,npart,xyzh,vxyzu,.true.)
 call set_profile_muGamma(old_npart+1,npart,T,mu,gam,xyzh)

 xyzmh_ptmass(4,wind_emitting_sink) = xyzmh_ptmass(4,wind_emitting_sink) - (npart - old_npart)*mass_of_gas_particle

 if (verbose == 1) then
    print *, ''
    print *, ' Injection time             :', time
    print *, ' Particles injected         :', (npart - old_npart)
    print *, ' Injection radius           :', r_inject
    print *, ' New total particles        :', npart
    print *, 'Reinjection complete.'
    print *, ''
 endif

end subroutine perform_reinjection

!----------------------------------------------------------------
!+
!  Build the initial atmospheric setup (i.e. build the shells)
!+
!----------------------------------------------------------------
subroutine setup_initial_atmosphere(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass,npart,npartoftype)
 use part,           only:igas,iboundary
 use injectutils,    only:inject_geodesic_sphere
 use wind_pulsating, only:interp_stellar_profile
 real,    intent(in)    :: time,vxyz_ptmass(:,:)
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 integer, intent(inout) :: npart,npartoftype(:)
 integer :: i,first
 real    :: rho,u,T,P,mu,gam,x0(3),v0(3)

 x0 = xyzmh_ptmass(1:3,wind_emitting_sink)
 v0 = vxyz_ptmass(1:3,wind_emitting_sink)

 npart = 0
 do i = 1,n_shells_bnd
    call interp_stellar_profile(shell_radii_bnd(i),rho,P,u,T,mu=mu,gamma=gam)
    first = npart + 1
    call inject_geodesic_sphere(i, first, npart_per_boundary_shell(i), shell_radii_bnd(i), 0., u, &
                                npart, npartoftype, xyzh, vxyzu, rho, iboundary, x0, v0, wind_emitting_sink)
    call set_profile_muGamma(first,npart,T,mu,gam,xyzh)
 enddo
 do i = 1,n_shells_total
    call interp_stellar_profile(shell_radii_gas(i),rho,P,u,T,mu=mu,gamma=gam)
    first = npart + 1
    call inject_geodesic_sphere(n_shells_bnd+i, first, npart_per_shell(i), shell_radii_gas(i), 0., u, &
                                npart, npartoftype, xyzh, vxyzu, rho, igas, x0, v0, wind_emitting_sink)
    call set_profile_muGamma(first,npart,T,mu,gam,xyzh)
 enddo

 n_boundary_particles = npartoftype(iboundary)
 allocate(r_boundary_equilibrium(n_boundary_particles))
 do i = 1,n_boundary_particles
    r_boundary_equilibrium(i) = norm2(xyzh(1:3,i) - x0) - deltaR_osc*sin(phi0)
 enddo
 boundary_info_ready = .true.

 ! shells are built at the radial-only position + add the non-radial displacement
 if (n_modes > 0) then
    call compute_boundary_ylm(xyzh,x0)
    call apply_pulsation(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass)

    ! the gas shells start on the deformed surface; gas velocities are left at zero,as for the radial term
    call displace_nonradial(time,x0,n_boundary_particles+1,npart,xyzh,vxyzu,.false.)
 endif

 print*,'Boundary particles : ',n_boundary_particles
 print*,'Gas particles      : ',npartoftype(igas)

end subroutine setup_initial_atmosphere

!----------------------------------------------------------------
!+
!  Give particles i1..i2 the temperature, mu and gamma of the stellar
!  profile, and their dust temperature. 
!+
!----------------------------------------------------------------
subroutine set_profile_muGamma(i1,i2,T,mu,gam,xyzh)
 use dim,              only:update_muGamma,store_dust_temperature
 use part,             only:eos_vars,itemp,imu,igamma,dust_temp,xyzmh_ptmass,nptmass
 use ptmass_radiation, only:get_dust_temperature_from_ptmass
 integer, intent(in) :: i1,i2
 real,    intent(in) :: T,mu,gam,xyzh(:,:)
 real :: tau0(max(i2-i1+1,0)),taul0(max(i2-i1+1,0))

 if (i2 < i1) return
 eos_vars(itemp,i1:i2) = T
 if (update_muGamma) then
    eos_vars(imu,i1:i2)    = mu
    eos_vars(igamma,i1:i2) = gam
 endif
 ! optical depths as initialised at the start of a run (initial.F90)
 if (store_dust_temperature) then
    tau0  = 0.
    taul0 = 2./3.
    call get_dust_temperature_from_ptmass(i2-i1+1,xyzh(:,i1:i2),eos_vars(:,i1:i2),nptmass,xyzmh_ptmass, &
                                          dust_temp(i1:i2),tau=tau0,tau_lucy=taul0)
 endif

end subroutine set_profile_muGamma

!----------------------------------------------------------------
!+
!  Reconstructs boundary particle info after resuming from a dump
!+
!----------------------------------------------------------------
subroutine reconstruct_boundary_info(time,xyzh,xyzmh_ptmass,npart)
 real,    intent(in) :: time,xyzh(:,:),xyzmh_ptmass(:,:)
 integer, intent(in) :: npart
 integer :: i
 real    :: x0(3),osc,r_dot,dr_nr,sterm(max_modes),cterm(max_modes)

 x0 = xyzmh_ptmass(1:3,wind_emitting_sink)
 call get_radial_terms(time,osc,r_dot)

 n_boundary_particles = 0
 do i = 1,npart
    if (is_live_boundary(i,xyzh(4,i))) n_boundary_particles = i
 enddo
 allocate(r_boundary_equilibrium(n_boundary_particles))
 r_boundary_equilibrium = 0.
 ! boundary particles only move radially, so Y_k can be recovered from their current direction
 if (n_modes > 0) call compute_boundary_ylm(xyzh,x0)
 call get_mode_terms(time,sterm,cterm)
 ! subtract the full displacement at the restart time (radial + all modes)
 do i = 1,n_boundary_particles
    if (.not.is_live_boundary(i,xyzh(4,i))) cycle
    dr_nr = 0.
    if (n_modes > 0) dr_nr = dot_product(ylm_boundary(1:n_modes,i),sterm(1:n_modes))
    r_boundary_equilibrium(i) = norm2(xyzh(1:3,i) - x0) - osc - dr_nr
 enddo
 boundary_info_ready = .true.

 if (n_boundary_particles > 0) then
    print *, 'Reconstructed boundary particle info:'
    print *, 'Boundary particles: ', n_boundary_particles
 endif

end subroutine reconstruct_boundary_info

!----------------------------------------------------------------
!+
!  Applies the pulsation to the boundary layers
!+
!----------------------------------------------------------------
subroutine apply_pulsation(time,xyzh,vxyzu,xyzmh_ptmass,vxyz_ptmass)
 use part, only:iTeff,iLum,iReff
 real, intent(in)    :: time,vxyz_ptmass(:,:)
 real, intent(inout) :: xyzh(:,:),vxyzu(:,:),xyzmh_ptmass(:,:)
 integer :: i
 real    :: osc,r_dot,x0(3),v0(3),x_hat(3)
 real    :: dr_nr,dv_nr,sterm(max_modes),cterm(max_modes)

 if (n_boundary_particles == 0) return

 x0 = xyzmh_ptmass(1:3,wind_emitting_sink)
 v0 = vxyz_ptmass(1:3,wind_emitting_sink)
 call get_radial_terms(time,osc,r_dot)
 call get_mode_terms(time,sterm,cterm)

 do i = 1,n_boundary_particles
    if (.not.is_live_boundary(i,xyzh(4,i))) cycle
    ! Radial unit vector from current position
    x_hat        = xyzh(1:3,i) - x0
    x_hat        = x_hat/norm2(x_hat)
    dr_nr        = 0.
    dv_nr        = 0.
    if (n_modes > 0) then
       dr_nr = dot_product(ylm_boundary(1:n_modes,i),sterm(1:n_modes))
       dv_nr = dot_product(ylm_boundary(1:n_modes,i),cterm(1:n_modes))
    endif
    xyzh(1:3,i)  = x0 + (r_boundary_equilibrium(i) + osc + dr_nr)*x_hat
    vxyzu(1:3,i) = v0 + (r_dot + dv_nr)*x_hat
 enddo


 if (update_L == 1) call get_lum(xyzmh_ptmass(iLum,wind_emitting_sink), xyzmh_ptmass(iTeff,wind_emitting_sink), &
                                 xyzmh_ptmass(iReff,wind_emitting_sink) + osc)

end subroutine apply_pulsation

!----------------------------------------------------------------
!+
!  Start-up phase 
!+
!----------------------------------------------------------------
subroutine get_amplitude_ramp(time,f,dfdt)
 real, intent(in)  :: time
 real, intent(out) :: f,dfdt
 real :: x

 if (ramp_time <= 0. .or. time >= ramp_time) then
    f    = 1.
    dfdt = 0.
 else
    x    = max(time,0.)/ramp_time
    f    = sin(0.5*pi*x)**2
    dfdt = 0.5*pi*sin(pi*x)/ramp_time
 endif

end subroutine get_amplitude_ramp

!----------------------------------------------------------------
!+
!  Radial piston displacement and its velocity r_dot = d(osc)/dt:
!
!    osc = dR [f sin(w t + phi0) + (1 - f) sin(phi0)]
!
!  with f the start-up ramp. At t=0 the piston is at dR sin(phi0),
!  as without a ramp, and the oscillation grows from there: for
!  phi0 = -pi/2 the star starts at its minimum radius, which stays
!  the bottom of the stroke while the top grows to r_eq + dR.
!+
!----------------------------------------------------------------
subroutine get_radial_terms(time,osc,r_dot)
 real, intent(in)  :: time
 real, intent(out) :: osc,r_dot
 real :: phase,f,dfdt

 call get_amplitude_ramp(time,f,dfdt)
 phase = omega_pulsation*time + phi0
 osc   = deltaR_osc*(f*sin(phase) + (1. - f)*sin(phi0))
 r_dot = f*piston_velocity*cos(phase) + dfdt*deltaR_osc*(sin(phase) - sin(phi0))

end subroutine get_radial_terms

!----------------------------------------------------------------
!+
!  Per-mode time factors. For stochastic modes sin(w t + phi) is
!  replaced by the mode signal x(t), a cubic Hermite interpolant of
!  the stored x and xdot. X and Xd are continuous across grid nodes,
!  and Xd = dX/dt, so that cterm = d(sterm)/dt also holds for them
!+
!----------------------------------------------------------------
subroutine get_mode_terms(time,sterm,cterm)
 real, intent(in)  :: time
 real, intent(out) :: sterm(max_modes),cterm(max_modes)
 integer :: k,j
 real    :: phase_k,f,dfdt,x,w,xx,xd

 sterm = 0.
 cterm = 0.
 call get_amplitude_ramp(time,f,dfdt)
 j = 0
 w = 0.
 if (n_stoch > 0) then
    if (time >= n_coh*dt_coh) call extend_coherence(time)
    x = max(time,0.)/dt_coh
    j = min(int(x),n_coh-1)
    w = x - j
 endif
 do k = 1,n_modes
    if (istoch(k) == 0) then
       phase_k  = mode_omega(k)*time + mode_phases(k)
       sterm(k) = f*mode_deltaR(k)*sin(phase_k)
       cterm(k) = f*mode_velocity(k)*cos(phase_k) + dfdt*mode_deltaR(k)*sin(phase_k)
    else
       call hermite_interp(w,dt_coh,coh_xv(:,istoch(k),j),coh_xv(:,istoch(k),j+1),xx,xd)
       sterm(k) = f*mode_deltaR(k)*xx
       cterm(k) = f*mode_deltaR(k)*xd + dfdt*mode_deltaR(k)*xx
    endif
 enddo

end subroutine get_mode_terms

!----------------------------------------------------------------
!+
!  Cubic Hermite interpolation between (x,xdot) at s=0 (v0) and
!  s=1 (v1), with s the fractional position in a step of length h:
!  value xx and its time derivative xd
!+
!----------------------------------------------------------------
pure subroutine hermite_interp(s,h,v0,v1,xx,xd)
 real, intent(in)  :: s,h,v0(2),v1(2)
 real, intent(out) :: xx,xd

 xx = (2.*s**3 - 3.*s**2 + 1.)*v0(1) + (-2.*s**3 + 3.*s**2)*v1(1) &
    + h*((s**3 - 2.*s**2 + s)*v0(2) + (s**3 - s**2)*v1(2))
 xd = ((6.*s**2 - 6.*s)*v0(1) + (-6.*s**2 + 6.*s)*v1(1))/h &
    + (3.*s**2 - 4.*s + 1.)*v0(2) + (3.*s**2 - 2.*s)*v1(2)

end subroutine hermite_interp

!----------------------------------------------------------------
!+
!  Set the coherence time of each mode and generate x_k, xdot_k for
!  the stochastic modes (tau_k > 0) from t=0 to beyond tmax_in. The
!  grid spacing depends only on the mode periods and coherence times.
!  Starts from the coherent values x = sin(phi_k), xdot = w_k cos(phi_k).
!+
!----------------------------------------------------------------
subroutine init_coherence(tmax_in)
 use physcon, only:days
 use units,   only:utime
 real, intent(in) :: tmax_in
 integer :: k
 real    :: period_k

 n_stoch  = 0
 istoch   = 0
 mode_tau = 0.
 dt_coh   = huge(dt_coh)
 do k = 1,n_modes
    period_k = 2.*pi/mode_omega(k)
    if (mode_tau_set(k)) then
       mode_tau(k) = mode_tau_days(k)*days/utime
    else
       mode_tau(k) = mode_tau_periods*period_k
    endif
    if (mode_tau(k) > 0.) then
       n_stoch   = n_stoch + 1
       istoch(k) = n_stoch
       dt_coh    = min(dt_coh,min(period_k,mode_tau(k))/50.)
    endif
 enddo
 if (allocated(coh_xv)) deallocate(coh_xv)
 n_coh = 0
 if (n_stoch == 0) return

 allocate(coh_xv(2,n_stoch,0:0))
 do k = 1,n_modes
    if (istoch(k) == 0) cycle
    coh_xv(1,istoch(k),0) = sin(mode_phases(k))
    coh_xv(2,istoch(k),0) = mode_omega(k)*cos(mode_phases(k))
 enddo
 seed1_coh = mode_seed
 seed2_coh = 123456789   ! as in ran2
 call extend_coherence(tmax_in)

end subroutine init_coherence

!----------------------------------------------------------------
!+
!  Extend x_k, xdot_k sequentially to beyond t_need. Each stochastic
!  mode is a damped oscillator driven by white noise:
!
!    x'' + 2 eta x' + w0^2 x = F(t),  <F(t)F(t')> = D delta(t-t')
!
!  with eta = 1/tau, wd = w_k, w0^2 = wd^2 + eta^2 and D = 2 eta w0^2,
!  so that <x^2> = 1/2 and the power spectrum is a Lorentzian at wd
!  with FWHM 1/(pi tau) in frequency. With z = (xdot + eta x) + i wd x,
!  z' = mu z + F with mu = -eta + i wd, and the exact update over dt is
!
!    z_{n+1} = exp(mu dt) z_n + xi,
!
!  where xi is complex Gaussian with <|xi|^2> = D (1 - exp(-2 eta dt))/(2 eta)
!  and <xi^2> = D (exp(2 mu dt) - 1)/(2 mu). Its real and imaginary
!  parts are drawn by Cholesky from g1, g2 ~ N(0,1), from the ran2
!  generator (Box-Muller); per grid step and mode, g1 then g2.
!  The generator state is kept, so extending
!  later gives the same values as generating further at once: the
!  series is identical on all MPI ranks and after a restart.
!+
!----------------------------------------------------------------
subroutine extend_coherence(t_need)
 use random,  only:get_random
 use io,      only:id,master
 use physcon, only:days
 use units,   only:utime
 real, intent(in) :: t_need
 real, allocatable :: tmp(:,:,:)
 integer :: n_old,j,k,ks,iunit
 real    :: rr,u2,dd,pw,nr,ni,a2,b2,req,imq,cuu,cvv,cuv,zr,zi,zr_new,zi_new
 real, dimension(max_modes) :: eta,wd,e1,c1,s1,l11,l21,l22

 n_old = n_coh
 n_coh = max(ceiling(1.1*max(t_need,0.)/dt_coh) + 10, n_old + 1)
 allocate(tmp(2,n_stoch,0:n_coh))
 tmp(:,:,0:n_old) = coh_xv
 call move_alloc(tmp,coh_xv)

 do k = 1,n_modes
    if (istoch(k) == 0) cycle
    ks      = istoch(k)
    eta(ks) = 1./mode_tau(k)
    wd(ks)  = mode_omega(k)
    dd      = 2.*eta(ks)*(wd(ks)**2 + eta(ks)**2)
    e1(ks)  = exp(-eta(ks)*dt_coh)
    c1(ks)  = cos(wd(ks)*dt_coh)
    s1(ks)  = sin(wd(ks)*dt_coh)
    pw      = (wd(ks)**2 + eta(ks)**2)*(1. - exp(-2.*eta(ks)*dt_coh))
    nr      = exp(-2.*eta(ks)*dt_coh)*cos(2.*wd(ks)*dt_coh) - 1.
    ni      = exp(-2.*eta(ks)*dt_coh)*sin(2.*wd(ks)*dt_coh)
    a2      = -2.*eta(ks)
    b2      = 2.*wd(ks)
    req     = dd*(nr*a2 + ni*b2)/(a2**2 + b2**2)
    imq     = dd*(ni*a2 - nr*b2)/(a2**2 + b2**2)
    cuu     = 0.5*(pw + req)
    cvv     = 0.5*(pw - req)
    cuv     = 0.5*imq
    l11(ks) = sqrt(cuu)
    l21(ks) = cuv/l11(ks)
    l22(ks) = sqrt(max(cvv - l21(ks)**2,0.))
 enddo
 do j = n_old+1,n_coh
    do ks = 1,n_stoch
       rr = sqrt(-2.*log(get_random(seed1_coh,seed2_coh)))
       u2 = get_random(seed1_coh,seed2_coh)
       zr = coh_xv(2,ks,j-1) + eta(ks)*coh_xv(1,ks,j-1)
       zi = wd(ks)*coh_xv(1,ks,j-1)
       zr_new = e1(ks)*(c1(ks)*zr - s1(ks)*zi) + l11(ks)*rr*cos(2.*pi*u2)
       zi_new = e1(ks)*(s1(ks)*zr + c1(ks)*zi) + l21(ks)*rr*cos(2.*pi*u2) + l22(ks)*rr*sin(2.*pi*u2)
       coh_xv(1,ks,j) = zi_new/wd(ks)
       coh_xv(2,ks,j) = zr_new - eta(ks)*coh_xv(1,ks,j)
    enddo
 enddo

 if (id /= master) return
 if (n_old == 0) then
    open(newunit=iunit,file='modes_coherence.dat',status='replace',action='write')
    write(iunit,"(a,100(1x,i0))") '# t [d], then x_k xdot_k/w_k for the stochastic modes k =', &
                                  pack([(k,k=1,n_modes)],istoch(1:n_modes) > 0)
    write(iunit,"(201(es23.15,1x))") 0.,(coh_xv(1,ks,0),coh_xv(2,ks,0)/wd(ks),ks=1,n_stoch)
 else
    open(newunit=iunit,file='modes_coherence.dat',status='old',position='append',action='write')
 endif
 do j = n_old+1,n_coh
    write(iunit,"(201(es23.15,1x))") j*dt_coh*utime/days,(coh_xv(1,ks,j),coh_xv(2,ks,j)/wd(ks),ks=1,n_stoch)
 enddo
 close(iunit)

end subroutine extend_coherence

!----------------------------------------------------------------
!+
!  Store Y_k(theta_i,phi_i) for every boundary particle and mode.
!+
!----------------------------------------------------------------
subroutine compute_boundary_ylm(xyzh,x0)
 real, intent(in) :: xyzh(:,:),x0(3)
 integer :: i,k
 real    :: x_hat(3)

 if (allocated(ylm_boundary)) deallocate(ylm_boundary)
 allocate(ylm_boundary(n_modes,n_boundary_particles))
 ylm_boundary = 0.
 do i = 1,n_boundary_particles
    if (.not.is_live_boundary(i,xyzh(4,i))) cycle
    x_hat = xyzh(1:3,i) - x0
    x_hat = x_hat/norm2(x_hat)
    do k = 1,n_modes
       ylm_boundary(k,i) = real_ylm(l_modes(k),m_modes(k),x_hat)
    enddo
 enddo

end subroutine compute_boundary_ylm

!----------------------------------------------------------------
!+
!  True if particle i is a boundary particle that has not been accreted
!+
!----------------------------------------------------------------
logical function is_live_boundary(i,hi)
 use part, only:iphase,iamtype,iboundary,isdead_or_accreted
 integer, intent(in) :: i
 real,    intent(in) :: hi

 is_live_boundary = (iamtype(iphase(i)) == iboundary .and. .not.isdead_or_accreted(hi))

end function is_live_boundary

!----------------------------------------------------------------
!+
!  Shift gas particles i1..i2 radially by the non-radial displacement
!  of the boundary in their direction
!+
!----------------------------------------------------------------
subroutine displace_nonradial(time,x0,i1,i2,xyzh,vxyzu,add_velocity)
 real,    intent(in)    :: time,x0(3)
 integer, intent(in)    :: i1,i2
 real,    intent(inout) :: xyzh(:,:),vxyzu(:,:)
 logical, intent(in)    :: add_velocity
 integer :: i,k
 real    :: x_hat(3),r,ylm,dr_nr,dv_nr,sterm(max_modes),cterm(max_modes)

 call get_mode_terms(time,sterm,cterm)
 do i = i1,i2
    x_hat = xyzh(1:3,i) - x0
    r     = norm2(x_hat)
    x_hat = x_hat/r
    dr_nr = 0.
    dv_nr = 0.
    do k = 1,n_modes
       ylm   = real_ylm(l_modes(k),m_modes(k),x_hat)
       dr_nr = dr_nr + ylm*sterm(k)
       dv_nr = dv_nr + ylm*cterm(k)
    enddo
    xyzh(1:3,i) = x0 + (r + dr_nr)*x_hat
    if (add_velocity) vxyzu(1:3,i) = vxyzu(1:3,i) + dv_nr*x_hat
 enddo

end subroutine displace_nonradial

!----------------------------------------------------------------
!+
!  Orthonormal real spherical harmonic Y_lm for a unit vector x_hat
!+
!----------------------------------------------------------------
real function real_ylm(l,m,x_hat)
 use mathfunc, only:legendre_associated
 integer, intent(in) :: l,m
 real,    intent(in) :: x_hat(3)
 integer :: i,ma
 real    :: plm(0:l),norm,phi

 ma = abs(m)
 call legendre_associated(l,ma,max(-1.,min(1.,x_hat(3))),plm)
 norm = (2.*l + 1.)/(4.*pi)
 do i = l-ma+1,l+ma
    norm = norm/i
 enddo
 norm = sqrt(norm)*(-1)**ma
 if (m == 0) then
    real_ylm = norm*plm(l)
 else
    phi = atan2(x_hat(2),x_hat(1))
    if (m > 0) then
       real_ylm = sqrt(2.)*norm*plm(l)*cos(ma*phi)
    else
       real_ylm = sqrt(2.)*norm*plm(l)*sin(ma*phi)
    endif
 endif

end function real_ylm

!----------------------------------------------------------------
!+
!  Placeholder function
!+
!----------------------------------------------------------------
subroutine update_injected_par
end subroutine update_injected_par

!----------------------------------------------------------------
!+
!  Get luminosity
!+
!----------------------------------------------------------------
subroutine get_lum(Lum,Teff,Reff)
 use physcon, only:steboltz
 use units,   only:udist,unit_luminosity
 real, intent(out) :: Lum
 real, intent(in)  :: Teff,Reff

 Lum = 4.*pi*steboltz*Teff**4*(Reff*udist)**2/unit_luminosity

end subroutine get_lum

!----------------------------------------------------------------
!+
!  Write mass-loss information to file for resume from dump
!+
!----------------------------------------------------------------
subroutine write_mass_loss_data()
 use io,      only:iprint
 use physcon, only:solarm,years
 use units,   only:umass,utime
 integer :: iunit,ierr

 open(newunit=iunit,file='mass_loss_rate.dat',status='replace',iostat=ierr)
 if (ierr /= 0) then
    write(iprint,*) 'Could not write mass_loss_rate.dat'
    return
 endif

 write(iunit,*) '# Mass-loss rate data for restart'
 write(iunit,*) r_max
 write(iunit,*) r_max
 write(iunit,*) mass_loss_rate_calculated
 write(iunit,*) mean_mass_loss_rate/(solarm/umass)/(utime/years)
 write(iunit,*) Mtotal
 write(iunit,*) particles_to_inject
 write(iunit,*) 0   ! number of per-interval rates: none, line kept so the file format is unchanged
 write(iunit,*) mass_of_gas_particle
 close(iunit)

 print *, ''
 write(iprint,*) 'Mass-loss rate data written to mass_loss_rate.dat'
 print *, ' '

end subroutine write_mass_loss_data

!----------------------------------------------------------------
!+
!  Read mass-loss information from file after resuming from dump
!+
!----------------------------------------------------------------
subroutine read_mass_loss_data()
 use io, only:iprint
 integer :: iunit,ierr

 open(newunit=iunit,file='mass_loss_rate.dat',status='old',iostat=ierr)
 if (ierr /= 0) return

 read(iunit,*)
 read(iunit,*,iostat=ierr) r_max
 read(iunit,*,iostat=ierr) r_max
 read(iunit,*,iostat=ierr) mass_loss_rate_calculated
 if (ierr /= 0) then
    close(iunit)
    return
 endif
 read(iunit,*,iostat=ierr) mean_mass_loss_rate
 read(iunit,*,iostat=ierr) Mtotal
 read(iunit,*,iostat=ierr) particles_to_inject
 read(iunit,*,iostat=ierr)   ! number of per-interval rates (older files list them below; not used)
 read(iunit,*,iostat=ierr) mass_of_gas_particle
 close(iunit)

 if (verbose == 1) then
    write(iprint,*) 'Mass-loss rate data read from mass_loss_rate.dat'
    write(iprint,*) ' Mean mass-loss rate          :', mean_mass_loss_rate
    write(iprint,*) ' Gas particle mass            :', mass_of_gas_particle
    write(iprint,*) ' Boundary particle mass       :', mass_of_gas_particle
    write(iprint,*) ' Particles to inject          :', particles_to_inject
 endif

end subroutine read_mass_loss_data

!----------------------------------------------------------------
!+
!  Use mass-period relation to estimate the pulsation period
!+
!----------------------------------------------------------------
subroutine calculate_period(M,R,pulsation_period_days)
 use physcon, only:solarm,solarr
 use units,   only:umass,udist
 real, intent(in)  :: M,R   ! code units
 real, intent(out) :: pulsation_period_days

 ! Ostlie & Cox (1986), M and R in solar units
 pulsation_period_days = 10.**(-1.92 - 0.73*log10(M*umass/solarm) + 1.86*log10(R*udist/solarr))
 print*,'Calculated pulsation period (days): ',pulsation_period_days

end subroutine calculate_period

!----------------------------------------------------------------
!+
!  Read the non-radial modes from a file with one mode per row
!+
!----------------------------------------------------------------
subroutine read_mode_file(filename,nerr)
 character(len=*), intent(in)    :: filename
 integer,          intent(inout) :: nerr
 character(len=256) :: line
 character(len=16)  :: extra
 integer :: iunit,ierr,iline,ic,l,m,nerr_in
 real    :: amp,period,phase,tau
 logical :: tau_set

 nerr_in = nerr
 n_modes = 0
 open(newunit=iunit,file=trim(filename),status='old',action='read',iostat=ierr)
 if (ierr /= 0) then
    print "(a)", ' ERROR: cannot open mode_file '//trim(filename)
    nerr = nerr + 1
    return
 endif
 iline = 0
 do
    read(iunit,'(a)',iostat=ierr) line
    if (ierr /= 0) exit
    iline = iline + 1
    ic = index(line,'#')
    if (ic > 0) line(ic:) = ' '
    if (len_trim(line) == 0) cycle
    read(line,*,iostat=ierr) l,m,amp,period,phase
    if (ierr /= 0) then
       print "(a,i0,a)", ' ERROR: '//trim(filename)//' line ',iline, &
                         ': cannot read 5 values (integers l m, then amplitude period phase)'
       nerr = nerr + 1
       cycle
    endif
    read(line,*,iostat=ierr) l,m,amp,period,phase,extra
    tau_set = (ierr == 0)
    tau     = 0.
    if (tau_set) then
       read(line,*,iostat=ierr) l,m,amp,period,phase,tau,extra
       if (ierr == 0) then
          print "(a,i0,a)", ' ERROR: '//trim(filename)//' line ',iline,': more than 6 columns'
          nerr = nerr + 1
          cycle
       endif
       read(line,*,iostat=ierr) l,m,amp,period,phase,tau
       if (ierr /= 0) then
          print "(a,i0,a)", ' ERROR: '//trim(filename)//' line ',iline,': cannot read column 6 (tau)'
          nerr = nerr + 1
          cycle
       endif
    endif
    if (l < 0 .or. abs(m) > l) then
       print "(a,i0,a,i0,a,i0,a)", ' ERROR: '//trim(filename)//' line ',iline,': l=',l,', m=',m,'; need l >= 0 and |m| <= l'
       nerr = nerr + 1
       cycle
    endif
    if (amp < 0.) then
       print "(a,i0,a)", ' ERROR: '//trim(filename)//' line ',iline,': negative amplitude'
       nerr = nerr + 1
       cycle
    endif
    if (n_modes >= max_modes) then
       print "(a,i0,a)", ' ERROR: '//trim(filename)//' has more than ',max_modes,' modes'
       nerr = nerr + 1
       exit
    endif
    n_modes = n_modes + 1
    l_modes(n_modes)          = l
    m_modes(n_modes)          = m
    mode_amplitudes(n_modes)  = amp
    mode_period_days(n_modes) = period
    mode_phases(n_modes)      = phase
    mode_tau_days(n_modes)    = tau
    mode_tau_set(n_modes)     = tau_set
 enddo
 close(iunit)
 if (n_modes == 0 .and. nerr == nerr_in) then
    print "(a)", ' ERROR: no modes found in mode_file '//trim(filename)
    nerr = nerr + 1
 endif

end subroutine read_mode_file

!----------------------------------------------------------------
!+
!  Write options to .in file
!+
!----------------------------------------------------------------
subroutine write_options_inject(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 call write_inopt(iboundary_spheres,     'iboundary_spheres', 'number of boundary spheres (piston layers)',iunit)
 call write_inopt(min_mass_fraction,     'min_mass_fraction', 'minimum mass fraction per shell',iunit)
 call write_inopt(rho_power_in,          'rho_power',         'density profile exponent: rho ~ r^(-rho_power)',iunit)
 call write_inopt(r_min_on_rstar,        'r_min_on_rstar',    'gas atmosphere inner radius as fraction of R_star',iunit)
 call write_inopt(rho_inner,             'rho_inner',         'inner boundary density at r_min (cgs)',iunit)
 call write_inopt(iwind,                 'iwind',             'wind type: 1=prescribed, 2=period from mass-radius relation',iunit)
 call write_inopt(pulsation_period_days, 'pulsation_period',  'pulsation period (days)',iunit)
 call write_inopt(piston_velocity_km_s,  'piston_velocity',   'piston velocity amplitude (km/s)',iunit)
 call write_inopt(phi0,                  'phi0',              'initial phase offset (radians)',iunit)
 call write_inopt(ramp_periods,          'ramp_periods',      'periods to ramp up the pulsation amplitude (0=off)',iunit)
 call write_inopt(wss,                   'wss',               'radial/tangential spacing ratio (best = 1.0)',iunit)
 call write_inopt(save_period,           'save_period',       'wether to save dumps as fraction of period (0=off, 1=on)',iunit)
 call write_inopt(dumps_p_period,        'dumps_p_period',    'number of dumps per period (if save_period = 1)',iunit)
 call write_inopt(reinject_enabled,      'reinject_enabled',  'enable dynamic reinjection (0=off, 1=on)',iunit)
 call write_inopt(n_inject_period,       'n_inject_period',   'period between reinjections (periods)',iunit)
 call write_inopt(mass_loss_start,       'mass_loss_start',   'start time for mass-loss calculation (periods)',iunit)
 call write_inopt(mass_loss_end,         'mass_loss_end',     'end time for mass-loss calculation (periods)',iunit)
 call write_inopt(use_file_mdot,         'use_file_mdot',     'skip measurement phase (0=off, 1=on)',iunit)
 call write_inopt(update_L,              'update_L',          'update luminosity with pulsation (0=off, 1=on)',iunit)
 call write_inopt(verbose,               'verbose',           'enable verbose output (0=off, 1=on)',iunit)
 call write_inopt(nonradial_modes,       'nonradial_modes',   'non-radial pulsation modes from mode_file (0=off, 1=on)',iunit)
 if (nonradial_modes == 1) call write_inopt(mode_file,'mode_file', &
                                            'file with the modes (columns: l m amplitude period phase [tau])',iunit)
 if (nonradial_modes == 1) call write_inopt(mode_normalisation,'mode_normalisation', &
    'mode amplitude normalisation (0=orthonormal Ylm, 1=rms: A=1 has the rms of the radial term)',iunit)
 if (nonradial_modes == 1) call write_inopt(mode_tau_periods,'mode_tau_periods', &
    'mode coherence time (mode periods) if not in mode_file (0=coherent)',iunit)
 if (nonradial_modes == 1) call write_inopt(mode_seed,'mode_seed','random seed for the stochastic mode amplitudes',iunit)

end subroutine write_options_inject

!----------------------------------------------------------------
!+
!  Read options from .in file
!+
!----------------------------------------------------------------
subroutine read_options_inject(db,nerr)
 use infile_utils, only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr

 call read_inopt(iboundary_spheres,     'iboundary_spheres', db,errcount=nerr,min=0)
 call read_inopt(min_mass_fraction,     'min_mass_fraction', db,errcount=nerr,min=0.)
 call read_inopt(rho_power_in,          'rho_power',         db,errcount=nerr,min=epsilon(rho_power_in))
 call read_inopt(r_min_on_rstar,        'r_min_on_rstar',    db,errcount=nerr,min=epsilon(r_min_on_rstar),max=2.)
 if (r_min_on_rstar >= 2.) call fatal(label,'r_min_on_rstar must be in (0,2)')
 call read_inopt(rho_inner,             'rho_inner',         db,errcount=nerr,min=epsilon(rho_inner))
 call read_inopt(iwind,                 'iwind',             db,errcount=nerr,min=1,max=2)
 call read_inopt(pulsation_period_days, 'pulsation_period',  db,errcount=nerr,min=0.)
 call read_inopt(piston_velocity_km_s,  'piston_velocity',   db,errcount=nerr,min=0.)
 call read_inopt(phi0,                  'phi0',              db,errcount=nerr,min=-pi,max=pi)
 call read_inopt(ramp_periods,          'ramp_periods',      db,errcount=nerr,min=0.,default=0.)
 call read_inopt(wss,                   'wss',               db,errcount=nerr,min=epsilon(wss),max=10.)
 call read_inopt(save_period,           'save_period',       db,errcount=nerr,min=0,max=1)
 call read_inopt(dumps_p_period,        'dumps_p_period',    db,errcount=nerr,min=0)
 call read_inopt(reinject_enabled,      'reinject_enabled',  db,errcount=nerr,min=0,max=1)
 call read_inopt(n_inject_period,       'n_inject_period',   db,errcount=nerr,min=1)
 call read_inopt(mass_loss_start,       'mass_loss_start',   db,errcount=nerr,min=0.)
 call read_inopt(mass_loss_end,         'mass_loss_end',     db,errcount=nerr,min=epsilon(mass_loss_end))
 call read_inopt(use_file_mdot,         'use_file_mdot',     db,errcount=nerr,min=0,max=1)
 call read_inopt(update_L,              'update_L',          db,errcount=nerr,min=0,max=1)
 call read_inopt(verbose,               'verbose',           db,errcount=nerr,min=0,max=1)
 call read_inopt(nonradial_modes,       'nonradial_modes',   db,errcount=nerr,min=0,max=1,default=0)
 n_modes = 0
 if (nonradial_modes == 1) then
    call read_inopt(mode_file,'mode_file',db,errcount=nerr)
    call read_inopt(mode_normalisation,'mode_normalisation',db,errcount=nerr,min=0,max=1,default=0)
    call read_inopt(mode_tau_periods,'mode_tau_periods',db,errcount=nerr,min=0.,default=0.)
    call read_inopt(mode_seed,'mode_seed',db,errcount=nerr,min=1,default=1)
    call read_mode_file(mode_file,nerr)
 endif

end subroutine read_options_inject

end module inject
