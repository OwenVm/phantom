!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ptmass_radiation
!
! Implementation of radiation from sink particles
!   Contains routines to compute dust temperature assuming radiative equilibrium
!   Also routine to compute radiative acceleration based on sink particle luminosity
!
! :References: Bladh & Hoefner (2012), A&A 546, A76
!
! :Owner: Lionel Siess
!
! :Runtime parameters:
!   - beta_vgrad : *characterize the steepness of the velocity gradient of the wind profile*
!   - tdust_exp  : *exponent of the dust temperature profile*
!   - tdust_p    : *power-law index p of the dust absorption efficiency (Q_abs ~ lambda^-p)*
!
! :Dependencies: dim, dust_formation, infile_utils, io, part, physcon,
!   raytracer, units
!
 implicit none
 integer, public  :: isink_radiation = 0
 integer, public  :: iget_tdust      = 0
 integer, public  :: iray_resolution = -1
 real,    public  :: tdust_exp       = 0.5
 real,    public  :: tdust_p         = 1.
 real,    public  :: beta_vgrad      = 0.8
 real,    public  :: alpha_eq        = 0.5
 real,    public  :: beta_eq         = 0.5
 real,    public  :: gamma_eq        = 0.5

 public :: get_rad_accel_from_ptmass,calc_alpha
 public :: read_options_ptmass_radiation,write_options_ptmass_radiation
 public :: get_dust_temperature,get_stellar_radius,get_Teff,get_dust_temperature_from_ptmass
 public :: init_radiation_ptmass
 public :: interp_tau_profile

 private
 ! 1D wind profile of (r [cm], tau_lucy, tau), used by the combination approximation (iget_tdust=5)
 real, allocatable, public :: rtau(:,:)
 ! true if rtau is the spherical average of the ray-traced depths instead of a 1D wind solution
 logical :: rtau_is_average = .false.

 character(len=*), parameter :: label = 'ptmass_radiation'

contains
!-----------------------------------------------------------------------
!+
!  Initialisation (if needed)
!+
!-----------------------------------------------------------------------
subroutine init_radiation_ptmass(ierr)

 integer, intent(out) :: ierr
 ierr = 0

end subroutine init_radiation_ptmass

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration from ALL sink particles
!+
!-----------------------------------------------------------------------
subroutine get_rad_accel_from_ptmass (nptmass,npart,i,xi,yi,zi,xyzmh_ptmass,fextx,fexty,fextz,tau,fsink_old,extrapfac)
 use part,    only:ilum,iseed_sink,iReff,ivwind,iwalpha
 use dim,     only:inject_parts
 integer, intent(in)    :: nptmass,npart,i
 real,    intent(in)    :: xi,yi,zi
 real,    intent(in)    :: xyzmh_ptmass(:,:)
 real,    intent(inout) :: fextx,fexty,fextz
 real,    intent(in), optional :: tau(:)
 real,    intent(in), optional :: fsink_old(:,:)
 real,    intent(in), optional :: extrapfac
 real                    :: dx,dy,dz,Mstar,Lstar,vwind,rstar,alpha_rad
 integer                 :: j
 logical                 :: extrap

 if (present(fsink_old)) then
    extrap = .true.
 else
    extrap = .false.
 endif

 do j=1,nptmass
    ! for the beta velocity profile, only compute the the radiative acceleration from the star the particle was emitted by
    if (isink_radiation == 4 .and. inject_parts) then
       if (iseed_sink(i) /= j) cycle
    endif
    if (xyzmh_ptmass(4,j) < 0.) cycle
    Mstar  = xyzmh_ptmass(4,j)
    Lstar  = xyzmh_ptmass(ilum,j)
    Rstar  = xyzmh_ptmass(iReff,j)
    vwind  = xyzmh_ptmass(ivwind,j)
    alpha_rad = xyzmh_ptmass(iwalpha,j)
    !compute radiative acceleration if sink particle is assigned a non-zero luminosity
    if (Lstar > 0.d0) then
       if (extrap) then
          ! separation from the extrapolated sink position, as in get_accel_sink_gas
          dx = xi - (xyzmh_ptmass(1,j) + extrapfac*fsink_old(1,j))
          dy = yi - (xyzmh_ptmass(2,j) + extrapfac*fsink_old(2,j))
          dz = zi - (xyzmh_ptmass(3,j) + extrapfac*fsink_old(3,j))
       else
          dx = xi - xyzmh_ptmass(1,j)
          dy = yi - xyzmh_ptmass(2,j)
          dz = zi - xyzmh_ptmass(3,j)
       endif
       call calc_rad_accel_from_ptmass(npart,i,dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad,fextx,fexty,fextz,tau)
    endif
 enddo

end subroutine get_rad_accel_from_ptmass

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration on all particles
!+
!-----------------------------------------------------------------------
subroutine calc_rad_accel_from_ptmass(npart,i,dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad,fextx,fexty,fextz,tau)
 use part,  only:dust_temp,nucleation,idkappa,idalpha,alpha_rad_part=>alpha_rad
 use dim,   only:do_nucleation,itau_alloc,itauL_alloc
 use dust_formation, only:calc_kappa_bowen
 integer, intent(in)    :: npart,i
 real,    intent(in)    :: dx,dy,dz,Lstar,Mstar,rstar,vwind,alpha_rad
 real,    intent(inout) :: fextx,fexty,fextz
 real,    intent(in), optional :: tau(:)
 real                             :: r,ax,ay,az,alpha,kappa

 r = sqrt(dx**2 + dy**2 + dz**2)
 if (do_nucleation) then
    if (itau_alloc == 1) then
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               nucleation(idkappa,i),alpha_rad,ax,ay,az,nucleation(idalpha,i),tau(i))
    else
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               nucleation(idkappa,i),alpha_rad,ax,ay,az,nucleation(idalpha,i))
    endif
 else
    kappa = calc_kappa_bowen(dust_temp(i))
    if (itau_alloc == 1) then
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               kappa,alpha_rad,ax,ay,az,alpha,tau(i))
    else
       call get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
               kappa,alpha_rad,ax,ay,az,alpha)
    endif
    if (itau_alloc == 1 .and. itauL_alloc == 1) alpha_rad_part(i) = alpha
 endif
 fextx = fextx + ax
 fexty = fexty + ay
 fextz = fextz + az

end subroutine calc_rad_accel_from_ptmass

!-----------------------------------------------------------------------
!
!  compute alpha to get a beta-velocity law (Müller & Vink 2008)
!
!-----------------------------------------------------------------------
subroutine calc_alpha(r,Mstar,rstar,vwind,alpha,dalpha_dr)
! Mstar,vwind,rstar in code units
 use io,  only:fatal
 use units,  only:unit_velocity
 real, intent(in)  :: r,Mstar,vwind,rstar
 real, intent(out) :: alpha,dalpha_dr
 real :: g0

 if (abs(vwind) < tiny(0.) .or. Rstar > r) then
    alpha = 0.
    dalpha_dr = 0.
    return
 endif

 call get_radiative_g0(mstar,vwind,g0)

 if (g0 < 0.) then
    print *,'mass=',mstar,', v=',vwind*unit_velocity/1e5,', g0=',g0
    call fatal(label,'beta-velocity law factor g0 interpolation impossible, need to manually fix g0')
 endif

 alpha = g0 * (1.-Rstar/r)**(2.*beta_vgrad - 1.)
 dalpha_dr = alpha*(2.*beta_vgrad-1.)/(1.000000000001-Rstar/r)*Rstar/r**2

end subroutine calc_alpha

!-----------------------------------------------------------------------
!
!  compute g0, the radiative acceleration given by the CAK theory
! under development
!-----------------------------------------------------------------------
subroutine get_radiative_g0(mstar,vwind,g0)
 use units,   only:umass,unit_velocity
 use physcon, only:km,solarm
 real, intent(in)  :: mstar,vwind
 real, intent(out) :: g0
 real :: mstar_msun,vwind_kms

 g0 = -1.
 mstar_msun = mstar*umass/solarm
! vwind is the terminal wind velocity, not the injection velocity
 vwind_kms = vwind*unit_velocity/km
 if (nint(mstar_msun) == 30) then
    if (abs(vwind_kms-2500.) < 10.) g0 = 10.99
    if (abs(vwind_kms-2000.) < 10.) g0 = 7.60
 elseif (nint(mstar_msun) == 20) then
    if (abs(vwind_kms-1000.) < 10.) g0 = 3.79
    if (abs(vwind_kms-2000.) < 10.) g0 = 10.20
    if (abs(vwind_kms-2500.) < 10.) g0 = 15.70
    if (abs(vwind_kms-5000.) < 10.) g0 = 55.88
 endif

end subroutine get_radiative_g0

!-----------------------------------------------------------------------
!+
!  compute radiative acceleration from a SINGLE sink particle
!  based on sink particle luminosity and computed opacities / column depth
!+
!-----------------------------------------------------------------------
subroutine get_radiative_acceleration_from_star(r,dx,dy,dz,Mstar,Lstar,rstar,vwind,&
     kappa,alpha_rad,ax,ay,az,alpha,tau_in)
 use units,          only:umass,unit_luminosity
 use dust_formation, only:calc_Eddington_factor
 real, intent(in)  :: r,dx,dy,dz,Mstar,Lstar,rstar,vwind,kappa,alpha_rad
 real, intent(out) :: ax,ay,az,alpha
 real, intent(in), optional :: tau_in
 real :: fac,tau,dalpha_dr
 real :: Mstar_cgs,Lstar_cgs
 real :: tau_lucy1D,tau_1D

 if (present(tau_in)) then
    if (iget_tdust == 5) then
       ! in the combination approximation only the non spherically symmetric part gets attenuated
       tau_lucy1D = 0.
       tau_1D     = tau_in
       call interp_tau_profile(r,tau_lucy1D,tau_1D)
       tau = gamma_eq*(tau_in - tau_1D)
    else
       tau = tau_in
    endif
 else
    tau = 0.
 endif
 select case (isink_radiation)
 case (1)
    ! alpha wind
    alpha = alpha_rad
 case (2)
    ! radiation pressure on dust
    Mstar_cgs = Mstar*umass; Lstar_cgs = Lstar*unit_luminosity
    alpha = calc_Eddington_factor(Mstar_cgs, Lstar_cgs, kappa, tau)
 case (3)
    ! radiation pressure on dust + alpha_rad (=1+2)
    Mstar_cgs = Mstar*umass; Lstar_cgs = Lstar*unit_luminosity
    alpha = calc_Eddington_factor(Mstar_cgs, Lstar_cgs, kappa, tau) + alpha_rad
 case (4)
    ! beta-velocity law
    call calc_alpha(r,Mstar,rstar,vwind,alpha,dalpha_dr)
 case default
    ! no radiation pressure
    alpha = 0.
 end select
 fac = alpha*Mstar/r**3
 ax = fac*dx
 ay = fac*dy
 az = fac*dz
end subroutine get_radiative_acceleration_from_star

!-----------------------------------------------------------------------
!+
!  compute dust temperature by performing simplistic ray tracing from sink particles
!  through the gas, or by simpler approximations
!+
!-----------------------------------------------------------------------
subroutine get_dust_temperature(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp)
 use part,      only:tau,tau_lucy,column_density,ikappa,nucleation,rho
 use raytracer, only:get_all_integrands
 use dust_formation, only:calc_kappa_bowen,idust_opacity
 use dim,       only:itau_alloc,itauL_alloc,icolumn_alloc
 integer, intent(in)  :: nptmass,npart
 real,    intent(in)  :: xyzh(:,:),xyzmh_ptmass(:,:),eos_vars(:,:)
 real,    intent(out) :: dust_temp(:)
 logical :: type(3)

 ! integrands to compute in the ray tracing: tau, tau_lucy, column density
 type = (/ itau_alloc == 1, itauL_alloc == 1, icolumn_alloc == 1 /)

 !
 ! compute dust temperature based on previous value of tau or tau_lucy
 !
 if (iget_tdust == 5) then
    ! calculate the dust temperature using the values of tau and tau_Lucy from the last timestep
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau,tau_lucy=tau_lucy)
 elseif (iget_tdust == 4) then
    ! calculate the dust temperature using the value of tau_Lucy from the last timestep
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau_lucy=tau_lucy)
 elseif (iget_tdust == 3) then
    ! calculate the dust temperature using attenuation of stellar flux (exp(-tau)) with the "standard" tau from the last timestep.
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau)
 else
    ! other case : T(r) relation, Flux dilution or Tdust = Tgas
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp)
 endif
 !
 ! do ray tracing to get optical depth : calculate new tau, tau_lucy
 !
 if (any(type)) then
    ! update tau, tau_Lucy and column density simultaneously
    if (idust_opacity == 2) then
       call get_all_integrands(npart, nptmass, xyzmh_ptmass, xyzh, rho, nucleation(:,ikappa),&
                               iray_resolution, tau, tau_lucy, column_density, type)
    else
       call get_all_integrands(npart, nptmass, xyzmh_ptmass, xyzh, rho, calc_kappa_bowen(dust_temp(1:npart)),&
                               iray_resolution, tau, tau_lucy, column_density, type)
    endif
 endif
 if (iget_tdust == 5) call update_tau_profile(npart,xyzh,xyzmh_ptmass(1:3,1),tau,tau_lucy)
 !
 ! update Tdust with new optical depth. This step gives more consistency but may not be needed. To be checked
 !
 if (iget_tdust == 5) then
    ! update dust temperature with new tau and tau_Lucy
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau,tau_lucy=tau_lucy)
 elseif (iget_tdust == 4) then
    ! update dust temperature with new tau_Lucy
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau_lucy=tau_lucy)
 elseif (iget_tdust == 3) then
    ! update dust temperature using new tau
    call get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau=tau)
 endif

end subroutine get_dust_temperature

!-----------------------------------------------------------------------
!+
!  compute dust temperature once the optical depth is known
!+
!-----------------------------------------------------------------------
subroutine get_dust_temperature_from_ptmass(npart,xyzh,eos_vars,nptmass,xyzmh_ptmass,dust_temp,tau,tau_lucy)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 use part,    only:isdead_or_accreted,iLum,iTeff,itemp,igas,massoftype,rhoh
 use units,   only:unit_density
 integer, intent(in)  :: nptmass,npart
 real,    intent(in)  :: xyzh(:,:),xyzmh_ptmass(:,:),eos_vars(:,:)
 real,    intent(out) :: dust_temp(:)
 real,    intent(inout), optional :: tau(:), tau_lucy(:)
 real                    :: r,L_star,T_star,R_star,xa,ya,za
 real                    :: tau_lucy1D,tau_1D,rho,dlnrho
 integer                 :: i,j

 !
 ! sanity check, return zero if no sink particles or dust flag is off
 !
 if (nptmass < 1) then
    dust_temp = 0.
    return
 endif

 !property of the sink particle
 j = 1
 T_star = xyzmh_ptmass(iTeff,j)
 L_star = xyzmh_ptmass(iLum,j)
 R_star = get_stellar_radius(xyzmh_ptmass(:,j))
 xa = xyzmh_ptmass(1,j)
 ya = xyzmh_ptmass(2,j)
 za = xyzmh_ptmass(3,j)
 select case (iget_tdust)
 case (1)
    ! simple T(r) relation
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          dust_temp(i) = T_star*(R_star/r)**tdust_exp
       endif
    enddo
    !$omp end parallel do
 case(2)
    ! Flux dilution without attenuation
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r > R_star) dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case(3)
    ! Flux dilution with attenuation (exp(-tau))
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp,tau) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r > R_star) dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2))*exp(-tau(i)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case(4)
    ! Lucy approximation for Tdust
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_exp,tau_lucy) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r  <  R_star) r = R_star
          if (ieee_is_nan(tau_lucy(i))) tau_lucy(i) = 2./3.
          dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2)+3./2.*tau_lucy(i)))**(1./4.)
       endif
    enddo
    !$omp end parallel do
 case(5)
    ! Combination approximation for Tdust: 1D Lucy profile + fraction of the 3D deviations of tau_Lucy and tau
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tau,tau_lucy,alpha_eq,beta_eq) &
    !$omp shared(massoftype,unit_density,eos_vars) &
    !$omp private(i,r,tau_lucy1D,tau_1D,rho,dlnrho)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r  <  R_star) r = R_star
          if (ieee_is_nan(tau_lucy(i))) tau_lucy(i) = 2./3.
          tau_lucy1D = tau_lucy(i)
          tau_1D     = tau(i)
          call interp_tau_profile(r,tau_lucy1D,tau_1D)
          dust_temp(i) = T_star * (.5*(1.-sqrt(1.-(R_star/r)**2)+ &
                          3./2.*(tau_lucy1D+alpha_eq*(tau_lucy(i)-tau_lucy1D))) &
                                                     *exp(-beta_eq*(tau(i)-tau_1D)))**(1./4.)
          ! at high density (rho > 1e-12 g/cm^3), Tdust smoothly tends to Tgas
          rho = rhoh(xyzh(4,i), massoftype(igas)) * unit_density
          dlnrho = (1e-12-rho)/1e-13
          if (dlnrho < 50.) then
             dust_temp(i) = (eos_vars(itemp,i)-dust_temp(i))/(1.0 + exp(dlnrho)) + dust_temp(i)
          endif
       endif
    enddo
    !$omp end parallel do
 case(6)
    ! Bladh & Hoefner (2012) power law, Tdust = Tstar*(Rstar/(2r))**(2/(4+p))
    !$omp parallel  do default(none) &
    !$omp shared(npart,xa,ya,za,R_star,T_star,xyzh,dust_temp,tdust_p) &
    !$omp private(i,r)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          r = sqrt((xyzh(1,i)-xa)**2 + (xyzh(2,i)-ya)**2 + (xyzh(3,i)-za)**2)
          if (r  <  R_star) r = R_star
          dust_temp(i) = T_star*(.5*R_star/r)**(2./(4.+tdust_p))
       endif
    enddo
    !$omp end parallel do
 case default
    ! sets Tdust = Tgas
    !$omp parallel do default(none) &
    !$omp shared(npart,xyzh,eos_vars,dust_temp) &
    !$omp private(i)
    do i=1,npart
       if (.not.isdead_or_accreted(xyzh(4,i))) then
          dust_temp(i) = eos_vars(itemp,i)
       endif
    enddo
    !$omp end parallel do
 end select

end subroutine get_dust_temperature_from_ptmass

!-----------------------------------------------------------------------
!+
!  write options to input file
!+
!-----------------------------------------------------------------------
subroutine write_options_ptmass_radiation(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# options controlling radiation pressure from sink particles'
 call write_inopt(isink_radiation,'isink_radiation', &
                  'sink radiation pressure method (0=off,1=alpha,2=dust,3=alpha+dust,4=alpha profile)',iunit)
 if (isink_radiation == 2 .or. isink_radiation == 3) then
    call write_inopt(iget_tdust,'iget_tdust',&
                     'dust temperature (0:Tdust=Tgas 1:T(r) 2:Flux dilution 3:Attenuation 4:Lucy 5:Combination 6:Bladh2012)',&
                     iunit)
    if (iget_tdust /= 2 .and. iget_tdust /= 6) call write_inopt(iray_resolution,&
                                   'iray_resolution','set the number of rays to 12*4**iray_resolution (deactivated if <0)',iunit)
 endif
 if (isink_radiation == 4) then
    call write_inopt(beta_vgrad,'beta_vgrad','characterize the steepness of the velocity gradient of the wind profile', iunit)
 endif
 if (iget_tdust == 1) then
    call write_inopt(tdust_exp,'tdust_exp','exponent of the dust temperature profile',iunit)
 elseif (iget_tdust == 5) then
    call write_inopt(alpha_eq,'alpha_eq',&
         'fraction of the 3D Lucy optical depth that is accounted for in the dust temperature (between 0 and 1)',iunit)
    call write_inopt(beta_eq,'beta_eq',&
         'fraction of the 3D optical depth that is accounted for in the dust temperature (between 0 and 1)',iunit)
    call write_inopt(gamma_eq,'gamma_eq',&
         'fraction of the 3D optical depth that is accounted for in the radiation acceleration (between 0 and 1)',iunit)
 elseif (iget_tdust == 6) then
    call write_inopt(tdust_p,'tdust_p','power-law index p of the dust absorption efficiency (Q_abs ~ lambda^-p)',iunit)
 endif

end subroutine write_options_ptmass_radiation

!-----------------------------------------------------------------------
!+
!  read options from input file
!+
!-----------------------------------------------------------------------
subroutine read_options_ptmass_radiation(db,nerr)
 use dim,            only:itau_alloc,itauL_alloc
 use infile_utils,   only:inopts,read_inopt
 type(inopts), intent(inout) :: db(:)
 integer,      intent(inout) :: nerr
 character(len=*), parameter :: label = 'read_infile'

 call read_inopt(isink_radiation,'isink_radiation',db,errcount=nerr,min=0,max=4)
 if (isink_radiation == 2 .or. isink_radiation == 3) then
    call read_inopt(iget_tdust,'iget_tdust',db,errcount=nerr,min=0,max=6)
    if (iget_tdust /= 2 .and. iget_tdust /= 6) call read_inopt(iray_resolution,'iray_resolution',db,errcount=nerr,min=-1)
    if (iray_resolution >= 0) itau_alloc = 1
    if (iget_tdust == 4) itauL_alloc = 1
 endif
 if (iget_tdust == 1) then
    call read_inopt(tdust_exp,'tdust_exp',db,errcount=nerr,min=0.)
 elseif (iget_tdust == 5) then
    call read_inopt(alpha_eq,'alpha_eq',db,errcount=nerr,min=0.,max=1.)
    call read_inopt(beta_eq,'beta_eq',db,errcount=nerr,min=0.,max=1.)
    call read_inopt(gamma_eq,'gamma_eq',db,errcount=nerr,min=0.,max=1.)
 elseif (iget_tdust == 6) then
    call read_inopt(tdust_p,'tdust_p',db,errcount=nerr,min=-3.9)
 endif
 if (isink_radiation == 4) then
    call read_inopt(beta_vgrad,'beta_vgrad',db,errcount=nerr,min=0.5,max=2.)
 endif

 !when Lucy is activated, no need to calculate optical depth
 if (iget_tdust == 4) itauL_alloc = 1
 if (iget_tdust == 3) itau_alloc  = 1
 if (iget_tdust == 4) itau_alloc  = 0
 if (iget_tdust == 5) then
    itau_alloc  = 1
    itauL_alloc = 1
 endif

end subroutine read_options_ptmass_radiation

!-----------------------------------------------------------------------
!+
!  stellar (photospheric) radius of a sink in code units, from
!  L = 4 pi sigma R^2 Teff^4. This can be smaller than the effective
!  radius iReff, which is where the wind is injected. If L or Teff
!  is not set, the effective radius is returned
!+
!-----------------------------------------------------------------------
real function get_stellar_radius(xyzmh_ptmassi) result(Rstar)
 use part,    only:ilum,iTeff,iReff
 use physcon, only:pi,steboltz
 use units,   only:udist,unit_luminosity
 real, intent(in) :: xyzmh_ptmassi(:)
 real :: Lstar,Teff

 Lstar = xyzmh_ptmassi(ilum)
 Teff  = xyzmh_ptmassi(iTeff)
 if (Lstar > 0. .and. Teff > 0.) then
    Rstar = real(sqrt(Lstar*unit_luminosity/(4.*pi*steboltz*Teff**4))/udist)
 else
    Rstar = xyzmh_ptmassi(iReff)
 endif

end function get_stellar_radius

!-----------------------------------------------------------------------
!+
!  effective temperature (K) from luminosity (Lsun) and radius (au)
!+
!-----------------------------------------------------------------------
real function get_Teff(lum_lsun,reff_au)
 use physcon, only:au,steboltz,solarl,pi
 real, intent(in) :: lum_lsun,reff_au

 get_Teff = real((lum_lsun*solarl/(4.*pi*steboltz*(reff_au*au)**2))**0.25)

end function get_Teff

!-----------------------------------------------------------------------
!+
!  interpolate tau_lucy and tau from the 1D profile at radius r (code units)
!  tau_lucy and tau are returned unchanged if there is no profile yet
!+
!-----------------------------------------------------------------------
subroutine interp_tau_profile(r,tau_lucy,tau)
 use table_utils, only:find_nearest_index_binary,interp_1d
 use units,       only:udist
 real, intent(in)    :: r
 real, intent(inout) :: tau_lucy,tau
 real    :: r_cgs
 integer :: indx

 if (.not.allocated(rtau)) return
 r_cgs = r*udist
 if (rtau_is_average) r_cgs = min(max(r_cgs,rtau(1,1)),rtau(1,size(rtau,2)))
 call find_nearest_index_binary(rtau(1,:),r_cgs,indx)
 tau_lucy = interp_1d(r_cgs,rtau(1,indx),rtau(1,indx+1),rtau(2,indx),rtau(2,indx+1))
 tau      = interp_1d(r_cgs,rtau(1,indx),rtau(1,indx+1),rtau(3,indx),rtau(3,indx+1))

end subroutine interp_tau_profile

!-----------------------------------------------------------------------
!+
!  spherical average of the ray-traced tau_lucy and tau in logarithmic
!  radial bins around the star, used as the 1D profile if there is no
!  1D wind solution (i.e. if rtau was not set by inject_wind) 
!  This is Claudes invention, havent tested it 
!+
!-----------------------------------------------------------------------
subroutine update_tau_profile(npart,xyzh,xyz_star,tau,tau_lucy)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 use part,  only:isdead_or_accreted
 use units, only:udist
 integer, intent(in) :: npart
 real,    intent(in) :: xyzh(:,:),xyz_star(3),tau(:),tau_lucy(:)
 integer, parameter  :: nbins = 200
 real    :: rsum(nbins),tsum(nbins),tlsum(nbins),r,rmin,rmax,dlogr
 integer :: nbin(nbins),i,k,n

 if (allocated(rtau) .and. .not.rtau_is_average) return

 rmin = huge(rmin)
 rmax = 0.
 !$omp parallel do default(none) shared(npart,xyzh,xyz_star) private(i,r) &
 !$omp reduction(min:rmin) reduction(max:rmax)
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    r = norm2(xyzh(1:3,i)-xyz_star)
    rmin = min(rmin,r)
    rmax = max(rmax,r)
 enddo
 !$omp end parallel do
 if (rmax <= rmin .or. rmin <= 0.) return

 dlogr = log(rmax/rmin)/nbins
 rsum  = 0.
 tsum  = 0.
 tlsum = 0.
 nbin  = 0
 !$omp parallel do default(none) shared(npart,xyzh,xyz_star,tau,tau_lucy,rmin,dlogr) &
 !$omp private(i,k,r) reduction(+:rsum,tsum,tlsum,nbin)
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    if (ieee_is_nan(tau(i)) .or. ieee_is_nan(tau_lucy(i))) cycle
    r = norm2(xyzh(1:3,i)-xyz_star)
    k = min(int(log(r/rmin)/dlogr)+1,nbins)
    rsum(k)  = rsum(k)  + r
    tsum(k)  = tsum(k)  + tau(i)
    tlsum(k) = tlsum(k) + tau_lucy(i)
    nbin(k)  = nbin(k)  + 1
 enddo
 !$omp end parallel do

 n = count(nbin > 0)
 if (n < 2) return
 if (allocated(rtau)) deallocate(rtau)
 allocate(rtau(3,n))
 rtau(1,:) = pack(rsum, nbin > 0)/pack(nbin,nbin > 0)*udist
 rtau(2,:) = pack(tlsum,nbin > 0)/pack(nbin,nbin > 0)
 rtau(3,:) = pack(tsum, nbin > 0)/pack(nbin,nbin > 0)
 rtau_is_average = .true.

end subroutine update_tau_profile

end module ptmass_radiation
