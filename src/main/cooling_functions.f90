!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module cooling_functions
!
! A library of cooling functions that can be handled by cooling_solver
!  Contributed by Lionel Siess and Ward Homan
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: physcon
!
 implicit none

 real, public :: bowen_Cprime     = 3.000d-5
 real, public :: lambda_shock_cgs = 1.d0
 real, public :: T1_factor = 20., T0_value = 0.
 real, public :: kappa_dust_min = 1e-3  ! dust opacity value below which dust cooling is not calculated
 real, public :: CO_abun = 3.e-4
 real, public :: H2O_abun = 2.e-4     
 real, public :: dust_vdrift = 5.e5     ! dust drift velocity (cm/s)
 real, public :: dust_d2g    = 0.01     ! dust-to-gas mass ratio
 real, public :: dust_Tcond = 1500., dust_delta = 60. ! dust condensation (copied from bowen_Tcond, bowen_delta)

 public :: cool_dust_discrete_contact, cool_coulomb, &
           cool_HI, cool_H_ionisation, cool_He_ionisation, &
           cool_H2_rovib, cool_H2_dissociation, cool_CO_rovib, &
           cool_H2O_rovib, cool_OH_rot, heat_dust_friction, &
           heat_dust_photovoltaic_soft, heat_CosmicRays, &
           heat_H2_recombination, &
           cool_dust_full_contact, cool_dust_radiation, &
           cooling_neutral_hydrogen, cool_metal_ions, &
           cool_thermal_bremsstrahlung, &
           heat_Compton, heat_recombination, &
           heat_dust_photovoltaic_hard, &
           piecewise_law, cooling_high_temp, &
           cooling_Bowen_relaxation, &
           cooling_dust_collision, &
           cooling_radiative_relaxation, &
           cooling_H2, &
           cooling_CO_rot_new, cooling_H2_vib_new, &
           cooling_neu_H2O_rot, cooling_neu_H2O_vib, cooling_neu_CO_rot, cooling_neu_CO_vib, &
           cooling_neu_H2_rot, cooling_neu_H2_vib, &
           heating_friction_new, heating_photoelectric_new, &
           heating_dustgas_new, heating_cosmicrays_new, &
           testing_cooling_functions, &
           saha_fractions, &
           heating_inner, set_inner_heating, clear_inner_heating

  private
  real, parameter  :: xH = 0.7, xHe = 0.28 !assumed H and He mass fractions
  real, parameter  :: amin_MRN = 5.e-7, amax_MRN = 2.5e-5, rhos_MRN = 3.3, x_elec = 3.e-4
  real, parameter  :: Tmin_NK93 = 100., Tmax_NK93 = 4000.
  real, parameter  :: logT_NK93(6) = log10([Tmin_NK93, 200., 400., 1000., 2000., Tmax_NK93])
  real, allocatable :: heat_tab_Td(:), heat_tab_rate(:), heat_tab_T(:)
  real, parameter   :: heat_dTfrac = 0.05   ! heating switched off between T_hs and (1+heat_dTfrac)*T_hs

contains
!-----------------------------------------------------------------------
!+
!  Piecewise cooling law for simple shock problem (Creasey et al. 2011)
!+
!-----------------------------------------------------------------------
subroutine piecewise_law(T, T0, rho_cgs, ndens, Q, dlnQ)

 real, intent(in)  :: T, T0, rho_cgs, ndens
 real, intent(out) :: Q, dlnQ
 real :: T1,Tmid !,dlnT,fac

 T1 = T1_factor*T0
 Tmid = 0.5*(T0+T1)
 if (T < T0) then
    Q    = 0.
    dlnQ = 0.
 elseif (T >= T0 .and. T <= Tmid) then
    !dlnT = (T-T0)/(T0/100.)
    Q = -lambda_shock_cgs*ndens**2/rho_cgs*(T-T0)/T0
    !fac = 2./(1.d0 + exp(dlnT))
    dlnQ = 1./(T-T0+epsilon(0.))
 elseif (T >= Tmid .and. T <= T1) then
    Q = -lambda_shock_cgs*ndens**2/rho_cgs*(T1-T)/T0
    dlnQ = -1./(T1-T+epsilon(0.))
 else
    Q    = 0.
    dlnQ = 0.
 endif
 !derivatives are discontinuous!

end subroutine piecewise_law

!-----------------------------------------------------------------------
!+
!  Bowen 1988 cooling prescription
!+
!-----------------------------------------------------------------------
subroutine cooling_Bowen_relaxation(T, Tdust, rho_cgs, mu, gamma, Q_cgs, dlnQ_dlnT)

 use physcon, only:Rg

 real, intent(in)  :: T, Tdust, rho_cgs, mu, gamma
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 Q_cgs     = Rg/((gamma-1.)*mu)*rho_cgs*(Tdust-T)/bowen_Cprime
 dlnQ_dlnT = -T/(Tdust-T+1.d-10)

end subroutine cooling_Bowen_relaxation

!-----------------------------------------------------------------------
!+
!  collisionnal cooling
!+
!-----------------------------------------------------------------------
subroutine cooling_dust_collision(T, Tdust, rho, K2, mu, Q_cgs, dlnQ_dlnT)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in)  :: T, Tdust, rho, K2, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 real, parameter   :: f = 0.15, a0 = 1.28e-8
 real              :: A

 A = 2. * f * kboltz * a0**2/(mass_proton_cgs**2*mu) &
         * (1.05/1.54) * sqrt(2.*pi*kboltz/mass_proton_cgs) * 2.*K2 * rho
 Q_cgs = A * sqrt(T) * (Tdust-T)
 if (Q_cgs  >  1.d6) then
    print *, f, kboltz, a0, mass_proton_cgs, mu
    print *, mu, K2, rho, T, Tdust, A, Q_cgs
    stop 'cooling'
 else
    dlnQ_dlnT = 0.5+T/(Tdust-T+1.d-10)
 endif

end subroutine cooling_dust_collision

!-----------------------------------------------------------------------
!+
!  Woitke (2006 A&A) cooling term
!+
!-----------------------------------------------------------------------
subroutine cooling_radiative_relaxation(T, Tdust, kappa, Q_cgs, dlnQ_dlnT)

 use physcon, only:steboltz

 real, intent(in)  :: T, Tdust, kappa
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 Q_cgs     = 4.*steboltz*(Tdust**4-T**4)*kappa
 dlnQ_dlnT = -4.*T**4/(Tdust**4-T**4+1.d-10)

end subroutine cooling_radiative_relaxation

!-----------------------------------------------------------------------
!+
!  Cooling due to electron excitation of neutral H (Spitzer 1978)
!+
!-----------------------------------------------------------------------
subroutine cooling_neutral_hydrogen(T, rho_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs
 real, intent(out) :: Q_cgs,dlnQ_dlnT

 real, parameter   :: f = 1.0d0
 real              :: ne,nH

 if (T > 3000. .and. T < 1.2e+04) then
    nH = rho_cgs/(1.4*mass_proton_cgs)
    ne = min(calc_eps_e(T),1.)*nH
    !the term 1/(1+sqrt(T)) comes from Cen (1992, ApjS, 78, 341)
    Q_cgs  = -f*7.3d-19*ne*nH*exp(-118400./T)/rho_cgs/(1.+sqrt(T/1.d5))
    dlnQ_dlnT = -118400./T+log(nH*calc_eps_e(1.001*T)/ne)/log(1.001) &
         - 0.5*sqrt(T/1.d5)/(1.+sqrt(T/1.d5))
 else
    Q_cgs = 0.
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_neutral_hydrogen

!-----------------------------------------------------------------------
!+
!  high temperatures cooling & heating due to recombination, metal ions,
!  thermal bremsstrahlung & Compton contribution (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
subroutine cooling_high_temp(T, rho_cgs, Q_cgs, dlnQ_dlnT)
 use physcon,        only: mass_proton_cgs
 real, intent(in)  :: T,rho_cgs
 real, intent(out) :: Q_cgs,dlnQ_dlnT

 real, parameter :: b1 = 1.57e-27, b2 = 1.25e-09, p = 1.2, q = 1.85
 real, parameter :: A = 1.28e-19, B = 1.71e-06, C = 3.02e-49
 real, parameter :: lambda = 2.4e-27, T_Compton = 2e+07
 real            :: mu, ne ! mean molecular weight & LTE electron density

 if (T > 1.1d4) then
    ! solve Saha equations for H, H2 and He to get the mean molecular weight
    call nelectron_mu(T, rho_cgs, 0., 0., ne, mu)
    ! Mathews & Doane 1990 (eq. 1)
    Q_cgs = (A * T**(-0.8) * max(0., 1. - B * T) - b1 * T**p / (1. + b2 * T**q) &
         - lambda * T**(1./2.) + C * (T_Compton - T) / rho_cgs) &
         * rho_cgs / (mu * mass_proton_cgs)**2
    ! could compute analytical formula but not needed for implicit cooling
    dlnQ_dlnT = 0.
 else
    Q_cgs = 0.
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_high_temp

!-----------------------------------------------------------------------
!+
!  Cooling by H2 molecules
!
! :References:
!   Groenenwegen (1994), A&A 290, 531
!+
!-----------------------------------------------------------------------
subroutine cooling_H2(T, rho_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 real, parameter   :: f = 1.0d0
 real              :: nH2

 if (T < 900.) then
    nH2 = 0.5 * rho_cgs/(1.4*mass_proton_cgs)
    Q_cgs = -f*2.61111e-21 * nH2 * (T/1000.)**(4.74) / rho_cgs
    dlnQ_dlnT = 4.74
 else
    Q_cgs = 0.
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_H2

!-----------------------------------------------------------------------
!+
!  CO cooling fit from Ceulemans et al. (2026) 
!+
!-----------------------------------------------------------------------
subroutine cooling_CO_rot_new(T, rho_cgs, divv_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs, divv_cgs   ! divv in s^-1
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 real, parameter :: a    = -17.424938947711073
 real, parameter :: b(3) = [1.08678135, -0.06837165, 0.0308211]
 real, parameter :: c(4) = [-6.13253761, 1.01649680, -5.32517202e-2, 9.04689294e-4]
 real, parameter :: d(1) = [0.9611932140011241]
 real, parameter :: e(2) = [0.22329612, -0.00630373]
 ! validity range of the fit (SI)
 real, parameter :: Tmin = 14., Tmax = 3000.
 real, parameter :: nH2_min = 1.4e8, nH2_max = 1.9e15
 real, parameter :: xCO_min = 1.e-4, xCO_max = 1.e-3
 real, parameter :: ndv_min = 1.5e13, ndv_max = 4.2e23
 real :: nH2, logT, lognH2, logxCO, logndv, logL
 integer :: i

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin) return

 nH2    = 0.5*rho_cgs/(1.4*mass_proton_cgs)*1.e6   ! m^-3
 logT   = log10(min(T, Tmax))
 lognH2 = log10(min(max(nH2, nH2_min), nH2_max))
 logxCO = log10(min(max(CO_abun, xCO_min), xCO_max))
 if (abs(divv_cgs) > tiny(0.)) then
    logndv = log10(min(max(CO_abun*nH2/abs(divv_cgs), ndv_min), ndv_max))
 else
    logndv = log10(ndv_max)
 endif

 logL = a
 do i = 1,size(b)
    logL = logL + b(i)*logT**i
 enddo
 do i = 1,size(c)
    logL = logL + c(i)*lognH2**i
 enddo
 do i = 1,size(d)
    logL = logL + d(i)*logxCO**i
 enddo
 do i = 1,size(e)
    logL = logL + e(i)*logndv**i
 enddo

 ! W/m^3 -> erg/s/cm^3 (x10)
 Q_cgs = -10.*10.**logL/rho_cgs
 if (T <= Tmax) then
    do i = 1,size(b)
       dlnQ_dlnT = dlnQ_dlnT + i*b(i)*logT**(i-1)
    enddo
 endif

end subroutine cooling_CO_rot_new

!-----------------------------------------------------------------------
!+
!  Neufeld & Kaufman (1993) tables
!+
!-----------------------------------------------------------------------
subroutine interp_weights_NK93(T, Ntilde, logT_tab, logN_min, dlogN, nN, i, j, wT, w)

 real,    intent(in)  :: T, Ntilde, logT_tab(:), logN_min, dlogN
 integer, intent(in)  :: nN
 integer, intent(out) :: i, j
 real,    intent(out) :: wT, w(2,2)
 integer              :: nT
 real                 :: x, y, wN

 nT = size(logT_tab)
 x = min(max(log10(T), logT_tab(1)), logT_tab(nT))
 i = 1
 do while (i < nT-1 .and. x > logT_tab(i+1))
    i = i+1
 enddo
 wT = (x-logT_tab(i))/(logT_tab(i+1)-logT_tab(i))
 y  = min(log10(max(Ntilde, 10.**logN_min)), logN_min+dlogN*real(nN-1))
 j  = min(int((y-logN_min)/dlogN)+1, nN-1)
 wN = (y-(logN_min+dlogN*real(j-1)))/dlogN
 w(:,1) = [1.-wT, wT]*(1.-wN)
 w(:,2) = [1.-wT, wT]*wN

end subroutine interp_weights_NK93

!-----------------------------------------------------------------------
!+
!  Neufeld & Kaufman (1993): number densities (cm^-3) of H2 and of the
!  coolant M, n(M) = abun*n(H2), and Ntilde(M) (Eq. 4, cm^-2 per km/s)
!+
!-----------------------------------------------------------------------
subroutine densities_NK93(rho_cgs, divv_cgs, abun, nH2, nM, Ntilde)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: rho_cgs, divv_cgs, abun
 real, intent(out) :: nH2, nM, Ntilde
 real, parameter   :: Ntilde_max = 1.e20
 real              :: dvdz

 nH2  = 0.5*rho_cgs/(1.4*mass_proton_cgs)
 nM   = abun*nH2
 dvdz = 1.e-5*abs(divv_cgs)
 if (nM < Ntilde_max*dvdz) then
    Ntilde = nM/dvdz
 else
    Ntilde = Ntilde_max
 endif

end subroutine densities_NK93

!-----------------------------------------------------------------------
!+
!  H2O rotational cooling rate coefficient L 
!  from Neufeld & Kaufman (1993, ApJ 418, 263) 
!+
!-----------------------------------------------------------------------
real function rate_H2O_rot_NK93(T, nH2, Ntilde)

 real, intent(in) :: T, nH2, Ntilde   
 integer, parameter :: nT = 6, nN = 10
 real, parameter :: logN_min = 10.   
 real, parameter :: mlogL0(nT) = [24.35, 23.87, 23.42, 22.88, 22.50, 22.14]

 real, parameter :: mlogLTE(nT,nN) = reshape([ &
      14.59, 13.85, 13.16, 12.32, 11.86, 11.64, &
      14.59, 13.86, 13.16, 12.32, 11.86, 11.64, &
      14.60, 13.86, 13.16, 12.32, 11.86, 11.64, &
      14.68, 13.88, 13.17, 12.32, 11.86, 11.64, &
      14.98, 14.05, 13.25, 12.34, 11.87, 11.65, &
      15.53, 14.46, 13.53, 12.49, 11.97, 11.72, &
      16.22, 15.05, 14.02, 12.87, 12.35, 12.06, &
      17.00, 15.74, 14.63, 13.46, 12.97, 12.66, &
      17.83, 16.50, 15.32, 14.16, 13.69, 13.36, &
      18.70, 17.31, 16.07, 14.94, 14.46, 14.13], [nT,nN])

 real, parameter :: logn12(nT,nN) = reshape([ &
      9.00, 9.04, 9.19, 9.50, 9.67, 9.60, &
      8.99, 9.04, 9.19, 9.50, 9.67, 9.60, &
      8.96, 9.03, 9.19, 9.50, 9.66, 9.59, &
      8.74, 8.89, 9.11, 9.47, 9.65, 9.59, &
      8.11, 8.37, 8.73, 9.31, 9.56, 9.53, &
      7.20, 7.51, 7.95, 8.74, 9.15, 9.20, &
      6.22, 6.53, 6.99, 7.87, 8.38, 8.50, &
      5.22, 5.57, 6.03, 6.94, 7.48, 7.64, &
      4.24, 4.59, 5.09, 6.02, 6.59, 6.78, &
      3.21, 3.58, 4.10, 5.08, 5.69, 5.89], [nT,nN])
 
 real, parameter :: alpha_tab(nT,nN) = reshape([ &
      0.43, 0.42, 0.39, 0.36, 0.34, 0.34, &
      0.43, 0.42, 0.39, 0.36, 0.34, 0.34, &
      0.42, 0.41, 0.39, 0.36, 0.34, 0.34, &
      0.41, 0.39, 0.37, 0.35, 0.33, 0.33, &
      0.42, 0.38, 0.34, 0.33, 0.32, 0.32, &
      0.45, 0.38, 0.34, 0.32, 0.30, 0.30, &
      0.47, 0.40, 0.35, 0.32, 0.29, 0.30, &
      0.50, 0.42, 0.36, 0.32, 0.28, 0.29, &
      0.52, 0.44, 0.37, 0.31, 0.27, 0.28, &
      0.53, 0.45, 0.39, 0.31, 0.27, 0.27], [nT,nN])
 real    :: wT, w(2,2), logL0, logLTE, n12, alpha, r
 integer :: i, j

 call interp_weights_NK93(T, Ntilde, logT_NK93, logN_min, 1., nN, i, j, wT, w)
 logL0  = -((1.-wT)*mlogL0(i) + wT*mlogL0(i+1))
 logLTE = -sum(w*mlogLTE(i:i+1,j:j+1))
 n12    = 10.**sum(w*logn12(i:i+1,j:j+1))
 alpha  = sum(w*alpha_tab(i:i+1,j:j+1))

 r = 10.**(logL0-logLTE)
 rate_H2O_rot_NK93 = 10.**logL0/(1. + nH2*r + (nH2/n12)**alpha*(1.-n12*r))

end function rate_H2O_rot_NK93

!-----------------------------------------------------------------------
!+
!  H2O vibrational cooling rate coefficient L (erg cm^3 s^-1) 
!  from Neufeld & Kaufman (1993, ApJ 418, 263)
!+
!-----------------------------------------------------------------------
real function rate_H2O_vib_NK93(T, nH2, Ntilde)

 real, intent(in) :: T, nH2, Ntilde   
 integer, parameter :: nT = 6, nN = 8
 real, parameter :: logN_min = 13.    

 real, parameter :: mlogLTE(nT,nN) = reshape([ &
      10.98, 11.05, 11.07, 10.88, 10.67, 10.67, &
      10.99, 11.05, 11.07, 10.88, 10.67, 10.67, &
      11.06, 11.09, 11.09, 10.88, 10.67, 10.67, &
      11.36, 11.31, 11.23, 10.93, 10.69, 10.68, &
      11.91, 11.82, 11.65, 11.15, 10.79, 10.72, &
      12.59, 12.50, 12.28, 11.61, 11.11, 10.90, &
      13.29, 13.20, 12.99, 12.25, 11.65, 11.30, &
      13.90, 13.90, 13.76, 13.01, 12.34, 11.88], [nT,nN])
 real    :: Tc, wT, w(2,2), L0, LLTE
 integer :: i, j

 call interp_weights_NK93(T, Ntilde, logT_NK93, logN_min, 1., nN, i, j, wT, w)
 Tc   = min(max(T, Tmin_NK93), Tmax_NK93)
 L0   = 1.03e-26*Tc*exp(-47.5/Tc**(1./3.) - 2325./Tc)
 LLTE = 10.**(-sum(w*mlogLTE(i:i+1,j:j+1)))*exp(-2325./Tc)
 rate_H2O_vib_NK93 = L0/(1. + nH2*L0/LLTE)

end function rate_H2O_vib_NK93

!-----------------------------------------------------------------------
!+
!  H2O rotational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_H2O_rot(T, rho_cgs, divv_cgs, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, rho_cgs, divv_cgs   ! divv in s^-1
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real :: nH2, nH2O, Ntilde, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 call densities_NK93(rho_cgs, divv_cgs, H2O_abun, nH2, nH2O, Ntilde)
 L     = rate_H2O_rot_NK93(T, nH2, Ntilde)
 Q_cgs = -L*nH2*nH2O/rho_cgs
 if (T <= Tmax_NK93) then
    dT = 0.01*T
    L1 = rate_H2O_rot_NK93(T+dT, nH2, Ntilde)
    L2 = rate_H2O_rot_NK93(T-dT, nH2, Ntilde)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_H2O_rot

!-----------------------------------------------------------------------
!+
!  H2O vibrational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_H2O_vib(T, rho_cgs, divv_cgs, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, rho_cgs, divv_cgs   ! divv in s^-1
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real :: nH2, nH2O, Ntilde, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 call densities_NK93(rho_cgs, divv_cgs, H2O_abun, nH2, nH2O, Ntilde)
 L     = rate_H2O_vib_NK93(T, nH2, Ntilde)
 Q_cgs = -L*nH2*nH2O/rho_cgs
 if (T <= Tmax_NK93) then
    dT = 0.01*T
    L1 = rate_H2O_vib_NK93(T+dT, nH2, Ntilde)
    L2 = rate_H2O_vib_NK93(T-dT, nH2, Ntilde)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_H2O_vib

!-----------------------------------------------------------------------
!+
!  CO rotational cooling rate coefficient L (erg cm^3 s^-1)
!  from Neufeld & Kaufman (1993, ApJ 418, 263), Eq. 5 and Table 3
!+
!-----------------------------------------------------------------------
real function rate_CO_rot_NK93(T, nH2, Ntilde)

 real, intent(in) :: T, nH2, Ntilde
 integer, parameter :: nT = 6, nN = 11
 real, parameter :: logN_min = 14., dlogN = 0.5
 real, parameter :: logT_tab(nT) = log10([100., 300., 600., 1000., 1500., 2000.])
 real, parameter :: mlogL0(nT) = [23.88, 23.40, 23.07, 22.81, 22.61, 22.47]

 real, parameter :: mlogLTE(nT,nN) = reshape([ &
      18.81, 17.82, 17.23, 16.82, 16.52, 16.33, &
      18.81, 17.82, 17.23, 16.82, 16.52, 16.33, &
      18.83, 17.83, 17.24, 16.82, 16.52, 16.33, &
      18.87, 17.84, 17.24, 16.83, 16.52, 16.33, &
      18.96, 17.88, 17.26, 16.84, 16.53, 16.33, &
      19.14, 17.98, 17.32, 16.88, 16.56, 16.35, &
      19.40, 18.15, 17.44, 16.96, 16.62, 16.40, &
      19.71, 18.41, 17.65, 17.13, 16.76, 16.52, &
      20.07, 18.72, 17.93, 17.38, 16.98, 16.72, &
      20.45, 19.07, 18.26, 17.69, 17.27, 17.00, &
      20.85, 19.45, 18.62, 18.03, 17.61, 17.33], [nT,nN])

 real, parameter :: logn12(nT,nN) = reshape([ &
      4.43, 4.95, 5.25, 5.43, 5.57, 5.68, &
      4.42, 4.95, 5.24, 5.43, 5.57, 5.68, &
      4.38, 4.93, 5.23, 5.42, 5.57, 5.68, &
      4.24, 4.88, 5.20, 5.42, 5.56, 5.68, &
      4.01, 4.75, 5.13, 5.36, 5.54, 5.65, &
      3.64, 4.50, 4.95, 5.24, 5.44, 5.58, &
      3.21, 4.12, 4.65, 5.00, 5.25, 5.41, &
      2.72, 3.67, 4.25, 4.63, 4.92, 5.13, &
      2.22, 3.20, 3.77, 4.18, 4.51, 4.73, &
      1.73, 2.69, 3.29, 3.70, 4.03, 4.26, &
      1.23, 2.20, 2.79, 3.20, 3.54, 3.78], [nT,nN])

 real, parameter :: alpha_tab(nT,nN) = reshape([ &
      0.39, 0.38, 0.38, 0.37, 0.36, 0.35, &
      0.38, 0.38, 0.38, 0.37, 0.36, 0.35, &
      0.37, 0.37, 0.37, 0.37, 0.36, 0.35, &
      0.36, 0.36, 0.36, 0.36, 0.35, 0.34, &
      0.36, 0.35, 0.35, 0.35, 0.34, 0.33, &
      0.38, 0.35, 0.34, 0.34, 0.33, 0.32, &
      0.41, 0.37, 0.35, 0.33, 0.32, 0.31, &
      0.44, 0.40, 0.37, 0.35, 0.32, 0.31, &
      0.47, 0.43, 0.40, 0.38, 0.35, 0.33, &
      0.49, 0.46, 0.43, 0.41, 0.38, 0.36, &
      0.51, 0.48, 0.46, 0.44, 0.41, 0.39], [nT,nN])
 real    :: wT, w(2,2), logL0, logLTE, n12, alpha, r
 integer :: i, j

 call interp_weights_NK93(T, Ntilde, logT_tab, logN_min, dlogN, nN, i, j, wT, w)
 logL0  = -((1.-wT)*mlogL0(i) + wT*mlogL0(i+1))
 logLTE = -sum(w*mlogLTE(i:i+1,j:j+1))
 n12    = 10.**sum(w*logn12(i:i+1,j:j+1))
 alpha  = sum(w*alpha_tab(i:i+1,j:j+1))

 r = 10.**(logL0-logLTE)
 rate_CO_rot_NK93 = 10.**logL0/(1. + nH2*r + (nH2/n12)**alpha*(1.-n12*r))

end function rate_CO_rot_NK93

!-----------------------------------------------------------------------
!+
!  CO vibrational cooling rate coefficient L (erg cm^3 s^-1)
!  from Neufeld & Kaufman (1993, ApJ 418, 263), Eq. 5 (first two terms)
!  and Table 5
!+
!-----------------------------------------------------------------------
real function rate_CO_vib_NK93(T, nH2, Ntilde)

 real, intent(in) :: T, nH2, Ntilde
 integer, parameter :: nT = 6, nN = 8
 real, parameter :: logN_min = 13.

 real, parameter :: mlogLTE(nT,nN) = reshape([ &
      10.83, 10.82, 10.82, 10.80, 10.77, 10.79, &
      10.84, 10.83, 10.82, 10.80, 10.77, 10.79, &
      10.88, 10.86, 10.84, 10.81, 10.77, 10.80, &
      11.20, 11.11, 11.03, 10.92, 10.82, 10.82, &
      11.99, 11.86, 11.73, 11.42, 11.17, 11.04, &
      12.89, 12.77, 12.61, 12.18, 11.95, 11.75, &
      13.82, 13.70, 13.44, 13.03, 12.63, 12.31, &
      14.76, 14.65, 14.30, 13.93, 13.46, 13.09], [nT,nN])
 real    :: Tc, wT, w(2,2), L0, LLTE
 integer :: i, j

 call interp_weights_NK93(T, Ntilde, logT_NK93, logN_min, 1., nN, i, j, wT, w)
 Tc   = min(max(T, Tmin_NK93), Tmax_NK93)
 L0   = 1.83e-26*Tc*exp(-68.0/Tc**(1./3.) - 3080./Tc)
 LLTE = 10.**(-sum(w*mlogLTE(i:i+1,j:j+1)))*exp(-3080./Tc)
 rate_CO_vib_NK93 = L0/(1. + nH2*L0/LLTE)

end function rate_CO_vib_NK93

!-----------------------------------------------------------------------
!+
!  H2 rotational cooling rate coefficient L (erg cm^3 s^-1)
!  from Neufeld & Kaufman (1993, ApJ 418, 263), Eq. 5 and Table 4
!+
!-----------------------------------------------------------------------
real function rate_H2_rot_NK93(T, nH2)

 real, intent(in) :: T, nH2
 integer, parameter :: nT = 17
 real, parameter :: logT_min = 2., dlogT = 0.1
 real, parameter :: mlogL0(nT) = [26.97, 26.51, 26.11, 25.75, 25.42, 25.12, 24.87, 24.64, 24.43, &
                                  24.24, 24.06, 23.87, 23.52, 23.28, 23.01, 22.70, 22.35]
 real, parameter :: mlogLTE(nT) = [25.39, 24.79, 24.25, 23.77, 23.34, 22.93, 22.53, 22.13, 21.75, &
                                   21.38, 21.03, 20.68, 20.35, 20.03, 19.72, 19.43, 19.16]
 real, parameter :: logn12(nT) = [1.38, 1.30, 1.23, 1.16, 1.12, 1.08, 1.08, 1.14, 1.24, &
                                  1.32, 1.75, 2.27, 2.21, 2.28, 2.34, 2.35, 2.30]
 real, parameter :: alpha_tab(nT) = [0.75, 0.67, 0.58, 0.48, 0.42, 0.39, 0.40, 0.42, 0.43, &
                                     0.44, 0.44, 0.55, 0.61, 0.59, 0.56, 0.57, 0.59]
 real    :: x, w(2), logL0, logLTE, n12, alpha, r
 integer :: i

 x = (min(max(log10(T), logT_min), logT_min+dlogT*real(nT-1)) - logT_min)/dlogT
 i = min(int(x)+1, nT-1)
 w = [real(i)-x, x-real(i-1)]
 logL0  = -sum(w*mlogL0(i:i+1))
 logLTE = -sum(w*mlogLTE(i:i+1))
 n12    = 10.**sum(w*logn12(i:i+1))
 alpha  = sum(w*alpha_tab(i:i+1))

 r = 10.**(logL0-logLTE)
 rate_H2_rot_NK93 = 10.**logL0/(1. + nH2*r + (nH2/n12)**alpha*(1.-n12*r))

end function rate_H2_rot_NK93

!-----------------------------------------------------------------------
!+
!  H2 vibrational cooling rate coefficient L (erg cm^3 s^-1)
!  from Neufeld & Kaufman (1993, ApJ 418, 263), Eq. 5 (first two terms)
!  and Table 5
!+
!-----------------------------------------------------------------------
real function rate_H2_vib_NK93(T, nH2)

 real, intent(in) :: T, nH2
 real :: Tc, L0, LLTE

 Tc   = min(max(T, Tmin_NK93), Tmax_NK93)
 L0   = 1.19e-24*sqrt(Tc)*exp(-18100./(Tc+1190.) - 5987./Tc)
 LLTE = 1.10e-18*exp(-6744./Tc)
 rate_H2_vib_NK93 = L0/(1. + nH2*L0/LLTE)

end function rate_H2_vib_NK93

!-----------------------------------------------------------------------
!+
!  CO rotational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_CO_rot(T, rho_cgs, divv_cgs, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, rho_cgs, divv_cgs   ! divv in s^-1
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real, parameter   :: Tmax = 2000.           ! highest T of Table 3
 real :: nH2, nCO, Ntilde, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 call densities_NK93(rho_cgs, divv_cgs, CO_abun, nH2, nCO, Ntilde)
 L     = rate_CO_rot_NK93(T, nH2, Ntilde)
 Q_cgs = -L*nH2*nCO/rho_cgs
 if (T <= Tmax) then
    dT = 0.01*T
    L1 = rate_CO_rot_NK93(T+dT, nH2, Ntilde)
    L2 = rate_CO_rot_NK93(T-dT, nH2, Ntilde)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_CO_rot

!-----------------------------------------------------------------------
!+
!  CO vibrational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_CO_vib(T, rho_cgs, divv_cgs, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, rho_cgs, divv_cgs   ! divv in s^-1
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real :: nH2, nCO, Ntilde, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 call densities_NK93(rho_cgs, divv_cgs, CO_abun, nH2, nCO, Ntilde)
 L     = rate_CO_vib_NK93(T, nH2, Ntilde)
 Q_cgs = -L*nH2*nCO/rho_cgs
 if (T <= Tmax_NK93) then
    dT = 0.01*T
    L1 = rate_CO_vib_NK93(T+dT, nH2, Ntilde)
    L2 = rate_CO_vib_NK93(T-dT, nH2, Ntilde)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_CO_vib

!-----------------------------------------------------------------------
!+
!  H2 rotational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_H2_rot(T, rho_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real :: nH2, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 nH2   = 0.5*rho_cgs/(1.4*mass_proton_cgs)
 L     = rate_H2_rot_NK93(T, nH2)
 Q_cgs = -L*nH2**2/rho_cgs
 if (T <= Tmax_NK93) then
    dT = 0.01*T
    L1 = rate_H2_rot_NK93(T+dT, nH2)
    L2 = rate_H2_rot_NK93(T-dT, nH2)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_H2_rot

!-----------------------------------------------------------------------
!+
!  H2 vibrational cooling from Neufeld & Kaufman (1993)
!+
!-----------------------------------------------------------------------
subroutine cooling_neu_H2_vib(T, rho_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real :: nH2, L, L1, L2, dT

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (T < Tmin_NK93) return

 nH2   = 0.5*rho_cgs/(1.4*mass_proton_cgs)
 L     = rate_H2_vib_NK93(T, nH2)
 Q_cgs = -L*nH2**2/rho_cgs
 if (T <= Tmax_NK93) then
    dT = 0.01*T
    L1 = rate_H2_vib_NK93(T+dT, nH2)
    L2 = rate_H2_vib_NK93(T-dT, nH2)
    dlnQ_dlnT = T*(L1-L2)/(2.*dT*L)
 endif

end subroutine cooling_neu_H2_vib

!-----------------------------------------------------------------------
!+
!  Number densities of H, H2, He and H nuclei (Decin et al. 2006, A&A 456,549). 
!+
!-----------------------------------------------------------------------
subroutine species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: rho_cgs, mu
 real, intent(out) :: nH, nH2, nHe, nHtot
 real              :: y

 y     = min(max(2.*(1.-(1./mu-0.25*xHe)/xH), 0.), 1.)
 nHtot = xH*rho_cgs/mass_proton_cgs
 nH2   = 0.5*y*nHtot
 nH    = (1.-y)*nHtot
 nHe   = 0.25*xHe/xH*nHtot

end subroutine species_densities

!-----------------------------------------------------------------------
!+
!  Fraction of condensed dust, same smooth step in Tdust as the Bowen
!  opacity (calc_kappa_bowen)
!+
!-----------------------------------------------------------------------
real function dust_fraction(Tdust)

 real, intent(in) :: Tdust
 real             :: dlnT

 dlnT = (Tdust-dust_Tcond)/dust_delta
 if (dlnT > 50.) then
    dust_fraction = 0.
 else
    dust_fraction = 1./(1.+exp(dlnT))
 endif

end function dust_fraction

!-----------------------------------------------------------------------
!+
!  Normalisation A (cm^2.5) of the MRN distribution n_d(a) da = A a^-3.5
!  n_Htot da, set by the dust-to-gas mass ratio (Decin et al. 2006)
!+
!-----------------------------------------------------------------------
real function A_MRN(rho_cgs, nHtot, Tdust)

 use physcon, only:pi

 real, intent(in) :: rho_cgs, nHtot, Tdust

 A_MRN = 3.*dust_d2g*dust_fraction(Tdust)*rho_cgs &
         /(8.*pi*rhos_MRN*nHtot*(sqrt(amax_MRN)-sqrt(amin_MRN)))

end function A_MRN

!-----------------------------------------------------------------------
!+
!  Gas-grain friction heating (Decin et al. 2006, Eqs. 7-8)
!+
!-----------------------------------------------------------------------
subroutine heating_friction_new(Tdust, rho_cgs, mu, Q_cgs, dlnQ_dlnT)

 use physcon, only:pi, mass_proton_cgs

 real, intent(in)  :: Tdust, rho_cgs, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real              :: nH, nH2, nHe, nHtot

 call species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)
 Q_cgs = 0.5*pi*A_MRN(rho_cgs, nHtot, Tdust)*mass_proton_cgs*nHtot**2*(1.+4.*nHe/nHtot) &
         *dust_vdrift**3*2.*(amin_MRN**(-0.5)-amax_MRN**(-0.5))/rho_cgs
 dlnQ_dlnT = 0.

end subroutine heating_friction_new

!-----------------------------------------------------------------------
!+
!  Photoelectric heating (Decin et al. 2006, Eqs. 9-10: Bakes & Tielens
!  1994 scaled by 0.2)
!+
!-----------------------------------------------------------------------
subroutine heating_photoelectric_new(T, Tdust, rho_cgs, mu, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, Tdust, rho_cgs, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real, parameter   :: G0 = 1., tau_uv = 0.
 real              :: nH, nH2, nHe, nHtot, x

 call species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)
 x         = 2.e-4*G0*sqrt(T)/(x_elec*nHtot)
 Q_cgs     = 0.2*1.e-24*3.e-2/(1.+x)*nHtot*G0*exp(-tau_uv)*dust_fraction(Tdust)/rho_cgs
 dlnQ_dlnT = -0.5*x/(1.+x)

end subroutine heating_photoelectric_new

!-----------------------------------------------------------------------
!+
!  Dust-gas heat exchange (Decin et al. 2006, Eqs. 12-14)
!  (heating if Tdust > T, cooling otherwise)
!+
!-----------------------------------------------------------------------
subroutine heating_dustgas_new(T, Tdust, rho_cgs, mu, Q_cgs, dlnQ_dlnT)

 use physcon, only:pi, kboltz, mass_proton_cgs

 real, intent(in)  :: T, Tdust, rho_cgs, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real              :: nH, nH2, nHe, nHtot, s, alpha_T, dalpha_dT

 call species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)
 s         = sqrt((Tdust+T)/500.)
 alpha_T   = 0.35*exp(-s)+0.1
 dalpha_dT = -0.35*exp(-s)/(1000.*s)
 Q_cgs     = 4.*pi*kboltz*sqrt(8.*kboltz/(pi*mass_proton_cgs))*A_MRN(rho_cgs, nHtot, Tdust) &
             *nHtot**2*alpha_T*sqrt(T)*(Tdust-T)*(amin_MRN**(-0.5)-amax_MRN**(-0.5))/rho_cgs
 dlnQ_dlnT = T*dalpha_dT/alpha_T + 0.5 - T/(Tdust-T+1.d-10)

end subroutine heating_dustgas_new

!-----------------------------------------------------------------------
!+
!  Cosmic ray heating (Decin et al. 2006, Eq. 15)
!+
!-----------------------------------------------------------------------
subroutine heating_cosmicrays_new(rho_cgs, mu, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: rho_cgs, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real              :: nH, nH2, nHe, nHtot

 call species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)
 ! n_H2 (1+f_H/2) = n_H2 + n_H/2
 Q_cgs     = 6.4e-28*(nH2+0.5*nH)*(1.+4.*nHe/nHtot)/rho_cgs
 dlnQ_dlnT = 0.

end subroutine heating_cosmicrays_new

!-----------------------------------------------------------------------
!+
!  H2 vibrational cooling rate (erg/cm^3/s) (Decin et al. 2006, Eqs. 23-27)
!+
!-----------------------------------------------------------------------
real function lambda_H2_vib(T, nH, nH2)

 use physcon, only:kboltz, eV

 real, intent(in) :: T, nH, nH2
 real, parameter  :: A10 = 3.e-7, E10 = 0.6*eV
 real             :: kH, kH2, alpha_n, ex

 kH      = 1.0e-12*sqrt(T)*exp(-1000./T)
 kH2     = 1.4e-12*sqrt(T)*exp(-18100./(T+1200.))
 alpha_n = nH*kH + nH2*kH2
 ex      = exp(-E10/(kboltz*T))
 lambda_H2_vib = A10*E10*nH2*alpha_n*ex/(alpha_n*(1.+ex)+A10)

end function lambda_H2_vib

!-----------------------------------------------------------------------
!+
!  H2 vibrational cooling (Decin et al. 2006)
!+
!-----------------------------------------------------------------------
subroutine cooling_H2_vib_new(T, rho_cgs, mu, Q_cgs, dlnQ_dlnT)

 real, intent(in)  :: T, rho_cgs, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 real              :: nH, nH2, nHe, nHtot, C0, C1, C2, dT

 call species_densities(rho_cgs, mu, nH, nH2, nHe, nHtot)
 dT = 0.01*T
 C0 = lambda_H2_vib(T,    nH, nH2)
 C1 = lambda_H2_vib(T+dT, nH, nH2)
 C2 = lambda_H2_vib(T-dT, nH, nH2)
 Q_cgs = -C0/rho_cgs
 if (C0 > 0.) then
    dlnQ_dlnT = T*(C1-C2)/(2.*dT*C0)
 else
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_H2_vib_new

!-----------------------------------------------------------------------
!+
!  compute electron equilibrium abundance per nH atom (Palla et al 1983)
!+
!-----------------------------------------------------------------------
real function calc_eps_e(T)

 real, intent(in) :: T

 real             :: k1, k2, k3, k8, k9, p, q

 k1 = 1.88d-10 / T**6.44e-1
 k2 = 1.83d-18 * T
 k3 = 1.35d-9
 k8 = 5.80d-11 * sqrt(T) * exp(-1.58d5/T)
 k9 = 1.7d-4 * k8
 p  = .5*k8/k9
 q  = k1*(k2+k3)/(k3*k9)
 calc_eps_e = min(1.,(p + sqrt(q+p**2))/q) !must be <= 1

end function calc_eps_e

!-----------------------------------------------------------------------
!+
!  cooling functions with analytical solutions (for analysis)
!+
!-----------------------------------------------------------------------
subroutine testing_cooling_functions(ifunct, T, Q, dlnQ_dlnT)

 integer, intent(in)  :: ifunct
 real,    intent(in)  :: T
 real,    intent(out) :: Q,dlnQ_dlnT

 select case(ifunct)
 case (0)
    !test1 : du/dt = cst --> linear decrease in time
    Q = -1e13
    dlnQ_dlnT = 0.
 case(1)
    !test2 : du/dt = -a*u --> exponential decrease in time
    Q = -1e7*T
    dlnQ_dlnT = 1.
 case(3)
    !test3 : du/dt = -a*u**3 --> powerlaw decrease in time**(-1/2)
    Q = -1e-5*T**3
    dlnQ_dlnT = 3.
 case(-3)
    !test4 : du/dt = -a*u**-3 --> powerlaw decrease in time**(1/4)
    Q = -1e20/T**3
    dlnQ_dlnT = -3.
 case default
    Q = 0.
    dlnQ_dlnT = 0.
 end select

end subroutine testing_cooling_functions

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute LTE electron density from SAHA equations
!                      (following D'Angelo & Bodenheimer 2013)
!+
!-----------------------------------------------------------------------
subroutine nelectron_mu(T_gas, rho_gas, nH, nHe, n_e, mu)

 real, intent(in)  :: T_gas, rho_gas, nH, nHe
 real, intent(out) :: n_e
 real, intent(out), optional :: mu
 real              :: xx, yy, z1, z2

 call saha_fractions(T_gas, rho_gas, xH, xHe, xx, yy, z1, z2)

 n_e = xx * nH + z1*(1.+z2) * nHe
 if (present(mu)) mu = 4./(2.*xH*(1.+yy+2.*xx*yy)+xHe*(1.+z1+z1*z2))

end subroutine nelectron_mu

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: LTE H2 dissociation and H, He, He+ ionisation
!                      fractions from SAHA equations
!                      (following D'Angelo & Bodenheimer 2013)
!+
!-----------------------------------------------------------------------
pure subroutine saha_fractions(T_gas, rho_gas, XH, YHe, xx, yy, z1, z2)

 use physcon, only:kboltz, mass_proton_cgs, mass_electron_cgs, planckhbar, pi

 real, intent(in)  :: T_gas, rho_gas, XH, YHe  ! H and He mass fractions
 real, intent(out) :: xx, yy, z1, z2

 real, parameter  :: H2_diss = 52490.*kboltz !  4.52 eV in erg
 real, parameter  :: H_ion   = 2.179d-11     ! 13.60 eV in erg
 real, parameter  :: He_ion  = 3.940d-11     ! 24.59 eV in erg
 real, parameter  :: He2_ion = 8.720d-11     ! 54.42 eV in erg
 real, parameter  :: Kmin    = sqrt(tiny(0.)) ! keeps 4./K finite in single and double precision
 real             :: KH, KH2, KHe, KHe2, B, cst, kT

 kT   = kboltz*T_gas
 cst  = mass_proton_cgs/rho_gas*sqrt(mass_electron_cgs*kT/(2.*pi*planckhbar**2))**3

 KH2  = max(2.11/(rho_gas*XH) * exp(-H2_diss/kT), Kmin)
 yy   = 2./(1. + sqrt(1. + 4./KH2)) !Eq. 15

 KH   = max(cst/XH * exp(-H_ion/kT), Kmin)
 xx   = 2./(1. + sqrt(1. + 4./KH)) ! Eq. 16

 KHe  = max(4.*cst * exp(-He_ion/kT), Kmin)
 KHe2 = max(   cst * exp(-He2_ion/kT), Kmin)

 z1   = 2.*KHe/(sqrt((KHe+XH)**2 + KHe*YHe) + KHe + XH) ! Eq. 17
 B    = KHe2 + XH + 0.25*YHe
 z2   = 2.*KHe2/(sqrt(B**2 + KHe2*YHe) + B) ! Eq. 18

end subroutine saha_fractions

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute mean thermal speed of molecules
!+
!-----------------------------------------------------------------------
real function v_th(T_gas,mu)

 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, mu

 v_th = sqrt((3.*kboltz*T_gas)/(mu*mass_proton_cgs))

end function v_th

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute fraction of gas that has speeds lower than v_crit
!                      from the cumulative distribution function of the
!                      Maxwell-Boltzmann distribution
! doi : 10.4236/ijaa.2020.103010
!-----------------------------------------------------------------------
real function MaxBol_cumul(T_gas, mu,  v_crit)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in) :: T_gas, mu, v_crit

 real             :: a

 a            = sqrt(2.*kboltz*T_gas/(mu*mass_proton_cgs))
 MaxBol_cumul = erf(v_crit/a) - 2./sqrt(pi) * v_crit/a *exp(-(v_crit/a)**2)

end function MaxBol_cumul

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute dust number density from dust-to-gas mass ratio,
!                      mean grain size a, and specific density of the grain
!+
!-----------------------------------------------------------------------
real function n_dust(rho_gas, d2g, a, rho_grain)

 use physcon, only:pi

 real, intent(in) :: rho_gas,d2g,a,rho_grain

 n_dust = ( rho_gas*d2g ) / ( (4./3.)*pi*a**3.*rho_grain )

end function n_dust

!=======================================================================
!=======================================================================
!=======================================================================
!
!  Cooling functions    **** ALL IN cgs  ****
!
!=======================================================================

!-----------------------------------------------------------------------
!+
!  DUST:  Full contact cooling (Bowen 1988)
!+
!-----------------------------------------------------------------------
real function cool_dust_full_contact(T_gas, rho_gas, mu, T_dust, kappa_dust)

 use physcon, only:Rg

 real, intent(in) :: T_gas, rho_gas, mu
 real, intent(in) :: T_dust, kappa_dust

 if (kappa_dust > kappa_dust_min) then
    cool_dust_full_contact = (3.*Rg)/(2.*mu*bowen_Cprime)*rho_gas*(T_gas-T_dust)
 else
    cool_dust_full_contact = 0.0
 endif
end function cool_dust_full_contact

!-----------------------------------------------------------------------
!+
!  DUST: Discrete contact cooling (Hollenbach & McKee 1979)
!+
!-----------------------------------------------------------------------
real function cool_dust_discrete_contact(T_gas, rho_gas, mu, T_dust, d2g, a, rho_grain, kappa_dust)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in) :: T_gas, rho_gas, mu
 real, intent(in) :: T_dust, d2g, a, rho_grain, kappa_dust

 real, parameter   :: alpha = 0.33  ! See Burke & Hollenbach 1983
 real              :: n_gas, sigma_dust

 if (kappa_dust > kappa_dust_min) then
    sigma_dust                 = 2.*pi*a**2
    n_gas                      = rho_gas/(mu*mass_proton_cgs)
    cool_dust_discrete_contact = alpha*n_gas*n_dust(rho_gas,d2g,a,rho_grain)*sigma_dust*v_th(T_gas,mu)*kboltz*(T_gas-T_dust)
 else
    cool_dust_discrete_contact = 0.0
 endif
end function cool_dust_discrete_contact

!-----------------------------------------------------------------------
!+
!  DUST: Radiative cooling (Woitke 2006) - DO NOT USE, PHYSICALLY INCORRECT
!+
!-----------------------------------------------------------------------
real function cool_dust_radiation(T_gas, kappa_gas, T_dust, kappa_dust)

 use physcon, only:steboltz

 real, intent(in) :: T_gas, kappa_gas
 real, intent(in) :: T_dust, kappa_dust

 if (kappa_dust > kappa_dust_min) then
    cool_dust_radiation = 4.*steboltz*(kappa_gas*T_gas**4-kappa_dust*T_dust**4)
 else
    cool_dust_radiation = 0.0
 endif
end function cool_dust_radiation

!-----------------------------------------------------------------------
!+
!  DUST: Friction heating caused by dust-drift through gas (Golreich & Scoville 1976)
!+
!-----------------------------------------------------------------------
real function heat_dust_friction(rho_gas, v_drift, d2g, a, rho_grain, kappa_dust)
 use physcon, only:pi
 real, intent(in) :: rho_gas
 real, intent(in) :: v_drift, d2g, a, rho_grain, kappa_dust

 real              :: sigma_dust
 real, parameter   :: alpha = 0.33                            ! see Burke & Hollenbach 1983

 ! Warning, alpha depends on the type of dust
 if (kappa_dust > kappa_dust_min) then
    sigma_dust         = 2.*pi*a**2
    heat_dust_friction = n_dust(rho_gas,d2g,a,rho_grain)*sigma_dust*v_drift*alpha*0.5*rho_gas*v_drift**2
 else
    heat_dust_friction = 0.0
 endif

end function heat_dust_friction

!-----------------------------------------------------------------------
!+
!  DUST: photovoltaic heating by soft UV field (Weingartner & Draine 2001)
!+
!-----------------------------------------------------------------------
real function heat_dust_photovoltaic_soft(T_gas, rho_gas, mu, nH, nHe, kappa_dust)

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real, intent(in) :: kappa_dust

 real              :: x,n_e
 real, parameter   :: G=1.68 ! ratio of true background UV field to Habing field
 real, parameter   :: C0=5.45, C1=2.50, C2=0.00945, C3=0.01453, C4=0.147, C5=0.623, C6=0.511 ! see Table 2 in Weingartner & Draine 2001, last line

 if (kappa_dust > kappa_dust_min) then
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    x = G*sqrt(T_gas)/n_e
    heat_dust_photovoltaic_soft = 1.d-26*G*nH*(C0+C1*T_gas**C4)/(1.+C2*x**C5*(1.+C3*x**C6))
 else
    heat_dust_photovoltaic_soft = 0.0
 endif

end function heat_dust_photovoltaic_soft

!-----------------------------------------------------------------------
!+
!  DUST: photovoltaic heating by hard UV field (Inoue & Kamaya 2010)
!+
!-----------------------------------------------------------------------
real function heat_dust_photovoltaic_hard(T_gas, nH, d2g, kappa_dust, JL)

 real, intent(in) :: T_gas, nH
 real, intent(in) :: d2g, kappa_dust
 real, intent(in) :: JL       ! mean intensity of background UV radiation at hydrogen Lyman limit (91.2 nm)

 if (kappa_dust > kappa_dust_min) then
    heat_dust_photovoltaic_hard = 1.2d-34*(d2g   /1.d-4) &
                                         *(nH   /1.d-5 )**(4. /3.) &
                                         *(T_gas/1.d4  )**(-1./6.) &
                                         *(JL   /1.d-21)**(2. /3.)
 else
    heat_dust_photovoltaic_hard = 0.0
 endif

end function heat_dust_photovoltaic_hard

!-----------------------------------------------------------------------
!+
!  PARTICLE: Coulomb cooling via electron scattering (Weingartner & Draine 2001)
!+
!-----------------------------------------------------------------------
real function cool_coulomb(T_gas, rho_gas, mu, nH, nHe)

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe

 real              :: x, n_e
 real, parameter   :: G=1.68 ! ratio of true background UV field to Habing field
 real, parameter   :: D0=0.4255, D1=2.457, D2=-6.404, D3=1.513, D4=0.05343 ! see Table 3 in Weingartner & Draine 2001, last line

 if (T_gas > 1000.) then !. .and. T_gas < 1.e4) then
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    x  = log(G*sqrt(T_gas)/n_e)
    cool_coulomb = 1.d-28*n_e*nH*T_gas**(D0+D1/x)*exp(D2+D3*x-D4*x**2)
 else
    cool_coulomb = 0.0
 endif

end function cool_coulomb

!-----------------------------------------------------------------------
!+
!  PARTICLE: Cosmic ray heating (Jonkheid et al. 2004)
!+
!-----------------------------------------------------------------------
real function heat_CosmicRays(nH, nH2)

 real, intent(in) :: nH, nH2
 real, parameter  :: Rcr = 5.0d-17  !cosmic ray ionisation rate [s^-1]

 heat_CosmicRays = Rcr*(5.5d-12*nH+2.5d-11*nH2)

end function heat_CosmicRays

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to electron excitation of neutral H (Spitzer 1978, Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_HI(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas,n_e

 ! all hydrogen atomic, so nH = n_gas
 ! Dalgarno & McCray (1972) provide data starting at 3000K
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 3000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_HI = 7.3d-19*n_e*n_gas/(1.+sqrt(T_gas/1.d5))*exp(-118400./T_gas)
 else
    cool_HI = 0.0
 endif

end function cool_HI

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to collisional ionisation of neutral H (Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_H_ionisation(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas, n_e

 ! all hydrogen atomic, so nH = n_gas
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 4000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_H_ionisation = 1.27d-21*n_e*n_gas*sqrt(T_gas)/(1.+sqrt(T_gas/1.d5))*exp(-157809./T_gas)
 else
    cool_H_ionisation = 0.0
 endif

end function cool_H_ionisation

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to collisional ionisation of neutral He (Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_He_ionisation(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas, n_e

 ! all hydrogen atomic, so nH = n_gas
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 4000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_He_ionisation = 9.38d-22*n_e*nHe*sqrt(T_gas)*(1+sqrt(T_gas/1.d5))**(-1)*exp(-285335./T_gas)
 else
    cool_He_ionisation = 0.0
 endif

end function cool_He_ionisation

!-----------------------------------------------------------------------
!+
!  CHEMICAL: Cooling due to ro-vibrational excitation of H2 (Lepp & Shull 1983)
!            (Smith & Rosen, 2003, MNRAS, 339)
!+
!-----------------------------------------------------------------------
real function cool_H2_rovib(T_gas, nH, nH2)

 real, intent(in) :: T_gas, nH, nH2
 real              :: kH_01, kH2_01
 real              :: Lvh, Lvl, Lrh, Lrl
 real              :: x, Qn

 if (T_gas < 1635.) then
    kH_01 = 1.4d-13*exp((T_gas/125.)-(T_gas/577.)**2)
 else
    kH_01 = 1.0d-12*sqrt(T_gas)*exp(-1000./T_gas)
 endif
 kH2_01 = 1.45d-12*sqrt(T_gas)*exp(-28728./(T_gas+1190.))
 Lvh    = 1.1d-18*exp(-6744./T_gas)
 Lvl    = 8.18d-13*(nH*kH_01+nH2*kH2_01)*exp(-6840./T_gas)

 x   = log10(T_gas/1.0d4)
 if (T_gas < 1087.) then
    Lrh = 10.**(-19.24+0.474*x-1.247*x**2)
 else
    Lrh = 3.9d-19*exp(-6118./T_gas)
 endif

 Qn = nH2**0.77+1.2*nH**0.77
 if (T_gas > 4031.) then
    Lrl = 10.**(-22.9-0.553*x-1.148*x**2)*Qn
 else
    Lrl = 1.38d-22*exp(-9243./T_gas)*Qn
 endif

 cool_H2_rovib = nH2*( Lvh/(1.+(Lvh/Lvl)) + Lrh/(1.+(Lrh/Lrl)) )

end function cool_H2_rovib

!-----------------------------------------------------------------------
!+
!  CHEMICAL: H2 dissociation cooling (Shapiro & Kang 1987, Smith & Rosen 2003)
!+
!-----------------------------------------------------------------------
real function cool_H2_dissociation(T_gas, rho_gas, mu, nH, nH2)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2

 real              :: n_gas
 real              :: x, n1, n2, beta
 real              :: kD_H, kD_H2

 n_gas = rho_gas/(mu*mass_proton_cgs)
 x     = log10(T_gas/1.0d4)
 n1    = 10.**(4.0   -0.416*x -0.327*x**2)
 n2    = 10.**(4.845 -1.3*x   +1.62*x**2)
 beta  = 1./(1.+n_gas*(2.*nH2/n_gas*((1./n2)-(1./n1))+1./n1))
 kD_H  = 1.2d-9*exp(-52400/T_gas)*(0.0933*exp(-17950./T_gas))**beta
 kD_H2 = 1.3d-9*exp(-53300/T_gas)*(0.0908*exp(-16200./T_gas))**beta

 cool_H2_dissociation = 7.18d-12*(nH2**2*kD_H2+nH*nH2*kD_H)

end function cool_H2_dissociation

!-----------------------------------------------------------------------
!+
!  CHEMICAL: H2 recombination heating (Hollenbach & Mckee 1979)
!            for an overview, see Wakelam et al. 2017, Smith & Rosen 2003
!+
!-----------------------------------------------------------------------
real function heat_H2_recombination(T_gas, rho_gas, mu, nH, nH2, T_dust)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, T_dust

 real              :: n_gas
 real              :: x, n1, n2, beta
 real              :: xi, fa, k_rec

 n_gas  = rho_gas/(mu*mass_proton_cgs)
 x      = log10(T_gas/1.0d4)
 n1     = 10.**(4.0   -0.416*x -0.327*x**2)
 n2     = 10.**(4.845 -1.3*x   +1.62*x**2)
 beta   = 1./(1.+n_gas*(2.*nH2/n_gas*((1./n2)-(1./n1))+1./n1))
 xi     = 7.18d-12*n_gas*nH*(1.-beta)

 fa     = 1./(1.+1.d4*exp(-600./T_dust))    ! eq 3.4
 k_rec  = 3.d-18*(sqrt(T_gas)*fa)/(1.+0.04*sqrt(T_gas+T_dust)+2.d-3*T_gas+8.d-6*T_gas**2) ! eq 3.8

 heat_H2_recombination = k_rec*xi

end function heat_H2_recombination

!-----------------------------------------------------------------------
!+
!  RADIATIVE: optically thin CO ro-vibrational cooling (Hollenbach & McKee 1979, McKee et al. 1982)
!+
!-----------------------------------------------------------------------
real function cool_CO_rovib(T_gas, rho_gas, mu, nH, nH2, nCO)

 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nCO

 real              :: Qrot, QvibH2, QvibH
 real              :: n_gas, n_crit, sigma
 real              :: v_crit, nfCO

! CO bond dissociation energy = 11.11 eV = 1.78e-11 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy CO

 if (T_gas > 3000. .or. T_gas < 250.) then
    cool_CO_rovib = 0.
    return
 endif
 v_crit = sqrt( 2.*1.78d-11/(mu*mass_proton_cgs) )  ! kinetic energy
 nfCO   = MaxBol_cumul(T_gas, mu,  v_crit) * nCO

 n_gas  = rho_gas/(mu*mass_proton_cgs)
 n_crit = 3.3d6*(T_gas/1000.)**0.75      !McKee et al. 1982 eq. 5.3
 sigma  = 3.d-16*(T_gas/1000.)**(-0.25)  !McKee et al. 1982 eq. 5.4
 !v_th = sqrt((8.*kboltz*T_gas)/(pi*mH2_cgs)) !3.1
 Qrot   = 0.5*n_gas*nfCO*kboltz*T_gas*sigma*v_th(T_gas, mu) / (1. + (n_gas/n_crit) + 1.5*sqrt(n_gas/n_crit))
!McKee et al. 1982 eq. 5.2

 QvibH2 = 1.83d-26*nH2*nfCO*T_gas*exp(-3080./T_gas)*exp(-68./(T_gas**(1./3.)))  !Smith & Rosen
 QvibH  = 1.28d-24*nH *nfCO*sqrt(T_gas)*exp(-3080./T_gas)*exp(-(2000./T_gas)**3.43) !Smith & Rosen

 cool_CO_rovib = Qrot+QvibH+QvibH2

end function cool_CO_rovib

!-----------------------------------------------------------------------
!+
!  RADIATIVE: H20 ro-vibrational cooling (Hollenbach & McKee 1989, Neufeld & Kaufman 1993)
!+
!-----------------------------------------------------------------------
real function cool_H2O_rovib(T_gas, rho_gas, mu, nH, nH2, nH2O)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nH2O

 real              :: Qrot, QvibH2, QvibH
 real              :: alpha, lambdaH2O
 real              :: v_crit, nfH2O

! Binding energy of singular O-H bond = 5.151 eV = 8.25e-12 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy H2O

 v_crit = sqrt( 2.*8.25d-12/(mu*mass_proton_cgs) )  ! kinetic energy
 nfH2O  = MaxBol_cumul(T_gas, mu,  v_crit) * nH2O

 alpha     = 1.35 - 0.3*log10(T_gas/1000.)          ! Neufeld & Kaufmann 1993
 lambdaH2O = 1.32d-23*(T_gas/1000.)**alpha
 Qrot      = (nH2+1.39*nH)*nfH2O*LambdaH2O

 QvibH2    = 1.03d-26*nH2*nfH2O*T_gas*exp(-2352./T_gas)*exp(-47.5/(T_gas**(1./3.)))            !Hollenbach & McKee 1989 eq 2.14b
 QvibH     = 7.40d-27*nH *nfH2O*lambdaH2O*T_gas*exp(-2352./T_gas)*exp(-34.5/(T_gas**(1./3.)))  !Hollenbach & McKee 1989 eq 2.14a

 cool_H2O_rovib = Qrot+QvibH+QvibH2

end function cool_H2O_rovib

!-----------------------------------------------------------------------
!+
!  RADIATIVE: OH rotational cooling (Hollenbach & McKee 1979, McKee et al. 1982)
!+
!-----------------------------------------------------------------------
real function cool_OH_rot(T_gas, rho_gas, mu, nOH)
 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nOH

 real              :: n_gas
 real              :: sigma, n_crit
 real              :: v_crit, nfOH

! Binding energy of singular O-H bond = 5.151 eV = 8.25e-12 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy OH

 v_crit = sqrt( 2.*8.25d-12/(mu*mass_proton_cgs) )  ! kinetic energy
 nfOH   = MaxBol_cumul(T_gas, mu,  v_crit) * nOH

 n_gas     = rho_gas/(mu*mass_proton_cgs)
 sigma     = 2.0d-16
 !n_crit    = 1.33d7*sqrt(T_gas)
 n_crit    = 1.5d10*sqrt(T_gas/1000.) !table 3 Hollenbach & McKee 1989

 cool_OH_rot = n_gas*nfOH*(kboltz*T_gas*sigma*v_th(T_gas, mu)) / (1 + n_gas/n_crit + 1.5*sqrt(n_gas/n_crit))  !McKee et al. 1982 eq. 5.2

end function cool_OH_rot

!-----------------------------------------------------------------------
!+
!  RADIATIVE: heating due to recombination (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function heat_recombination(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: A = 1.28e-19, B = 1.71e-06

 if (T_gas > 1e+04) then
    heat_recombination = A * T_gas**(-0.8) * max(0., 1. - B * T_gas) ! Mathews & Doane 1990 eq. (1)
 else
    heat_recombination = 0.0
 endif

end function heat_recombination

!-----------------------------------------------------------------------
!+
!  RADIATIVE: radiative cooling & heating (Raymond et al. 1976, Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function cool_metal_ions(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: b1 = 1.53e-27, b2 = 1.25e-9, p = 1.2, q = 1.85

 if (T_gas > 1e+04) then
    cool_metal_ions = b1 * T_gas**p / (1. + b2 * T_gas**q) ! Mathews & Doane 1990 eq. (1)
 else
    cool_metal_ions = 0.0
 endif

end function cool_metal_ions

!-----------------------------------------------------------------------
!+
!  RADIATIVE: cooling due to thermal bremsstrahlung (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function cool_thermal_bremsstrahlung(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: lambda = 2.4e-27

 if (T_gas > 1e+04) then
    cool_thermal_bremsstrahlung = lambda * sqrt(T_gas) ! Mathews & Doane 1990 eq. (1)
 else
    cool_thermal_bremsstrahlung = 0.0
 endif

end function cool_thermal_bremsstrahlung

!-----------------------------------------------------------------------
!+
!  RADIATIVE: Compton heating (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function heat_Compton(T_gas, rho_gas)

 real, intent(in) :: T_gas, rho_gas
 real, parameter :: C = 3.02e-49, T_Compton = 2e+07

 if (T_gas > 1e+04) then
    heat_Compton = C * (T_Compton - T_gas) / rho_gas ! Mathews & Doane 1990 eq. (1)
 else
    heat_Compton = 0.0
 endif

end function heat_Compton

!-----------------------------------------------------------------------
!+
!  Inner heating: constant heating that cancels the net cooling of the
!  initial hydrostatic atmosphere
!+
!-----------------------------------------------------------------------
subroutine heating_inner(T, Tdust, Q_cgs, dlnQ_dlnT)
 real, intent(in)  :: T, Tdust
 real, intent(out) :: Q_cgs, dlnQ_dlnT
 integer :: n,ilo,ihi,imid
 real    :: w,Gam,Tref,x

 Q_cgs     = 0.
 dlnQ_dlnT = 0.
 if (.not.allocated(heat_tab_Td)) return
 n = size(heat_tab_Td)
 if (n < 2) return
 if (Tdust < heat_tab_Td(1) .or. Tdust > heat_tab_Td(n)) return
 ilo = 1
 ihi = n
 do while (ihi - ilo > 1)
    imid = (ilo + ihi)/2
    if (heat_tab_Td(imid) > Tdust) then
       ihi = imid
    else
       ilo = imid
    endif
 enddo
 w    = (Tdust - heat_tab_Td(ilo))/(heat_tab_Td(ihi) - heat_tab_Td(ilo))
 Gam  = (1. - w)*heat_tab_rate(ilo) + w*heat_tab_rate(ihi)
 Tref = (1. - w)*heat_tab_T(ilo)    + w*heat_tab_T(ihi)

 x = (T/Tref - 1.)/heat_dTfrac
 if (x <= 0.) then
    Q_cgs = Gam
 elseif (x < 1.) then
    Q_cgs     = Gam*(1. - x)
    dlnQ_dlnT = -(T/Tref)/heat_dTfrac/(1. - x)
 endif

end subroutine heating_inner

!-----------------------------------------------------------------------
!+
!  Store the inner heating table
!+
!-----------------------------------------------------------------------
subroutine set_inner_heating(Tdust,rate,Thyd)
 real, intent(in) :: Tdust(:),rate(:),Thyd(:)
 integer :: n

 n = size(Tdust)
 call clear_inner_heating()
 allocate(heat_tab_Td(n),heat_tab_rate(n),heat_tab_T(n))
 heat_tab_Td   = Tdust
 heat_tab_rate = rate(1:n)
 heat_tab_T    = Thyd(1:n)

end subroutine set_inner_heating

!-----------------------------------------------------------------------
!+
!  Remove the inner heating table (heating_inner then returns zero)
!+
!-----------------------------------------------------------------------
subroutine clear_inner_heating()

 if (allocated(heat_tab_Td)) deallocate(heat_tab_Td,heat_tab_rate,heat_tab_T)

end subroutine clear_inner_heating

end module cooling_functions
