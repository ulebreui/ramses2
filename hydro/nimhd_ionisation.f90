!################################################################
!################################################################
! Ambipolar diffusion coefficient for the CPU unsplit solver,
! ported from RAMSES_ISM (patch ion_collapse):
!   - phys_const + ionisation_commons + ionisation_functions (nimhd/ionisation_commons.f90)
!   - charge computation of ctoprim/cmpdt (NDUST==0 branch)
!   - betaad (ntestDADM=1 and 2) and betaad_SC (mhd/umuscl.f90)
! No global state: parameters and precomputed quantities live in
! type(nimhd_t), stored in ramses_t (s%nimhd) and filled in init_time,
! as cooling_t. No dependency on the rest of RAMSES II (standalone test).
!################################################################
!################################################################
module nimhd_ionisation
  implicit none

  !--------------------------------------------------------------
  ! Physical constants (cgs), as in RAMSES_ISM phys_const
  !--------------------------------------------------------------
  real(kind=8),parameter::e_el_stat  = 4.8d-10      ! Electron charge in statcoulomb
  real(kind=8),parameter::m_el       = 9.109d-28    ! Electron mass in grams
  real(kind=8),parameter::clight_loc = 3d10         ! Speed of light
  real(kind=8),parameter::mH_loc     = 1.67d-24     ! Mass of an hydrogen atom
  real(kind=8),parameter::kb_loc     = 1.38d-16     ! Boltzmann constant
  real(kind=8),parameter::pi_loc     = 3.141592653589793238462643383279d0
  ! Constants used by RAMSES_ISM in betaad_SC (cooling_module and constants)
  real(kind=8),parameter::clight_ism = 2.9979250d+10
  real(kind=8),parameter::mH_ism     = 1.6600000d-24
  ! Constants of RAMSES II (cooling/constants.f90), for scale_T2 as in amr/units.f90
  real(kind=8),parameter::mH_r2      = 1.6605390d-24
  real(kind=8),parameter::kB_r2      = 1.3806490d-16

  !--------------------------------------------------------------
  ! Fixed constants of the ionisation model (RAMSES_ISM ionisation_commons)
  !--------------------------------------------------------------
  integer,parameter     :: ndust_ions=5
  integer,parameter     :: ncharge=3*ndust_ions+2   ! zd(1:nd), ni, ne, n_k(1:nd), a_k(1:nd)
  real(kind=8),parameter:: mu_H2             = 2.8d0     ! Gas mass per H2 molecule incl. He (in mH)
  real(kind=8),parameter:: mu_ions           = 25.0d0    ! Mean ion mass (in units of mH_loc)
  real(kind=8),parameter:: stickeff_el       = 0.5d0     ! Sticking coefficient of electrons
  integer,parameter     :: nitermax_ionis    = 1000      ! Maximum number of iterations
  real(kind=8),parameter:: psi0_ionis        = -2.5d0    ! Initial guess for psi_min
  real(kind=8),parameter:: epsone            = 0.99999d0 ! Maximal electron fraction (1 is a singularity)
  real(kind=8),parameter:: default_dtg       = 0.01d0
  real(kind=8),parameter:: default_graindens = 2.3d0

  !--------------------------------------------------------------
  ! State of the AD/ionisation model (one per rank, s%nimhd)
  !--------------------------------------------------------------
  type nimhd_t
     ! Copied from run_t (&NONIDEALMHD_PARAMS) in init_time
     integer     :: ntestDADM          = 2
     real(kind=8):: gammaAD            = 1.0d0
     real(kind=8):: rhoi0              = 1.0d0
     real(kind=8):: rho_threshold      = 1.d-10
     real(kind=8):: mu_gas             = 2.31d0
     logical     :: self_consistent_ionis = .false.
     real(kind=8):: plaw_mrn           = 3.5d0
     real(kind=8):: grainsize_min_ion  = 5d-7
     real(kind=8):: grainsize_max_ion  = 250d-7
     real(kind=8):: zeta_ionis_default = 5d-17
     real(kind=8):: epsilon_ionis      = 1d-6
     ! Computed by init_nimhd
     real(kind=8):: scale_d=1.0d0, scale_l=1.0d0, scale_t=1.0d0, scale_v=1.0d0, scale_T2=1.0d0
     real(kind=8):: psi_min_ionis = -3.23d0              ! psi at eps=epsone
     real(kind=8),dimension(1:ndust_ions):: distribution        = 1.0d0
     real(kind=8),dimension(1:ndust_ions):: grainsize_ion       = 1.0d0
     real(kind=8),dimension(1:ndust_ions):: grainsize_ion_minus = 1.0d0
     real(kind=8),dimension(1:ndust_ions):: grainsize_ion_plus  = 1.0d0
  end type nimhd_t

contains
  !################################################################
  subroutine init_nimhd(n,units_density,units_length,units_time)
    ! Units, MRN distribution and psi_min, as in RAMSES_ISM read_hydro_params.
    ! The parameter fields of n must be set before the call.
    type(nimhd_t),intent(inout)::n
    real(kind=8),intent(in)::units_density,units_length,units_time
    n%scale_d=units_density
    n%scale_l=units_length
    n%scale_t=units_time
    n%scale_v=n%scale_l/n%scale_t
    n%scale_T2=mH_r2/kB_r2*n%scale_v**2     ! T/mu in K = p/rho * scale_T2, as amr/units.f90
    if(n%self_consistent_ionis)then
       call compute_dust_distrib(n)
       call init_PSI(n,n%psi_min_ionis)
    endif
  end subroutine init_nimhd
  !################################################################
  subroutine compute_dust_distrib(n)
    type(nimhd_t),intent(inout)::n
    real(kind=8) :: eta_dust
    integer  :: idust

    eta_dust= (n%grainsize_max_ion/n%grainsize_min_ion)**(1./ndust_ions)

    do idust=1,ndust_ions
       n%grainsize_ion_minus(idust)  = n%grainsize_min_ion*eta_dust**(idust-1)
       n%grainsize_ion_plus(idust)   = n%grainsize_min_ion*eta_dust**(idust)
       n%grainsize_ion(idust)        = sqrt(n%grainsize_ion_minus(idust)*n%grainsize_ion_plus(idust))
    end do

    do idust=1,ndust_ions
       n%distribution(idust) = (n%grainsize_ion_plus(idust)**(4-n%plaw_mrn)-n%grainsize_ion_minus(idust)**(4-n%plaw_mrn)) &
            & /(n%grainsize_ion_plus(ndust_ions)**(4-n%plaw_mrn)-n%grainsize_ion_minus(1)**(4-n%plaw_mrn))
    end do
  end subroutine compute_dust_distrib
  !################################################################
  subroutine init_PSI(n,psi_loc)
    type(nimhd_t),intent(in)::n
    real(kind=8) :: psi_loc, fpsi, dfdpsi,convergence_ionis, thetai, psi0
    integer :: niter_ionis

    psi0              = psi0_ionis
    convergence_ionis = 1d4
    niter_ionis       = 0
    thetai=stickeff_el*dsqrt(mu_ions*mH_loc/m_el)
    do while(convergence_ionis>n%epsilon_ionis.and.niter_ionis<nitermax_ionis)
       psi_loc=psi0
       fpsi=(1.d0-psi_loc)/(epsone*thetai)*exp(-psi_loc)-1.0d0
       dfdpsi=-exp(-psi_loc)/(epsone*thetai)-(1.d0-psi_loc)/(epsone*thetai)*exp(-psi_loc)
       psi_loc=psi_loc-fpsi/dfdpsi
       convergence_ionis=abs(fpsi)
       niter_ionis=niter_ionis+1
       psi0=psi_loc
    end do
    psi_loc =psi0
  end subroutine init_PSI
  !################################################################
  subroutine compute_charges(n,ni,ne,zd,nH_loc, n_k, T, l_grain_loc, zeta_ionis, psi_guess, psi_new, ndust)
    type(nimhd_t),intent(in)::n
    integer :: ndust,idust
    real(kind=8),intent(out)   :: ni,ne
    real(kind=8),intent(inout) :: psi_new   ! in: starting guess (warm start), out: converged psi
    real(kind=8),dimension(1:ndust),intent(out) :: zd
    real(kind=8) :: nH_loc, T,psi_guess,thetai,zeta_ionis
    real(kind=8),dimension(1:ndust) :: l_grain_loc, n_k,tau_k,alpha_k
    real(kind=8) :: psi_loc,sigmav_ie,vi
    real(kind=8) :: convergence_ionis
    real(kind=8) :: fpsi, eps_psi, eps_theta,n_i_loc,dfdpsi,dni_dpsi
    integer :: niter_ionis
    real(kind=8) :: psi_lo, psi_hi, psi_try
    logical :: dustfree

    convergence_ionis = 1d4
    niter_ionis       = 0

    thetai=stickeff_el*dsqrt(mu_ions*mH_loc/m_el)
    ! Ion electron collisional cross-section
    sigmav_ie=(2d-7)/dsqrt(T/300.0d0)
    ! Reduced dust temperature
    tau_k = l_grain_loc*kb_loc*T/e_el_stat**2.
    ! Ion thermal velocity
    vi=dsqrt(8.0d0*kb_loc*T/(pi_loc*mu_ions*mH_loc))
    ! Variable alpha_k for convenience (Marchand et al. 2021)
    alpha_k=dsqrt(8.0d0/(pi_loc*tau_k))

    dustfree = (sum(n_k(:)*l_grain_loc(:)**2) <= 0.0d0)
    convergence_ionis=1d4
    niter_ionis=0

    psi_lo  = psi_guess          ! f > 0 on this side
    psi_hi  = 0.0d0              ! f = -1 at psi = 0
    psi_loc = psi_new
    if(.not.(psi_loc>psi_guess .and. psi_loc<0.0d0)) psi_loc = -1.0d0

    do while(convergence_ionis>n%epsilon_ionis .and. niter_ionis<nitermax_ionis .and. .not.dustfree)

       ! Electron fraction
       eps_psi  = (1.0d0-psi_loc)/thetai*exp(-psi_loc)
       eps_theta= eps_psi*thetai
       ! Ion number density
       n_i_loc  = sum(-(psi_loc*tau_k(:)+(1.0d0-eps_theta**2.0)/(1.0d0+eps_theta*alpha_k(:)+eps_theta**2.0))*n_k(:)/(1.0d0-eps_psi))

       ! f(psi), the function we try to zero
       fpsi=sigmav_ie*eps_psi*n_i_loc**2.0/(zeta_ionis*nH_loc)+n_i_loc*vi/(zeta_ionis*nH_loc)* &
            & (sum(n_k(:)*pi_loc*l_grain_loc(:)**2.0*((1.0d0-psi_loc)+(2.0d0/tau_k(:))*(eps_theta**2.0+eps_theta) &
            & /(1.0d0+eps_theta*alpha_k(:)+eps_theta**2.0))))-1.0d0

       dni_dpsi   = -1.0d0/(1.0d0-eps_psi)**2.*(-eps_psi*(2.0d0-psi_loc)/(1.0d0-psi_loc))&
            &*(sum(n_k(:)*(-eps_theta**4.0 + (4.0d0*thetai**2.-thetai**3.*alpha_k(:))*eps_psi**2.&
            &+(2.0d0*thetai*alpha_K(:)-4.0d0*thetai**2.0)*eps_psi +1.0d0 - thetai*alpha_k(:))/(1.0d0 + eps_theta*alpha_k(:) + eps_theta**2.0d0)**2.0))&
            &-(psi_loc/(1.0d0-eps_psi)*(-eps_psi*(2.0d0-psi_loc)/(1.0d0-psi_loc))+1.0d0)*sum(n_k(:)*tau_k(:))/(1.0d0-eps_psi)

       dfdpsi=sigmav_ie*n_i_loc/(zeta_ionis*nH_loc)*(n_i_loc*(-eps_psi*(2.0d0-psi_loc)/(1.0d0-psi_loc))+2.0d0*eps_psi*dni_dpsi)+2.0d0*n_i_loc*vi/&
            &(zeta_ionis*nH_loc)*(eps_theta**2.+eps_theta)*((dni_dpsi/n_i_loc+(-eps_psi*(2.0d0-psi_loc)/(1.0d0-psi_loc))*(2.0d0*eps_theta+1.0d0)/(eps_psi*(1.0+eps_theta)))&
            &*(sum(n_k(:)*pi_loc*l_grain_loc(:)**2.0/(tau_k(:)*(1.0d0+eps_theta*alpha_k(:)+eps_theta**2.0d0))))&
            &-((-eps_psi*(2.0d0-psi_loc)/(1.0d0-psi_loc))*sum(n_k(:)*pi_loc*l_grain_loc(:)**2.0*(2.0d0*eps_psi*thetai**2.+thetai*alpha_k(:))&
            &/(tau_k(:)*(1.0d0+eps_theta*alpha_k(:)+eps_theta**2.0d0)**2.0d0))))+n_i_loc*vi/(zeta_ionis*nH_loc)*(dni_dpsi/n_i_loc*(1.0d0-psi_loc)-1.0d0)*(sum(n_k(:)*pi_loc*l_grain_loc(:)**2.0))

       convergence_ionis=abs(fpsi)
       if(convergence_ionis<=n%epsilon_ionis) exit     ! keep the psi where f was evaluated
       ! Update the bracket
       if(fpsi>0.0d0) then
          psi_lo = psi_loc
       else
          psi_hi = psi_loc
       end if
       ! Root pinned against psi_guess: not enough dust, eps would need to exceed epsone
       if(psi_hi-psi_guess < 1.0d-6*abs(psi_guess)) then
          dustfree = .true.
          exit
       end if
       ! Newton step, bisection if it leaves the bracket
       psi_try = psi_loc-fpsi/dfdpsi
       if(.not.(psi_try>psi_lo .and. psi_try<psi_hi)) psi_try = 0.5d0*(psi_lo+psi_hi)
       psi_loc = psi_try
       niter_ionis=niter_ionis+1
    end do

    if(dustfree) then
       ! Gas-phase recombination only: zeta nH = sigmav_ie n_i n_e, n_e = eps n_i
       eps_psi = epsone
       ni = sqrt(zeta_ionis*nH_loc/(sigmav_ie*eps_psi))
       ne = eps_psi*ni
       do idust=1,ndust
          zd(idust)=psi_guess*tau_k(idust)+(1.0d0-eps_psi**2*thetai**2)/(1.0d0+eps_psi*thetai*alpha_k(idust)+eps_psi**2*thetai**2)
       end do
       psi_new=psi_guess
    else
       eps_psi=(1.0d0-psi_loc)/thetai*exp(-psi_loc)
       ni=0.0d0
       do idust=1,ndust
          zd(idust)=psi_loc*tau_k(idust)+(1.0d0-eps_psi**2*thetai**2)/(1.0d0+eps_psi*thetai*alpha_k(idust)+eps_psi**2*thetai**2)
          ni= ni-zd(idust)*n_k(idust)/(1.0d0-eps_psi)
       end do
       ne=eps_psi*ni
       psi_new=psi_loc
    end if
  end subroutine compute_charges
  !################################################################
  double precision function tau_i(nH,T)
    real(kind=8) :: nH,T
    real(kind=8) :: mu_i,vrms_i,sigmav_ions,as_He_ions
    as_He_ions  = 1.14
    mu_i        = 2.0d0*mH_loc*mu_ions*mH_loc/(2.0d0*mH_loc+mu_ions*mH_loc) ! Guillet et al.
    vrms_i      = sqrt(8.0d0*kb_loc*T/(pi_loc*mu_i))*1d-5  ! km/s for the Pinto & Galli 2008 fit
    sigmav_ions = 2.4d-9  *vrms_i**0.6
    tau_i       = 1.0d0/as_He_ions*((mu_ions*mH_loc+2.0d0*mH_loc)/(2.0d0*mH_loc))/sigmav_ions/nH
  end function tau_i
  !################################################################
  double precision function tau_el(nH,T)
    real(kind=8) :: nH,T
    real(kind=8) :: mu_el,vrms_el,sigmav_el,as_He_el
    as_He_el     = 1.16
    mu_el        = 2.0d0*mH_loc*m_el/(m_el+2.0d0*mH_loc) ! Guillet et al.
    vrms_el      = sqrt(8.0d0*kb_loc*T/(pi_loc*mu_el))*1d-5 ! km/s for the Pinto & Galli 2008 fit
    sigmav_el    = 3.16d-11*vrms_el**1.3
    tau_el       = 1.0d0/as_He_el*((m_el+2.0d0*mH_loc)/(2.0d0*mH_loc))/sigmav_el/nH
  end function tau_el
  !################################################################
  double precision function tau_d(adust,rhograin,nH,T,m_gas)
    real(kind=8) :: nH,T,rhograin
    real(kind=8) :: m_gas ! mu mH
    real(kind=8) :: adust
    tau_d = rhograin*adust/(nH*m_gas*sqrt(8.0d0*kb_loc*T/m_gas/pi_loc))
  end function tau_d
  !################################################################
  double precision function sigma_j(np,zp,taup,mp)
    real(kind=8) :: np,zp,taup,mp
    sigma_j = np*(zp*e_el_stat)**2.*taup/mp
  end function sigma_j
  !################################################################
  double precision function Omega_j_over_B(mass_part,charge)
    real(kind=8) :: charge    ! In units of e
    real(kind=8) :: mass_part ! Mass of the particle in gram
    Omega_j_over_B  = charge*e_el_stat/clight_loc/mass_part
  end function Omega_j_over_B
  !################################################################
  double precision function SigmaP(sigmaj,omegaj_B,tauj,B_gauss)
    real(kind=8) :: sigmaj,omegaj_B,tauj,B_gauss,x
    x = omegaj_B*B_gauss*tauj
    SigmaP = sigmaj/(1.0d0+x*x)
  end function SigmaP
  !################################################################
  double precision function SigmaH(sigmaj,omegaj_B,tauj,B_gauss)
    real(kind=8) :: sigmaj,omegaj_B,tauj,B_gauss,x
    x = omegaj_B*B_gauss*tauj
    SigmaH = -sigmaj*x/(1.0d0+x*x)
  end function SigmaH
  !################################################################
  subroutine cell_charges(n,rho,temp,psi,charges)
    ! Charges of one cell, as in RAMSES_ISM ctoprim (NDUST==0 branch)
    ! rho in code units, temp in K, psi: in starting guess / out converged
    type(nimhd_t),intent(in)::n
    real(kind=8),intent(in)::rho,temp
    real(kind=8),intent(inout)::psi
    real(kind=8),dimension(1:ncharge),intent(out)::charges
    real(kind=8)::ni_loc,ne_loc,gas_density
    real(kind=8),dimension(1:ndust_ions)::zd_loc,n_k,l_grain_loc
    integer::idust_ion

    gas_density = rho*n%scale_d/(mu_H2*mH_ism)
    do idust_ion=1,ndust_ions
       n_k(idust_ion) = default_dtg*n%distribution(idust_ion)*rho*n%scale_d &
            & /(4./3.*acos(-1.0d0)*default_graindens*n%grainsize_ion(idust_ion)**3.0d0)
       l_grain_loc(idust_ion) = n%grainsize_ion(idust_ion)
    end do
    call compute_charges(n,ni_loc,ne_loc,zd_loc,gas_density,n_k,temp,l_grain_loc, &
         & n%zeta_ionis_default,n%psi_min_ionis,psi,ndust_ions)
    do idust_ion = 1,ndust_ions
       charges(idust_ion) = zd_loc(idust_ion)
       charges(ndust_ions+2+idust_ion)   = n_k(idust_ion)
       charges(2*ndust_ions+2+idust_ion) = l_grain_loc(idust_ion)
    end do
    charges(ndust_ions+1) = ni_loc
    charges(ndust_ions+2) = ne_loc
  end subroutine cell_charges
  !################################################################
  double precision function betaad_SC(n,rhon,charge_abundancesn,bsquare,temper)
    ! RAMSES_ISM betaad_SC: eta_A/B^2 in code units (rhon, bsquare in code units, temper in K)
    type(nimhd_t),intent(in)::n
    real(kind=8) :: rhon,ne,ni,bsquare,temper,bCGS
    real(kind=8) :: sigma_o,sigma_h,sigma_p,eta_A
    real(kind=8) :: nH2
    real(kind=8),dimension(1:ncharge):: charge_abundancesn
    real(kind=8),dimension(1:ndust_ions+2):: tau_js,Omega_js_B,Sigma_js
    real(kind=8),dimension(1:ndust_ions):: n_k,zd,adust,mdust,ddust
    integer :: idust

    bCGS = sqrt(bsquare*(4.d0*acos(-1.0d0)*n%scale_d*(n%scale_v)**2))

    do idust=1,ndust_ions
       adust(idust)     = charge_abundancesn(2*ndust_ions+2+idust)
       ddust(idust)     = default_graindens
       mdust(idust)     = 4./3.*acos(-1.0d0)*ddust(idust)*adust(idust)**3
       n_k(idust)       = charge_abundancesn(ndust_ions+2+idust)
       zd(idust)        = charge_abundancesn(idust)
    end do
    ni = charge_abundancesn(ndust_ions+1)
    ne = charge_abundancesn(ndust_ions+2)

    ! /!\ Only deliberate change from RAMSES_ISM: tau_d gets the gas number density
    ! rho*scale_d/(mu_gas mH) instead of rho in code units. Identical when
    ! scale_d = mu_gas*mH (RAMSES_ISM collapse units), correct for any units.
    nH2 = rhon*n%scale_d/(n%mu_gas*mH_ism)
    do idust =1,ndust_ions
       tau_js(idust)     =  tau_d(adust(idust),ddust(idust),nH2,temper,n%mu_gas*mH_ism)
       Sigma_js(idust)   =  sigma_j(n_k(idust),zd(idust),tau_js(idust),mdust(idust))
       Omega_js_B(idust) =  Omega_j_over_B(mdust(idust),zd(idust))
    end do

    nH2 = rhon*n%scale_d/(mu_H2*mH_ism)   ! Pinto & Galli rates are per H2 (He in as_He)
    tau_js(ndust_ions+1)     =  tau_i(nH2,temper)
    Sigma_js(ndust_ions+1)   =  sigma_j(ni,1.0d0,tau_js(ndust_ions+1),mu_ions*mH_ism)
    Omega_js_B(ndust_ions+1) =  Omega_j_over_B(mu_ions*mH_ism,1.0d0)

    tau_js(ndust_ions+2)     = tau_el(nH2,temper)
    Sigma_js(ndust_ions+2)   = sigma_j(ne,-1.0d0,tau_js(ndust_ions+2),m_el)
    Omega_js_B(ndust_ions+2) = Omega_j_over_B(m_el,-1.0d0)

    sigma_o = 0.0d0
    sigma_P = 0.0d0
    sigma_H = 0.0d0
    do idust =1,ndust_ions+2
       sigma_o = sigma_o + Sigma_js(idust)
       sigma_P = sigma_P + SigmaP(Sigma_js(idust),Omega_js_B(idust),tau_js(idust),bCGS)
       sigma_H = sigma_H + SigmaH(Sigma_js(idust),Omega_js_B(idust),tau_js(idust),bCGS)
    end do

    eta_a=(sigma_p/(sigma_p*sigma_p+sigma_H*sigma_H)-1.0d0/sigma_o)*(clight_ism*clight_ism/(4.0d0*pi_loc))/(n%scale_l*n%scale_l)*n%scale_t
    betaad_SC=eta_A/bsquare
  end function betaad_SC
  !################################################################
  double precision function betaad_cell(n,rho,bsquare,temper,charges)
    ! AD coefficient of a cell (code units), without the time step threshold:
    ! eta_AD = betaad_cell * B^2, EMF_AD = betaad_cell * (J x B) x B
    type(nimhd_t),intent(in)::n
    real(kind=8)::rho,bsquare,temper
    real(kind=8),dimension(1:ncharge)::charges
    if(n%ntestDADM==1)then
       betaad_cell=1.d0/(n%gammaAD*n%rhoi0*rho)
    else
       betaad_cell=betaad_SC(n,max(rho,n%rho_threshold),charges,bsquare,temper)
    endif
  end function betaad_cell
  !################################################################
  double precision function cell_temperature(n,rho,p)
    ! T in K from code density and pressure (barotropic/isothermal EOS: p = rho kT/(mu mH))
    type(nimhd_t),intent(in)::n
    real(kind=8)::rho,p
    cell_temperature=p/rho*n%scale_T2*n%mu_gas
  end function cell_temperature
end module nimhd_ionisation

