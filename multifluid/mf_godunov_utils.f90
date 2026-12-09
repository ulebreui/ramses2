!###########################################################
!###########################################################
!###########################################################
!###########################################################
! Multifluid dust (port of RAMSES_ISM multifluid/mf_godunov_utils.f90):
! CFL time step and Riemann solver of one dust fluid.
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NFLUID>0
subroutine cmpdt_mf(r,ud,gg,dx,dt)
  use amr_parameters, only: ndim
  use amr_commons, only: run_t
  use const
  implicit none
  type(run_t)::r
  real(kind=8)::dx,dt
  real(kind=8),dimension(1:4)::ud
  real(kind=8),dimension(1:ndim)::gg
  !----------------------------------------------------------------------
  ! CFL time step of one dust fluid (RAMSES_ISM mf_cmpdt, written as cmpdt)
  ! ud: rho_d, rho_d vx, rho_d vy, rho_d vz
  ! Wave speed: dust velocity + mf_cs (0: pressureless)
  !----------------------------------------------------------------------
  real(kind=8)::dtcell,rhod,ctot,grav
  integer::idim

  ! Density
  rhod = max(ud(1),r%smallr)

  ! Compute wave speed (note that we use ndim here, not 3)
  ctot = zero
  do idim = 1,ndim
     ctot = ctot+abs(ud(idim+1))/rhod+r%mf_cs
  end do
  ctot = max(ctot,r%smallc)

  ! Compute gravity strength ratio
  grav = zero
  do idim = 1,ndim
     grav = grav+abs(gg(idim))
  end do
  grav = grav*dx/ctot**2
  grav = MAX(grav,0.0001d0)

  ! Compute maximum time step
  dt = r%courant_factor*dx/r%smallc
  dtcell = two*r%courant_factor*dx/(ctot*(one+sqrt(one+two*r%courant_factor*grav)))
  dt = min(dt,dtcell)

end subroutine cmpdt_mf
!###########################################################
!###########################################################
!###########################################################
!###########################################################

subroutine riemann_llf_mf(qleft,qright,fgdnv,params)
  use amr_commons, only: hydro_params_t
  use const
  implicit none
  ! LLFd Riemann solver for one dust fluid at one interface
  ! (RAMSES_ISM riemann_llf_mf, Verrier et al. 2025, Appendix A)
  ! States: 1 density, 2 normal velocity, 3-4 tangential velocities
  ! Fluxes: 1 mass, 2 normal momentum, 3-4 tangential momenta
  ! mf_cs: dust sound speed (0: pressureless)
  ! dummy arguments
  type(hydro_params_t)::params
  real(kind=8),dimension(1:4)::qleft,qright
  real(kind=8),dimension(1:4)::fgdnv

  real(kind=8),dimension(1:4)::fleft,fright
  real(kind=8),dimension(1:4)::uleft,uright
  real(kind=8)::cmax,cs2
  integer::n

  cs2 = params%mf_cs**2

  !===========================
  ! Compute maximum wave speed
  !===========================
  cmax = min(max(abs(qleft(2)),abs(qright(2)))+params%mf_cs,params%smax_cap)

  !===============================
  ! Compute conservative variables
  !===============================
  ! Mass density
  uleft (1) = qleft (1)
  uright(1) = qright(1)
  ! Normal and transverse momenta
  do n = 2,4
     uleft (n) = qleft (1)*qleft (n)
     uright(n) = qright(1)*qright(n)
  end do

  !==============================
  ! Compute left and right fluxes
  !==============================
  ! Mass density
  fleft (1) = qleft (2)*uleft (1)
  fright(1) = qright(2)*uright(1)
  ! Normal momentum
  fleft (2) = qleft (2)*uleft (2) + cs2*qleft (1)
  fright(2) = qright(2)*uright(2) + cs2*qright(1)
  ! Transverse momentum
  do n = 3,4
     fleft (n) = qleft (2)*uleft (n)
     fright(n) = qright(2)*uright(n)
  end do

  !=============================
  ! Compute Lax-Friedrich fluxes
  !=============================
  do n = 1,4
     fgdnv(n) = half*(fleft(n)+fright(n)-cmax*(uright(n)-uleft(n)))
  end do

end subroutine riemann_llf_mf

#endif