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
  use hydro_parameters, only: nvarspec
  use const
  implicit none
  ! LLFd Riemann solver for one dust fluid at one interface
  ! (RAMSES_ISM riemann_llf_mf, Verrier et al. 2025, Appendix A)
  ! States: 1 density, 2 normal velocity, 3-4 tangential velocities
  ! Fluxes: 1 mass, 2 normal momentum, 3-4 tangential momenta
  ! mf_cs: dust sound speed (0: pressureless)
  ! dummy arguments
  type(hydro_params_t)::params
  real(kind=8),dimension(1:nvarspec)::qleft,qright
  real(kind=8),dimension(1:nvarspec)::fgdnv

  real(kind=8),dimension(1:nvarspec)::fleft,fright
  real(kind=8),dimension(1:nvarspec)::uleft,uright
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
  do n = 2,nvarspec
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
  do n = 3,nvarspec
     fleft (n) = qleft (2)*uleft (n)
     fright(n) = qright(2)*uright(n)
  end do

  !=============================
  ! Compute Lax-Friedrich fluxes
  !=============================
  do n = 1,nvarspec
     fgdnv(n) = half*(fleft(n)+fright(n)-cmax*(uright(n)-uleft(n)))
  end do

end subroutine riemann_llf_mf


!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine riemann_hll_mf(qleft,qright,qleft_mf,qright_mf,fgdnv,params)
  use hydro_parameters, only: nprim, nener,nvarspec
  use amr_commons, only: hydro_params_t
  use const
  implicit none
  ! Common HLL Riemann solver for one dust fluid at one interface
  ! (RAMSES_ISM common_hll, HLLgd in Verrier et al. 2025).
  ! The gas flux is unchanged (riemann_hll or riemann_hll_mhd). The dust uses
  ! the HLL wave fan of the gas when its characteristics lie inside it,
  ! the upwind flux when the gas fan is supersonic, and LLFd otherwise.
  ! mf_common_hydro_switch: 0 automatic, 1 always LLFd, -1 always the gas fan.
  ! Gas states as in cmpflxm: 1 rho, 2 vn, 3-4 vt, 5 P (MHD: 6 Bn, 7-8 Bt).
  ! Dust states: 1 density, 2 normal velocity, 3-4 tangential velocities.
  ! mf_cs: dust sound speed (0: pressureless)
  ! dummy arguments
  type(hydro_params_t)::params
  real(kind=8),dimension(1:nprim)::qleft,qright
  real(kind=8),dimension(1:nvarspec)::qleft_mf,qright_mf
  real(kind=8),dimension(1:nvarspec)::fgdnv

  real(kind=8),dimension(1:nvarspec)::fleft,fright
  real(kind=8),dimension(1:nvarspec)::uleft,uright
  real(kind=8)::cl,cr,SLg,SRg,SL,SR,mfSL,mfSR,mfs,cs,cs2
  logical::llfd
  integer::n
#ifdef MHD
  real(kind=8),dimension(1:nprim)::ql,qr
#endif
#if NENER>0 && !defined(MHD)
  integer::irad
#endif

  cs = params%mf_cs
  cs2 = cs**2

  !=====================================
  ! Gas wave fan, as in riemann_hll(_mhd)
  !=====================================
#ifdef MHD
  ql = qleft
  qr = qright
  ql(6) = half*(qleft(6)+qright(6))
  qr(6) = ql(6)
  CALL find_speed_fast(ql,cl,params)
  CALL find_speed_fast(qr,cr,params)
#else
  cl = params%gamma*qleft(5)
  cr = params%gamma*qright(5)
#if NENER>0
  do irad = 1,nener
     cl = cl + params%gamma_rad(irad)*qleft(5+irad)
     cr = cr + params%gamma_rad(irad)*qright(5+irad)
  end do
#endif
  cl = sqrt(cl/max(qleft(1),params%smallr))
  cr = sqrt(cr/max(qright(1),params%smallr))
#endif
  SLg = min(qleft(2),qright(2))-max(cl,cr)
  SRg = max(qleft(2),qright(2))+max(cl,cr)
  SL = max(min(SLg,zero),-params%smax_cap)
  SR = min(max(SRg,zero), params%smax_cap)

  !==============================
  ! Dust wave fan (HLLgd or LLFd)
  !==============================
  llfd = .false.
  if(params%mf_common_hydro_switch==1)then
     ! Always LLFd
     llfd = .true.
  else if(params%mf_common_hydro_switch==-1)then
     ! Always the gas fan
     mfSL = SL
     mfSR = SR
  else
     if(SLg>zero)then
        ! Gas fan moves right: upwind from the left if the dust does too
        mfs = min(qleft_mf(2),qright_mf(2))-cs
        if(mfs>zero)then
           mfSL = zero
           mfSR = mfs
        else
           llfd = .true.
        endif
     else if(SRg<zero)then
        ! Gas fan moves left: upwind from the right if the dust does too
        mfs = max(qleft_mf(2),qright_mf(2))+cs
        if(mfs<zero)then
           mfSL = mfs
           mfSR = zero
        else
           llfd = .true.
        endif
     else
        ! Gas fan contains the interface: gas fan if the dust fan is inside it
        mfSL = min(qleft_mf(2),qright_mf(2))-cs
        mfSR = max(qleft_mf(2),qright_mf(2))+cs
        if(SLg<=mfSL.and.SRg>=mfSR)then
           mfSL = SL
           mfSR = SR
        else
           llfd = .true.
        endif
     endif
  endif
  if(llfd)then
     mfs = max(abs(qleft_mf(2)),abs(qright_mf(2)),params%smallc)+cs
     mfSL = -mfs
     mfSR = mfs
  endif

  !===============================
  ! Compute conservative variables
  !===============================
  ! Mass density
  uleft (1) = qleft_mf (1)
  uright(1) = qright_mf(1)
  ! Normal and transverse momenta
  do n = 2,nvarspec
     uleft (n) = qleft_mf (1)*qleft_mf (n)
     uright(n) = qright_mf(1)*qright_mf(n)
  end do

  !==============================
  ! Compute left and right fluxes
  !==============================
  ! Mass density
  fleft (1) = qleft_mf (2)*uleft (1)
  fright(1) = qright_mf(2)*uright(1)
  ! Normal momentum
  fleft (2) = qleft_mf (2)*uleft (2) + cs2*qleft_mf (1)
  fright(2) = qright_mf(2)*uright(2) + cs2*qright_mf(1)
  ! Transverse momentum
  do n = 3,nvarspec
     fleft (n) = qleft_mf (2)*uleft (n)
     fright(n) = qright_mf(2)*uright(n)
  end do

  !================
  ! Compute HLL fluxes
  !================
  do n = 1,nvarspec
     fgdnv(n) = (mfSR*fleft(n)-mfSL*fright(n)+mfSR*mfSL*(uright(n)-uleft(n)))/(mfSR-mfSL)
  end do

end subroutine riemann_hll_mf


#endif