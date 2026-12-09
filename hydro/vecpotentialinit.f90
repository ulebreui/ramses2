!================================================================
!================================================================
!================================================================
!================================================================
subroutine vecpotentialinit(r,g,x,A,idim,nn)
  use amr_parameters, only: ndim, nvector
  use amr_commons, only: run_t, global_t
  use constants, only: M_sun
  implicit none
  type(run_t)::r
  type(global_t)::g
  integer::nn                                 ! Number of cells
  integer::idim                               ! Direction of the component
  real(kind=8),dimension(1:nvector)::A        ! Vector potential component
  real(kind=8),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !================================================================
  ! This routine generates initial conditions for RAMSES.
  ! Positions are in user (aka code) units:
  ! x(i,1:ndim) are in [0,box_size]**ndim.
  ! A is the component of the vector potential corresponding
  ! to direction idim.
  ! A(:) is in user (aka code) units.
  !================================================================
#define LOOP 4
#define OT 5
#define PONO 6
#define CURRENTSHEET 7
#define CR_LOOP 8
#define BELTRAMI 9
#define CPAW 12
#define COLLAPSE_ISM 13
#define CSHOCK 14

#if INIT==COLLAPSE_ISM
  real(kind=8)::xx,yy,rc2,f,r0,d0,cs2,B0,dB,mass_c_cu,pi
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
#endif
  integer::i
#if INIT==LOOP
  real(kind=8)::R0, A0, xx, yy
#endif
#if INIT==OT
  real(kind=8)::B0, pi, xx, yy
#endif
#if INIT==CPAW
  real(kind=8)::c, ss
#endif
#if INIT==PONO
  real(kind=8)::A0, twopi, xx, yy, zz, rr, tt
#endif
#if INIT==CR_LOOP
  real(kind=8)::A0, xx, yy
#endif
#if INIT==BELTRAMI
  real(kind=8)::B0, kx
#endif
#if INIT==CSHOCK
  real(kind=8)::xjump
#endif
#if INIT==CURRENTSHEET
  real(kind=8)::B0, pi, xx, yy, tt
#else
  do i = 1,nn
     A(i)=0.0
  end do
#endif

#if INIT==LOOP
  R0 = 0.3
  A0 = 1d-3
  do i = 1,nn
     xx = x(i,1)-r%box_size(1)/2.0
     yy = x(i,2)-r%box_size(2)/2.0
     if(idim==1)A(i) = 0.0
     if(idim==2)A(i) = 0.0
     if(idim==3)A(i) = A0*max(R0-sqrt(xx**2+yy**2),0.0d0)
  end do
#endif

#if INIT==OT
  pi = ACOS(-1.0d0)
  B0 = 1.0/sqrt(4.0*pi)
  do i = 1,nn
     xx = x(i,1)
     yy = x(i,2)
     A(i) = 0.0
     if(idim==3)A(i) = B0*(cos(4.0*pi*xx)/(4.0*pi)+cos(2.0*pi*yy)/(2.0*pi))
  end do
#endif

#if INIT==CPAW
  ! dB = 0.1 (sin(s) e1 + cos(s) e2), s = 2 pi (x+y), e1 = (-1,1,0)/sqrt(2), e2 = z.
  c = 0.1d0/(2.0d0*ACOS(-1.0d0)*sqrt(2.0d0))
  do i = 1,nn
     ss = 2.0d0*ACOS(-1.0d0)*(x(i,1)+x(i,2))
     if(idim==1)A(i) = -c*sin(ss)/sqrt(2.0d0)
     if(idim==2)A(i) = +c*sin(ss)/sqrt(2.0d0)
     if(idim==3)A(i) = c*cos(ss)
  end do
#endif

#if INIT==CSHOCK
  ! C-shock (RAMSES_ISM nimhd-cshock-ad): By = B_ave - dAz/dx
  ! By = B_ave for x < xjump, B_region(2) beyond (Az piecewise linear in x)
  xjump=r%x_center(1)+0.5d0*r%length_x(1)
  do i = 1,nn
     A(i) = 0.0
     if(idim==3)A(i) = -(r%B_region(2)-r%B_ave)*max(x(i,1)-xjump,0.0d0)
  end do
#endif

#if INIT==PONO
  A0 = 0.1
  twopi = 2.0d0*ACOS(-1.0d0)
  do i = 1,nn
     xx = x(i,1)-r%box_size(1)/2.0
     yy = x(i,2)-r%box_size(2)/2.0
     zz = x(i,3)
     rr = sqrt(xx**2+yy**2)
     if(rr > 0.0.and.rr < 2.0)then
        if(yy>0)then
           tt=acos(xx/rr)
        else
           tt=-acos(xx/rr)+twopi
        endif
        A(i) = A0*(2d0-rr)*rr*cos(tt)*sin(twopi*zz/r%box_size(1))
        if(idim==1)A(i) = A(i)*cos(tt)
        if(idim==2)A(i) = A(i)*sin(tt)
        if(idim==3)A(i) = 0.0
     else
        A(i)=0.0
     endif
  end do
#endif

#if INIT==CURRENTSHEET
  pi = ACOS(-1.0d0)
  B0 = sqrt(4.0*pi)
  do i = 1,nn
     xx = x(i,1)
     yy = x(i,2)
     if(xx<=0.5)then
        A(i) = B0*xx
     else if(xx<=1.5)then
        A(i) = B0 * (1.0 - xx)
     else
        A(i) = B0*(xx - 2.0)
     endif
     if(idim/=3)A(i) = 0.0
  end do
#endif

#if INIT==CR_LOOP
  A0 = 1d0
  do i = 1,nn
     xx = x(i,1)-r%box_size(1)/2.0
     yy = x(i,2)-r%box_size(2)/2.0
     if(idim==1)A(i) = 0.0
     if(idim==2)A(i) = 0.0
     if(idim==3)A(i) = A0*(-sqrt(xx**2+yy**2))
  end do
#endif

#if INIT==BELTRAMI
  ! B = B0*(0,sin(kx*x),cos(kx*x)) satisfies curl B = kx*B
  B0 = 0.1
  kx = 2.0d0*ACOS(-1.0d0)/r%box_size(1)
  do i = 1,nn
     if(idim==2)A(i) = B0/kx*sin(kx*x(i,1))
     if(idim==3)A(i) = B0/kx*cos(kx*x(i,1))
  end do
#endif

#if INIT==COLLAPSE_ISM
  ! A = A_phi e_phi: Bz = dB for rc<r0, 0 outside (ambient field is C_ave)
  pi=acos(-1.0d0)
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  mass_c_cu=r%mass_c*(M_sun/scale_m)
  cs2=r%eos_T2/scale_T2
  r0=2.0d0*r%alpha_dense_core*mass_c_cu/(5.0d0*cs2)
  d0=3.0d0*mass_c_cu/(4.0d0*pi*r0**3)
  B0=sqrt(4.0d0*pi/5.0d0)/0.53d0*r%crit*d0*r0
  dB=B0*(1.0d0-r%contrast**(-2.0d0/3.0d0))
  do i=1,nn
     xx=x(i,1)-0.5d0*r%box_size(1)
     yy=x(i,2)-0.5d0*r%box_size(2)
     rc2=xx**2+yy**2
     if(rc2<=r0**2)then
        f=0.5d0*dB
     else
        f=0.5d0*dB*r0**2/rc2
     endif
     if(idim==1)A(i)=-f*yy
     if(idim==2)A(i)= f*xx
     if(idim==3)A(i)=0.0d0
  end do
#endif


end subroutine vecpotentialinit
