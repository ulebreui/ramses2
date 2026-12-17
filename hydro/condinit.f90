!================================================================
!================================================================
!================================================================
!================================================================
module condinit_turb_module
contains
subroutine read_init_turb(filename,vturb)
  !--------------------------------------------------------------
  ! A routine to read a turbulent velocity field in the format of
  ! the RAMSES_ISM file init_turb.data: a line n, ind, seed1, seed2,
  ! seed3, then n**3 lines x, y, z, vx, vy, vz, with x fastest.
  ! Used by INIT=COLLAPSE_ISM and INIT=CLOUD.
  !--------------------------------------------------------------
  implicit none
  character(len=*),intent(in)::filename
  real(kind=8),dimension(:,:,:,:),allocatable,intent(out)::vturb
  integer::nt,ii,jj,kk
  real(kind=8),dimension(1:4)::idum   ! ind, seed1, seed2, seed3 (reals, as in RAMSES_ISM)
  real(kind=8)::xi,yi,zi,vx,vy,vz

  open(20,file=filename,form='formatted',status='old')
  read(20,*)nt,idum(1:4)
  allocate(vturb(1:3,1:nt,1:nt,1:nt))
  do kk=1,nt
     do jj=1,nt
        do ii=1,nt
           read(20,*)xi,yi,zi,vx,vy,vz
           vturb(1:3,ii,jj,kk)=(/vx,vy,vz/)
        end do
     end do
  end do
  close(20)
end subroutine read_init_turb
end module condinit_turb_module
!================================================================
!================================================================
!================================================================
!================================================================
subroutine condinit(r,g,x,q,dx,nn)
  use amr_parameters, only: ndim, nvector
  use hydro_parameters, only: nvar, nener
  use amr_commons, only: run_t, global_t
  use input_hydro_condinit_module, only: region_condinit
  use condinit_turb_module, only: read_init_turb
  use constants, only: kB, mH, M_sun, factG_in_cgs
  implicit none
  type(run_t)::r
  type(global_t)::g
  integer ::nn                            ! Number of cells
  real(kind=8)::dx                            ! Cell size
#ifdef MHD
  real(kind=8),dimension(1:nvector,1:nvar+3-ndim)::q ! Primitive variables
#else
  real(kind=8),dimension(1:nvector,1:nvar)::q ! Primitive variables
#endif
  real(kind=8),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !================================================================
  ! This routine generates initial conditions for RAMSES.
  ! Positions are in user (aka code) units:
  ! x(i,1:ndim) are in [0,box_size]**ndim.
  ! Q is the primitive variable vector. Conventions are here:
  ! Q(i,1): d, Q(i,2:4):u,v,w and Q(i,5): P.
  ! If nvar >= 6, remaining variables are treated as passive
  ! scalars or non-thermal energies in the hydro solver.
  ! For 1D MHD, Q(i,nvar+1) is By and Q(i,nvar+2) is Bz.
  ! For 2D MHD, Q(i,nvar+1) is Bz.
  ! Q(:,:) are in user (aka code) units.
  !================================================================
#define COEUR 1
#define INSTA 2
#define DOUBLEMACH 3
#define OT 4
#define PONO 5
#define ABC 6
#define CURRENTSHEET 7
#define RTZEQM 8
#define PANCAKE 9
#define ALFVENWAVE 10
#define COLLAPSE 11
#define CPAW 12
#define COLLAPSE_ISM 13
#define CLOUD 14

  real(kind=8)::pi
#ifdef DO_CR
  integer::icr
  real(kind=8)::xcr,ycr,zcr,rcr,theta,xcenter,ttmin,ttmax
#endif
#if INIT==CPAW
  integer::i
  real(kind=8)::ss
#endif
#if INIT==COEUR
  integer::i
  real(kind=8)::r2,rx,ry,rz,d,p,vx,vy,vz,r_trunc,r2_trunc,c2
  real(kind=8)::omega_code,AU,Msol,M,sigma,r_min,r2_min,omega_const,r_vortex,invr2_vortex
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
#elif INIT==INSTA
  integer::i,id,iu,iv,iw,ip,ix,iy
  real(kind=8)::x0,lambday,ky,lambdaz,kz,rho1,rho2,p0,v0,v1,v2
#elif INIT==DOUBLEMACH
  integer::i,id,iu,iv,iw,ip
  real(kind=8)::xp
#elif INIT==OT
  integer::i
  real(kind=8)::xc,yc
#elif INIT==PONO
  integer::i
  real(kind=8)::xx,yy,rr,vx,vy,vz,tt,omega,R0,twopi
#elif INIT==ABC
  integer::i
  real(kind=8)::xx,yy,zz,vx,vy,vz,A0,twopi
#elif INIT==CURRENTSHEET
  integer::i
  real(kind=8)::xc,yc,beta,v0
#elif INIT==RTZEQM
  integer::i
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
#elif INIT==PANCAKE
  integer::i
  real(kind=8)::del_ini,T2_ini
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
#elif INIT==ALFVENWAVE
  integer::i
  real(kind=8)::del_ini
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
#elif INIT==COLLAPSE
  integer::i
  real(kind=8)::x0,y0,z0,rc,rs,phi,xx,yy,zz
  real(kind=8)::r0,d0,p0,omega0,B0,mass_c_cu,scale_m
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8),parameter::delta_rho=0.1d0             ! m=2 density perturbation amplitude
  real(kind=8),parameter::alpha_dense_core=0.1d0      ! thermal-to-gravitational energy ratio
  real(kind=8),parameter::beta_dense_core=0.01d0      ! rotational-to-gravitational energy ratio
  real(kind=8),parameter::crit_dense_core=0.08d0      ! 1/mu for Bfield strength
  real(kind=8),parameter::theta_mag=0.0d0             ! angle in degrees for rotation misalignment between Bfield and rotation
  real(kind=8),parameter::mass_c=1.0d0                ! mass of the collapsing core in solar masses
  real(kind=8),parameter::Mach=0.0d0
  real(kind=8),parameter::T_eos=10.0d0
  real(kind=8),parameter::mu_gas=2.31d0
#elif INIT==COLLAPSE_ISM
  integer::i
  real(kind=8)::xx,yy,zz
  real(kind=8)::x0,y0,z0,rs,phi
  real(kind=8)::r0,d0,cs2,omega0,B0,mass_c_cu,scale_m
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8)::th,ct,st,xr,yr,xi,yi,zi,vrms,v2sum
  real(kind=8),dimension(1:3)::vt,vsum
  integer::ii,jj,kk,it,jt,kt,nt,nin
  real(kind=8),dimension(:,:,:,:),allocatable,save::vturb
  real(kind=8),dimension(1:3),save::vmean=0.0d0
  real(kind=8),save::vfac=0.0d0
#elif INIT==CLOUD
  integer::i,ii,jj,kk,it,jt,kt,nt
  real(kind=8)::xx,yy,zz,xi,yi,zi,eli,phi,th,ltb,dw,mtot
  real(kind=8)::mass_cu,cs,r_0,d_c,zeta,omega,p_wnm,vrms
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8),dimension(1:3)::vsum,v2sum
  real(kind=8),dimension(:,:,:,:),allocatable,save::vturb
  real(kind=8),dimension(1:3),save::vmean=0.0d0
  real(kind=8),save::vfac=0.0d0
#else
  ! Call built-in initial condition generator
  call region_condinit(r,g,x,q,dx,nn)
#endif

  pi=acos(-1.0d0)

  ! Add here, if you wish, some user-defined initial conditions
  ! ........

#if INIT==COEUR
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  ! constants
  AU=1.49598d13
  Msol= 1.98892d33
  ! mass, radius, and ratio of rotational to gravitational energy
  r_trunc=25*4000.*AU/scale_l
  r_min=10.*AU/scale_l
  r_vortex=4000.*AU/scale_l
  M=100.*Msol/scale_m
  sigma=M/(4*pi*r_trunc)
  r2_trunc=r_trunc**2
  r2_min=r_min**2
  invr2_vortex=1./r_vortex**2
  omega_const=0.1*sqrt(1./r2_trunc+invr2_vortex)*sqrt(M/r_trunc)
  c2=(18939.2/(scale_l/scale_t))**2
  do i=1,nn
     rx=x(i,1)-r%box_size(1)/2.
     ry=x(i,2)-r%box_size(2)/2.
     rz=x(i,3)-r%box_size(3)/2.
     !density
     r2=rx**2+ry**2+rz**2
     d=sigma/(r2+r2_min)
     omega_code=omega_const/sqrt(1.+invr2_vortex*r2)
     if (r2>=r2_trunc)then
        d=d*1.e-4
        omega_code=omega_code/sqrt(r2)*exp(10.*(r2_trunc-r2))
     end if
     !pressure
     p=d*c2
     !velocity
     vx=-omega_code*ry
     vy=omega_code*rx
     vz=0.
     ! primitive variables
     q(i,1)=d
     q(i,2)=vx
     q(i,3)=vy
     q(i,4)=vz
     q(i,5)=p
  end do
#endif

#if INIT==INSTA
  id=1; iu=2; iv=3; iw=4; ip=5
  x0=r%x_center(1)
  if(r%constant_gravity(2) .ne. 0)then
     ix=2
     iy=1
     iu=3
     iv=2
  else
     ix=1
     iy=2
     iu=2
     iv=3
  endif

  lambday=0.25
  ky=2.*acos(-1.0d0)/lambday
  lambdaz=0.25
  kz=2.*acos(-1.0d0)/lambdaz
  rho1=r%d_region(1)
  rho2=r%d_region(2)
  v1=r%v_region(1)
  v2=r%v_region(2)
  v0=0.1
  p0=10.
  do i=1,nn
     if(x(i,ix) < x0)then
        q(i,id)=rho1
        q(i,iu)=0.0
        q(i,iu)=v0*cos(ky*(x(i,iy)-lambday/2.))*exp(+ky*(x(i,ix)-x0))
        q(i,iv)=v1
        q(i,iw)=0.0D0
        q(i,ip)=p0+rho1*r%constant_gravity(ix)*x(i,ix)
     else
        q(i,id)=rho2
        q(i,iu)=0.0
        q(i,iu)=v0*cos(ky*(x(i,iy)-lambday/2.))*exp(-ky*(x(i,ix)-x0))
        q(i,iv)=v2
        q(i,iw)=0.0D0
        q(i,ip)=p0+rho1*r%constant_gravity(ix)*x0+rho2*r%constant_gravity(ix)*(x(i,ix)-x0)
     endif
  end do
#endif

#if INIT==DOUBLEMACH
  id=1; iu=2; iv=3; iw=4; ip=5
  do i=1,nn
     xp=x(i,1)-x(i,2)/tan(pi/3.0)-10./sin(pi/3.0)*g%t
     if(xp<1./6.)then
        q(i,id)=8.
        q(i,iu)=7.145
        q(i,iv)=-4.125
        q(i,iw)=0
        q(i,ip)=116.5
     else
        q(i,id)=r%gamma
        q(i,iu)=0.0
        q(i,iv)=0.0
        q(i,iw)=0.0
        q(i,ip)=1.0
     endif
  end do
#endif

#if INIT==OT
  do i=1,nn
     xc=x(i,1)
     yc=x(i,2)
     q(i,1)=25.0/(36.0*pi)
     q(i,2)=-sin(2.0*pi*yc)
     q(i,3)=+sin(2.0*pi*xc)
     q(i,4)=0.0
     q(i,5)=5.0/(12.0*pi)
#if NDIM==2
     q(i,nvar+1)=0.0 ! Bz
#endif
  end do
#endif

#if INIT==PONO
  R0=1.0
  twopi=2d0*ACOS(-1d0)
  do i=1,nn
     q(i,1)=1.0
     q(i,5)=1.0*(r%gamma-1.0)
     xx=x(i,1)-r%box_size(1)/2.
     yy=x(i,2)-r%box_size(2)/2.
     rr = SQRT(xx**2+yy**2)
     if(rr < 1.0)then
        omega=0.609711
        vz=0.792624
     else
        omega=0.0
        vz=0.0
     endif
     if(rr > 0.0)then
        if(yy > 0.0)then
           tt=acos(xx/rr)
        else
           tt=-acos(xx/rr)+twopi
        endif
        vx=-sin(tt)*rr*omega
        vy=+cos(tt)*rr*omega
     else
        vx=0.0
        vy=0.0
     endif
     q(i,2)=vx
     q(i,3)=vy
     q(i,4)=vz
  end do
#endif

#if INIT==ABC
  A0=1.0
  twopi=2d0*ACOS(-1d0)
  do i=1,nn
     q(i,1)=1.0
     q(i,5)=1.0*(r%gamma-1.0)
     xx=x(i,1)-r%box_size(1)/2.
     yy=x(i,2)-r%box_size(2)/2.
     zz=x(i,3)-r%box_size(3)/2.
     vx=A0*(cos(twopi*yy)+sin(twopi*zz))
     vy=A0*(sin(twopi*xx)+cos(twopi*zz))
     vz=A0*(cos(twopi*xx)+sin(twopi*yy))
     q(i,2)=vx
     q(i,3)=vy
     q(i,4)=vz
  end do
#endif

#if INIT==CURRENTSHEET
  beta = 0.1
  v0 = 0.1
  do i = 1,nn
     xc = x(i,1)
     yc = x(i,2)
     q(i,1) = 1.0
     q(i,2) = v0*sin(pi*yc)
     q(i,3) = 0.0
     q(i,4) = 0.0
     q(i,5) = 0.5*beta
#if NDIM==2
     q(i,nvar+1) = 0.0 ! Bz
#endif
  end do
#endif

#if INIT==RTZEQM
  ! get the units
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  ! Smoothly interpolate gas density between
  ! 1e-3 and 1e5, fix T to 10^4, and convert everything to code units
  ! note that this assumes a boxsize of 1 and Nx = Ny and unigrid
  do i = 1,nn
     q(i,1) = (10.d0**(x(i,1) * 8.d0 - 3.d0)) / scale_nH
     q(i,2) = 0.0 ! Vx
     q(i,3) = 0.0 ! Vy
     q(i,4) = 0.0 ! Vz
     q(i,5) = 1.d4 / scale_T2 ! Temperature is 10^4 K
  end do
#endif

#if INIT==PANCAKE
  del_ini = r%delta_ini ! Must match --delta_ini of utils/py/pancake.py
  ! get cgs units
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  ! Starting temperature T/mu (K): from the cooling model if any,
  ! otherwise adiabatic evolution capped by T_CMB (neutral gas, mu=1.22)
  if(r%cooling .or. r%neq_chem)then
     T2_ini = g%T2_start
  else
     T2_ini = min(1.356d-2/g%aexp**2, 2.726d0/g%aexp/1.22d0)
  endif
  do i = 1,nn
     q(i,1) = g%omega_b/g%omega_m/(1+del_ini*COS(2.0d0*pi*x(i,1)))
     q(i,2) = del_ini*g%vfact(1)*SIN(2.0d0*pi*x(i,1))/(2.0d0*pi)
     q(i,3) = 0.0 ! Vy
     q(i,4) = 0.0 ! Vz
     q(i,5) = q(i,1)*T2_ini/scale_T2 ! Pressure
  end do
#endif

#if INIT==CPAW
  ! Circularly polarized Alfven wave along n=(1,1,0)/sqrt(2), wavelength 1/sqrt(2).
  ! The field comes from vecpotentialinit; with A_ave=B_ave=1/sqrt(2) the guide field
  ! is n and v=-dB moves the wave along +n at vA=1 (period 1/sqrt(2)).
  do i=1,nn
     ss=2.0d0*pi*(x(i,1)+x(i,2))
     q(i,1)=1.0d0
     q(i,2)=+0.1d0*sin(ss)/sqrt(2.0d0)
     q(i,3)=-0.1d0*sin(ss)/sqrt(2.0d0)
     q(i,4)=-0.1d0*cos(ss)
     q(i,5)=0.1d0
  end do
#endif

#if INIT==ALFVENWAVE
  del_ini = 0.1
  ! get cgs units
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  do i = 1,nn
     q(i,1) = 1 ! rho
     q(i,2) = 0 ! Vx
     q(i,3) = 0.1*SIN(2.0d0*pi*x(i,1)) ! Vy
     q(i,4) = 0.1*COS(2.0d0*pi*x(i,1)) ! Vz
     q(i,5) = 0.1 ! Pressure
     q(i,6) = 0.1*SIN(2.0d0*pi*x(i,1)) ! By
     q(i,7) = 0.1*COS(2.0d0*pi*x(i,1)) ! Bz
  end do
#endif

#if INIT==COLLAPSE
  if(abs(theta_mag)>0.0d0)then
     write(*,*)'COLLAPSE condinit currently supports theta_mag=0 only'
     stop
  endif
  if(abs(Mach)>0.0d0)then
     write(*,*)'COLLAPSE condinit currently supports Mach=0 only'
     stop
  endif

  x0=0.5d0*r%box_size(1)
  y0=0.5d0*r%box_size(2)
  z0=0.5d0*r%box_size(3)

  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**ndim
  mass_c_cu=mass_c*(M_sun/scale_m)

  r0=alpha_dense_core*2.0d0*factG_in_cgs*mass_c_cu*scale_m*mu_gas*mH &
       & /(5.0d0*kB*T_eos)/scale_l
  d0=3.0d0*mass_c_cu/(4.0d0*pi*r0**3)
  omega0=sqrt(beta_dense_core*4.0d0*pi*d0)
  p0=alpha_dense_core*d0*d0*r0*r0*8.0d0*pi/15.0d0
  B0=sqrt(4.0d0*pi/5.0d0)/0.53d0*crit_dense_core*d0*r0

#ifdef MHD
#if NDIM==3
  r%A_ave=0.0d0
  r%B_ave=0.0d0
  r%C_ave=B0
#endif
#endif

  do i=1,nn
     xx=x(i,1)-x0
#if NDIM>1
     yy=x(i,2)-y0
#else
     yy=0.0d0
#endif
#if NDIM>2
     zz=x(i,3)-z0
#else
     zz=0.0d0
#endif
     rc=sqrt(xx**2+yy**2)
     rs=sqrt(xx**2+yy**2+zz**2)

     if(rc>0.0d0)then
        phi=atan2(yy,xx)
     else
        phi=0.0d0
     endif

     if(rs<=r0)then
        q(i,1)=d0*(1.0d0+delta_rho*cos(2.0d0*phi))
        q(i,2)= omega0*yy
        q(i,3)=-omega0*xx
        q(i,4)=0.0d0
        q(i,5)=p0
     else
        q(i,1)=d0/100.0d0
        q(i,2)=0.0d0
        q(i,3)=0.0d0
        q(i,4)=0.0d0
        q(i,5)=p0/100.0d0
     endif

#ifdef MHD
#if NDIM==1
     q(i,nvar+1)=0.0d0
     q(i,nvar+2)=B0
#endif
#if NDIM==2
     q(i,nvar+1)=B0
#endif
#endif
  end do
#endif


#if INIT==COLLAPSE_ISM
  ! RAMSES_ISM bb_test: uniform sphere, solid body rotation, B along z
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  if(abs(factG_in_cgs*scale_d*scale_t**2-1.0d0)>1d-2)then
     write(*,*)'COLLAPSE_ISM requires units with G=1'
     stop
  endif
  mass_c_cu=r%mass_c*(M_sun/scale_m)
  cs2=r%eos_T2/scale_T2                              ! c_s^2 in code units (eos_T2 = T/mu)
  r0=2.0d0*r%alpha_dense_core*mass_c_cu/(5.0d0*cs2)  ! = RAMSES_ISM r0 (G=1)
  d0=3.0d0*mass_c_cu/(4.0d0*pi*r0**3)
  omega0=sqrt(r%beta_dense_core*4.0d0*pi*d0)
  B0=sqrt(4.0d0*pi/5.0d0)/0.53d0*r%crit*d0*r0
#ifdef MHD
  r%A_ave=0.0d0
  r%B_ave=0.0d0
  r%C_ave=B0/r%contrast**(2.0d0/3.0d0)   ! ambient; core excess from vecpotentialinit
#endif
  x0=0.5d0*r%box_size(1)
  y0=0.5d0*r%box_size(2)
  z0=0.5d0*r%box_size(3)
  th=r%theta_mag*pi/180.0d0
  ct=cos(th)
  st=sin(th)

  ! Read the turbulent velocity field once (format of RAMSES_ISM init_turb.data)
  if(r%Mach>0.0d0.and..not.allocated(vturb))then
     call read_init_turb('init_turb.data',vturb)
     nt=size(vturb,2)
     vsum=0.0d0
     v2sum=0.0d0
     nin=0
     do kk=1,nt
        do jj=1,nt
           do ii=1,nt
              xi=r%box_size(1)*((ii-0.5d0)/nt)-x0
              yi=r%box_size(2)*((jj-0.5d0)/nt)-y0
              zi=r%box_size(3)*((kk-0.5d0)/nt)-z0
              if(sqrt(xi**2+yi**2+zi**2)<=r0)then
                 vsum=vsum+vturb(1:3,ii,jj,kk)
                 v2sum=v2sum+sum(vturb(1:3,ii,jj,kk)**2)
                 nin=nin+1
              endif
           end do
        end do
     end do
     vmean=vsum/dble(nin)
     vrms=sqrt(v2sum/dble(nin)-sum(vmean)**2)   ! same estimator as RAMSES_ISM
     vfac=r%Mach*sqrt(cs2)/vrms
     if(g%myid==1)write(*,'(" COLLAPSE_ISM: init_turb.data n=",I0,", v_rms=",ES12.5,", factor=",ES12.5)')nt,vrms,vfac
  endif

  do i=1,nn
     xx=x(i,1)-x0
     yy=x(i,2)-y0
     zz=x(i,3)-z0
     rs=sqrt(xx**2+yy**2+zz**2)
     ! Coordinates in the frame of the rotation axis (rot_M of RAMSES_ISM)
     xr=ct*xx-st*zz
     yr=yy
     vt=0.0d0
     if(r%Mach>0.0d0)then
        nt=size(vturb,2)
        it=min(max(int(x(i,1)/r%box_size(1)*nt)+1,1),nt)
        jt=min(max(int(x(i,2)/r%box_size(2)*nt)+1,1),nt)
        kt=min(max(int(x(i,3)/r%box_size(3)*nt)+1,1),nt)
        vt=vfac*(vturb(1:3,it,jt,kt)-vmean)
     endif
     if(rs<=r0)then
        phi=0.0d0
        if(xr**2+yr**2>0.0d0)phi=atan2(yr,xr)
        q(i,1)=d0*(1.0d0+r%delta_rho*cos(2.0d0*phi))
        ! rot_invM . omega0*(yr,-xr,0)
        q(i,2)=vt(1)+ct*omega0*yr
        q(i,3)=vt(2)-omega0*xr
        q(i,4)=vt(3)-st*omega0*yr
     else
        q(i,1)=d0/r%contrast
        q(i,2:4)=vt(1:3)
     endif
     q(i,5)=q(i,1)*cs2
  end do
#endif

#if INIT==CLOUD
#if NDIM<3
#error "INIT=CLOUD needs NDIM=3"
#endif
  ! Collapsing cloud of RAMSES-PL (condinit_cloud): rho = rho_c/(1+r^2/r_0^2) (1+delta_rho cos 2 phi) out
  ! to r = zeta r_0 (an ellipsoid of axis ratio rap along z), rho_c/cont/10 outside; P = rho c_s^2, at least
  ! that of the warm neutral medium; solid-body rotation and optional turbulence. The box size is set in
  ! read_params. The other variables (passive scalars, magnetic field) are those of region_condinit.
  call region_condinit(r,g,x,q,dx,nn)
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  mass_cu=r%mass_c*M_sun/(scale_d*scale_l**3)
  cs=sqrt(r%eos_T2/scale_T2)                       ! isothermal sound speed (eos_T2 = T/mu)
  call cloud_core(mass_cu,r%cont,r%rap,r%ff_sct,cs,r_0,d_c,zeta)
  omega=r%ff_rt*2.0d0*pi*sqrt(32.0d0*d_c/3.0d0/pi)
  p_wnm=8000.0d0/scale_T2*0.5d0/scale_nH           ! warm neutral medium: T = 8000 K, nH = 0.5 cm-3
  th=r%theta_mag*pi/180.0d0                        ! rotation axis (cos th, sin th, 0)
  ltb=r%boxlen/r%bl_fac                            ! side of the turbulent velocity field

  ! Read the turbulent velocity field once, and scale it so that its density-weighted rms
  ! velocity in the core is ff_vct r_0 / t_ff (t_ff = (3 pi / 32 rho_c)^1/2, G = 1)
  if(r%ff_vct/=0.0d0.and..not.allocated(vturb))then
     call read_init_turb('init_turb.data',vturb)
     nt=size(vturb,2)
     vsum=0.0d0
     v2sum=0.0d0
     mtot=0.0d0
     do kk=1,nt
        do jj=1,nt
           do ii=1,nt
              xi=ltb*((ii-0.5d0)/nt-0.5d0)
              yi=ltb*((jj-0.5d0)/nt-0.5d0)
              zi=ltb*((kk-0.5d0)/nt-0.5d0)
              eli=(xi/r_0)**2+(yi/r_0)**2+(zi/(r_0*r%rap))**2
              if(eli<zeta**2)then
                 dw=d_c/(1.0d0+eli)
                 vsum=vsum+dw*vturb(1:3,ii,jj,kk)
                 v2sum=v2sum+dw*vturb(1:3,ii,jj,kk)**2
                 mtot=mtot+dw
              endif
           end do
        end do
     end do
     vmean=vsum/mtot
     vrms=sqrt(sum(v2sum/mtot-vmean**2))
     vfac=r%ff_vct*sqrt(32.0d0*d_c/3.0d0/pi)*r_0/vrms
     if(g%myid==1)write(*,'(" CLOUD: init_turb.data n=",I0,", v_rms=",ES12.5,", factor=",ES12.5)')nt,vrms,vfac
  endif

  do i=1,nn
     xx=x(i,1)-0.5d0*r%box_size(1)
     yy=x(i,2)-0.5d0*r%box_size(2)
     zz=x(i,3)-0.5d0*r%box_size(3)
     eli=(xx/r_0)**2+(yy/r_0)**2+(zz/(r_0*r%rap))**2
     if(eli<=zeta**2)then
        ! Core, with the m = 2 perturbation about the rotation axis
        phi=atan2(zz,cos(th)*xx-sin(th)*yy)
        q(i,1)=d_c/(1.0d0+eli)*(1.0d0+r%delta_rho*cos(2.0d0*phi))
        q(i,5)=max(q(i,1)*cs**2,p_wnm)
     else
        ! External medium, warmer than the warm neutral medium by 1/0.8
        q(i,1)=d_c/r%cont/10.0d0
        q(i,5)=max(q(i,1)*cs**2,p_wnm/0.8d0)
     endif
     q(i,2:4)=0.0d0
     if(max(abs(xx),abs(yy),abs(zz))<=0.5d0*ltb)then
        ! Turbulence (nearest point of the field, periodic), then rotation inside r < zeta rap r_0
        if(allocated(vturb))then
           nt=size(vturb,2)
           it=1+modulo(int((xx/ltb+0.5d0)*nt),nt)
           jt=1+modulo(int((yy/ltb+0.5d0)*nt),nt)
           kt=1+modulo(int((zz/ltb+0.5d0)*nt),nt)
           q(i,2:4)=vfac*(vturb(1:3,it,jt,kt)-vmean)
        endif
        if((xx/r_0)**2+(yy/r_0)**2+(zz/r_0)**2<(zeta*r%rap)**2)then
           q(i,2)=q(i,2)-omega*zz*sin(th)
           q(i,3)=q(i,3)+omega*zz*cos(th)
           q(i,4)=q(i,4)+omega*(xx*sin(th)-yy*cos(th))
        endif
     endif
  end do
#endif



  ! Compute entropy if needed
  if(r%entropy)then
     q(1:nn,r%ientropy)=q(1:nn,5)/q(1:nn,1)**r%gamma
  endif

  ! Compute metallicity if needed
  if(r%metal)then
     q(1:nn,r%imetal)=r%z_ave*0.02
  endif

#ifdef DO_CR
  if(r%cr_test_setup=='streaming_triangle') then
     q(1:nn,6)=(2d0-1d0*sqrt((x(1:nn,1)-r%box_size(1)*0.5d0)**2))/3.
  else if(r%cr_test_setup=='diffusion') then
    q(1:nn,6)=exp(-40d0*(x(1:nn,1)-r%box_size(1)*0.5d0)**2)/3.
  else if(r%cr_test_setup=='1d_cr_cloud') then
     q(1:nn,1)=0.1d0+(10d0-0.1d0)*(1d0+tanh((x(1:nn,1)-200d0)/25d0)) &
          &                       *(1d0+tanh((200d0-x(1:nn,1))/25d0))
  else if(r%cr_test_setup=='circular_diffusion') then
     ! CR energy: enhanced on one arc of the loop (around the z-axis).
     ! atan2 replaces atan(yy/xx) to avoid a divide-by-zero FPE at xx=0;
     ! it is identical in the xx>0 region that the arc condition selects.
     ttmin=-pi/12d0
     ttmax= pi/12d0
     xcenter=r%box_size(1)*0.5d0
     do icr=1,nn
        xcr=x(icr,1)-xcenter
        ycr=0d0
        zcr=0d0
#if NDIM>1
        ycr=x(icr,2)-xcenter
#endif
#if NDIM>2
        zcr=x(icr,3)-xcenter
#endif
        rcr=sqrt(xcr**2+ycr**2)
        theta=atan2(ycr,xcr)
        if(rcr>0.25d0*r%box_size(1) .and. rcr<0.35d0*r%box_size(1) .and. theta>ttmin .and. &
            & theta<ttmax .and. xcr>0d0 .and. zcr>-0.1d0*r%box_size(1) .and. zcr<0.1d0*r%box_size(1))then
          q(icr,6)=1.2d1
        else
          q(icr,6)=1.0d1
        endif
     end do
  endif
#endif


end subroutine condinit
!================================================================
!================================================================
!================================================================
!================================================================
subroutine cloud_core(mass,cont,rap,ff_sct,cs,r_0,d_c,zeta)
  !--------------------------------------------------------------
  ! A routine to compute the radius r_0, the central density d_c
  ! and zeta = r_ext/r_0 of the core of INIT=CLOUD, in code units
  ! (G = 1): rho = d_c/(1+r^2/r_0^2) out to r = zeta r_0, of mass
  ! `mass`, centre-to-edge contrast cont, axis ratio rap, and
  ! free-fall time over sound-crossing time ff_sct for the sound
  ! speed cs. Used by read_params (box size) and condinit.
  !--------------------------------------------------------------
  implicit none
  real(kind=8),intent(in)::mass,cont,rap,ff_sct,cs
  real(kind=8),intent(out)::r_0,d_c,zeta
  real(kind=8)::pi,res_int
  integer::i

  pi=acos(-1.0d0)
  zeta=sqrt(cont-1.0d0)
  ! Integral of the mass: mass = 2 pi rap d_c r_0^3 res_int
  res_int=0.0d0
  do i=1,1000
     res_int=res_int+log(1.0d0+(zeta/1000.0d0*i)**2)*zeta/1000.0d0
  end do
  res_int=zeta*log(1.0d0+zeta**2)-res_int
  ! ff_sct = (3 pi / 32 d_c)^1/2 cs / r_0
  r_0=mass/(2.0d0*pi*rap*res_int)*ff_sct**2/(3.0d0*pi/32.0d0)/cs**2
  d_c=mass/(2.0d0*pi*rap*res_int)/r_0**3
end subroutine cloud_core
