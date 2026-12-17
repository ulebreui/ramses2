module mf_growth_utils
  !---------------------------------------------------------
  ! Multifluid dust: functions shared by the grain growth
  ! schemes (monodisperse, COALA, hybrid).
  !---------------------------------------------------------
#if NFLUID>0
contains

!###########################################################
!###########################################################
!###########################################################
!###########################################################
function mf_cs_fun(r,rhog,eint,scale_nH,scale_T2) result(cs)
  use amr_commons, only: run_t
  use constants, only: mH
  implicit none
  type(run_t)::r
  real(kind=8)::rhog,eint,scale_nH,scale_T2,cs
  !---------------------------------------------------------
  ! Adiabatic sound speed of the gas [code units] for the drag
  ! and the growth. With isothermal=.true., uold(5) is reset to
  ! the EOS temperature only in cooling_fine, after the drag and
  ! the growth: c_s is then computed from the EOS temperature
  ! (same T2 as cooling_fine, eos_type 1 to 5). Otherwise, from the internal energy eint
  !---------------------------------------------------------
  real(kind=8)::nH,T2

   if(r%isothermal.and.r%eos_type>=1.and.r%eos_type<=5)then
     nH=rhog*scale_nH
     select case(r%eos_type)
     case(1)
        T2=r%eos_T2
     case(2)
        T2=r%eos_T2*(nH/r%eos_nH)**(r%eos_index-1.0d0)
     case(3)
        T2=r%eos_T2*(1.0d0+(nH/r%eos_nH)**(r%eos_index-1.0d0))
     case(5)
      ! Second collapse EOS, same T2 as cooling_fine.f90
      T2=r%eos_T2*sqrt(1.0d0+(nH/(3.866301516d-15*r%X_H/mH))**0.8d0) &
           & *(1.0d0+nH/(3.866301516d-10*r%X_H/mH))**(-0.3d0) &
           & *(1.0d0+nH/(3.866301516d-5*r%X_H/mH))**0.56667d0
     case default
        if(nH<r%eos_nH)then
           T2=r%eos_T2
        else
           T2=r%eos_T2*(nH/r%eos_nH)**(r%eos_index-1.0d0)
        endif
     end select
     cs=sqrt(max(r%gamma*T2/scale_T2,r%smallc**2))
  else
     cs=sqrt(max(r%gamma*(r%gamma-1.0d0)*eint/rhog,r%smallc**2))
  endif

end function mf_cs_fun


!###########################################################
!###########################################################
!###########################################################
!###########################################################
function mf_vturb_fun(r,rho,pres,scale_v,sigma) result(vturb)
  use amr_commons, only: run_t
  implicit none
  type(run_t)::r
  real(kind=8)::rho,pres,scale_v,sigma,vturb
  !---------------------------------------------------------
  ! Turbulent velocity used for the grain relative velocity
  ! [code units], as a function of the gas density, pressure
  ! and local velocity dispersion sigma (mf_vturb_model):
  !   0: constant mf_vturb [cm/s]
  !   1: local mass-weighted dispersion sigma
  !---------------------------------------------------------
  if(r%mf_vturb_model==1)then
     vturb=sigma
  else
     vturb=r%mf_vturb/scale_v
  endif

end function mf_vturb_fun
!###########################################################
!###########################################################
!###########################################################
!###########################################################
function mf_vfrag_fun(r,rho,pres,scale_v) result(vfrag)
  use amr_commons, only: run_t
  implicit none
  type(run_t)::r
  real(kind=8)::rho,pres,scale_v,vfrag
  !---------------------------------------------------------
  ! Fragmentation velocity [code units], as a function of the
  ! gas density and pressure. For now: constant mf_v_frag [cm/s].
  !---------------------------------------------------------
  vfrag=r%mf_v_frag/scale_v

end function mf_vfrag_fun

!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine mf_turb_scales(r,rhog,pres,cs,dx,gacc,scale_v,vturb,tL,turb_ok)
  use amr_commons, only: run_t
  implicit none
  type(run_t)::r
  real(kind=8)::rhog,pres,cs,dx,scale_v,vturb,tL
  real(kind=8),dimension(1:3)::gacc
  logical::turb_ok
  !---------------------------------------------------------
  ! Turbulent velocity and eddy time for the grain relative
  ! velocity (mf_turb_grow, mf_vturb_model=0) [code units]:
  !   v_turb = mf_vturb_fun
  !   t_L = c_s/|g| (mf_tL_model=0) or dx/v_turb (mf_tL_model=1)
  ! turb_ok=.false. if t_L is undefined (|g|=0 or v_turb=0).
  ! gacc: gravitational acceleration, 0 beyond ndim.
  !---------------------------------------------------------
  real(kind=8)::gmod

  turb_ok=.false.
  vturb=0.0d0
  tL=0.0d0
  if(.not.r%mf_turb_grow)return
  vturb=mf_vturb_fun(r,rhog,pres,scale_v,0.0d0)
  if(r%mf_tL_model==1)then
     if(vturb>0.0d0)then
        tL=dx/vturb
        turb_ok=.true.
     endif
  else
     gmod=sqrt(gacc(1)**2+gacc(2)**2+gacc(3)**2)
     if(gmod>0.0d0)then
        tL=cs/gmod
        turb_ok=.true.
     endif
  endif

end subroutine mf_turb_scales
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine mf_dv_matrix(r,n,ts,mgr,vd,cs,vturb,tL,turb_ok,scale_m,dvij)
  use amr_commons, only: run_t
  use constants, only: mH
  implicit none
  type(run_t)::r
  integer::n
  real(kind=8),dimension(1:n)::ts,mgr
  real(kind=8),dimension(1:3,1:n)::vd
  real(kind=8)::cs,vturb,tL,scale_m
  logical::turb_ok
  real(kind=8),dimension(1:n,1:n)::dvij
  !---------------------------------------------------------
  ! Relative velocity between n grain populations [code units]
  ! (stopping time ts, grain mass mgr, velocity vd):
  !   dv_ij = max(sqrt(dv_turb^2 + dv_drift^2 + dv_brow^2), smallc)
  !   dv_turb : Ormel & Cuzzi (2007), v_turb sqrt(f(x) St_l), St_l = t_s,l/t_L,
  !             x = t_s,s/t_s,l (mf_turb_grow, if turb_ok)
  !   dv_drift: |v_i - v_j| (mf_drift_grow)
  !   dv_brow : sqrt(8 kT/pi (m_i+m_j)/(m_i m_j)) (mf_brow_grow)
  ! Used by COALA and the hybrid growth.
  !---------------------------------------------------------
  integer::i,j
  real(kind=8)::pi,tsl,tss,x,fst,dvt,dvd,dvb

  pi=acos(-1.0d0)
  do i=1,n
     do j=1,n
        dvt=0.0d0
        if(turb_ok)then
           tsl=max(ts(i),ts(j))
           tss=min(ts(i),ts(j))
           x=tss/tsl
           fst=3.2d0-1.0d0-x+2.0d0/(1.0d0+x)*(1.0d0/2.6d0+x**3/(1.6d0+x))
           dvt=vturb*sqrt(fst*tsl/tL)
        endif
        dvd=0.0d0
        if(r%mf_drift_grow)then
           dvd=sqrt((vd(1,i)-vd(1,j))**2+(vd(2,i)-vd(2,j))**2+(vd(3,i)-vd(3,j))**2)
        endif
        dvb=0.0d0
        if(r%mf_brow_grow)then
           dvb=cs*sqrt(8.0d0/(pi*r%gamma))*sqrt(r%mu_gas*mH/scale_m &
                & *(mgr(i)+mgr(j))/(mgr(i)*mgr(j)))
        endif
        dvij(i,j)=max(sqrt(dvt**2+dvd**2+dvb**2),r%smallc)
     end do
  end do

end subroutine mf_dv_matrix


#endif
end module mf_growth_utils