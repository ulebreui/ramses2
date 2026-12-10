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
  implicit none
  type(run_t)::r
  real(kind=8)::rhog,eint,scale_nH,scale_T2,cs
  !---------------------------------------------------------
  ! Adiabatic sound speed of the gas [code units] for the drag
  ! and the growth. With isothermal=.true., uold(5) is reset to
  ! the EOS temperature only in cooling_fine, after the drag and
  ! the growth: c_s is then computed from the EOS temperature
  ! (same T2 as cooling_fine, eos_type 1 to 4). Otherwise, and for
  ! eos_type=5, from the internal energy eint.
  !---------------------------------------------------------
  real(kind=8)::nH,T2

  if(r%isothermal.and.r%eos_type>=1.and.r%eos_type<=4)then
     nH=rhog*scale_nH
     select case(r%eos_type)
     case(1)
        T2=r%eos_T2
     case(2)
        T2=r%eos_T2*(nH/r%eos_nH)**(r%eos_index-1.0d0)
     case(3)
        T2=r%eos_T2*(1.0d0+(nH/r%eos_nH)**(r%eos_index-1.0d0))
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
#endif
end module mf_growth_utils