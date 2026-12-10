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