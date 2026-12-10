module monodisperse_growth_module
  !---------------------------------------------------------
  ! Multifluid dust (port of RAMSES_ISM multifluid/mf_stepinski.f90):
  ! monodisperse grain growth (Stepinski scheme, Tsukamoto et al. 2023),
  ! applied to the grain size scalar of each fluid in uold after the drag.
  !---------------------------------------------------------
#if NFLUID>0 && MFPSCAL>0
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_monodisperse_growth_fine(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_MONODISPERSE_GROWTH,pst%iUpper+1,input_size,0,ilevel)
     call r_monodisperse_growth_fine(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call monodisperse_growth_fine(pst%s%r,pst%s%g,pst%s%m,ilevel)
  endif

end subroutine r_monodisperse_growth_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine monodisperse_growth_fine(r,g,m,ilevel)
  use amr_parameters, only: ndim, twotondim
  use hydro_parameters, only: nener, nfluid, irhomf
  use amr_commons, only: run_t, global_t, mesh_t
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(mesh_t)::m
  integer::ilevel
  !---------------------------------------------------------
  ! Stepinski growth (RAMSES_ISM mf_stepinski_fine), explicit, on uold:
  !   v_rel  = v_turb*sqrt(f_St*t_s/t_L),  t_L = c_s/|g|  (Ormel & Cuzzi 2007)
  !   t_grow = 1/(4 pi s^2 n_d v_rel) = s rho_gr/(3 rho_d v_rel)
  !   s_frag : size at which v_rel = v_frag
  !   s <- max(min(s_frag, s*(1+dt/(3 t_grow))), mf_grainsize)
  ! v_turb and v_frag are given by mf_vturb_fun and mf_vfrag_fun
  ! (constant for now). Cells with |g| = 0 do not grow.
  !---------------------------------------------------------
  integer::igrid,ind,ifluid,idim
#if NENER>0
  integer::irad
#endif
  real(kind=8),parameter::f_Stokes=1.9692307692307693d0
  real(kind=8)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
  real(kind=8)::dteff,pi,rhog,rhod,cs,eint,emag,ekin,pres,gmod,tL
  real(kind=8)::vturb,vfrag,sgr,dgr,ts,dv,vrel,tgrow,sfrag

  if(m%noct(ilevel)==0)return

  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  pi=acos(-1.0d0)
  dteff=g%dtnew(ilevel)

  do igrid=m%head(ilevel),m%tail(ilevel)
     do ind=1,twotondim

        ! Gas state and adiabatic sound speed (same as the drag)
        rhog=max(m%uold(ind,1,igrid),r%smallr)
        ekin=0.5d0*(m%uold(ind,2,igrid)**2+m%uold(ind,3,igrid)**2+m%uold(ind,4,igrid)**2)/rhog
        emag=0.0d0
#ifdef MHD
        do idim=1,3
           emag=emag+0.125d0*(m%bold(ind,idim,igrid)+m%bold(ind,idim+3,igrid))**2
        end do
#endif
        eint=m%uold(ind,5,igrid)-ekin-emag
#if NENER>0
        do irad=1,nener
           eint=eint-m%uold(ind,5+irad,igrid)
        end do
#endif
        cs=sqrt(max(r%gamma*(r%gamma-1.0d0)*eint/rhog,r%smallc**2))
        pres=rhog*cs**2/r%gamma

        ! Eddy time from the gravitational acceleration
        gmod=0.0d0
#ifdef GRAV
        do idim=1,ndim
           gmod=gmod+m%f(ind,idim,igrid)**2
        end do
#else
        do idim=1,ndim
           gmod=gmod+r%constant_gravity(idim)**2
        end do
#endif
        gmod=sqrt(gmod)
        if(gmod<=0.0d0)cycle
        tL=cs/gmod

        ! Turbulent and fragmentation velocities (code units)
        vturb=mf_vturb_fun(r,rhog,pres,scale_v)
        vfrag=mf_vfrag_fun(r,rhog,pres,scale_v)

        do ifluid=1,nfluid
           if(r%ismf(ifluid)<=0)cycle
           rhod=max(m%uold(ind,irhomf(ifluid),igrid),r%smallr)
           sgr=m%uold(ind,r%ismf(ifluid),igrid)/rhod
           dgr=r%mf_graindens(ifluid)/scale_d
           if(r%idensmf(ifluid)>0)dgr=m%uold(ind,r%idensmf(ifluid),igrid)/rhod

           ! Stopping time (same as the drag: Epstein + Kwok correction)
           ts=sqrt(pi*r%gamma/8.0d0)*dgr*sgr/(rhog*cs)
           if(r%mf_kwok_drag_correction)then
              dv=0.0d0
              do idim=1,3
                 dv=dv+(m%uold(ind,1+idim,igrid)/rhog-m%uold(ind,irhomf(ifluid)+idim,igrid)/rhod)**2
              end do
              ts=ts/sqrt(1.0d0+9.0d0*pi/128.0d0*dv/cs**2)
           endif

           ! Growth time and fragmentation size
           vrel=vturb*sqrt(f_Stokes*ts/tL)
           if(vrel<=0.0d0)cycle
           tgrow=sgr*dgr/(3.0d0*rhod*vrel)
           sfrag=vfrag**2*tL*rhog*cs/(f_Stokes*vturb**2*sqrt(pi*r%gamma/8.0d0)*dgr)

           ! Explicit update, between the initial size and the fragmentation size
           sgr=max(min(sfrag,sgr*(1.0d0+dteff/(3.0d0*tgrow))),r%mf_grainsize(ifluid)/scale_l)
           m%uold(ind,r%ismf(ifluid),igrid)=rhod*sgr
        end do

     end do
  end do

end subroutine monodisperse_growth_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
function mf_vturb_fun(r,rho,pres,scale_v) result(vturb)
  use amr_commons, only: run_t
  implicit none
  type(run_t)::r
  real(kind=8)::rho,pres,scale_v,vturb
  !---------------------------------------------------------
  ! Turbulent velocity used for the grain relative velocity
  ! [code units], as a function of the gas density and pressure.
  ! For now: constant mf_vturb [cm/s].
  !---------------------------------------------------------
  vturb=r%mf_vturb/scale_v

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
end module monodisperse_growth_module
