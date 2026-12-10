module multifluid_drag_module
  !---------------------------------------------------------
  ! Multifluid dust (port of RAMSES_ISM multifluid/mf_drag.f90):
  ! drag between the gas and the dust fluids, applied to uold
  ! after set_uold.
  !---------------------------------------------------------
#if NFLUID>0
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_multifluid_drag_fine(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel
  integer::rID
 
  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_MULTIFLUID_DRAG,pst%iUpper+1,input_size,0,ilevel)
     call r_multifluid_drag_fine(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call multifluid_drag_fine(pst%s%r,pst%s%g,pst%s%m,ilevel)
  endif
 
end subroutine r_multifluid_drag_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine multifluid_drag_fine(r,g,m,ilevel)
  use amr_parameters, only: twotondim
  use hydro_parameters, only: nener, nfluid, irhomf
  use amr_commons, only: run_t, global_t, mesh_t
  use mf_growth_utils, only: mf_cs_fun
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(mesh_t)::m
  integer::ilevel
  !---------------------------------------------------------
  ! Drag between the gas and the dust fluids, applied to uold
  ! after set_uold (port of RAMSES_ISM multifluid_drag).
  ! mf_drag_solver=-1: first-order implicit scheme
  ! (Krapp & Benitez-Llambay 2020, RNAAS).
  ! Stopping time: Epstein (+ Kwok correction), or ts=rho_d/Kdrag_dustywave if >0.
  !---------------------------------------------------------
  integer::igrid,ind,ifluid,idim
#if NENER>0
  integer::irad
#endif
  real(kind=8)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
  real(kind=8)::dteff,pi,rhog,rhod,rhon,cs,ts,dv,eint,emag,ekin,ekinold,de,sgr,dgr
  real(kind=8),dimension(1:3)::pn
  real(kind=8),dimension(1:nfluid)::alphak
 
  if(m%noct(ilevel)==0)return
 
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  pi=acos(-1.0d0)
  dteff=g%dtnew(ilevel)
 
  do igrid=m%head(ilevel),m%tail(ilevel)
     do ind=1,twotondim
 
        ! Gas state
        rhog=max(m%uold(ind,1,igrid),r%smallr)
        rhon=rhog
        do idim=1,3
           pn(idim)=m%uold(ind,1+idim,igrid)
        end do
        ekinold=0.5d0*(pn(1)**2+pn(2)**2+pn(3)**2)/rhog
 
        ! Adiabatic sound speed of the gas
        emag=0.0d0
#ifdef MHD
        do idim=1,3
           emag=emag+0.125d0*(m%bold(ind,idim,igrid)+m%bold(ind,idim+3,igrid))**2
        end do
#endif
        eint=m%uold(ind,5,igrid)-ekinold-emag
#if NENER>0
        do irad=1,nener
           eint=eint-m%uold(ind,5+irad,igrid)
        end do
#endif
        cs=mf_cs_fun(r,rhog,eint,scale_nH,scale_T2)
        ! Kinetic energy of the dust before the drag
        de=0.0d0
        do ifluid=1,nfluid
           rhod=max(m%uold(ind,irhomf(ifluid),igrid),r%smallr)
           do idim=1,3
              de=de+0.5d0*m%uold(ind,irhomf(ifluid)+idim,igrid)**2/rhod
           end do
        end do
 
        ! Stopping times and implicit weights
        do ifluid=1,nfluid
           rhod=max(m%uold(ind,irhomf(ifluid),igrid),r%smallr)
           if(r%Kdrag_dustywave(ifluid)>0.0d0)then
              ts=rhod/r%Kdrag_dustywave(ifluid)
           else
              sgr=r%mf_grainsize(ifluid)/scale_l
              dgr=r%mf_graindens(ifluid)/scale_d
#if MFPSCAL>0
              if(r%ismf(ifluid)>0)sgr=m%uold(ind,r%ismf(ifluid),igrid)/rhod
              if(r%idensmf(ifluid)>0)dgr=m%uold(ind,r%idensmf(ifluid),igrid)/rhod
#endif
            ts=sqrt(pi*r%gamma/8.0d0)*dgr*sgr/(rhog*cs)
            if(r%mf_kwok_drag_correction)then
                 dv=0.0d0
                 do idim=1,3
                    dv=dv+(m%uold(ind,1+idim,igrid)/rhog-m%uold(ind,irhomf(ifluid)+idim,igrid)/rhod)**2
                 end do
                 ts=ts/sqrt(1.0d0+9.0d0*pi/128.0d0*dv/cs**2)
              endif
           endif
           alphak(ifluid)=dteff/ts
           do idim=1,3
              pn(idim)=pn(idim)+alphak(ifluid)/(1.0d0+alphak(ifluid))*m%uold(ind,irhomf(ifluid)+idim,igrid)
           end do
           rhon=rhon+alphak(ifluid)/(1.0d0+alphak(ifluid))*rhod
        end do
 
        ! Update the dust momenta
        do ifluid=1,nfluid
           rhod=max(m%uold(ind,irhomf(ifluid),igrid),r%smallr)
           do idim=1,3
              m%uold(ind,irhomf(ifluid)+idim,igrid)=m%uold(ind,irhomf(ifluid)+idim,igrid)/(1.0d0+alphak(ifluid)) &
                   & +alphak(ifluid)/(1.0d0+alphak(ifluid))*pn(idim)/rhon*rhod
           end do
        end do
 
        ! Back-reaction on the gas
        if(r%mf_backreaction)then
           do idim=1,3
              m%uold(ind,1+idim,igrid)=pn(idim)/rhon*rhog
           end do
           if(r%mf_gasheating)then
              ! Total energy conservation: the gas gains the kinetic energy lost by the dust
              do ifluid=1,nfluid
                 rhod=max(m%uold(ind,irhomf(ifluid),igrid),r%smallr)
                 do idim=1,3
                    de=de-0.5d0*m%uold(ind,irhomf(ifluid)+idim,igrid)**2/rhod
                 end do
              end do
              m%uold(ind,5,igrid)=m%uold(ind,5,igrid)+de
           else
              ! Only the gas kinetic energy changes (internal energy unchanged)
              ekin=0.5d0*(m%uold(ind,2,igrid)**2+m%uold(ind,3,igrid)**2+m%uold(ind,4,igrid)**2)/rhog
              m%uold(ind,5,igrid)=m%uold(ind,5,igrid)+ekin-ekinold
           endif
        endif
 
     end do
  end do
 
end subroutine multifluid_drag_fine
#endif
end module multifluid_drag_module
 