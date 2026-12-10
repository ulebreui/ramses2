module mf_hybrid_growth_module
  !---------------------------------------------------------
  ! Multifluid dust: hybrid growth (port of RAMSES_ISM
  ! multifluid/mf_stepinski.f90, mf_hybrid_fine).
  !   - population S: nsmalldust log bins from mf_size_min to
  !     mf_size_max, stored as gas passive scalars (rho_S of each
  !     bin, from r%ismalldust), moving with the gas
  !   - population L: the dust fluid 1, monodisperse, with its
  !     grain size in the scalar r%ismf(1)
  ! Solver: multifluid/mf_hybrid.f90 (module coag_hybrid).
  !---------------------------------------------------------
#if NFLUID>0 && MFPSCAL>0 && SMALLDUST>0
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_mf_hybrid_growth_fine(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_HYBRID_GROWTH,pst%iUpper+1,input_size,0,ilevel)
     call r_mf_hybrid_growth_fine(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call mf_hybrid_growth_fine(pst%s,ilevel)
  endif

end subroutine r_mf_hybrid_growth_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine mf_hybrid_growth_fine(s,ilevel)
  use amr_parameters, only: ndim, twotondim
  use hydro_parameters, only: nener, nsmalldust, irhomf
  use ramses_commons, only: ramses_t
  use coag_hybrid, only: solve_coagulation_hybrid
  use mf_growth_utils, only: mf_cs_fun, mf_vfrag_fun, mf_turb_scales, mf_dv_matrix
  implicit none
  type(ramses_t)::s
  integer::ilevel
  !---------------------------------------------------------
  ! Hybrid growth step on uold, after the drag (RAMSES_ISM
  ! mf_hybrid_fine). In each cell:
  !   - relative velocities of the nsmalldust S bins and of L with
  !     mf_dv_matrix (as COALA): S moves with the gas, L with fluid 1
  !     dv(1:ns,1:ns) -> S-S, dv(1:ns,ns+1) -> S-L, dv(ns+1,ns+1) -> L-L
  !   - fragmentation velocities (RAMSES_ISM): v_frag = mf_vfrag_fun,
  !     scaled by sqrt(mu)(1+1/mu)/2 with mu the mass ratio, no
  !     fragmentation (1e10 cm/s) if a grain is below mf_size_nofrag;
  !     L-L: v_frag
  !   - solve_coagulation_hybrid over dt (explicit, CFL substeps)
  !   - rho_S, rho_L and rho_L*s_L updated; the momenta are not
  !     changed (as RAMSES_ISM)
  ! S and L share the grain density of fluid 1.
  ! Units: code units (lengths, masses, velocities, times).
  !---------------------------------------------------------
  integer::igrid,ind,idim,is,js,ns
#if NENER>0
  integer::irad
#endif
  real(kind=8)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,scale_m
  real(kind=8)::pi,dx,dteff,rhog,ekin,emag,eint,cs,pres,tL,vturb
  real(kind=8)::dgr,rho_L,rho_L_m_L,s_L,m_L,vfrag0,vnofrag,mu,smin,smax,snofrag
  logical::turb_ok
  real(kind=8),dimension(1:nsmalldust+1)::sdb
  real(kind=8),dimension(1:nsmalldust)::sS,rho_S
  real(kind=8),dimension(1:nsmalldust+1)::ts,mgr,dv_hyb,v_frag_hyb
  real(kind=8),dimension(1:3,1:nsmalldust+1)::vd
  real(kind=8),dimension(1:nsmalldust+1,1:nsmalldust+1)::dvij
  real(kind=8),dimension(1:nsmalldust,1:nsmalldust)::dv_full,v_frag
  real(kind=8),dimension(1:3)::gacc

  associate(r=>s%r,g=>s%g,m=>s%m)
  if(m%noct(ilevel)==0)return

  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  pi=acos(-1.0d0)
  dx=r%boxlen/2**ilevel
  dteff=g%dtnew(ilevel)
  ns=nsmalldust

  ! S bins (code units): edges and geometric centres, as in the solver
  smin=r%mf_size_min/scale_l
  smax=r%mf_size_max/scale_l
  snofrag=r%mf_size_nofrag/scale_l
  do is=1,ns+1
     sdb(is)=10.0d0**(log10(smin)+dble(is-1)*(log10(smax)-log10(smin))/dble(ns))
  end do
  do is=1,ns
     sS(is)=sqrt(sdb(is)*sdb(is+1))
  end do
  vnofrag=1.0d10/scale_v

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
        cs=mf_cs_fun(r,rhog,eint,scale_nH,scale_T2)
        pres=rhog*cs**2/r%gamma

        ! L (fluid 1): density, size, grain density and mass
        rho_L=max(m%uold(ind,irhomf(1),igrid),r%smallr)
        s_L=m%uold(ind,r%ismf(1),igrid)/rho_L
        if(r%idensmf(1)>0)then
           dgr=m%uold(ind,r%idensmf(1),igrid)/rho_L
        else
           dgr=r%mf_graindens(1)/scale_d
        endif
        m_L=4.0d0/3.0d0*pi*dgr*s_L**3
        rho_L_m_L=rho_L*m_L

        ! Stopping times, masses and velocities: S bins (gas velocity), then L
        do is=1,ns
           rho_S(is)=max(m%uold(ind,r%ismalldust+is-1,igrid),r%smallr)
           ts(is)=sqrt(pi*r%gamma/8.0d0)*dgr*sS(is)/(rhog*cs)
           mgr(is)=4.0d0/3.0d0*pi*dgr*sS(is)**3
           do idim=1,3
              vd(idim,is)=m%uold(ind,1+idim,igrid)/rhog
           end do
        end do
        ts(ns+1)=sqrt(pi*r%gamma/8.0d0)*dgr*s_L/(rhog*cs)
        mgr(ns+1)=m_L
        do idim=1,3
           vd(idim,ns+1)=m%uold(ind,irhomf(1)+idim,igrid)/rho_L
        end do

        ! Turbulent velocity, eddy time and relative velocities (as COALA)
        gacc=0.0d0
#ifdef GRAV
        do idim=1,ndim
           gacc(idim)=m%f(ind,idim,igrid)
        end do
#else
        do idim=1,ndim
           gacc(idim)=r%constant_gravity(idim)
        end do
#endif
        call mf_turb_scales(r,rhog,pres,cs,dx,gacc,scale_v,vturb,tL,turb_ok)
        call mf_dv_matrix(r,ns+1,ts,mgr,vd,cs,vturb,tL,turb_ok,scale_m,dvij)

        dv_full(1:ns,1:ns)=dvij(1:ns,1:ns)
        dv_hyb(1:ns)=dvij(1:ns,ns+1)
        dv_hyb(ns+1)=dvij(ns+1,ns+1)

        ! Fragmentation velocities (RAMSES_ISM mf_hybrid_fine)
        vfrag0=mf_vfrag_fun(r,rhog,pres,scale_v)
        do is=1,ns
           do js=1,ns
              mu=max(sS(is)/sS(js),sS(js)/sS(is))**3
              v_frag(is,js)=vfrag0*sqrt(mu)*(1.0d0+1.0d0/mu)*0.5d0
              if(sS(is)<snofrag.or.sS(js)<snofrag)v_frag(is,js)=vnofrag
           end do
        end do
        do is=1,ns
           mu=m_L/mgr(is)
           v_frag_hyb(is)=vfrag0*sqrt(mu)*(1.0d0+1.0d0/mu)*0.5d0
           if(sS(is)<snofrag)v_frag_hyb(is)=vnofrag
        end do
        v_frag_hyb(ns+1)=vfrag0

        ! Hybrid coagulation/fragmentation over dt
        call solve_coagulation_hybrid(dteff,ns,rho_S,dv_full,v_frag, &
             & dgr,smin,smax,r%mf_hybrid_frag, &
             & r%mf_slope_frag,0.1d0,r%smallr, &
             & .true.,rho_L,rho_L_m_L,v_frag_hyb, &
             & dv_hyb,m_L,s_L)

        do is=1,ns
           m%uold(ind,r%ismalldust+is-1,igrid)=rho_S(is)
        end do
        m%uold(ind,irhomf(1),igrid)=rho_L
        m%uold(ind,r%ismf(1),igrid)=rho_L*s_L
        if(r%idensmf(1)>0)m%uold(ind,r%idensmf(1),igrid)=rho_L*dgr

     end do
  end do

  end associate

end subroutine mf_hybrid_growth_fine
#endif
end module mf_hybrid_growth_module
