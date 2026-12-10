module coala_growth_module
  !---------------------------------------------------------
  ! Multifluid dust: polydisperse grain growth with the COALA
  ! library (coala/lib_coala, Lombart & Laibe 2021), on the
  ! dust fluids seen as fixed-size mass bins.
  ! Port of RAMSES_ISM coala/init_coala.f90 and
  ! coala/dust_growth_coala.f90 (order 0, coagulation only).
  !---------------------------------------------------------
#if NFLUID>0
#ifdef COALA
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_coala_growth_fine(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_COALA_GROWTH,pst%iUpper+1,input_size,0,ilevel)
     call r_coala_growth_fine(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call coala_growth_fine(pst%s,ilevel)
  endif

end subroutine r_coala_growth_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################

subroutine coala_growth_fine(s,ilevel)
  use amr_parameters, only: ndim, twotondim
  use hydro_parameters, only: nener, nfluid, irhomf
  use ramses_commons, only: ramses_t
  use constants, only: mH
  use coala_commons, only: massgrid, massbins, tabflux_coag_k0
  use coala_interface, only: coala_coag_k0
  use mf_growth_utils, only: mf_vturb_fun
  implicit none
  type(ramses_t)::s
  integer::ilevel
  !---------------------------------------------------------
  ! COALA growth step on uold, after the drag (RAMSES_ISM
  ! dust_growth_coala, order 0, coagulation only).
  ! In each cell, the dust densities of the nfluid bins are evolved
  ! over dt by coala_coag_k0 with the relative velocities
  !   dv_ij = max(sqrt(dv_turb^2 + dv_drift^2 + dv_brow^2), smallc)
  !   dv_turb : Ormel & Cuzzi (2007), v_turb sqrt(f(x) St_l), St_l = t_s,l/t_L,
  !             x = t_s,s/t_s,l (smaller/larger stopping time),
  !             v_turb = mf_vturb_fun, t_L = c_s/|g| or dx/v_turb (mf_tL_model)
  !   dv_drift: |v_i - v_j| between the dust fluids
  !   dv_brow : sqrt(8 kT/pi (m_i+m_j)/(m_i m_j))
  ! Bin sizes = MRN bins (mf_grainsize), t_s Epstein as in the drag.
  ! Only the dust densities change: the momenta are not transferred
  ! between bins (as RAMSES_ISM).
  !---------------------------------------------------------
  integer::igrid,ind,ifluid,jfluid,idim
#if NENER>0
  integer::irad
#endif
  real(kind=8)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,scale_m
  real(kind=8)::pi,dx,dteff,rhog,ekin,emag,eint,cs,pres,gmod,tL,vturb
  real(kind=8)::tsl,tss,x,fst,dvt,dvd,dvb,eps_rhodust
  logical::turb_ok
  real(kind=8),dimension(1:nfluid)::sgr,dgr,mgr,ts,rhod_in,rhod_out
  real(kind=8),dimension(1:3,1:nfluid)::vd
  real(kind=8),dimension(1:nfluid,1:nfluid)::dvij

  associate(r=>s%r,g=>s%g,m=>s%m)

  ! COALA tables, built once on each process
  if(.not.allocated(massgrid))call init_coala_tables(r,g)
  if(m%noct(ilevel)==0)return

  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  pi=acos(-1.0d0)
  dx=r%boxlen/2**ilevel
  dteff=g%dtnew(ilevel)

  ! Grain size, density and mass of each bin (code units)
  do ifluid=1,nfluid
     sgr(ifluid)=r%mf_grainsize(ifluid)/scale_l
     dgr(ifluid)=r%mf_graindens(ifluid)/scale_d
     mgr(ifluid)=4.0d0/3.0d0*pi*dgr(ifluid)*sgr(ifluid)**3
  end do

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

        ! Stopping times and velocities of the bins
        do ifluid=1,nfluid
           ts(ifluid)=sqrt(pi*r%gamma/8.0d0)*dgr(ifluid)*sgr(ifluid)/(rhog*cs)
           rhod_in(ifluid)=m%uold(ind,irhomf(ifluid),igrid)
           do idim=1,3
              vd(idim,ifluid)=m%uold(ind,irhomf(ifluid)+idim,igrid)/max(rhod_in(ifluid),r%smallr)
           end do
        end do

        ! Turbulent velocity and eddy time (mf_vturb_model=0 only)
        turb_ok=.false.
        vturb=0.0d0
        tL=0.0d0
        if(r%mf_turb_grow)then
           vturb=mf_vturb_fun(r,rhog,pres,scale_v,0.0d0)
           if(r%mf_tL_model==1)then
              if(vturb>0.0d0)then
                 tL=dx/vturb
                 turb_ok=.true.
              endif
           else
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
              if(gmod>0.0d0)then
                 tL=cs/gmod
                 turb_ok=.true.
              endif
           endif
        endif

        ! Relative velocities between the bins
        do ifluid=1,nfluid
           do jfluid=1,nfluid
              dvt=0.0d0
              if(turb_ok)then
                 tsl=max(ts(ifluid),ts(jfluid))
                 tss=min(ts(ifluid),ts(jfluid))
                 x=tss/tsl
                 fst=3.2d0-1.0d0-x+2.0d0/(1.0d0+x)*(1.0d0/2.6d0+x**3/(1.6d0+x))
                 dvt=vturb*sqrt(fst*tsl/tL)
              endif
              dvd=0.0d0
              if(r%mf_drift_grow)then
                 dvd=sqrt((vd(1,ifluid)-vd(1,jfluid))**2+(vd(2,ifluid)-vd(2,jfluid))**2 &
                      &  +(vd(3,ifluid)-vd(3,jfluid))**2)
              endif
              dvb=0.0d0
              if(r%mf_brow_grow)then
                 dvb=cs*sqrt(8.0d0/(pi*r%gamma))*sqrt(r%mu_gas*mH/scale_m &
                      & *(mgr(ifluid)+mgr(jfluid))/(mgr(ifluid)*mgr(jfluid)))
              endif
              dvij(ifluid,jfluid)=max(sqrt(dvt**2+dvd**2+dvb**2),r%smallc)
           end do
        end do

        ! Coagulation over dt (COALA, order 0)
        eps_rhodust=rhog*1.0d-11
        call coala_coag_k0(eps_rhodust,nfluid,massgrid,massbins,tabflux_coag_k0, &
             & rhod_in,dvij,dteff,rhod_out)
        do ifluid=1,nfluid
           m%uold(ind,irhomf(ifluid),igrid)=rhod_out(ifluid)
        end do

     end do
  end do

  end associate

end subroutine coala_growth_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine init_coala_tables(r,g)
  use hydro_parameters, only: nfluid
  use amr_commons, only: run_t, global_t
  use precision, only: wp
  use coala_commons
  use coala_parameters
  use coala_GQLeg_nodes_weights, only: GQLeg_nodes_weights_compute
  use coala_polynomials_legendre, only: compute_mat_coeffs
  use coala_generate_tabflux_tabintflux, only: compute_coagtabflux_GQ_fixed_k0
  implicit none
  type(run_t)::r
  type(global_t)::g
  !---------------------------------------------------------
  ! COALA tables (RAMSES_ISM init_coala, order_growth = 0):
  ! - bin edges in size: nfluid log bins from mf_size_min to
  !   mf_size_max (RAMSES_ISM mf_size_dust_interface)
  ! - mass grid (code units) with the grain density of each bin,
  !   massbins = middle of each bin
  ! - Gauss-Legendre nodes/weights, Legendre coefficients
  ! - ballistic kernel (kernel=3), K0 = pi*(4/3 pi rho_gr(1))^(-2/3)
  ! - coagulation flux table tabflux_coag_k0(nfluid,nfluid,nfluid)
  !---------------------------------------------------------
  integer::ifluid
  real(kind=8)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2,pi
  real(kind=8),dimension(1:nfluid+1)::sedge
  real(kind=8),dimension(1:nfluid)::dgr

  if(order_growth/=0)then
     write(*,*)'Error: COALA order_growth>0 is not supported (coala_parameters)'
     stop
  endif

  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  pi=acos(-1.0d0)

  ! Bin edges [cm] and grain densities [code units]
  do ifluid=1,nfluid+1
     sedge(ifluid)=10.0d0**(log10(r%mf_size_max/r%mf_size_min)*dble(ifluid-1)/dble(nfluid)+log10(r%mf_size_min))
  end do
  do ifluid=1,nfluid
     dgr(ifluid)=r%mf_graindens(ifluid)/scale_d
  end do

  ! Mass grid and bin centres [code units]
  allocate(massgrid(1:nfluid+1),massbins(1:nfluid),massmeanlog(1:nfluid))
  massmeanlog=0.0_wp
  do ifluid=1,nfluid
     massgrid(ifluid)  =4.0d0/3.0d0*pi*dgr(ifluid)*(sedge(ifluid)/scale_l)**3
     massgrid(ifluid+1)=4.0d0/3.0d0*pi*dgr(ifluid)*(sedge(ifluid+1)/scale_l)**3
  end do
  do ifluid=1,nfluid
     massbins(ifluid)=0.5d0*(massgrid(ifluid+1)+massgrid(ifluid))
  end do

  ! Quadrature, Legendre coefficients, kernel normalisation
  allocate(vecnodes(Q_intGQ),vecweights(Q_intGQ))
  vecnodes=0.0_wp
  vecweights=0.0_wp
  call GQLeg_nodes_weights_compute(Q_intGQ,vecnodes,vecweights)
  allocate(mat_coeffs_leg(order_growth+1,order_growth+1))
  call compute_mat_coeffs(order_growth,mat_coeffs_leg)
  kernel=3
  K0=pi*(4.0d0/3.0d0*pi*dgr(1))**(-2.0d0/3.0d0)

  ! Coagulation flux table
  allocate(tabflux_coag_k0(nfluid,nfluid,nfluid))
  call compute_coagtabflux_GQ_fixed_k0(kernel,K0,Q_intGQ,vecnodes,vecweights,nfluid,order_growth, &
       & massgrid,mat_coeffs_leg,tabflux_coag_k0)

  if(g%myid==1)then
     write(*,'(" COALA: ",I0," bins, sizes ",ES10.3," - ",ES10.3," cm, tables built")') &
          & nfluid,r%mf_size_min,r%mf_size_max
  endif

end subroutine init_coala_tables
#endif
#endif
end module coala_growth_module
