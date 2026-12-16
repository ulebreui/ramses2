module courant_fine_module
#ifdef _CUDA
  use gpu_runner, only: gpu_cmpdt, gpu_cmpdt_2, gpu_nimhd_dt
#endif
#ifdef _METAL
  use metal_runner, only: metal_cmpdt
#endif

  type :: out_courant_fine_t
     real(kind=8)::mass,ekin,eint,emag,dt
     real(kind=8)::dt_ad=1d36       ! Ambipolar diffusion time step (nambipolar=1)
  end type out_courant_fine_t

contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_courant_fine(pst,ilevel,input_size,output,output_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  type(out_courant_fine_t)::output, next_output

  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_COURANT_FINE,pst%iUpper+1,input_size,output_size,ilevel)
     call r_courant_fine(pst%pLower,ilevel,input_size,output,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_output)
     output%mass=output%mass+next_output%mass
     output%ekin=output%ekin+next_output%ekin
     output%eint=output%eint+next_output%eint
     output%emag=output%emag+next_output%emag
     output%dt=MIN(output%dt,next_output%dt)
     output%dt_ad=MIN(output%dt_ad,next_output%dt_ad)
  else
#ifdef _CUDA
!     call gpu_cmpdt(pst%s,ilevel,output%mass,output%ekin,output%eint,output%emag,output%dt)
     call gpu_cmpdt_2(pst%s,ilevel,output%mass,output%ekin,output%eint,output%emag,output%dt)
     call gpu_nimhd_dt(pst%s,ilevel,output%dt)
#elif defined(_METAL)
     call metal_cmpdt(pst%s,ilevel,output%mass,output%ekin,output%eint,output%emag,output%dt)
#else
     call courant_fine(pst%s%r,pst%s%g,pst%s%m,pst%s%nimhd,ilevel,output%mass,output%ekin,output%eint,output%emag,output%dt,output%dt_ad)
#endif
  endif

end subroutine r_courant_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine courant_fine(r,g,m,nimhd,ilevel,mass,ekin,eint,emag,dt,dt_ad)
  use amr_parameters, only: nvector, ndim, twotondim
  use hydro_parameters, only: nvar, nener
#if NFLUID>0
  use hydro_parameters, only: nfluid, irhomf
#endif
  use amr_commons, only: run_t,global_t,mesh_t
  use nimhd_ionisation, only: nimhd_t
  use nimhd_ambipolar, only: dt_ambip_cell
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(mesh_t)::m
  type(nimhd_t)::nimhd
  real(kind=8)::dt_ad,rho_ad,p_ad,b2_ad,psi_ad
  integer::ilevel
  real(kind=8)::mass,ekin,eint,emag,dt
  !----------------------------------------------------------------------
  ! Using the Courant-Friedrich-Levy stability condition,               !
  ! this routine computes the maximum allowed time-step.                !
  !----------------------------------------------------------------------
#ifdef HYDRO
  integer::ivar,idim,ind,igrid
  real(kind=8)::dt_lev,dx,vol
  real(kind=8),dimension(1:nvar)::uu
  real(kind=8),dimension(1:ndim)::gg
  real(kind=8),dimension(1:6)::bb
#if NFLUID>0
  integer::ifluid
  real(kind=8)::dt_mf
#endif
  ! Mesh spacing at that level
  dx=r%boxlen/2**ilevel
  vol=dx**ndim

  mass=0.0D0
  ekin=0.0D0
  eint=0.0D0
  emag=0.0D0
  dt=dx/r%smallc
  dt_ad=1d36
  if(r%induction)call reset_init(r,g,m,ilevel)

  ! Loop over active grids by vector sweeps
#if NFLUID>0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(igrid, ind, ivar, idim, uu, bb, gg, dt_lev,rho_ad, p_ad, b2_ad,psi_ad, ifluid, dt_mf) REDUCTION(+:mass, ekin, eint, emag) REDUCTION(MIN:dt,dt_ad)
#else
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(igrid, ind, ivar, idim, uu, bb, gg, dt_lev,rho_ad, p_ad, b2_ad,psi_ad) REDUCTION(+:mass, ekin, eint, emag) REDUCTION(MIN:dt,dt_ad)
#endif
  do igrid=m%head(ilevel),m%tail(ilevel)

     ! Loop over cells
     do ind=1,twotondim

        ! Gather leaf cells
        if(.NOT. m%grid(igrid)%refined(ind))then

           ! Gather hydro variables
           do ivar=1,nvar
              uu(ivar)=m%uold(ind,ivar,igrid)
           end do

           ! Gather MHD variables
           bb=0.0d0
#ifdef MHD
           do ivar=1,6
              bb(ivar)=m%bold(ind,ivar,igrid)
           end do
#endif
           ! Gather gravitational acceleration
#ifdef GRAV
           do idim=1,ndim
              gg(idim)=m%f(ind,idim,igrid)
           end do
#else
           do idim=1,ndim
              gg(idim)=r%constant_gravity(idim)
           end do
#endif
           ! Gather turbulent driving
#ifdef TURB
           if(r%turb)then
              do idim=1,ndim
                 gg(idim)=gg(idim)+m%fturb(ind,idim,igrid)
              end do
           endif
#endif
           ! Compute total mass
           mass=mass+uu(1)*vol

           ! Compute total energy
           ekin=ekin+uu(5)*vol

           ! Compute total internal energy
           eint=eint+uu(5)*vol
           do idim=1,3
              eint=eint-0.5D0*uu(1+idim)**2/max(uu(1),r%smallr)*vol
           end do
#if NENER>0
           do ivar=1,nener
              eint=eint-uu(5+ivar)*vol
           end do
#endif
#ifdef MHD
           ! Compute total magnetic energy
           do idim=1,3
              emag=emag+0.125D0*(bb(idim)+bb(idim+3))**2*vol
              eint=eint-0.125D0*(bb(idim)+bb(idim+3))**2*vol
           end do
#endif

#ifdef MHD
           ! Ambipolar diffusion time step (RAMSES_ISM cmpdt)
           if(r%nambipolar==1)then
              rho_ad=max(uu(1),r%smallr)
              b2_ad=0.0d0
              p_ad=uu(5)
              do idim=1,3
                 b2_ad=b2_ad+0.25d0*(bb(idim)+bb(idim+3))**2
                 p_ad=p_ad-0.5d0*uu(1+idim)**2/rho_ad
              end do
              ! Floor as cmpdt/ctoprim (eint can be <0 in cells just accreted by a sink)
              p_ad=max((r%gamma-1.0d0)*(p_ad-0.5d0*b2_ad),rho_ad*r%smallc**2/r%gamma)
              ! psi warm start (RAMSES_ISM cmpdt): read, solve, store the converged value
              psi_ad=0.0d0
              if(r%ipsi_ionis>0)psi_ad=-uu(r%ipsi_ionis)/rho_ad
              dt_ad=min(dt_ad,dt_ambip_cell(nimhd,rho_ad,p_ad,b2_ad,dx,r%coefad,psi_ad))
              if(r%ipsi_ionis>0)m%uold(ind,r%ipsi_ionis,igrid)=-psi_ad*rho_ad

            endif
#endif

           ! Compute CFL time-step
           call cmpdt(r,uu,bb,gg,dx,dt_lev)
           dt=min(dt,dt_lev)

#if NFLUID>0
           ! Dust CFL time-step
           do ifluid=1,nfluid
              call cmpdt_mf(r,uu(irhomf(ifluid):irhomf(ifluid)+3),gg,dx,dt_mf)
              dt=min(dt,dt_mf)
           end do
#endif

        endif

     end do
     ! End loop over cells
  end do
!$OMP END PARALLEL DO
  ! End loop over grids

#endif

end subroutine courant_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine reset_init(r,g,m,ilevel)
  use amr_parameters, only: nvector, ndim, twotondim
  use hydro_parameters, only: nvar, nener
  use amr_commons, only: run_t, global_t, mesh_t
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(mesh_t)::m
  integer::ilevel
  !----------------------------------------------------------------------
  ! This routine overwrites all Euler variables with initial conditions.
  !----------------------------------------------------------------------
#ifdef HYDRO
  ! Local variables
  integer::igrid,ngrid,ind,idim,nstride,i
  real(kind=8),dimension(1:nvector,1:ndim)::xx
#ifdef MHD
  real(kind=8),dimension(1:nvector,1:nvar+3-ndim)::qq
#else
  real(kind=8),dimension(1:nvector,1:nvar)::qq
#endif
  real(kind=8)::dx
  real(kind=8)::rr,vx,vy,vz,pp
#ifdef MHD
  real(kind=8)::bx,by,bz
#endif
  real(kind=8)::eint,ekin,emag,erad
#if NENER>0
  integer::irad
#endif
#if NVAR>5+NENER
  integer::ivar
#endif

  ! Mesh size at level ilevel in code units
  dx=r%boxlen/2**ilevel
  ! Loop over grids by vector sweeps
  do igrid=m%head(ilevel),m%tail(ilevel),nvector
     ngrid=MIN(nvector,m%tail(ilevel)-igrid+1)
     ! Loop over cells
     do ind=1,twotondim
        ! Compute cell centre position in code units
        do idim=1,ndim
           nstride=2**(idim-1)
           do i=1,ngrid
              xx(i,idim)=(2*m%grid(igrid+i-1)%ckey(idim)+MOD((ind-1)/nstride,2)+0.5)*dx-m%skip(idim)
           end do
        end do
        ! Call initial condition routine
        call condinit(r,g,xx,qq,dx,ngrid)
        ! Comvert to conservative variables
        do i=1,ngrid
           rr=qq(i,1)
           vx=qq(i,2)
           vy=qq(i,3)
           vz=qq(i,4)
           pp=qq(i,5)
           ekin=0.5d0*rr*(vx**2+vy**2+vz**2)
           eint=pp/(r%gamma-1.0)
           emag=0.0d0
#ifdef MHD
           ! Compute magnetic energy for all cells
           bx=0.5d0*(m%bold(ind,1,igrid+i-1)+m%bold(ind,4,igrid+i-1))
           by=0.5d0*(m%bold(ind,2,igrid+i-1)+m%bold(ind,5,igrid+i-1))
           bz=0.5d0*(m%bold(ind,3,igrid+i-1)+m%bold(ind,6,igrid+i-1))
           emag=0.5d0*(bx**2+by**2+bz**2)
#endif
           erad=0.0d0
#if NENER>0
           ! Compute non-thermal energy densities
           do irad=1,nener
              m%uold(ind,5+irad,igrid+i-1)=qq(i,5+irad)/(r%gamma_rad(irad)-1.0d0)
              erad=erad+m%uold(ind,5+irad,igrid+i-1)
           end do
#endif
           ! Compute total fluid energy density
           m%uold(ind,5,igrid+i-1)=eint+ekin+erad+emag
           ! Compute momentum density
           do idim=1,3
              m%uold(ind,idim+1,igrid+i-1)=rr*qq(i,idim+1)
           end do
           ! Compute mass density
           m%uold(ind,1,igrid+i-1)=rr
#if NVAR>5+NENER
           ! Compute passive scalar density
           do ivar=6+nener,nvar
              m%uold(ind,ivar,igrid+i-1)=rr*qq(i,ivar)
           enddo
#endif
        end do
     end do
  end do
#endif

end subroutine reset_init
!###########################################################
!###########################################################
!###########################################################
!###########################################################
end module courant_fine_module
