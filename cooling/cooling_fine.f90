module cooling_fine_module
  use cooling_module, only: set_table, cooling_needs_update
#ifdef _CUDA
  use gpu_runner, only: gpu_cooling, gpu_check_nan
  use cooling_device, only: gpu_upload_cooling_table
#ifndef DO_RTZ
  use neq_cooling_device, only: gpu_neq_cooling
#endif
#elif defined(_METAL)
  use metal_runner, only: metal_cooling, metal_upload_cooling_table
#endif
contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_cooling_fine(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel

  integer::rID
#if defined(DO_RT) && !defined(_CUDA) && !defined(_METAL)
  real(kind=8),dimension(:,:),allocatable::colmin
#endif

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_COOLING_FINE,pst%iUpper+1,input_size,0,ilevel)
     call r_cooling_fine(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
#ifdef _CUDA
#ifndef DO_RTZ
     if(pst%s%r%neq_chem)then
        call gpu_neq_cooling(pst%s, ilevel)
     else
        call gpu_cooling(pst%s, ilevel)
     endif
#else
     call gpu_cooling(pst%s, ilevel)
#endif
     call gpu_check_nan(pst%s, ilevel, 'cooling')
#elif defined(_METAL)
     call metal_cooling(pst%s, ilevel)
#else
#ifdef DO_RT
     if(pst%s%r%rt_isIRtrap.and.pst%s%r%rt_min_tau_nbor_IRtrap)then
        ! IR trapping: smallest column density of the face neighbours, before the update
        call ir_trap_nbor_column(pst%s,ilevel,colmin)
        call cooling_fine(pst%s%r,pst%s%g,pst%s%m,pst%s%cool,pst%s%tables,ilevel,colmin)
        deallocate(colmin)
     else
        call cooling_fine(pst%s%r,pst%s%g,pst%s%m,pst%s%cool,pst%s%tables,ilevel)
     endif
#else
     call cooling_fine(pst%s%r,pst%s%g,pst%s%m,pst%s%cool,pst%s%tables,ilevel)
#endif
#endif

     ! Compute new cooling table for cosmo runs
#ifndef DO_RTZ
     if(pst%s%r%cooling.and.ilevel==pst%s%r%levelmin.and.pst%s%r%cosmo)then
        if (cooling_needs_update(pst%s%cool, dble(pst%s%g%aexp))) then
           if(pst%s%g%myid==1)write(*,*)'Computing new cooling table'
           call set_table(pst%s%cool,dble(pst%s%g%aexp))
#ifdef _CUDA
           call gpu_upload_cooling_table(pst%s%cool)
#elif defined(_METAL)
           call metal_upload_cooling_table(pst%s%cool)
#endif
        endif
     endif
#endif

  endif

end subroutine r_cooling_fine
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cooling_fine(r,g,m,c,tables,ilevel,colmin)
  use constants
  use amr_parameters, only: ndim, nvector, twotondim
  use hydro_parameters, only: nener, nion
  use rt_parameters, only: nrtgrp, smallnp
  use amr_commons, only: run_t, global_t, mesh_t
  use cooling_module, only: cooling_t, solve_cooling, T2_min_fix
  use coolrates_module, only: neq_cooling_t
#ifdef DO_RTZ
  use rtz_cooling_module, only: rtz_solve_cooling
  use rtz_module, only: n_elements, elements
#else
  use neq_cooling_module, only: neq_solve_cooling
#endif
#ifdef DO_RT
  use ir_opacity_module, only: ir_rosseland_opacity
#endif
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(mesh_t)::m
  type(cooling_t)::c
  type(neq_cooling_t)::tables
  integer::ilevel
  ! IR trapping: smallest rho Z (1-xHII) [kappa_R] of the face neighbours (ir_trap_nbor_column)
  real(kind=8),dimension(1:twotondim,m%head(ilevel):m%tail(ilevel)),intent(in),optional::colmin
  !-------------------------------------------------------------------
  ! Compute cooling for leaf cells at level ilevel
  !-------------------------------------------------------------------
#ifdef HYDRO
  integer::i,ii,ind,igrid,idim,ngrid,nleaf
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8)::dtcool,nH_eos,nCOM
  integer,dimension(1:nvector)::ind_leaf
  real(kind=8),dimension(1:nvector)::nH,T2,delta_T2,ekk,err,emag
  real(kind=8),dimension(1:nvector)::T2min,Zsolar,boost
  real(kind=8)::factor1, factor2, factor3
  !  logical,dimension(1:nvector)::cooling_on=.true.
#ifdef DO_RTZ
  integer::jj,counter,e_counter
  real(kind=8),dimension(1:n_elements, 1:n_elements, 1:nvector):: xion
#else
  real(kind=8),dimension(nion, 1:nvector):: xion
#endif
#ifdef DO_RT
  integer::ig,iNp
  real(kind=8),dimension(1:ndim)::Fpnew
  real(kind=8),dimension(nrtgrp, 1:nvector):: Np, dNpdt=0d0
  real(kind=8),dimension(ndim, nrtgrp, 1:nvector):: Fp, dFpdt=0
  real(kind=8),dimension(ndim, 1:nvector):: p_gas
  real(kind=8)::scale_Np,scale_Fp,Npnew
  real(kind=8),dimension(1:nvector)::Ntrap
  real(kind=8)::Np2Ep,unit_tau,NIRtot,kIR,tau,f_trap,EIR_trapped,TgasK
#endif
#ifdef DO_RTZ
  real(kind=8), dimension(n_elements, 1:nvector):: nElement
  real(kind=8):: dx_SS_H2
#endif
#if NENER>0
  integer::irad
#endif

  if(r%verbose.and.g%myid==1)write(*,'("   Entering cooling_fine for level ",I2)')ilevel

  ! Conversion factor from user units to cgs units
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
#ifdef DO_RT
  call rt_units(r,g,scale_Np,scale_Fp)
  Np2Ep=1d0 ; unit_tau=0d0
  if(r%rt_isIRtrap)then
     ! Photon number density to energy density of the IR group, both in code units
     Np2Ep = scale_Np*r%group_egy(1)*eV2erg*r%rt_pressBoost/scale_d/scale_v**2
     ! Optical depth = rho Z (1-xHII) kappa_R unit_tau, rho in code units
     unit_tau = 1.5d0*r%boxlen*0.5d0**ilevel*scale_l*scale_d
  endif
#endif
  ! Density for isothermal/polytropic EOS in H/cc
  nH_eos = r%eos_nH

  ! This is used only for cosmological runs
  if(r%cosmo)then
     nCOM = 200.0*g%omega_b*rhoc*(g%h0/100)**2/g%aexp**3*c%X/mH
     nH_eos = MAX(nCOM,nH_eos)
  endif

  ! Loop over cells
  do ind=1,twotondim
     ! Loop over octs with vector sweeps
     do igrid=m%head(ilevel),m%tail(ilevel),nvector

        ! Collect a vector of leaf cells
        ngrid=MIN(nvector,m%tail(ilevel)-igrid+1)
        nleaf=0
        do i=1,ngrid
           if(.NOT. m%grid(igrid+i-1)%refined(ind))then
              nleaf=nleaf+1
              ind_leaf(nleaf)=igrid+i-1
           endif
        end do
        if(nleaf.eq.0)cycle

        ! Compute rho
        do i=1,nleaf
           nH(i)=MAX(dble(m%uold(ind,1,ind_leaf(i))),r%smallr)
        end do

        ! Compute metallicity in solar units
        if(r%metal)then
           do i=1,nleaf
              Zsolar(i)=m%uold(ind,r%imetal,ind_leaf(i))/nH(i)/0.02d0
           end do
        else
           do i=1,nleaf
              Zsolar(i)=r%z_ave
           end do
        endif

        ! Total energy
        do i=1,nleaf
           T2(i)=m%uold(ind,5,ind_leaf(i))
        end do

        ! Kinetic energy
        do i=1,nleaf
           ekk(i)=0.0d0
        end do
        do idim=1,3
           do i=1,nleaf
              ekk(i)=ekk(i)+0.5d0*m%uold(ind,idim+1,ind_leaf(i))**2/nH(i)
           end do
        end do

        ! Non-thermal energies
        do i=1,nleaf
           err(i)=0.0d0
        end do
#if NENER>0
        do irad=1,nener
           do i=1,nleaf
              err(i)=err(i)+m%uold(ind,5+irad,ind_leaf(i))
           end do
        end do
#endif
        ! Magnetic energy
        do i=1,nleaf
           emag(i)=0.0d0
        end do
#ifdef MHD
        do idim=1,3
           do i=1,nleaf
              emag(i)=emag(i)+0.125d0*(m%bold(ind,idim,ind_leaf(i)) &
                   &                  +m%bold(ind,idim+3,ind_leaf(i)))**2
           end do
        end do
#endif
        ! Gas thermal pressure
        do i=1,nleaf
           T2(i)=(r%gamma-1.0d0)*(T2(i)-ekk(i)-err(i)-emag(i))
        end do

        ! Compute T2=T/mu in Kelvin
        do i=1,nleaf
           T2(i)=T2(i)/nH(i)*scale_T2
        end do

        ! Compute nH in H/cc
        do i=1,nleaf
           nH(i)=nH(i)*scale_nH
        end do

        ! Compute radiation self-shielding factor
        if(r%self_shielding)then
           do i=1,nleaf
              boost(i)=MAX(exp(-nH(i)/0.01d0),1.0D-20)
           end do
        else
           do i=1,nleaf
              boost(i)=1
           end do
        endif

        ! Compute ionization fraction
#ifdef DO_RTZ
        counter = 0
        e_counter = 0
        do ii=1,n_elements ! loop over elements
           if (elements(ii)%atomic_number.gt.0) then
              do jj=1,elements(ii)%n_ions ! loop over ions
                 do i=1,nleaf !loop over leaf cells
                    xion(ii,jj,i) = m%uold(ind,r%iIons+counter,ind_leaf(i)) &
                                   /m%uold(ind,1,ind_leaf(i))
                    if (jj.eq.1) then
                       ! This gives us a number density [Atoms/cm^3]
                       nElement(ii,i) = m%uold(ind,r%ichem+e_counter,ind_leaf(i)) &
                                       *scale_nH / elements(ii)%atomic_mass
                    end if
                 end do ! end loop over leaf cells
                 counter = counter + 1 ! increment ionization counter
              end do ! end loop over ions
              e_counter = e_counter + 1 ! increment element counter
           end if
        end do ! end loop over elements

        ! deal with molecules separately
        if (elements(1)%atomic_number.gt.0 .and. r%isH2_rtz) then
           do i=1,nleaf !loop over leaf cells
              xion(1,3,i) = m%uold(ind,r%iIons+counter,ind_leaf(i)) &
                           /m%uold(ind,1,ind_leaf(i))
           end do ! end loop over leaf cells
           counter = counter + 1
        endif
#else
        if(r%neq_chem) then
           do ii=0,nIon-1
              do i=1,nleaf
                 xion(1+ii,i) = m%uold(ind,r%iIons+ii,ind_leaf(i)) &
                      &        /m%uold(ind,1,ind_leaf(i))
              end do
           end do
        endif
#endif

        ! Get photon densities and flux magnitudes
#ifdef DO_RT
        do ig=1,nrtgrp
           iNp=1+(ig-1)*(ndim+1)
           do i=1,nleaf
              Np(ig,i)          = scale_Np * m%rtuold(ind,iNp,ind_leaf(i))
              Fp(1:ndim, ig, i) = scale_Fp * m%rtuold(ind,iNp+1:iNp+ndim,ind_leaf(i))
           enddo
        end do
        ! IR trapping: the trapped photons take part in the thermochemistry
        if(r%rt_isIRtrap)then
           do i=1,nleaf
              Ntrap(i) = scale_Np * m%uold(ind,r%iIRtrapVar,ind_leaf(i)) / Np2Ep
              Np(1,i) = Np(1,i) + Ntrap(i)
           end do
        endif
#endif

        ! Compute gas momentum for radiation force
#ifdef DO_RT
        do i=1,nleaf
           p_gas(1:ndim,i) = m%uold(ind,2:1+ndim,ind_leaf(i)) * scale_d * scale_v
        end do
#endif
        !==========================================
        ! Compute minimum temperature  for cooling
        ! floor or for isothermal/polytropic EOS.
        ! You can put your own polytrope EOS here.
        !==========================================
        if(r%eos_type==1)then ! Strictly isothermal
           do i=1,nleaf
              T2min(i) = r%eos_T2
           end do
        else if(r%eos_type==2)then ! Power law
           do i=1,nleaf
              T2min(i) = r%eos_T2*(nH(i)/nH_eos)**(r%eos_index-1.0d0)
           end do
        else if(r%eos_type==3)then ! Smooth transition from isothermal to power law
           do i=1,nleaf
              T2min(i) = r%eos_T2*(1+(nH(i)/nH_eos)**(r%eos_index-1.0d0))
           end do
        else if(r%eos_type==4)then ! Sharp transition from isothermal to power law
           do i=1,nleaf
              if(nH(i)<nH_eos)then
                 T2min(i) = r%eos_T2
              else
                 T2min(i) = r%eos_T2*(nH(i)/nH_eos)**(r%eos_index-1.0d0)
              endif
           end do
        else if(r%eos_type==5)then ! Second collapse
           do i=1,nleaf
            factor1 = sqrt(1 + (nH(i)/(3.866301516d-15*c%X/mH))**(2*0.4))
            factor2 = (1 + (nH(i)/(3.866301516d-10*c%X/mH)))**(-0.3)
            factor3 = (1 + (nH(i)/(3.866301516d-5*c%X/mH)))**0.56667
            T2min(i) = r%eos_T2 * factor1 * factor2 * factor3
           end do
        endif

        ! Compute thermal temperature by subtracting the polytrope
        if(r%cooling.or.r%cooling_ism.or.r%neq_chem)then
           do i=1,nleaf
              T2(i) = min(max(T2(i)-T2min(i),T2_min_fix),dble(r%T2max))
           end do
        endif

        ! Compute cooling time step in second
        dtcool = g%dtnew(ilevel)*scale_t

#ifdef DO_RT
        ! Isotropic emission (star and sink particles) in cgs units
        do ig=1,nrtgrp
           do i=1,nleaf
              dNpdt(ig,i) = m%emissivity(ind,ig,ind_leaf(i)) * scale_Np / scale_t
              dFpdt(:,ig,i) = 0
           end do
        end do

        ! Smooth RT update
        if(r%rt_smooth) then
           do ig=1,nrtgrp
              iNp=1+(ig-1)*(ndim+1)
              do i=1,nleaf ! Calc addition per sec to Np, Fp for current dt
                 Npnew = scale_Np * m%rtunew(ind,iNp,ind_leaf(i))
                 if(r%rt_isIRtrap.and.ig==1) Npnew = Npnew + Ntrap(i)
                 Fpnew = scale_Fp * m%rtunew(ind,iNp+1:iNp+ndim,ind_leaf(i))
                 dNpdt(ig,i) = dNpdt(ig,i) + (Npnew - Np(ig,i)) / dtcool
                 dFpdt(:,ig,i) = dFpdt(:,ig,i) + (Fpnew - Fp(:,ig,i)) / dtcool
              end do
           end do
        end if
#endif
        !==========================================
        ! Compute net cooling at constant nH
        !==========================================
        if(r%cooling)then
           ! Use classical ramses cooling
           call solve_cooling(c,nH,T2,Zsolar,boost,dtcool,delta_T2,nleaf)
        else if(r%cooling_ism)then
           ! Use cooling from cooling_module_frig described in Audit & Hennebelle 2005
           call solve_cooling_ism(nH,T2,dtcool,delta_T2,r%gamma,r%mu_mol,nleaf)
#ifdef DO_RTZ
        else if(r%neq_chem.and.r%rtz_cooling) then
           ! If both non-equilibrium chemistry and rtz_cooling are turned on
           ! we use a detailed model for the chemistry

           if (r%rtz_equilibrium_test.eq.2) then
               ! for now, just assume some density solar metallicity
               nElement(1:n_elements,1:nleaf)  = 0.d0  ! Initialize to zero
               nElement(1,1:nleaf)  = 1.d-1                          ! Hydrogen
               nElement(2,1:nleaf)  = nElement(1,1:nleaf) * 8.51d-02 ! Helium
               nElement(6,1:nleaf)  = nElement(1,1:nleaf) * 2.69d-04 ! Carbon
               nElement(7,1:nleaf)  = nElement(1,1:nleaf) * 6.76d-05 ! Nitrogen
               nElement(8,1:nleaf)  = nElement(1,1:nleaf) * 4.90d-04 ! Oxygen
               nElement(10,1:nleaf) = nElement(1,1:nleaf) * 8.51d-05 ! Neon
               nElement(12,1:nleaf) = nElement(1,1:nleaf) * 3.98d-05 ! Magnesium
               nElement(14,1:nleaf) = nElement(1,1:nleaf) * 3.24d-05 ! Silicon
               nElement(16,1:nleaf) = nElement(1,1:nleaf) * 1.32d-05 ! Sulfur
               nElement(26,1:nleaf) = nElement(1,1:nleaf) * 3.16d-05 ! Iron
           end if

           ! Compute the cell length in cm if needed
           dx_SS_H2 = 0.d0
           if (r%isH2_rtz) then
              dx_SS_H2 = r%boxlen/2**ilevel * scale_l
           endif

           call rtz_solve_cooling(r, tables, T2, g%aexp, xion, nElement, &
#ifdef DO_RT
                & Np, Fp, p_gas, dNpdt, dFpdt, ilevel, &
#endif
                & dtcool, nleaf, dx_SS_H2)
#else
        else if(r%neq_chem)then
           call neq_solve_cooling(r, tables, T2, xion, nH, Zsolar, &
#ifdef DO_RT
                & Np, Fp, p_gas, dNpdt, dFpdt, ilevel, &
#endif
                & dtcool, nleaf)
#endif
        endif

        ! Compute rho in code units
        do i=1,nleaf
           nH(i) = nH(i)/scale_nH
        end do

        ! Update fluid momentum and kinetic energy due to radiation force
#ifdef DO_RT
        do i=1,nleaf
           m%uold(ind,2:1+ndim,ind_leaf(i)) = p_gas(1:ndim,i) / scale_d / scale_v
        end do
        do i=1,nleaf
           ekk(i)=0.0d0
        end do
        do idim=1,3
           do i=1,nleaf
              ekk(i)=ekk(i)+0.5d0*m%uold(ind,idim+1,ind_leaf(i))**2/nH(i)
           end do
        end do
#endif
        ! Compute radiated energy in code units
        if(r%cooling.or.r%cooling_ism)then
           ! Compute net energy sink
           do i=1,nleaf
              delta_T2(i) = delta_T2(i)*nH(i)/scale_T2/(r%gamma-1.0d0)
           end do
        endif

        ! Compute fluid internal energy in code units
        if(r%cooling.or.r%cooling_ism.or.r%neq_chem)then
           do i=1,nleaf
              T2(i) = T2(i)*nH(i)/scale_T2/(r%gamma-1.0d0)
           end do
        endif

        ! Compute polytrope internal energy in code units
        do i=1,nleaf
           T2min(i) = T2min(i)*nH(i)/scale_T2/(r%gamma-1.0d0)
        end do

        ! Update fluid internal energy
        if(r%cooling.or.r%cooling_ism)then
           do i=1,nleaf
              T2(i) = T2(i) + delta_T2(i)
           end do
        endif

        ! Update ionization fraction
#ifdef DO_RTZ
        counter = 0
        do ii=1,n_elements ! loop over elements
           if (elements(ii)%atomic_number.gt.0) then
              do jj=1,elements(ii)%n_ions ! loop over ions
                 do i=1,nleaf !loop over leaf cells
                    m%uold(ind,r%iIons+counter,ind_leaf(i)) = xion(ii,jj,i)*nH(i)
                 end do ! end loop over leaf cells
                 counter = counter + 1
              end do ! end loop over ions
           end if
        end do ! end loop over elements

        ! deal with molecules separately
        if (elements(1)%atomic_number.gt.0 .and. r%isH2_rtz) then
           do i=1,nleaf !loop over leaf cells
              m%uold(ind,r%iIons+counter,ind_leaf(i)) = xion(1,3,i)*nH(i)
           end do ! end loop over leaf cells
           counter = counter + 1
        endif
#else
        if(r%neq_chem) then
           do ii=0,nion-1
              do i=1,nleaf
                 m%uold(ind,r%iIons+ii,ind_leaf(i)) = xion(1+ii,i)*nH(i)
              end do
           end do
        endif
#endif

        ! Update entropy if dual energy scheme is activated
        if(r%entropy.and.r%dual_energy.GE.0)then
           if(r%isothermal)then ! use only polytrope energy
              do i=1,nleaf
                 m%uold(ind,r%ientropy,ind_leaf(i)) = (T2min(i))/nH(i)**(r%gamma-1)*(r%gamma-1)
              end do
           else if(r%cooling.or.r%cooling_ism.or.r%neq_chem)then
              do i=1,nleaf
                 m%uold(ind,r%ientropy,ind_leaf(i)) = (T2(i) + T2min(i))/nH(i)**(r%gamma-1)*(r%gamma-1)
              end do
           endif
        endif

        ! Update total fluid energy
        if(r%isothermal)then ! use only polytrope energy
           do i=1,nleaf
              m%uold(ind,5,ind_leaf(i)) = T2min(i) + ekk(i) + err(i) + emag(i)
           end do
        else if(r%cooling.or.r%cooling_ism.or.r%neq_chem)then ! add polytrope to thermal energy
           do i=1,nleaf
              m%uold(ind,5,ind_leaf(i)) = T2(i) + T2min(i) + ekk(i) + err(i) + emag(i)
           end do
        endif

        ! Update photon densities and flux magnitudes
#ifdef DO_RT
        do ig=1,nrtgrp
           iNp=1+(ig-1)*(ndim+1)
           do i=1,nleaf
              m%rtuold(ind,iNp,ind_leaf(i)) = max(Np(ig,i)/scale_Np,smallNp)
              m%rtuold(ind,iNp+1:iNp+ndim,ind_leaf(i)) = Fp(1:ndim,ig,i)/scale_Fp
           enddo
        end do

#ifndef DO_RTZ
        ! IR trapping (Rosdahl & Teyssier 2015): split the IR photons into
        ! streaming photons and trapped energy, with f_trap = exp(-1/tau)
        if(r%rt_isIRtrap)then
           do i=1,nleaf
              NIRtot = max(m%rtuold(ind,1,ind_leaf(i)),smallNp)
              if(r%rt_use_vaytet_opacities)then
                 ! Rosseland mean at the gas density and temperature (T/mu x mu_mol)
                 TgasK = max((m%uold(ind,5,ind_leaf(i))-ekk(i)-err(i)-emag(i)) &
                      &  *(r%gamma-1.0d0)*scale_T2/nH(i),T2_min_fix)*r%mu_mol
                 kIR = ir_rosseland_opacity(nH(i)*scale_d,TgasK)
              else
                 kIR = ir_trap_kappa(r,ilevel,NIRtot,m%rtuold(ind,:,ind_leaf(i)),scale_Np)
              endif
              tau = nH(i) * Zsolar(i) * (1d0-xion(r%ixHII,i)) * unit_tau * kIR
              if(present(colmin))then
                 ! Smallest optical depth of the cell and its face neighbours
                 if(r%rt_use_vaytet_opacities)then
                    tau = min(tau, colmin(ind,ind_leaf(i))*unit_tau)
                 else
                    tau = min(tau, colmin(ind,ind_leaf(i))*unit_tau*kIR)
                 endif
              endif
              f_trap = 0d0
              if(tau .gt. 0d0) f_trap = min(max(exp(-1d0/tau),0d0),1d0)
              ! Streaming photons, trapped energy, and total energy
              m%rtuold(ind,1,ind_leaf(i)) = max(smallNp,(1d0-f_trap)*NIRtot)
              m%rtuold(ind,2:1+ndim,ind_leaf(i)) = m%rtuold(ind,2:1+ndim,ind_leaf(i))*(1d0-f_trap)
              EIR_trapped = max(0d0,NIRtot-m%rtuold(ind,1,ind_leaf(i)))*Np2Ep
              m%uold(ind,5,ind_leaf(i)) = m%uold(ind,5,ind_leaf(i)) &
                   & - m%uold(ind,r%iIRtrapVar,ind_leaf(i)) + EIR_trapped
              m%uold(ind,r%iIRtrapVar,ind_leaf(i)) = EIR_trapped
           end do
        endif
#endif
#endif
     end do
     ! End loop over grid
  end do
  ! End loop over cells
#endif

end subroutine cooling_fine
#ifdef DO_RT
!###########################################################
!###########################################################
!###########################################################
!###########################################################
function ir_trap_kappa(r,ilevel,NIRtot,rtu,scale_Np)
  ! IR opacity of the trapping optical depth without the opacity table [cm2/g]:
  ! kappaSc(1), scaled with the radiation temperature if is_kIR_T, as in the
  ! thermochemistry (neq_cooling_module); NIRtot is the IR photon density and
  ! rtu the RT variables of the cell, in code units
  use amr_parameters, only: ndim
  use rt_parameters, only: nrtgrp, smallnp
  use amr_commons, only: run_t
  use constants, only: a_r, eV2erg
  implicit none
  type(run_t)::r
  integer::ilevel
  real(kind=8)::NIRtot,scale_Np
  real(kind=8),dimension(:)::rtu
  real(kind=8)::ir_trap_kappa
  real(kind=8)::E_rad,TR,kAbs_IR
  integer::ig
  ir_trap_kappa = r%kappaSc(1)
  if(r%is_kIR_T)then
     E_rad = r%group_egy(1)*eV2erg*NIRtot*scale_Np
     TR = max(0d0,(E_rad*r%rt_c_fraction(ilevel)/a_r)**0.25d0)
     kAbs_IR = r%kappaAbs(1)*(TR/10d0)**2
     do ig=2,nrtgrp
        E_rad = E_rad + r%kappaAbs(ig)/kAbs_IR*r%group_egy(ig)*eV2erg &
             & *max(rtu(1+(ig-1)*(ndim+1)),smallnp)*scale_Np
     end do
     TR = max(0d0,(E_rad*r%rt_c_fraction(ilevel)/a_r)**0.25d0)
     ir_trap_kappa = r%kappaSc(1)*(TR/10d0)**2*exp(-TR/1d3)
  endif
end function ir_trap_kappa
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine ir_trap_nbor_column(s,ilevel,colmin)
  ! IR trapping with rt_min_tau_nbor_IRtrap: for each leaf cell of level
  ! ilevel, the smallest rho Z (1-xHII) of its 2 ndim face neighbours, times
  ! their Rosseland mean with the opacity table (rho in code units). A
  ! neighbour is the cell of the same level, or the coarser cell that holds
  ! it. Computed before the thermochemistry of the level, in a cache pass of
  ! its own: every rank sees the same states.
  use amr_parameters, only: ndim, twondim, twotondim
  use hydro_parameters, only: nener
  use boundaries, only: init_bound_refine
  use cache
  use cache_commons, only: msg_large_realdp
  use cooling_module, only: T2_min_fix
  use marshal, only: pack_fetch_refine, unpack_fetch_refine
  use nbors_utils
  use ramses_commons, only: ramses_t
  use ir_opacity_module, only: ir_rosseland_opacity
  implicit none
  type(ramses_t)::s
  integer::ilevel
  real(kind=8),dimension(:,:),allocatable::colmin
  !-------------------------------------------------------------------
  integer::ind,igrid,inbor,idim,igridp,icellp,irad
  integer,dimension(1:3,1:8),save::iii=reshape(&
       & (/0,0,0,1,0,0,0,1,0,1,1,0,0,0,1,1,0,1,0,1,1,1,1,1/),(/3,8/))
  integer,dimension(1:3,1:6),save::shift=reshape(&
       & (/-1,0,0,1,0,0,0,-1,0,0,1,0,0,0,-1,0,0,1/),(/3,6/))
  integer(kind=8),dimension(0:ndim)::hash_key,hash_nbor
  type(msg_large_realdp)::dummy_large_realdp
  real(kind=8)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(kind=8)::rho,col,eint,TgasK

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  allocate(colmin(1:twotondim,m%head(ilevel):m%tail(ilevel)))
  colmin=huge(1d0)
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  call open_cache(mdl, m, pack_size=storage_size(dummy_large_realdp)/32, &
       pack=pack_fetch_refine, unpack=unpack_fetch_refine, bound=init_bound_refine)

  hash_key(0)=ilevel+1
  do igrid=m%head(ilevel),m%tail(ilevel)
     do ind=1,twotondim
        if(m%grid(igrid)%refined(ind))cycle
        ! Key of the cell, as the key of an oct of level ilevel+1
        hash_key(1:ndim)=2*m%grid(igrid)%ckey(1:ndim)+iii(1:ndim,ind)
        do inbor=1,twondim
           hash_nbor(0)=hash_key(0)
           do idim=1,ndim
              hash_nbor(idim)=hash_key(idim)+shift(idim,inbor)
              if(r%periodic(idim))then
                 if(hash_nbor(idim)< m%box_ckey_min(idim,ilevel+1))hash_nbor(idim)=m%box_ckey_max(idim,ilevel+1)-1
                 if(hash_nbor(idim)>=m%box_ckey_max(idim,ilevel+1))hash_nbor(idim)=m%box_ckey_min(idim,ilevel+1)
              endif
           enddo
           ! Neighbour cell of the same level, else the coarser cell that holds it
           call get_parent_cell(s,hash_nbor,igridp,icellp,flush_cache=.false.,fetch_cache=.true.,lock=.true.)
           if(igridp==0)then
              hash_nbor(0)=hash_nbor(0)-1
              hash_nbor(1:ndim)=hash_nbor(1:ndim)/2
              call get_parent_cell(s,hash_nbor,igridp,icellp,flush_cache=.false.,fetch_cache=.true.,lock=.true.)
           endif
           if(igridp==0)cycle
           rho=max(m%uold(icellp,1,igridp),r%smallr)
           col=rho*(1d0-m%uold(icellp,r%iIons-1+r%ixHII,igridp)/rho)
           if(r%metal)then
              col=col*m%uold(icellp,r%imetal,igridp)/rho/0.02d0
           else
              col=col*r%z_ave
           endif
           if(r%rt_use_vaytet_opacities)then
              eint=m%uold(icellp,5,igridp)-0.5d0*sum(m%uold(icellp,2:4,igridp)**2)/rho
#if NENER>0
              do irad=1,nener
                 eint=eint-m%uold(icellp,5+irad,igridp)
              end do
#endif
#ifdef MHD
              do idim=1,3
                 eint=eint-0.125d0*(m%bold(icellp,idim,igridp)+m%bold(icellp,idim+3,igridp))**2
              end do
#endif
              TgasK=max(eint*(r%gamma-1.0d0)*scale_T2/rho,T2_min_fix)*r%mu_mol
              col=col*ir_rosseland_opacity(rho*scale_d,TgasK)
           endif
           colmin(ind,igrid)=min(colmin(ind,igrid),col)
           call unlock_cache(m,igridp)
        end do
     end do
  end do

  call close_cache(mdl)

  end associate

end subroutine ir_trap_nbor_column
#endif

end module cooling_fine_module
