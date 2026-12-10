!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: solver DG + GQ integral
!-------------------------------------------

module coala_solver_DG
   use precision
   use coala_generate_flux_intflux
   use coala_polynomials_legendre
   use coala_limiter
   use coala_L2proj_legbasis_GQ
   implicit none

contains


!-------------------------------
! functions solver coag
!-------------------------------

!> @brief Coagulation CFL for DG scheme k=0 piecewise constant approximation (simple kernels), with indices optimisation
!!
!! CFL formulation from Filbet & Laurencot 2004, dt <= mean_g * dm/dF
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   3D array to evaluate coagulation flux
!! @return                      CFL restriction for coagulation, DG k=0
real(wp) function compute_CFL_coag_k0(eps,nbins,massgrid,massbins,gij,tabflux_coag) result(CFL)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins)
   
   real(wp) :: flux(nbins),tabdtCFL(nbins)
   real(wp) :: hj,start,finish,arr_gij(nbins,nbins)
   integer  :: j,ind_min,ind_max,ind_min_flux,ind_max_flux

   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)
   call compute_arr_gij_k0(nbins,gij,ind_min,ind_max,arr_gij)
   call compute_flux_coag_k0(nbins,arr_gij,tabflux_coag,flux)

   ! print*,"display flux from compute_CFL_k0_opt"
   ! do j=1,nbins
   !    print*,"j=",j,", gij = ",gij(j),",flux =",flux(j)
   ! enddo


   tabdtCFL = 0._wp

   !loop in mass domain [massmin,massmax]
   do j=1,nbins
      hj = massgrid(j+1)-massgrid(j)
      
      if (gij(j) > eps) then
         if (j==1) then
            !bin 1, where flux(0) = 0, no mass entering the mass domain [massmin,massmax]
            tabdtCFL(j) = abs(gij(j)*hj/flux(j))
         else
            tabdtCFL(j) = abs(gij(j)*hj/(flux(j)-flux(j-1)))
         endif
      endif

   enddo
      
   CFL = minval(tabdtCFL,tabdtCFL > 0._wp)


   if ( CFL ==0._wp) then
      print*,"j,gij,hj,flux,tabdtCFL"
      do j=1,nbins
         print*,j,gij(j),massgrid(j+1)-massgrid(j),flux(j),tabdtCFL(j)
      enddo
      print*,"CFL = ",CFL
      print*,"issue in CFL coagulation k=0, opt"
      stop
   endif



end function



!> @brief Coagulation CFL for DG scheme k=0 piecewise constant approximation (physical kernel), with indices optimisation
!!
!! CFL formulation from Filbet & Laurencot 2004, dt <= mean_g * dm/dF
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   3D array to evaluate coagulation flux
!! @param[in]    dv             2D array of the differential velocity between grains in bins
!! @return                      CFL restriction for coagulation, DG k=0
real(wp) function compute_CFL_coag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,dv) result(CFL)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: gij(nbins),eps
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),dv(nbins,nbins)

   
   real(wp) :: flux(nbins),tabdtCFL(nbins),flux_v0(nbins)
   real(wp) :: arr_gij_dv(nbins,nbins),arr_gij_dv_v0(nbins,nbins) 
   real(wp) :: hj
   integer  :: j,ind_min,ind_max,ind_min_flux,ind_max_flux


   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv,arr_gij_dv)
   call compute_flux_coag_k0(nbins,arr_gij_dv,tabflux_coag,flux)

   
   ! print*,"display flux from compute_CFL_k0_kdv_opt"
   ! do j=1,nbins
   !    print*,"j=",j,", gij = ",gij(j),",flux =",flux(j)
   ! enddo


   tabdtCFL = 0._wp

   !loop in mass domain [massmin,massmax]
   do j=1,nbins

      hj = massgrid(j+1)-massgrid(j)

      if (gij(j) > eps) then
         if (j==1) then
            !bin 1, where flux(0) = 0, no mass entering the mass domain [massmin,massmax]
            tabdtCFL(j) = abs(gij(j)*hj/flux(j))
         else
            tabdtCFL(j) = abs(gij(j)*hj/(flux(j)-flux(j-1)))
         endif
      endif

   enddo
   
   CFL = minval(tabdtCFL,tabdtCFL > 0._wp)


   if ( CFL == 0._wp) then
      print*,"j,gij,hj,flux,tabdtCFL"
      do j=1,nbins
         print*,j,gij(j),massgrid(j+1)-massgrid(j),flux(j),tabdtCFL(j)
      enddo
      print*,"CFL = ",CFL
      print*,"issue in CFL coagulation k=0 kdv opt"
      stop
   endif



end function


!> @brief compute the DG operator L for piecewise constant approximation and simple kernels (see Lombart et al., 2021), with indices optimisation (only with gij > eps)
!!
!! It is used for the time solver
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   3D array to evaluate coagulation flux
!! @param[out]   Lk0            DG operator for piecewise constant approximation in each bin
subroutine L_func_coag_k0(eps,nbins,massgrid,massbins,gij,tabflux_coag,Lk0)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins)
   real(wp), intent(out) :: Lk0(nbins)

   real(wp) :: flux(nbins),start,finish
   real(wp) :: arr_gij(nbins,nbins)
   real(wp) :: hj
   integer  :: j
   integer  :: ind_min,ind_max
   integer  :: ind_min_flux,ind_max_flux

   
   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)
   call compute_arr_gij_k0(nbins,gij,ind_min,ind_max,arr_gij)
   call compute_flux_coag_k0(nbins,arr_gij,tabflux_coag,flux)


   ! do j=1,nbins
   !    print*,"j=",j,",gij(j) =",gij(j),", flux =",flux(j)
   ! enddo

   Lk0 = 0._wp
   !bin 1 with flux(0) = 0
   Lk0(1) = -flux(1)/(massgrid(2)-massgrid(1))
   do j=2,nbins
      hj = massgrid(j+1)-massgrid(j)
      ! Lk0(j) = -(flux(j) - flux(j-1))/hj
      Lk0(j) = -(flux(j)/hj - flux(j-1)/hj)

   enddo


end subroutine L_func_coag_k0



!> @brief compute the DG operator L for piecewise constant approximation and physical kernel, with indices optimisation (only with gij > eps)
!!
!! It is used for the time solver
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   3D array to evaluate coagulation flux
!! @param[in]    dv             2D array of the differential velocity between grains in bins
!! @param[out]   Lk0            DG operator for piecewise constant approximation in each bin
subroutine L_func_coag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,dv,Lk0)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: gij(nbins),eps
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),dv(nbins,nbins)
   real(wp), intent(out) :: Lk0(nbins)

   real(wp) :: flux(nbins)
   real(wp) :: arr_gij_dv(nbins,nbins)
   real(wp) :: hj
   integer  :: j
   integer  :: ind_min,ind_max
   integer  :: ind_min_flux,ind_max_flux
   
   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv,arr_gij_dv)
   call compute_flux_coag_k0(nbins,arr_gij_dv,tabflux_coag,flux)
   

   ! do j=1,nbins
   !    print*,"j=",j,",gij(j) =",gij(j),", flux =",flux(j)
   ! enddo
   

   
   !bin 1 with flux(0) = 0
   Lk0(1) = -flux(1)/(massgrid(2)-massgrid(1))

   do j=2,nbins
      hj = massgrid(j+1)-massgrid(j)
      !original expression
      ! Lk0(j) = -(flux(j) - flux(j-1))/hj

      !kind of normalisation to reduce errors from substraction
      Lk0(j) = -(flux(j)/hj - flux(j-1)/hj)
   enddo


end subroutine L_func_coag_k0_kdv



!> @brief Function to compute SSPRK order 3 time solver with piecewise constant approximation for simple kernels, with indices optimisation (only with gij > eps)
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]     eps            minimum value for mass distribution approximation gij
!! @param[in]     nbins          number of dust bins
!! @param[in]     massgrid       grid of masses, borders value of mass bins
!! @param[in]     massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]     gij            components of g on the polynomial basis
!! @param[in]     tabflux_coag   3D array to evaluate coagulation flux
!! @param[in]     dt             timestep
!! @param[out]    gijnew         evolved components of g on the polynomial basis
subroutine solver_coag_k0(eps,nbins,massgrid,massbins,gij,tabflux_coag,dt,gijnew)

   implicit none

   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins)
   real(wp), intent(in)  :: dt,eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(out) :: gijnew(nbins)


   real(wp) :: gij1(nbins),gij2(nbins)
   real(wp) :: Lk0(nbins),Lk0_1(nbins),Lk0_2(nbins)

   integer :: j,i


   !SSPRK3 algo (Zhang & Shu 2010)
   !step 1
   ! print*,"gij, Lk0"
   call L_func_coag_k0(eps,nbins,massgrid,massbins,gij,tabflux_coag,Lk0)

   gij1 = gij + dt*Lk0

   ! print*,"j,gij,Lk0,gij1"
   ! do j=1,nbins
   !    print*,j,gij(j),Lk0(j),gij1(j)
   ! enddo


   !limit to eps value
   do j=1,nbins
      if ( gij1(j) < 0._wp  ) then
         print*,"i,gij,dt*Lk0"
         do i=1,nbins
            print*,i,gij(i),dt*Lk0(i)
         enddo
         print*,"j=",j,", gij1 =",gij1(j)
         stop
      else if ( gij1(j) <= eps  ) then
         gij1(j) = eps
      endif
   enddo



   !step 2
   ! print*,"gij1, Lk0_1"
   call L_func_coag_k0(eps,nbins,massgrid,massbins,gij1,tabflux_coag,Lk0_1)

   gij2 = 3._wp*gij/4._wp + (gij1 + dt*Lk0_1)/4._wp

   ! print*,"j,gij,gij1,Lk0_1,gij2"
   ! do j=1,nbins
   !    print*,j,gij(j),gij1(j),Lk0_1(j),gij2(j)
   ! enddo

   !limit to eps value
   do j=1,nbins
      if ( gij2(j) < 0._wp  ) then
         print*,"i,gij1,dt*Lk0_2"
         do i=1,nbins
            print*,i,gij1(i),dt*Lk0_1(i)
         enddo
         print*,"j=",j,", gij2 =",gij2(j)
         stop

      else if ( gij2(j) <= eps  ) then
         gij2(j) = eps
      endif
   enddo


   !step 3
   ! print*,"gij2, Lk0_2"
   call L_func_coag_k0(eps,nbins,massgrid,massbins,gij2,tabflux_coag,Lk0_2)

   gijnew = gij/3._wp + 2._wp*(gij2 + dt*Lk0_2)/3._wp

   ! print*,"j,gij,gij2,Lk0_2,gijnew"
   ! do j=1,nbins
   !    print*,j,gij(j),gij2(j),Lk0_2(j),gijnew(j)
   ! enddo

   !limit to eps value
   do j=1,nbins
      if ( gijnew(j) < 0._wp ) then
         print*,"i,gij2,dt*Lk0_2"
         do i=1,nbins
            print*,i,gij2(i),dt*Lk0_2(i)
         enddo
         print*,"j=",j,", gij =",gijnew(j)
         stop
      else if ( gijnew(j) <= eps  ) then
         gijnew(j) = eps
      endif
   enddo

end subroutine solver_coag_k0



!> @brief Function to compute SSPRK order 3 time solver with piecewise constant approximation for physical kernel, with indices optimisation (only with gij > eps) 
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]     eps            minimum value for mass distribution approximation gij
!! @param[in]     nbins          number of dust bins
!! @param[in]     massgrid       grid of masses, borders value of mass bins
!! @param[in]     massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]     gij            components of g on the polynomial basis
!! @param[in]     tabflux_coag   3D array to evaluate coagulation flux
!! @param[in]     dv             2D array of the differential velocity between grains in bins lp and l
!! @param[in]     dt             timestep
!! @param[out]    gijnew         evolved components of g on the polynomial basis
subroutine solver_coag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,dv,dt,gijnew)

   implicit none

   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),dv(nbins,nbins)
   real(wp), intent(in)  :: dt,eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(out) :: gijnew(nbins)


   real(wp) :: gij1(nbins),gij2(nbins)
   real(wp) :: Lk0(nbins),Lk0_1(nbins),Lk0_2(nbins)

   integer :: j,i


   !SSPRK3 algo (Zhang & Shu 2010)
   !step 1
   call L_func_coag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,dv,Lk0)

   gij1 = gij + dt*Lk0


   !limit to eps value
   do j=1,nbins
      if ( gij1(j) < 0._wp  ) then
         print*,"i,gij,dt*Lk0"
         do i=1,nbins
            print*,i,gij(i),dt*Lk0(i)
         enddo
         print*,"j=",j,", gij1 =",gij1(j)
         stop
      else if ( gij1(j) <= eps  ) then
         gij1(j) = eps

      endif
   enddo

   ! print*,"j,gij,Lk0,gij1"
   ! do j=1,nbins
   !    print*,j,gij(j),Lk0(j),gij1(j)
   ! enddo


   !step 2
   call L_func_coag_k0_kdv(eps,nbins,massgrid,massbins,gij1,tabflux_coag,dv,Lk0_1)

   gij2 = 3._wp*gij/4._wp + (gij1 + dt*Lk0_1)/4._wp

   !limit to eps value
   do j=1,nbins
      if ( gij2(j) < 0._wp  ) then
         print*,"i,gij1,dt*Lk0_2"
         do i=1,nbins
            print*,i,gij1(i),dt*Lk0_1(i)
         enddo
         print*,"j=",j,", gij2 =",gij2(j)
         stop

      else if ( gij2(j) <= eps  ) then
         gij2(j) = eps
      endif
   enddo

   ! print*,"j,gij,gij1,Lk0_1,gij2"
   ! do j=1,nbins
   !    print*,j,gij(j),gij1(j),Lk0_1(j),gij2(j)
   ! enddo


   !step 3
   call L_func_coag_k0_kdv(eps,nbins,massgrid,massbins,gij2,tabflux_coag,dv,Lk0_2)

   gijnew = gij/3._wp + 2._wp*(gij2 + dt*Lk0_2)/3._wp

   !limit to eps value
   do j=1,nbins
      if ( gijnew(j) < 0._wp ) then
         print*,"i,gij2,dt*Lk0_2"
         do i=1,nbins
            print*,i,gij2(i),dt*Lk0_2(i)
         enddo
         print*,"j=",j,", gij =",gijnew(j)
         stop
      else if ( gijnew(j) <= eps  ) then
         gijnew(j) = eps
      endif
   enddo

   ! print*,"j,gij,gij2,Lk0_2,gijnew"
   ! do j=1,nbins
   !    print*,j,gij(j),gij2(j),Lk0_2(j),gijnew(j)
   ! enddo
   



end subroutine solver_coag_k0_kdv





!> @brief Coagulation CFL for DG scheme k>0 piecewise polynomial approximation (simple kernels),  with indices optimisation (only with gij > eps) 
!!
!! CFL formulation from Filbet & Laurencot 2004, dt <= mean_g * dm/dF
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    kpol           degree of polynomials for approximation
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   5D array to evaluate coagulation flux
!! @return                      CFL restriction for coagulation, DG k>0
real(wp) function compute_CFL_coag(eps,nbins,kpol,massgrid,massbins,gij,tabflux_coag) result(CFL)
   implicit none
   integer,            intent(in)  :: nbins,kpol
   real(wp),           intent(in)  :: massgrid(nbins+1),massbins(nbins),eps
   real(wp),           intent(in)  :: gij(nbins,kpol+1)
   real(wp),           intent(in)  :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   
   real(wp) :: flux(nbins),tabdtCFL(nbins)
   real(wp) :: arr_gij(nbins,nbins,kpol+1,kpol+1) 
   real(wp) :: hj,start,finish
   integer  :: j,ind_min,ind_max,ind_min_flux,ind_max_flux

   call compute_min_max_indices(eps,nbins,massbins,gij(:,1),ind_min,ind_max)
   call compute_arr_gij(nbins,kpol,gij,ind_min,ind_max,arr_gij)
   call compute_flux_coag(nbins,kpol,arr_gij,tabflux_coag,flux)


   ! do j=1,nbins
   !    print*,"j=",j,",gij =",reshape(gij(j,:),(/kpol+1/)),",flux=",flux(j)
   ! enddo

 
   tabdtCFL = 0._wp

   !loop in mass domain [massmin,massmax]
   do j=1,nbins
      hj = massgrid(j+1)-massgrid(j)
      
      if (gij(j,1) > eps) then
         if (j==1) then
            !bin 1, where flux(0) = 0, no mass entering the mass domain [massmin,massmax]
            tabdtCFL(j) = abs(gij(j,1)*hj/flux(j))
         else
            tabdtCFL(j) = abs(gij(j,1)*hj/(flux(j)-flux(j-1)))
         endif
      endif

   enddo
   
   CFL = minval(tabdtCFL,tabdtCFL > 0._wp)

   if ( CFL == 0._wp) then
      print*,"j,gij,hj,flux,tabdtCFL"
      do j=1,nbins
         print*,j,reshape(gij(j,:),(/kpol+1/)),massgrid(j+1)-massgrid(j),flux(j),tabdtCFL(j)
      enddo
      print*,"CFL = ",CFL
      print*,"issue in CFL coagulation k > 0, opt"
      stop
   endif

end function




!> @brief Coagulation CFL for DG scheme k>0 piecewise polynomial approximation (physical kernel), with indices optimisation (only with gij > eps) 
!!
!! CFL formulation from Filbet & Laurencot 2004, dt <= mean_g * dm/dF
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps            minimum value for mass distribution approximation gij
!! @param[in]    nbins          number of dust bins
!! @param[in]    kpol           degree of polynomials for approximation
!! @param[in]    massgrid       grid of masses, borders value of mass bins
!! @param[in]    massbins       arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij            components of g on the polynomial basis
!! @param[in]    tabflux_coag   5D array to evaluate coagulation flux
!! @param[in]    dv             2D array of the differential velocity between grains in bins
!! @return                      CFL restriction for coagulation, DG k>0
real(wp) function compute_CFL_coag_kdv(eps,nbins,kpol,massgrid,massbins,gij,tabflux_coag,dv) result(CFL)
   implicit none
   integer,            intent(in)  :: nbins,kpol
   real(wp),           intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp),           intent(in)  :: gij(nbins,kpol+1),eps
   real(wp),           intent(in)  :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   real(wp),           intent(in)  :: dv(nbins,nbins)
   
   real(wp) :: flux(nbins),tabdtCFL(nbins)
   real(wp) :: arr_gij_dv(nbins,nbins,kpol+1,kpol+1) 
   real(wp) :: hj
   integer  :: j,ind_min,ind_max
   
   call compute_min_max_indices(eps,nbins,massbins,gij(:,1),ind_min,ind_max)
   call compute_arr_gij_kdv(nbins,kpol,gij,ind_min,ind_max,dv,arr_gij_dv)
   call compute_flux_coag(nbins,kpol,arr_gij_dv,tabflux_coag,flux)
   

   tabdtCFL = 0._wp

   !loop in mass domain [massmin,massmax]
   do j=1,nbins

      hj = massgrid(j+1)-massgrid(j)

      if (j==1) then
         !bin 1, where flux(0) = 0, no mass entering the mass domain
         tabdtCFL(j) = abs(gij(j,1)*hj/flux(j))
      else
         tabdtCFL(j) = abs(gij(j,1)*hj/(flux(j)-flux(j-1)))
      endif
   enddo
   
   CFL = minval(tabdtCFL,tabdtCFL > 0._wp)


   if ( CFL == 0._wp) then
      print*,"j,gij,hj,flux,tabdtCFL"
      do j=1,nbins
         print*,j,reshape(gij(j,:),(/kpol+1/)),massgrid(j+1)-massgrid(j),flux(j),tabdtCFL(j)
      enddo
      print*,"CFL = ",CFL
      print*,"issue in CFL coagulation k > 0, kdv opt"
      stop
   endif

end function






!> @brief compute the DG operator L for piecewise polynomial approximation and simple kernels (see Lombart et al., 2021), with indices optimisation (only with gij > eps)  
!!
!! It is used for the time solver
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      5D array to evaluate coagulation flux
!! @param[in]    tabintflux_coag   6D array to evaluate the term including the integral of coagulation flux
!! @param[out]   Lk                DG operator for piecewise polynomial approximation in each bin
subroutine L_func_coag(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,Lk)
   
   implicit none
   integer, intent(in)  :: nbins,kpol
   real(wp),intent(in)  :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1),eps
   real(wp),intent(in)  :: gij(nbins,kpol+1)
   real(wp),intent(in)  :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)  :: tabintflux_coag(nbins,kpol+1,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(out) :: Lk(nbins,kpol+1)

   real(wp) :: flux(nbins),intflux(nbins,kpol+1)
   real(wp) :: c,LegPleft,LegPright,hj,start,finish
   real(wp) :: arr_gij(nbins,nbins,kpol+1,kpol+1) 
   integer  :: j,k,ind_min,ind_max
   integer  :: ind_min_flux,ind_max_flux,ind_min_intflux,ind_max_intflux
   real(wp), allocatable :: ak(:)

   call compute_min_max_indices(eps,nbins,massbins,gij(:,1),ind_min,ind_max)
   call compute_arr_gij(nbins,kpol,gij,ind_min,ind_max,arr_gij)
   call compute_flux_intflux_coag(nbins,kpol,arr_gij,tabflux_coag,tabintflux_coag,flux,intflux)


   ! do j=1,nbins
   !    print*,"j=",j,"flux = ",flux(j),",intflux =",reshape(intflux(j,:),(/kpol+1/))
   ! enddo

   Lk = 0._wp
   do k=0,kpol
      call coeffnorm(k,c)
      
      allocate(ak(k+1))
      ak = mat_coeffs_leg(k+1,:k+1)

      LegPleft  = phi_pol(k,ak,-1._wp)
      LegPright = phi_pol(k,ak,1._wp)

      do j=1,nbins
         hj = massgrid(j+1)-massgrid(j)
         if (j==1)  then
            Lk(j,k+1) = (2._wp*(intflux(j,k+1)- flux(j)*LegPright))/(c*hj)
         else
            Lk(j,k+1) = (2._wp*(intflux(j,k+1)-(flux(j)*LegPright - flux(j-1)*LegPleft)))/(c*hj)
         endif
      enddo

      deallocate(ak)
   enddo

end subroutine L_func_coag






!> @brief compute the DG operator L for piecewise polynomial approximation and physical kernel (see Lombart et al., 2021), with indices optimisation (only with gij > eps) 
!!
!! It is used for the time solver
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      5D array to evaluate coagulation flux
!! @param[in]    tabintflux_coag   6D array to evaluate the term including the integral of coagulation flux
!! @param[in]    dv                2D array of the differential velocity between grains in bins lp and l
!! @param[out]   Lk                DG operator for piecewise polynomial approximation in each bin
subroutine L_func_coag_kdv(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,dv,Lk)
   
   implicit none
   integer, intent(in)  :: nbins,kpol
   real(wp),intent(in)  :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: gij(nbins,kpol+1),eps
   real(wp),intent(in)  :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)  :: tabintflux_coag(nbins,kpol+1,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)  :: dv(nbins,nbins)
   real(wp),intent(out) :: Lk(nbins,kpol+1)

   real(wp) :: flux(nbins),intflux(nbins,kpol+1) 
   real(wp) :: arr_gij_dv(nbins,nbins,kpol+1,kpol+1) 
   real(wp) :: c,LegPleft,LegPright,hj
   integer  :: j,k,ind_min,ind_max
   integer  :: ind_min_flux,ind_max_flux
   integer  :: ind_min_intflux,ind_max_intflux
   real(wp), allocatable :: ak(:)

   call compute_min_max_indices(eps,nbins,massbins,gij(:,1),ind_min,ind_max)
   call compute_arr_gij_kdv(nbins,kpol,gij,ind_min,ind_max,dv,arr_gij_dv)
   call compute_flux_intflux_coag(nbins,kpol,arr_gij_dv,tabflux_coag,tabintflux_coag,flux,intflux)


   ! do j=1,nbins
   !    print*,"j=",j,"gij =",reshape(gij(j,:),(/kpol+1/))
   ! enddo
   

   ! do j=1,nbins
   !    print*,"j=",j,"flux = ",flux(j),",intflux =",reshape(intflux(j,:),(/kpol+1/))
   ! enddo

   ! print*,"ind_min=",ind_min,", ind_max=",ind_max



   Lk = 0._wp
   do k=0,kpol
      call coeffnorm(k,c)
      
      allocate(ak(k+1))
      ak = mat_coeffs_leg(k+1,:k+1)

      LegPleft  = phi_pol(k,ak,-1._wp)
      LegPright = phi_pol(k,ak,1._wp)

      do j=1,nbins
         hj = massgrid(j+1)-massgrid(j)
         if (j==1)  then
            Lk(j,k+1) = (2._wp*(intflux(j,k+1)- flux(j)*LegPright))/(c*hj)
         else
            Lk(j,k+1) = (2._wp*(intflux(j,k+1)-(flux(j)*LegPright - flux(j-1)*LegPleft)))/(c*hj)
         endif
      enddo

      deallocate(ak)
   enddo


end subroutine L_func_coag_kdv





!> @brief compute SSPRK order 3 time solver with piecewise polynomial approximation for simple kernels, with indices optimisation (only with gij > eps) 
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      5D array to evaluate coagulation flux
!! @param[in]    tabintflux_coag   6D array to evaluate the term including the integral of coagulation flux
!! @param[in]    dt                timestep
!! @param[out]   gijnew            evolved components of g on the polynomial basis
subroutine solver_coag(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,dt,gijnew)
   implicit none
   integer, intent(in)   :: nbins,kpol
   real(wp),intent(in)   :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)   :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)   :: tabintflux_coag(nbins,kpol+1,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)   :: dt,eps
   real(wp),intent(in)   :: gij(nbins,kpol+1)
   real(wp),intent(out)  :: gijnew(nbins,kpol+1)


   real(wp) :: gij1(nbins,kpol+1),gij2(nbins,kpol+1)
   real(wp) :: Lk(nbins,kpol+1),Lk_1(nbins,kpol+1),Lk_2(nbins,kpol+1)
   real(wp) :: tab_gamma(nbins),start,finish
   integer  :: j,k


   !SSPRK3 algo (Zhang & Shu 2010)
   !step 1
   call L_func_coag(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,Lk)
   gij1 = gij + dt*Lk


   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij1,tab_gamma)
   do k=1,kpol
      gij1(:,k+1) = tab_gamma(:)*gij1(:,k+1)
   enddo

   !limit to eps value
   do j=1,nbins
      if (gij1(j,1) < 0._wp) then
         print*,"j=",j,", gij1 =",gij1(j,1)
         stop

      else if ( gij1(j,1) <= eps  ) then
         gij1(j,1) = eps
         gij1(j,2:) = 0._wp
      endif
   enddo

   

   !step 2
   call L_func_coag(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij1,tabflux_coag,tabintflux_coag,Lk_1)

   gij2 = 3._wp*gij/4._wp + (gij1 + dt*Lk_1)/4._wp


   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij2,tab_gamma)

   do k=1,kpol
      gij2(:,k+1) = tab_gamma(:)*gij2(:,k+1)
   enddo



   !limit to eps value
   do j=1,nbins
      if (gij2(j,1) < 0._wp) then
         print*,"j=",j,", gij2 =",gij2(j,1)
         stop

      else if ( gij2(j,1) <= eps  ) then
         gij2(j,1) = eps
         gij2(j,2:) = 0._wp
      endif
   enddo


   !step 3
   call L_func_coag(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij2,tabflux_coag,tabintflux_coag,Lk_2)
   gijnew = gij/3._wp + 2._wp*(gij2 + dt*Lk_2)/3._wp


   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gijnew,tab_gamma)

   do k=1,kpol
      gijnew(:,k+1) = tab_gamma(:)*gijnew(:,k+1)
   enddo



   !limit to eps value
   do j=1,nbins
      if (gijnew(j,1) < 0._wp) then
         print*,"j=",j,", gijnew =",gijnew(j,1)
         stop

      else if ( gijnew(j,1) <= eps  ) then
         gijnew(j,1) = eps
         gijnew(j,2:) = 0._wp
      endif
   enddo


end subroutine solver_coag



!> @brief compute SSPRK order 3 time solver with piecewise polynomial approximation for physical kernel, with indices optimisation (only with gij > eps) 
!!
!! See Zhang & Shu 2010 and Lombart et al., 2021
!!
!! with indices optimisation (where gij > eps)
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      5D array to evaluate coagulation flux
!! @param[in]    tabintflux_coag   6D array to evaluate the term including the integral of coagulation flux
!! @param[in]    dv                2D array of the differential velocity between grains in bins lp and l
!! @param[in]    dt                timestep
!! @param[out]   gijnew            evolved components of g on the polynomial basis
subroutine solver_coag_kdv(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,dv,dt,gijnew)
   implicit none
   integer, intent(in)  :: nbins,kpol
   real(wp),intent(in)  :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: tabflux_coag(nbins,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)  :: tabintflux_coag(nbins,kpol+1,nbins,nbins,kpol+1,kpol+1)
   real(wp),intent(in)  :: dv(nbins,nbins)
   real(wp),intent(in)  :: dt,eps
   real(wp),intent(in)  :: gij(nbins,kpol+1)
   real(wp),intent(out) :: gijnew(nbins,kpol+1)


   real(wp) :: gij1(nbins,kpol+1),gij2(nbins,kpol+1)
   real(wp) :: Lk(nbins,kpol+1),Lk_1(nbins,kpol+1),Lk_2(nbins,kpol+1)
   real(wp) :: tab_gamma(nbins),start,finish
   integer  :: j,k


   ! call cpu_time(start)

   !SSPRK3 algo (Zhang & Shu 2010)
   !step 1
   call L_func_coag_kdv(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij,tabflux_coag,tabintflux_coag,dv,Lk)
   gij1 = gij + dt*Lk


   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij1,tab_gamma)

   do k=1,kpol
      gij1(:,k+1) = tab_gamma(:)*gij1(:,k+1)
   enddo


   !limit to eps value
   do j=1,nbins
      if (gij1(j,1) < 0._wp) then
         print*,"gij1 <0"
         print*,"j=",j,", gij1 =",gij1(j,1)
         stop

      else if ( gij1(j,1) <= eps  ) then
         gij1(j,1) = eps
         gij1(j,2:) = 0._wp
      endif
   enddo



   !step 2
   call L_func_coag_kdv(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij1,tabflux_coag,tabintflux_coag,dv,Lk_1)

   gij2 = 3._wp*gij/4._wp + (gij1 + dt*Lk_1)/4._wp

   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij2,tab_gamma)

   do k=1,kpol
      gij2(:,k+1) = tab_gamma(:)*gij2(:,k+1)
   enddo

   !limit to eps value
   do j=1,nbins
      if (gij2(j,1) < 0._wp) then
         print*,"gij2 <0"
         print*,"j=",j,", gij2 =",gij2(j,1)
         stop

      else if ( gij2(j,1) <= eps  ) then
         gij2(j,1) = eps
         gij2(j,2:) = 0._wp
      endif
   enddo


   !step 3
   call L_func_coag_kdv(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gij2,tabflux_coag,tabintflux_coag,dv,Lk_2)
   gijnew = gij/3._wp + 2._wp*(gij2 + dt*Lk_2)/3._wp

   !apply limiter coefficient
   call gammafunction(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,gijnew,tab_gamma)

   do k=1,kpol
      gijnew(:,k+1) = tab_gamma(:)*gijnew(:,k+1)
   enddo

   !limit to eps value
   do j=1,nbins
      if (gijnew(j,1) < 0._wp) then
         print*,"gij <0"
         print*,"j=",j,", gijnew =",gijnew(j,1)
         stop

      else if ( gijnew(j,1) <= eps  ) then
         gijnew(j,1) = eps
         gijnew(j,2:) = 0._wp

      endif
   enddo


end subroutine solver_coag_kdv



!-------------------------------
! functions solver coag + frag
!-------------------------------



!> @brief Coagulation and fragmentation CFL for DG scheme k=0 piecewise constant approximation
!! 
!! Physical kernel collision and power law mass distribution of fragments       
!!
!! CFL formulation from Filbet & Laurencot 2004, dt <= mean_g * dm/dF
!!
!! flux coag+frag defined on the right boundary, i.e. flux(j) ~ F(m_{j+1/2})
!! coag+frag flux direction is defined from small to large masses
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean of massgrid
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      3D array to evaluate coagulation flux
!! @param[in]    tabflux_frag_T1   3D array to evaluate 1st term in fragmentation flux
!! @param[in]    tabflux_frag_T2   3D array to evaluate 2nd term in fragmentation flux
!! @param[in]    dv_coag           2D array of the differential velocity between grains in bins only for coagulation
!! @param[in]    dv_frag           2D array of the differential velocity between grains in bins only for fragmentation
!! @return                         CFL restriction for fragmentation, DG k=0
real(wp) function compute_CFL_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag) result(CFL)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),tabflux_frag_T1(nbins,nbins,nbins),tabflux_frag_T2(nbins,nbins,nbins)
   real(wp), intent(in)  :: dv_coag(nbins,nbins),dv_frag(nbins,nbins)
   
   real(wp) :: flux_coag(nbins),flux_frag_T1(nbins),flux_frag_T2(nbins),flux_coag_frag(nbins),tabdtCFL(nbins)
   real(wp) :: arr_gij_dv_coag(nbins,nbins),arr_gij_dv_frag(nbins,nbins)  
   real(wp) :: hj
   integer  :: j,ind_min,ind_max

   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)




   !coag
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv_coag,arr_gij_dv_coag)
   call compute_flux_coag_k0(nbins,arr_gij_dv_coag,tabflux_coag,flux_coag)

   !frag
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv_frag,arr_gij_dv_frag)
   call compute_flux_coag_k0(nbins,arr_gij_dv_frag,tabflux_coag,flux_frag_T1)
   call compute_flux_frag_T1T2_k0(nbins,arr_gij_dv_frag,tabflux_frag_T1,tabflux_frag_T2,flux_frag_T2)
   
   flux_coag_frag = flux_coag + (flux_frag_T1 - flux_frag_T2)

   ! print*,"ind_min = ",ind_min,",ind_max = ",ind_max

   ! do j=1,nbins
   !    print*,"j=",j,", gij =",gij(j),", flux_frag_T1=",flux_frag_T1(j),", flux_frag_T2=",flux_frag_T2(j)
   ! enddo
   ! print*,""
   ! do j=1,nbins
   !    print*,"j=",j,", gij =",gij(j),", flux_coag=",flux_coag(j),", flux_frag=",flux_frag_T1(j) - flux_frag_T2(j),", flux_coag_frag=",flux_coag_frag(j)
   ! enddo
   ! print*,"eps=",eps
   ! stop


   tabdtCFL = 0._wp


   !loop in mass domain [massmin,massmax]
   do j=1,nbins
      hj = massgrid(j+1)-massgrid(j)
      
      if (gij(j) > eps) then
         if (flux_coag_frag(j) == 0._wp) then
            continue
         else
            if (j==1) then
               !bin 1, where flux(0) = 0, no mass entering the mass domain [massmin,massmax]
               tabdtCFL(j) = abs(gij(j)*hj/flux_coag_frag(j))
            else
               tabdtCFL(j) = abs(gij(j)*hj/(flux_coag_frag(j)-flux_coag_frag(j-1)))
            endif
         endif
      endif

   enddo
   
   CFL = minval(tabdtCFL,tabdtCFL > 0._wp)

   if ( CFL == 0._wp) then
      print*,"j,gij,hj,flux,tabdtCFL"
      do j=1,nbins
         print*,j,gij(j),massgrid(j+1)-massgrid(j),flux_coag_frag(j),tabdtCFL(j)
      enddo
      print*,"CFL = ",CFL
      print*,"issue in CFL coagulation/fragmentation k=0 kdv"
      stop
   endif

end function



!> @brief compute the DG operator L for coag/frag with piecewise constant approximation, with indices optimisation (only with gij > eps)
!!
!! Physical kernel collision and power law mass distribution of fragments
!!
!! It is used for the time solver
!! flux coag+frag defined on the right boundary, i.e. flux(j) ~ F(m_{j+1/2})
!! coag+frag flux direction is defined from small to large masses
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      3D array to evaluate coagulation flux
!! @param[in]    tabflux_frag_T1   3D array to evaluate 1st term in fragmentation flux
!! @param[in]    tabflux_frag_T2   3D array to evaluate 2nd term in fragmentation flux
!! @param[in]    dv_coag           2D array of the differential velocity between grains in bins only for coagulation
!! @param[in]    dv_frag           2D array of the differential velocity between grains in bins only for fragmentation
!! @param[out]   Lk0               DG operator for piecewise constant approximation in each bin
subroutine L_func_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,Lk0)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),tabflux_frag_T1(nbins,nbins,nbins),tabflux_frag_T2(nbins,nbins,nbins)
   real(wp), intent(in)  :: dv_coag(nbins,nbins),dv_frag(nbins,nbins)
   real(wp), intent(out) :: Lk0(nbins)

   real(wp) :: flux_coag(nbins),flux_frag_T1(nbins),flux_frag_T2(nbins),flux_coag_frag(nbins)
   real(wp) :: arr_gij_dv_coag(nbins,nbins),arr_gij_dv_frag(nbins,nbins)
   real(wp) :: hj
   integer  :: j
   integer  :: ind_min,ind_max


   call compute_min_max_indices(eps,nbins,massbins,gij,ind_min,ind_max)

   
   !coag
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv_coag,arr_gij_dv_coag)
   call compute_flux_coag_k0(nbins,arr_gij_dv_coag,tabflux_coag,flux_coag)

   !frag
   call compute_arr_gij_k0_kdv(nbins,gij,ind_min,ind_max,dv_frag,arr_gij_dv_frag)   
   call compute_flux_coag_k0(nbins,arr_gij_dv_frag,tabflux_coag,flux_frag_T1)
   call compute_flux_frag_T1T2_k0(nbins,arr_gij_dv_frag,tabflux_frag_T1,tabflux_frag_T2,flux_frag_T2)
   
   flux_coag_frag = flux_coag + (flux_frag_T1 - flux_frag_T2)

   ! print*,""
   ! do j=1,nbins
   !    print*,"j=",j,", gij =",gij(j),", flux_coag=",flux_coag(j),", flux_frag=",flux_frag_T1(j) - flux_frag_T2(j),", flux_coag_frag=",flux_coag_frag(j)
   ! enddo
   ! stop



   Lk0 = 0._wp

   !bin 1, no mass entering the mass domain
   Lk0(1) = -flux_coag_frag(1)/(massgrid(2)-massgrid(1))
   do j=2,nbins
      hj = massgrid(j+1)-massgrid(j)
      ! Lk0(j) = (flux_coag_frag(j-1) - flux_coag_frag(j))/hj
      Lk0(j) = flux_coag_frag(j-1)/hj - flux_coag_frag(j)/hj
   enddo


end subroutine L_func_coag_frag_k0_kdv


!> @brief Function to compute SSPRK order 3 time solver for fragmentation with piecewise constant approximation, with indices optimisation (only with gij > eps) 
!!
!! Physical kernel collision and power law mass distribution of fragments
!!
!! See Zhang & Shu 2010 and Lombart et al., 2024
!!
!! @param[in]    eps               minimum value for mass distribution approximation gij
!! @param[in]    nbins             number of dust bins
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    gij               components of g on the polynomial basis
!! @param[in]    tabflux_coag      3D array to evaluate coagulation flux
!! @param[in]    tabflux_frag_T1   3D array to evaluate 1st term in fragmentation flux
!! @param[in]    tabflux_frag_T2   3D array to evaluate 2nd term in fragmentation flux!! @param[in]    dv_coag           2D array of the differential velocity between grains in bins only for coagulation
!! @param[in]    dv_coag           2D array of the differential velocity between grains in bins only for coagulation
!! @param[in]    dv_frag           2D array of the differential velocity between grains in bins only for fragmentation
!! @param[in]    dt                timestep
!! @param[out]   gijnew            evolved components of g on the polynomial basis
subroutine solver_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,dt,gijnew)

   implicit none

   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),tabflux_frag_T1(nbins,nbins,nbins),tabflux_frag_T2(nbins,nbins,nbins)
   real(wp), intent(in)  :: dv_coag(nbins,nbins),dv_frag(nbins,nbins)
   real(wp), intent(in)  :: dt,eps
   real(wp), intent(in)  :: gij(nbins)
   real(wp), intent(out) :: gijnew(nbins)


   real(wp) :: gij1(nbins),gij2(nbins)
   real(wp) :: Lk0(nbins),Lk0_1(nbins),Lk0_2(nbins)

   integer :: j,i


   !SSPRK3 algo (Zhang & Shu 2010)
   !step 1
   call L_func_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,Lk0)

   gij1 = gij + dt*Lk0


   ! print*,""
   ! print*,"j,gij,dt,Lk0,gij1"
   ! do j=1,nbins
   !    print*,j,gij(j),dt,Lk0(j),gij1(j)
   ! enddo

   ! stop



   !limit to eps value
   do j=1,nbins
      if ( gij1(j) < 0._wp  ) then
         print*,"i,gij,dt,Lk0"
         do i=1,nbins
            print*,i,gij(i),dt,Lk0(i)
         enddo
         print*,"j=",j,", gij1 =",gij1(j)
         stop
      else if ( gij1(j) <= eps  ) then
         gij1(j) = eps
         ! gij1(j) = 0._wp

      endif
   enddo

   ! gij = gij1


   !step 2
   call L_func_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij1,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,Lk0_1)

   gij2 = 3._wp*gij/4._wp + (gij1 + dt*Lk0_1)/4._wp


   ! print*,""
   ! print*,"j,dt,Lk0_1,gij2"
   ! do j=1,nbins
   !    print*,j,dt,Lk0_1(j),gij2(j)
   ! enddo

   !limit to eps value
   do j=1,nbins
      if ( gij2(j) < 0._wp  ) then
         print*,"i,gij1,dt,Lk0_1"
         do i=1,nbins
            print*,i,gij1(i),dt,Lk0_1(i)
         enddo
         print*,"j=",j,", gij2 =",gij2(j)
         stop

      else if ( gij2(j) <= eps  ) then
         gij2(j) = eps
         ! gij2(j) = 0._wp
      endif
   enddo


   !step 3
   call L_func_coag_frag_k0_kdv(eps,nbins,massgrid,massbins,gij2,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,Lk0_2)

   gijnew = gij/3._wp + 2._wp*(gij2 + dt*Lk0_2)/3._wp


   ! print*,""
   ! print*,"j,dt,Lk0_2,gij,gijnew"
   ! do j=1,nbins
   !    print*,j,dt,Lk0_2(j),gij(j),gijnew(j)
   ! enddo
   ! stop

   !limit to eps value
   do j=1,nbins
      if ( gijnew(j) < 0._wp ) then
         print*,"i,gij2,dt,Lk0_2"
         do i=1,nbins
            print*,i,gij2(i),dt,Lk0_2(i)
         enddo
         print*,"j=",j,", gijnew =",gijnew(j)
         stop
      else if ( gijnew(j) <= eps  ) then
         gijnew(j) = eps
         ! gij(j) = 0._wp
      endif
   enddo


end subroutine solver_coag_frag_k0_kdv


end module coala_solver_DG
