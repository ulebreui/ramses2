!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: Function to interface COALA with other code
!-------------------------------------------

module coala_interface
   use precision
   use coala_L2proj_legbasis_GQ
   use coala_limiter
   use coala_compute_coag_frag

   implicit none
contains


!> @brief Compute coagulation solver in hydro code for 1 hydro time-step 
!!
!! DG scheme k=0, piecewise constant approximation
!! Function for interface with hydro code with phydiscal kernel
!!
!! @param[in]    eps_rhodsut   threshold value for rhodust
!! @param[in]    nbins         number of dust bins
!! @param[in]    massgrid      grid of masses, borders value of mass bins
!! @param[in]    massbins      arithmetic mean of massgrid
!! @param[in]    tabflux_coag  3D array to evaluate coagulation flux
!! @param[in]    rhodust       1D array dust density for each grain size
!! @param[in]    eps_rhodust   minimum value for dust density
!! @param[in]    dv_coag       2D array of the differential velocity between grains in bins lp and l for coagulation
!! @param[in]    dthydro       hydro timestep
!! @param[out]   new_rhodust   evolved 1D array dust density for each grain size
subroutine coala_coag_k0(eps_rhodust,nbins,massgrid,massbins,tabflux_coag,rhodust,dv_coag,dthydro,new_rhodust)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),dv_coag(nbins,nbins)
   real(wp), intent(in)  :: dthydro,eps_rhodust
   real(wp), intent(in)  :: rhodust(nbins)
   real(wp), intent(out) :: new_rhodust(nbins)

   integer  :: j,iprogress,nsub,ndt,i
   real(wp) :: gij(nbins),gijnew(nbins),coeff_CFL,eps_gij

   !rhodust -> gij
   gij = 0._wp
   do j=1,nbins
      if (rhodust(j) > eps_rhodust) then
         gij(j) = rhodust(j)/(massgrid(j+1)-massgrid(j))
      endif
   enddo

   iprogress=1
   nsub = 0
   ndt = 0

   coeff_CFL = 3e-1_wp
   eps_gij = 1e-30_wp

   !Solve coagulation for 1 dthydro
   call compute_coag_k0_kdv(eps_gij,coeff_CFL,nbins,massgrid,massbins,&
                                 tabflux_coag,dv_coag,dthydro,gij,gijnew,nsub,ndt)


   !gij -> rhodust
   new_rhodust = 0._wp
   do j=1,nbins
      new_rhodust(j) = gijnew(j)*(massgrid(j+1)-massgrid(j))
      if (new_rhodust(j) < eps_rhodust) then
         new_rhodust(j) = eps_rhodust
      endif
   enddo

end subroutine coala_coag_k0



! !> @brief Compute coagulation solver in hydro code for 1 hydro time-step 
! !!
! !! DG scheme k>0, piecewise polynomial approximation
! !! Function for interface with hydro code
! !!
! !! @param[in]    eps_rhodsut       threshold value for rhodust
! !! @param[in]    nbins             number of dust bins
! !! @param[in]    kpol              degree of polynomials for approximation
! !! @param[in]    massgrid          grid of masses, borders value of mass bins
! !! @param[in]    massbins          arithmetic mean value of massgrid for each mass bins
! !! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
! !! @param[in]    Q                 number of points for Gauss-Legendre quadrature
! !! @param[in]    vecnodes          nodes of the Legendre polynomials
! !! @param[in]    vecweights        weights coefficients for the Gauss-Legendre polynomials
! !! @param[in]    tabflux_coag      5D array to evaluate coagulation flux
! !! @param[in]    tabintflux_coag   6D array to evaluate the term including the integral of coagulation flux
! !! @param[in]    rhodust           1D array dust density for each grain size
! !! @param[in]    eps_rhodust       minimum value for dust density
! !! @param[in]    dv                2D array of the differential velocity between grains in bins lp and l
! !! @param[in]    dthydro           hydro timestep
! !! @param[out]   new_rhodust       evolved 1D array dust density for each grain size

! subroutine coala_coag(eps,nbins,kflux,massgrid,massbins,Q_coag,vecnodes,vecweights,tabflux_coag,tabintflux_coag,&
!                         rhodust,dv,dthydro,new_rhodust)
!    implicit none
!    integer,  intent(in)  :: nbins,kflux,Q_coag
!    real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
!    real(wp), intent(in)  :: vecnodes(Q_coag),vecweights(Q_coag)
!    real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins,kflux+1,kflux+1)
!    real(wp), intent(in)  :: tabintflux_coag(nbins,kflux+1,nbins,nbins,kflux+1,kflux+1)
!    real(wp), intent(in)  :: dv(nbins,nbins)
!    real(wp), intent(in)  :: dthydro,eps
!    real(wp), intent(in)  :: rhodust(nbins)
!    real(wp), intent(out) :: new_rhodust(nbins)

!    integer  :: j,k,iprogress,nsub,ndt
!    real(wp) :: gij(nbins,kflux+1),tabgamma(nbins),coeff_CFL

!    !rhodust -> gij + enforcing mass conservation after interpolation
!    gij = 0._wp
!    call L2proj_gij_GQ(nbins,kflux,massgrid,massbins,Q_coag,vecnodes,vecweights,eps,rhodust,gij)

!    !positivity of the polynomials approx
!    !apply scale limiter
!    call gammafunction(nbins,kflux,massgrid,massbins,gij,tabgamma)
!    do k=1,kflux
!       gij(:,k+1) = tabgamma(:)*gij(:,k+1)
!    enddo

!    !limit to eps value
!    do j=1,nbins
!       if (gij(j,1) < 0._wp) then
!          print*,"j=",j,", gij =",gij(j,1)
!          stop
!       endif
!    enddo

!    print*,"eps=",eps
!    ! print*,"rhodust=",rhodust
!    do j=1,nbins
!       print*,"j=",j,", rhodust=",rhodust(j),",gij old =",reshape(gij(j,:),(/kflux+1/))
!    enddo

!    !variable for analysis
!    iprogress=1
!    nsub = 0
!    ndt = 0

!    !CFL coefficient for SSPRK 3
!    coeff_CFL = 3e-1_wp

!    !Solve coagulation for 1 dthydro
!    call compute_coag(eps,coeff_CFL,nbins,kflux,massgrid,massbins,gij,&
!                         tabflux_coag,tabintflux_coag,dv,&
!                         dthydro,nsub,ndt)

!    ! print*,"nsub=",nsub

   

!    !gij -> rhodust
!    new_rhodust = 0._wp
!    do j=1,nbins
!       new_rhodust(j) = gij(j,1)*(massgrid(j+1)-massgrid(j))
!       if (new_rhodust(j) < eps) then
!          new_rhodust(j) = eps
!       endif
!    enddo

!    do j=1,nbins
!       print*,"j=",j,",gij new =",reshape(gij(j,:),(/kflux+1/)),"new_rhodust=",new_rhodust(j)
!    enddo
!    ! print*,"new_rhodust=",new_rhodust
   

! end subroutine coala_coag


!> @brief Compute coagulation + fragmentation solver in hydro code for 1 hydro time-step 
!!
!! DG scheme k=0, piecewise constant approximation
!! Function for interface with hydro code with physical kernel
!!
!! @param[in]    nbins             number of dust bins
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    massbins          arithmetic mean of massgrid
!! @param[in]    tabflux_coag      3D array to evaluate coagulation flux
!! @param[in]    tabflux_frag_T1   3D array to evaluate term T1 in fragmentation flux 
!! @param[in]    tabflux_frag_T2   3D array to evaluate term T2 in fragmentation flux
!! @param[in]    eps_rhodsut       threshold value for rhodust
!! @param[in]    rhodust           1D array dust density for each grain size
!! @param[in]    eps_gij           threshold value for g function for coag/frag eq
!! @param[in]    coeff_CFL         timestep coefficient for stability of the SSPRK order 3 scheme
!! @param[in]    dv_coag           2D array of the differential velocity between grains in bins only for coagulation
!! @param[in]    dv_frag           2D array of the differential velocity between grains in bins only for fragmentation
!! @param[in]    dthydro           hydro timestep
!! @param[out]   new_rhodust       evolved 1D array dust density for each grain size
subroutine coala_coag_frag_k0(nbins,massgrid,massbins,tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,&
                              eps_rhodust,rhodust,eps_gij,coeff_CFL,dv_coag,dv_frag,dthydro,new_rhodust)
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: tabflux_coag(nbins,nbins,nbins),tabflux_frag_T1(nbins,nbins,nbins),tabflux_frag_T2(nbins,nbins,nbins)
   real(wp), intent(in)  :: dv_coag(nbins,nbins),dv_frag(nbins,nbins)
   real(wp), intent(in)  :: dthydro,eps_rhodust
   real(wp), intent(in)  :: rhodust(nbins)
   real(wp), intent(out) :: new_rhodust(nbins)

   integer  :: j,iprogress,nsub,ndt,i
   real(wp) :: gij(nbins),gijnew(nbins),coeff_CFL,eps_gij

   !rhodust -> gij
   gij = 0._wp
   do j=1,nbins
      if (rhodust(j) > eps_rhodust) then
         gij(j) = rhodust(j)/(massgrid(j+1)-massgrid(j))
      endif

   enddo



   iprogress=1
   nsub = 0
   ndt = 0

   coeff_CFL = 3e-1_wp
   eps_gij = 1e-30_wp


   !Solve coagulation for 1 dthydro

   call compute_coag_frag_k0_kdv(eps_gij,coeff_CFL,nbins,massgrid,massbins,&
                                       tabflux_coag,tabflux_frag_T1,tabflux_frag_T2,dv_coag,dv_frag,&
                                       dthydro,gij,gijnew,nsub,ndt)

   !gij -> rhodust
   new_rhodust = 0._wp
   do j=1,nbins
      new_rhodust(j) = gijnew(j)*(massgrid(j+1)-massgrid(j))
      if (new_rhodust(j) < eps_rhodust) then
         new_rhodust(j) = eps_rhodust
      endif
   enddo

   ! do j=1,nbins
   !    print*,"j=",j,", rhodust_old = ",rhodust(j),", rhodust_new = ",new_rhodust(j) 
   ! enddo
   ! stop

end subroutine coala_coag_frag_k0

end module coala_interface





