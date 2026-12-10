!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: generate tabflux and tabintflux GQ
!-------------------------------------------

module coala_generate_tabflux_tabintflux
   use precision
   use coala_progress_bar
   use coagflux_functions_GQ
   use coagintflux_functions_GQ
   use fragflux_functions_GQ
   use fragintflux_functions_GQ

   implicit none

contains



!> @brief Precompute array depending only on massgrid to evaluate the coagulation flux
!!
!! DG scheme with piecewise constant approximation
!!
!! @param[in]    kernel            select the collisional kernel function
!! @param[in]    K0                constant value of the kernel function (used to adapt to code unit)
!! @param[in]    Q                 number of points for Gauss-Legendre quadrature
!! @param[in]    vecnodes          nodes of the Legendre polynomials
!! @param[in]    vecweights        weights coefficients for the Gauss-Legendre polynomials
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[out]   tabflux           3D array to evaluate coagulation flux
subroutine compute_coagtabflux_k0(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,tabflux)
   implicit none
   integer, intent(in)  :: kernel,Q,nbins,kpol
   real(wp),intent(in)  :: vecnodes(Q),vecweights(Q),K0,mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: massgrid(nbins+1)
   real(wp),intent(out) :: tabflux(nbins,nbins,nbins)

   integer  :: j,lp,l,iprogress
   real(wp) :: res

   tabflux = 0._wp

   iprogress = 1

   do j = 1,nbins
      do lp = 1,j
         do l = 1,nbins
            call coagfluxfunction_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,0,0,res)
   
            if (res /= res) then
               print*,"NAN in coagfluxfunction_GQ for k=0"; stop
            endif
            tabflux(j,lp,l) = res

         enddo
      enddo
      call progress_bar(nbins,iprogress)
      iprogress = iprogress+1
   enddo
   print*,""


end subroutine compute_coagtabflux_k0



!> @brief Precompute array depending only on massgrid to evaluate the coagulation flux
!!
!! DG scheme with piecewise constant approximation
!!
!! GQ fixed version
!!
!! @param[in]    kernel            select the collisional kernel function
!! @param[in]    K0                constant value of the kernel function (used to adapt to code unit)
!! @param[in]    Q                 number of points for Gauss-Legendre quadrature
!! @param[in]    vecnodes          nodes of the Legendre polynomials
!! @param[in]    vecweights        weights coefficients for the Gauss-Legendre polynomials
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[out]   tabflux           3D array to evaluate coagulation flux
subroutine compute_coagtabflux_GQ_fixed_k0(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,tabflux)
   implicit none
   integer, intent(in)  :: kernel,Q,nbins,kpol
   real(wp),intent(in)  :: vecnodes(Q),vecweights(Q),K0,mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: massgrid(nbins+1)
   real(wp),intent(out) :: tabflux(nbins,nbins,nbins)

   integer  :: j,lp,l,iprogress
   real(wp) :: res

   tabflux = 0._wp

   iprogress = 1

   do j = 1,nbins-1
      do lp = 1,j
         do l = 1,nbins
            call coagfluxfunction_GQ_fixed(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,0,0,res)
            
            if (res /= res) then
               print*,"NAN in coagfluxfunction_GQ_fixed for k=0"; stop
            endif
            tabflux(j,lp,l) = res

         enddo
      enddo
      ! call progress_bar(nbins,iprogress)
      ! iprogress = iprogress+1
   enddo
   ! print*,""


end subroutine compute_coagtabflux_GQ_fixed_k0


!> @brief Precompute array depending only on massgrid to evaluate the coagulation flux
!!
!! DG scheme with piecewise polynomial approximation
!!
!! @param[in]    kernel            select the collisional kernel function
!! @param[in]    K0                constant value of the kernel function (used to adapt to code unit)
!! @param[in]    Q                 number of points for Gauss-Legendre quadrature
!! @param[in]    vecnodes          nodes of the Legendre polynomials
!! @param[in]    vecweights        weights coefficients for the Gauss-Legendre polynomials
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    tabflux           5D array to evaluate coagulation flux
subroutine compute_coagtabflux(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,tabflux)
   implicit none
   integer, intent(in)  :: kernel,Q,nbins,kpol
   real(wp),intent(in)  :: vecnodes(Q),vecweights(Q),K0,mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: massgrid(nbins+1)
   real(wp),intent(out) :: tabflux(nbins,nbins,nbins,kpol+1,kpol+1)

   integer  :: j,lp,l,ip,i,iprogress
   real(wp) :: res

   tabflux = 0._wp

   iprogress = 1
   do j = 1,nbins
      do lp = 1,j
         do l = 1,nbins
            do ip= 0,kpol
               do i= 0,kpol
                  call coagfluxfunction_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,ip,i,res)
         
                  if (res /= res) then
                     print*,"NAN in coagfluxfunction_GQ for k=",kpol; stop
                  endif
                  tabflux(j,lp,l,ip+1,i+1) = res

               enddo
            enddo
         enddo
      enddo
      call progress_bar(nbins,iprogress)
      iprogress = iprogress+1
   enddo
   print*,""

end subroutine compute_coagtabflux



!> @brief Precompute array depending only on massgrid to evaluate the term including integral of the coagulation flux
!!
!! DG scheme with piecewise polynomial approximation
!!
!! @param[in]    kernel            select the collisional kernel function
!! @param[in]    K0                constant value of the kernel function (used to adapt to code unit)
!! @param[in]    Q                 number of points for Gauss-Legendre quadrature
!! @param[in]    vecnodes          nodes of the Legendre polynomials
!! @param[in]    vecweights        weights coefficients for the Gauss-Legendre polynomials
!! @param[in]    nbins             number of dust bins
!! @param[in]    kpol              degree of polynomials for approximation
!! @param[in]    massgrid          grid of masses, borders value of mass bins
!! @param[in]    mat_coeffs_leg    array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[out]   tabintflux        6D array to evaluate coagulation flux
subroutine compute_coagtabintflux(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,tabintflux)
   implicit none
   integer,          intent(in)  :: kernel,Q,nbins,kpol
   real(wp),         intent(in)  :: vecnodes(Q),vecweights(Q),K0,mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),         intent(in)  :: massgrid(nbins+1)
   real(wp),         intent(out) :: tabintflux(nbins,kpol+1,nbins,nbins,kpol+1,kpol+1)

   integer  :: j,k,lp,l,ip,i,iprogress
   real(wp) :: res

   tabintflux = 0._wp

   iprogress = 1


   do j = 1,nbins
      do k=1,kpol
         do lp = 1,j
            do l = 1,nbins
               do ip=0,kpol
                  do i=0,kpol
                     call coagintfluxfunction_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,k,lp,l,ip,i,res)
                     if (res /= res) then
                        print*,"NAN in coagintfluxfunction_GQ for k=",kpol; stop
                     endif
                     tabintflux(j,k+1,lp,l,ip+1,i+1) = res
                  enddo
               enddo
            enddo
         enddo
      enddo
      call progress_bar(nbins,iprogress)
      iprogress = iprogress+1

   enddo

   print*,""

end subroutine compute_coagtabintflux



!> @brief Precompute array depending only on massgrid to evaluate the fragmentation flux with power law mass distribution of fragments
!!
!! 1st term in Eq.40 in Lombart et al., 2024
!! DG scheme with piecewise constant approximation
!! Frag flux is calculated from the expression (similar to coag) dg/dt + dF/dm = 0
!! -> frag flux defined from small to large masses
!! -> frag flux is defined on the right boundary of bin j
!!
!! @param[in]    kernel                  select the collisional kernel function
!! @param[in]    K0                      constant value of the kernel function (used to adapt to code unit)
!! @param[in]    Q                       number of points for Gauss-Legendre quadrature
!! @param[in]    vecnodes                nodes of the Legendre polynomials
!! @param[in]    vecweights              weights coefficients for the Gauss-Legendre polynomials
!! @param[in]    nbins                   number of dust bins
!! @param[in]    kpol                    degree of polynomials for approximation
!! @param[in]    massgrid                grid of masses, borders value of mass bins
!! @param[in]    mat_coeffs_leg          array containing on each line Legendre polynomial coefficients from degree 0 to kpol, on each line coefficients are ordered from low to high orders
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution
!! @param[out]   tabflux_frag_T1         3D array to evaluate term T1 in fragmentation flux 
!! @param[out]   tabflux_frag_T2         3D array to evaluate term T2 in fragmentation flux 
subroutine compute_fragtabflux_T1T2_k0(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,frac_mass_fragments,beta,tabflux_frag_T1,tabflux_frag_T2)
   implicit none
   integer, intent(in)  :: kernel,Q,nbins,kpol
   real(wp),intent(in)  :: vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp),intent(in)  :: massgrid(nbins+1)
   real(wp),intent(in)  :: K0,beta,frac_mass_fragments
   real(wp),intent(out) :: tabflux_frag_T1(nbins,nbins,nbins),tabflux_frag_T2(nbins,nbins,nbins)

   integer  :: j,lp,l,iprogress
   real(wp) :: res_T1,res_T2

   tabflux_frag_T1 = 0._wp
   tabflux_frag_T2 = 0._wp

   iprogress = 1

   do j = 1,nbins
      do lp = 1,nbins
         do l = 1,nbins

            !term T1
            if (lp<=j) then
               call fragfluxfunction_T1_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,0,0,frac_mass_fragments,beta,res_T1)
      
               if (res_T1 /= res_T1) then
                  print*,"NAN in tabflux_frag_T1 for k=",kpol; stop
               endif
               tabflux_frag_T1(j,lp,l) = res_T1

            endif

            !term T2
            if (lp > j) then
               call fragfluxfunction_T2_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,0,0,frac_mass_fragments,beta,res_T2)
      
               if (res_T2 /= res_T2) then
                  print*,"NAN in tabflux_frag_T2 for k=",kpol; stop
               endif
               tabflux_frag_T2(j,lp,l) = res_T2

            endif

         enddo
      enddo
      call progress_bar(nbins,iprogress)
      iprogress = iprogress+1
   enddo
   print*,""

end subroutine compute_fragtabflux_T1T2_k0


end module coala_generate_tabflux_tabintflux


