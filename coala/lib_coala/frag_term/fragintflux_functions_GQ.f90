!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: frag intflux function GQ
!-------------------------------------------
module fragintflux_functions_GQ
   use precision
   use coala_collision_kernels
   use coala_polynomials_legendre
   use fragflux_functions_GQ
   
   implicit none

   public :: fragintfluxfunction_T1_GQ,fragintfluxfunction_T2_GQ

   private

contains

!> @brief Evaluate the integrand of the fragmentation flux with power law mass distribution of fragments
!!
!! @param[in]    kernel                  select the collisional kernel function
!! @param[in]    K0                      constant value of the kernel function (used to adapt to code unit)
!! @param[in]    i                       order of polynomials
!! @param[in]    ip                      order of polynomials
!! @param[in]    ak                      coefficients of polynomial of degree k, sorted from low to high order
!! @param[in]    ai                      coefficients of polynomial of degree i, sorted from low to high order
!! @param[in]    aip                     coefficients of polynomial of degree ip, sorted from low to high order
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[in]    hj                      bin size in j
!! @param[in]    xmin                    minimum mass of massgrid
!! @param[in]    x                       upper limit of the integral of the fragment distribution
!! @param[in]    y                       mass variable (colliding grain of mass y)
!! @param[in]    z                       mass variable (colliding grain of mass v)
!! @param[in]    xilp                    variable mapping the mass bin lp in [-1,1] from variable z, needed for Legendre polynomials
!! @param[in]    xil                     variable mapping the mass bin l in [-1,1] from variable y, needed for Legendre polynomials
!! @return                               integrand of fragmentation flux evaluated at w,u,v,xilp,xil
real(wp) function func_frag_intflux(kernel,K0,k,i,ip,ak,ai,aip,frac_mass_fragments,beta,hj,xmin,x,y,z,xij,xilp,xil) result(res)
   implicit none 
   integer,  intent(in) :: kernel,k,i,ip
   real(wp), intent(in) :: K0,ak(0:k),ai(0:i),aip(0:ip),x,y,z,xij,xilp,xil,frac_mass_fragments,beta,hj,xmin

   res = dphi_pol_k(k,ak,hj,xij)*func_kernel(kernel,K0,y,z)*int_distrib_frag_generic(frac_mass_fragments,beta,xmin,x,y,z)*phi_pol(ip,aip,xilp)*phi_pol(i,ai,xil)/(y*z)
   
end function


!> @brief Evaluate the triple integral for integral of fragmentation flux term 1 (term in DG scheme), depending only masses with Gauss-Legendre quadrature method.
!!
!! This function is used to calculate the array for the integral of fragmentation flux as precomputation.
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
!! @param[in]    j                       index corresponding to the mass of the new formed grain
!! @param[in]    k                       degree of polynomials in Legendre basis for approximation in bin j
!! @param[in]    lp                      index corresponding to the mass of one colliding grain
!! @param[in]    l                       index corresponding to the mass of the second colliding grain
!! @param[in]    ip                      degree of polynomials in Legendre basis for approximation in bin lp
!! @param[in]    i                       degree of polynomials in Legendre basis for approximation in bin l
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[out]   res                     triple integral for the coagulation flux evaluated at j,lp,l,ip,i
subroutine fragintfluxfunction_T1_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,k,lp,l,ip,i,frac_mass_fragments,beta,res)
   implicit none

   integer,          intent(in)  :: kernel,Q
   real(wp),         intent(in)  :: vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1)
   integer,          intent(in)  :: nbins,kpol
   integer,          intent(in)  :: j,k,lp,l,ip,i
   real(wp),         intent(in)  :: massgrid(nbins+1),K0,frac_mass_fragments,beta
   real(wp),         intent(out) :: res

   real(wp) :: xlgridl,xlgridr,xlpgridl,xlpgridr,xjgridl,xjgridr,xmin,xmax
   real(wp) :: xlp,hlp,xl,hl,xj,hj
   real(wp) :: xj_alpha,zlp_alpha,yl_alpha
   real(wp) :: xilp,xil,xij
   real(wp) :: a_yl,b_yl,b_zlp,a_zlp,a_j,b_j
   integer  :: alpha_z,alpha_y,alpha_x
   real(wp) :: aip(0:ip),ai(0:i),ak(0:k)

   xlgridr  = massgrid(l + 1)
   xlgridl  = massgrid(l)
   xlpgridl = massgrid(lp)
   xlpgridr = massgrid(lp + 1)

   xjgridr  = massgrid(j + 1)
   xjgridl  = massgrid(j)
   xmin     = massgrid(1)
   xmax     = massgrid(nbins+1)

   hlp = xlpgridr-xlpgridl
   xlp = 0.5_wp*(xlpgridr+xlpgridl)

   hl = xlgridr-xlgridl
   xl = 0.5_wp*(xlgridr+xlgridl)

   hj = xjgridr-xjgridl
   xj = 0.5_wp*(xjgridr+xjgridl)


   aip = mat_coeffs_leg(ip+1,:ip+1)
   ai  = mat_coeffs_leg(i+1,:i+1)
   ak  = mat_coeffs_leg(k+1,:k+1)

   res = 0._wp

   do alpha_x = 1,Q
      xj_alpha = xj + 0.5_wp*hj*vecnodes(alpha_x)
      xij = vecnodes(alpha_x)

      a_zlp = max(xmin, xlpgridl)
      b_zlp = min(xj_alpha, xlpgridr)

      if (xj_alpha > xlpgridl) then

         do alpha_z=1,Q
            zlp_alpha = 0.5_wp*(b_zlp + a_zlp) + 0.5_wp*(b_zlp - a_zlp)*vecnodes(alpha_z)
            xilp = 2._wp*(zlp_alpha - xlp)/hlp

            a_yl = max(xj_alpha - zlp_alpha + xmin, xlgridl)
            b_yl = min(xmax - zlp_alpha + xmin, xlgridr)

            if (xmax - zlp_alpha + xmin > xlgridl .and. xlgridr > xj_alpha - zlp_alpha + xmin) then

               do alpha_y=1,Q
                  
                  yl_alpha = 0.5_wp*(b_yl + a_yl) + 0.5_wp*(b_yl - a_yl)*vecnodes(alpha_y)
                  xil = 2._wp*(yl_alpha-xl)/hl

                  res = res + 0.125_wp*hj*(b_zlp - a_zlp)*(b_yl - a_yl) &
                              *vecweights(alpha_x)*vecweights(alpha_z)*vecweights(alpha_y)&
                              *func_frag_intflux(kernel,K0,k,i,ip,ak,ai,aip,frac_mass_fragments,beta,hj,xmin,xj_alpha,yl_alpha,zlp_alpha,xij,xilp,xil)
                           
               enddo
            endif
         enddo
      endif
   enddo

   res = 0.5_wp*res

   

end subroutine fragintfluxfunction_T1_GQ


!> @brief Evaluate the triple integral for integral of fragmentation flux term 2 (term in DG scheme), depending only masses with Gauss-Legendre quadrature method.
!!
!! This function is used to calculate the array for the integral of fragmentation flux as precomputation.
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
!! @param[in]    j                       index corresponding to the mass of the new formed grain
!! @param[in]    k                       degree of polynomials in Legendre basis for approximation in bin j
!! @param[in]    lp                      index corresponding to the mass of one colliding grain
!! @param[in]    l                       index corresponding to the mass of the second colliding grain
!! @param[in]    ip                      degree of polynomials in Legendre basis for approximation in bin lp
!! @param[in]    i                       degree of polynomials in Legendre basis for approximation in bin l
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[out]   res                     triple integral for the coagulation flux evaluated at j,lp,l,ip,i
subroutine fragintfluxfunction_T2_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,k,lp,l,ip,i,frac_mass_fragments,beta,res)
   implicit none

   integer,          intent(in)  :: kernel,Q
   real(wp),         intent(in)  :: vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1)
   integer,          intent(in)  :: nbins,kpol
   integer,          intent(in)  :: j,k,lp,l,ip,i
   real(wp),         intent(in)  :: massgrid(nbins+1),K0,frac_mass_fragments,beta
   real(wp),         intent(out) :: res

   real(wp) :: xlgridl,xlgridr,xlpgridl,xlpgridr,xjgridl,xjgridr,xmin,xmax
   real(wp) :: xlp,hlp,xl,hl,xj,hj
   real(wp) :: xj_alpha,zlp_alpha,yl_alpha
   real(wp) :: xilp,xil,xij
   real(wp) :: a_yl,b_yl,b_zlp,a_zlp,a_j,b_j
   integer  :: alpha_z,alpha_y,alpha_x
   real(wp) :: aip(0:ip),ai(0:i),ak(0:k)

   xlgridr  = massgrid(l + 1)
   xlgridl  = massgrid(l)
   xlpgridl = massgrid(lp)
   xlpgridr = massgrid(lp + 1)

   xjgridr  = massgrid(j + 1)
   xjgridl  = massgrid(j)
   xmin     = massgrid(1)
   xmax     = massgrid(nbins+1)

   hlp = xlpgridr-xlpgridl
   xlp = 0.5_wp*(xlpgridr+xlpgridl)

   hl = xlgridr-xlgridl
   xl = 0.5_wp*(xlgridr+xlgridl)

   hj = xjgridr-xjgridl
   xj = 0.5_wp*(xjgridr+xjgridl)


   aip = mat_coeffs_leg(ip+1,:ip+1)
   ai  = mat_coeffs_leg(i+1,:i+1)
   ak  = mat_coeffs_leg(k+1,:k+1)

   res = 0._wp

   do alpha_x = 1,Q
      xj_alpha = xj + 0.5_wp*hj*vecnodes(alpha_x)
      xij = vecnodes(alpha_x)

      a_zlp = max(xj_alpha, xlpgridl)
      b_zlp = min(xmax, xlpgridr)

      if (xj_alpha < xlpgridr) then

         do alpha_z=1,Q
            
            zlp_alpha = 0.5_wp*(b_zlp + a_zlp) + 0.5_wp*(b_zlp - a_zlp)*vecnodes(alpha_z)
            xilp = 2._wp*(zlp_alpha-xlp)/hlp

            a_yl = max(xmin, xlgridl)
            b_yl = min(xmax - zlp_alpha + xmin, xlgridr)

            if (xmax - zlp_alpha + xmin > xlgridl .and. xlgridr > xmin) then

               do alpha_y=1,Q
                  
                  yl_alpha = 0.5_wp*(b_yl + a_yl) + 0.5_wp*(b_yl - a_yl)*vecnodes(alpha_y)
                  xil = 2._wp*(yl_alpha-xl)/hl

                  res = res + 0.125_wp*hj*(b_zlp - a_zlp)*(b_yl - a_yl) &
                              *vecweights(alpha_x)*vecweights(alpha_z)*vecweights(alpha_y)&
                              *func_frag_intflux(kernel,K0,k,i,ip,ak,ai,aip,frac_mass_fragments,beta,hj,xmin,xj_alpha,yl_alpha,zlp_alpha,xij,xilp,xil)
                           
               enddo
            endif
         enddo
      endif
   enddo

   res = 0.5_wp*res

   

end subroutine fragintfluxfunction_T2_GQ




end module fragintflux_functions_GQ
