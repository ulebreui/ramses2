!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: frag flux function GQ
! frag flux is defined on the right boundary of bin j
!-------------------------------------------
module fragflux_functions_GQ
   use precision
   use coala_collision_kernels
   use coala_polynomials_legendre
   implicit none

   public :: int_distrib_frag_generic,fragfluxfunction_T1_GQ,fragfluxfunction_T2_GQ

   private

contains




!> @brief Function to evaluate analytically the integral over x of the term x.b(x,y,z),
!! with b fragments distribution function as a power law with coefficient beta -> b(x;u,v) = A(u,v).x^beta + delta(x-m_left)
!! full destruction of colliding grains with masses y and z
!!
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[in]    xmin                    minimum mass of massgrid
!! @param[in]    x                       mass variable of fragments
!! @param[in]    y                       mass variable (colliding grain of mass y)
!! @param[in]    z                       mass variable (colliding grain of mass z)
!! @return                               integral over x of x.b(x;y,z)
real(wp) function int_distrib_frag_generic(frac_mass_fragments,beta,xmin,x,y,z) result(res)
   implicit none 
   real(wp), intent(in)  :: frac_mass_fragments,beta,xmin,x,y,z

   real(wp) :: m_frag,m_left
   m_frag = frac_mass_fragments * (y+z)
   m_left = y+z - m_frag

   !condition if m_left in [xmin,x] for delta function
   if (xmin < m_left .and. m_left < x) then
      res = m_frag*(x**(2._wp + beta) - xmin**(2._wp + beta))/(m_frag**(2._wp + beta) - xmin**(2._wp + beta)) + m_left 
   else
      res = m_frag*(x**(2._wp + beta) - xmin**(2._wp + beta))/(m_frag**(2._wp + beta) - xmin**(2._wp + beta))
   endif
end function


!> @brief Evaluate the integrand of the fragmentation flux with power law mass distribution of fragments
!!
!! @param[in]    kernel                  select the collisional kernel function
!! @param[in]    K0                      constant value of the kernel function (used to adapt to code unit)
!! @param[in]    i                       order of polynomials
!! @param[in]    ip                      order of polynomials
!! @param[in]    ai                      coefficients of polynomial of degree i, sorted from low to high order
!! @param[in]    aip                     coefficients of polynomial of degree ip, sorted from low to high order
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[in]    xmin                    minimum mass of massgrid
!! @param[in]    x                       upper limit of the integral of the fragment distribution
!! @param[in]    y                       mass variable (colliding grain of mass y)
!! @param[in]    z                       mass variable (colliding grain of mass v)
!! @param[in]    xilp                    variable mapping the mass bin lp in [-1,1] from variable z, needed for Legendre polynomials
!! @param[in]    xil                     variable mapping the mass bin l in [-1,1] from variable y, needed for Legendre polynomials
!! @return                               integrand of fragmentation flux evaluated at w,u,v,xilp,xil
real(wp) function func_frag_flux(kernel,K0,i,ip,ai,aip,frac_mass_fragments,beta,xmin,x,y,z,xilp,xil) result(res)
   implicit none 
   integer,  intent(in) :: kernel,i,ip
   real(wp), intent(in) :: K0,ai(0:i),aip(0:ip),beta,xmin,x,y,z,xilp,xil,frac_mass_fragments

   res = int_distrib_frag_generic(frac_mass_fragments,beta,xmin,x,y,z)*func_kernel(kernel,K0,y,z)*phi_pol(ip,aip,xilp)*phi_pol(i,ai,xil)/(y*z)

   
end function


!!> @brief Evaluate the integral of the term 1 for fragmentation flux depending only masses.
!! Gauss-Legendre quadrature method is used.
!! This function is used to calculate the array for the fragmentation flux as precomputation.
!!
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
!! @param[in]    j                       index corresponding to the mass of the new formed grain
!! @param[in]    lp                      index corresponding to the mass of one colliding grain (linked to variable z)
!! @param[in]    l                       index corresponding to the mass of the second colliding grain (linked to variable y)
!! @param[in]    ip                      degree of polynomials in Legendre basis for approximation in bin lp
!! @param[in]    i                       degree of polynomials in Legendre basis for approximation in bin l
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[out]   res                     triple integral for the fragmentation flux (term T1) evaluated at j,lp,l,ip,i
subroutine fragfluxfunction_T1_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,ip,i,frac_mass_fragments,beta,res)
   implicit none

   integer,  intent(in)  :: kernel,Q,nbins,kpol
   real(wp), intent(in)  :: vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1)
   integer,  intent(in)  :: j,lp,l,ip,i
   real(wp), intent(in)  :: massgrid(nbins+1)
   real(wp), intent(in)  :: K0,beta,frac_mass_fragments
   real(wp), intent(out) :: res

   real(wp) :: xlgridl,xlgridr,xlpgridl,xlpgridr,xjgridr,xmin,xmax
   real(wp) :: xlp,hlp,xl,hl
   real(wp) :: zlp_alpha,yl_alpha,xilp,xil,a_zlp,b_zlp,a_yl,b_yl
   integer  :: alpha_z,alpha_y
   real(wp) :: aip(0:ip),ai(0:i)


   xlgridr  = massgrid(l + 1)
   xlgridl  = massgrid(l)
   xlpgridl = massgrid(lp)
   xlpgridr = massgrid(lp + 1)

   xjgridr  = massgrid(j+1)
   xmin     = massgrid(1)
   xmax     = massgrid(nbins+1)

   hlp = xlpgridr-xlpgridl
   xlp = 0.5_wp*(xlpgridr+xlpgridl)

   hl = xlgridr-xlgridl
   xl = 0.5_wp*(xlgridr+xlgridl)

   aip = mat_coeffs_leg(ip+1,:ip+1)
   ai  = mat_coeffs_leg(i+1,:i+1)

   res = 0._wp

   do alpha_z=1,Q
      zlp_alpha = xlp + 0.5_wp*hlp*vecnodes(alpha_z)
      xilp = vecnodes(alpha_z)

      a_yl = max(xjgridr - zlp_alpha + xmin , xlgridl)
      b_yl = min(xmax - zlp_alpha + xmin, xlgridr)

      if (xmax - zlp_alpha + xmin > xlgridl .and. xlgridr > xjgridr - zlp_alpha + xmin) then

         do alpha_y=1,Q
            yl_alpha = 0.5_wp*(b_yl + a_yl) + 0.5_wp*(b_yl - a_yl)*vecnodes(alpha_y)
            xil = 2._wp*(yl_alpha-xl)/hl

            res = res + 0.125_wp*hlp*(b_yl - a_yl) &
                        *vecweights(alpha_z)*vecweights(alpha_y)&
                        *func_frag_flux(kernel,K0,i,ip,ai,aip,frac_mass_fragments,beta,xmin,xjgridr,yl_alpha,zlp_alpha,xilp,xil) 

         enddo
      endif

   enddo 

end subroutine fragfluxfunction_T1_GQ


!!> @brief Evaluate the integral of the term 2 for fragmentation flux depending only masses.
!! Gauss-Legendre quadrature method is used.
!! This function is used to calculate the array for the fragmentation flux as precomputation.
!!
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
!! @param[in]    j                       index corresponding to the mass of the new formed grain
!! @param[in]    lp                      index corresponding to the mass of one colliding grain (linked to variable z)
!! @param[in]    l                       index corresponding to the mass of the second colliding grain (linked to variable y)
!! @param[in]    ip                      degree of polynomials in Legendre basis for approximation in bin lp
!! @param[in]    i                       degree of polynomials in Legendre basis for approximation in bin l
!! @param[in]    frac_mass_fragments     mass fraction of total mass (y+z) represented by fragments, m_frag = frac_mass_fragments*(y+z)
!! @param[in]    beta                    coefficient for power law fragment distribution in massrange [xmin,mfrag]
!! @param[out]   res                     triple integral for the fragmentation flux (term T1 test F88) evaluated at j,lp,l,ip,i
subroutine fragfluxfunction_T2_GQ(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,j,lp,l,ip,i,frac_mass_fragments,beta,res)
   implicit none

   integer,          intent(in)  :: kernel,Q,nbins,kpol
   real(wp),         intent(in)  :: vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1)
   integer,          intent(in)  :: j,lp,l,ip,i
   real(wp),         intent(in)  :: massgrid(nbins+1)
   real(wp),         intent(in)  :: K0,beta,frac_mass_fragments
   real(wp),         intent(out) :: res

   real(wp) :: xlpgridl,xlpgridr,xlgridl,xlgridr,xjgridr,xmin,xmax
   real(wp) :: xlp,hlp,xl,hl
   real(wp) :: zlp_alpha,yl_alpha,xilp,xil,b_zlp,a_zlp,a_yl,b_yl
   integer  :: alpha_z,alpha_y
   real(wp) :: aip(0:ip),ai(0:i)

   xlpgridl = massgrid(lp)
   xlpgridr = massgrid(lp+1)
   xlgridl  = massgrid(l)
   xlgridr  = massgrid(l+1)

   xjgridr  = massgrid(j+1)
   xmin     = massgrid(1)
   xmax     = massgrid(nbins+1)

   hlp = xlpgridr-xlpgridl
   xlp = 0.5_wp*(xlpgridr+xlpgridl)

   hl = xlgridr-xlgridl
   xl = 0.5_wp*(xlgridr+xlgridl)

   aip = mat_coeffs_leg(ip+1,:ip+1)
   ai  = mat_coeffs_leg(i+1,:i+1)

   res = 0._wp

   do alpha_z=1,Q
      zlp_alpha = xlp + 0.5_wp*hlp*vecnodes(alpha_z)
      xilp = vecnodes(alpha_z)

      a_yl = xlgridl
      b_yl = min(xmax - zlp_alpha + xmin, xlgridr)

      if (xmax - zlp_alpha + xmin > xlgridl .and. xlgridr > xmin) then

        do alpha_y=1,Q
            
            yl_alpha = 0.5_wp*(b_yl + a_yl) + 0.5_wp*(b_yl - a_yl)*vecnodes(alpha_y)
            xil = 2._wp*(yl_alpha-xl)/hl
            
            res = res + 0.125_wp*hlp*(b_yl - a_yl) &
                        *vecweights(alpha_z)*vecweights(alpha_y)&
                        *func_frag_flux(kernel,K0,i,ip,ai,aip,frac_mass_fragments,beta,xmin,xjgridr,yl_alpha,zlp_alpha,xilp,xil)  
         
        enddo
      endif

   enddo

end subroutine fragfluxfunction_T2_GQ

end module fragflux_functions_GQ
