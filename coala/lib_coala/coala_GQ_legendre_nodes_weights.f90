!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: GQ legendre nodes and weights to order 20
!-------------------------------------------
module coala_GQLeg_nodes_weights
   use precision
   implicit none

contains

!> @brief Compute Gauss-Legendre nodes and weights for an arbitrary order k
!!
!! Classic Newton-Raphson root finding applied to the Legendre polynomial P_k(x),
!! evaluated at each Newton iterate through the three-term recurrence
!!    P_0(x)=1, P_1(x)=x, j*P_j(x) = (2j-1)*x*P_{j-1}(x) - (j-1)*P_{j-2}(x)
!! Roots come in +/- symmetric pairs about 0 (an odd k has an exact root at
!! x=0), so only the k/2 (rounded up) roots on [0,1) are iterated and the
!! rest are filled in by symmetry. Weights follow from
!!    w_i = 2 / [ (1-x_i^2) * (P_k'(x_i))^2 ],  P_k'(x_i) = k*(x_i*P_k(x_i)-P_{k-1}(x_i)) / (x_i^2-1)
!! This replaces the previous hardcoded-table implementation restricted to
!! k<=20 and works for any k>=1 (validated up to several thousand points).
!!
!! @param[in]    k              number of Gauss-Legendre points (order of quadrature)
!! @param[out]   vecnodes       1D array with nodes values, sorted from -1 to 1
!! @param[out]   vecweights     1D array with weights coefficient values, matching vecnodes
subroutine GQLeg_nodes_weights_compute(k,vecnodes,vecweights)
   implicit none
   integer,  intent(in)  :: k
   real(wp), intent(out) :: vecnodes(k),vecweights(k)

   integer,  parameter :: maxiter = 100
   real(wp), parameter :: pi  = 3.14159265358979323846_wp
   real(wp), parameter :: tol = 1.0e-15_wp

   integer  :: i,j,m,iter
   real(wp) :: z,z1,p1,p2,p3,pp

   if (k < 1) then
      stop 'coala_GQ_legendre_nodes_weights.f90 -> subr GQLeg_nodes_weights_compute, k must be >= 1'
   endif

   vecnodes   = 0._wp
   vecweights = 0._wp

   m = (k+1)/2   ! only the non-negative roots are iterated, the rest follow by symmetry

   do i=1,m
      ! initial guess for the i-th root (asymptotic Chebyshev approximation)
      z = cos(pi*(real(i,wp)-0.25_wp)/(real(k,wp)+0.5_wp))

      do iter=1,maxiter
         p1 = 1._wp
         p2 = 0._wp
         do j=1,k
            p3 = p2
            p2 = p1
            p1 = ((2._wp*real(j,wp)-1._wp)*z*p2 - (real(j,wp)-1._wp)*p3)/real(j,wp)
         enddo
         ! p1 = P_k(z), p2 = P_{k-1}(z) ; pp = P_k'(z)
         pp = real(k,wp)*(z*p1-p2)/(z*z-1._wp)

         z1 = z
         z  = z1 - p1/pp

         if (abs(z-z1) <= tol) exit
      enddo

      vecnodes(i)       = -z
      vecnodes(k+1-i)   =  z
      vecweights(i)     = 2._wp/((1._wp-z*z)*pp*pp)
      vecweights(k+1-i) = vecweights(i)
   enddo

end subroutine GQLeg_nodes_weights_compute




end module coala_GQLeg_nodes_weights