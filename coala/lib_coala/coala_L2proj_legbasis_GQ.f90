!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: L2 projection on Legendre polynomials basis with GQ method
!         For initial condition of g
!-------------------------------------------
module coala_L2proj_legbasis_GQ
   implicit none

contains

!-------------------------------------------
!+
!  Initial condition: L2 projection of g on Legendre polynomials basis
!  g(x,0) = x*exp(-x)
!
!+
!-------------------------------------------

subroutine L2proj_GQ_k0(eps,nbins,massgrid,massbins,Q,vecnodes,vecweights,gij)
   use precision
   use coala_polynomials_legendre
   implicit none
   integer,  intent(in)  :: nbins,Q
   real(wp), intent(in)  :: eps
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins)
   real(wp), intent(in)  :: vecnodes(Q),vecweights(Q)
   real(wp), intent(out) :: gij(nbins)

   real(wp) :: c,xj,hj,term_sum,xjalpha,LegP_out,node,init_func
   integer  :: alpha,j

   do j=1,nbins
      
      xj = massbins(j)
      hj = massgrid(j+1)-massgrid(j)

      call coeffnorm(0,c)
      term_sum = 0._wp

      do alpha=1,Q
         node = vecnodes(alpha)
         xjalpha = xj + hj*node/2._wp
         if (xjalpha > 1e2_wp) then
            init_func = 0._wp
         else
            init_func = xjalpha*exp(-xjalpha)
         endif

         term_sum = term_sum + vecweights(alpha)*init_func
      enddo

      if ( (abs(term_sum) < eps .and. abs(term_sum) >= 0._wp)  ) then
         gij(j) = sign(eps,term_sum)
      else
         gij(j) = term_sum/c
      endif



   enddo

end subroutine L2proj_GQ_k0


subroutine L2proj_GQ(eps,nbins,kpol,massgrid,massbins,mat_coeffs_leg,Q,vecnodes,vecweights,gij)
   use precision
   use coala_polynomials_legendre
   implicit none
   integer,  intent(in)  :: nbins,kpol,Q
   real(wp), intent(in)  :: eps
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp), intent(in)  :: vecnodes(Q),vecweights(Q)
   real(wp), intent(out) :: gij(nbins,kpol+1)

   real(wp) :: c,xj,hj,term_sum,xjalpha,LegP_out,node,init_func
   integer  :: alpha,k,j
   real(wp), allocatable :: ak(:)

   do j=1,nbins
      xj = massbins(j)
      hj = massgrid(j+1)-massgrid(j)

      do k=0,kpol
         allocate(ak(k+1))
         ak = mat_coeffs_leg(k+1,:k+1)

         call coeffnorm(k,c)
         term_sum = 0._wp

         do alpha=1,Q
            node = vecnodes(alpha)
            xjalpha = xj + hj*node/2._wp
            if (xjalpha > 1e2_wp) then
               init_func = 0._wp
            else
               init_func = xjalpha*exp(-xjalpha)
            endif

            term_sum = term_sum + vecweights(alpha)*init_func*phi_pol(k,ak,vecnodes(alpha))
         enddo

         if ( (abs(term_sum) < eps .and. abs(term_sum) >= 0._wp)  ) then
            gij(j,k+1) = sign(eps,term_sum)
         else
            gij(j,k+1) = term_sum/c
         endif

         deallocate(ak)

      enddo
   enddo

end subroutine L2proj_GQ



!-------------------------
! Generate gij by 
! tension spline interpolation 
! +
! Gauss quadrature method
!-------------------------
subroutine L2proj_gij_GQ(nbins,kpol,massgrid,massbins,mat_coeffs_leg,Q,vecnodes,vecweights,eps,rhodust,gij)
   use precision
   use coala_polynomials_legendre
   use coala_tension_mod
   implicit none
   integer,  intent(in)  :: nbins,kpol,Q
   real(wp), intent(in)  :: massgrid(nbins+1),massbins(nbins),mat_coeffs_leg(kpol+1,kpol+1)
   real(wp), intent(in)  :: vecnodes(Q),vecweights(Q)
   real(wp), intent(in)  :: eps
   real(wp), intent(in)  :: rhodust(nbins)
   real(wp), intent(out) :: gij(nbins,kpol+1)

   real(wp) :: c,xj,hj,term_sum,xjalpha,LegP_out,node,init_func
   integer  :: alpha,k,j
   integer  :: IER,SigErr
   real(wp) :: Vfunc(nbins+1),YP(nbins+1),SIGMA(nbins+1)
   real(wp), allocatable :: ak(:)


   !value of the cumulative function Vfunc
   Vfunc = 0._wp
   do j=2,nbins+1
      Vfunc(j) = sum(rhodust(1:j-1))
   enddo

   ! print*,"Vfunc=",Vfunc
   ! stop

   YP = 0._wp
   SIGMA = 0._wp

   !interpolation of the cumulative function Vfunc to get gij
   
   !interpolation Vfunc(x)
   ! call TSPSI (nbins+1,massgrid, Vfunc,YP, SIGMA,IER,SigErr)

   !interpolation Vfunc(log(x))
   call TSPSI (nbins+1,log(massgrid), Vfunc,YP, SIGMA,IER,SigErr)

   ! print*,"YP=",YP

   gij = 0._wp

   ! print*,"eps=",eps
   ! print*,"rhodust=",rhodust


   do j=1,nbins
      ! print*,"rhodust(j)-eps=",rhodust(j)-eps
      if (rhodust(j) > eps) then
         xj = massbins(j)
         hj = massgrid(j+1)-massgrid(j)

         do k=0,kpol
            allocate(ak(k+1))
            ak = mat_coeffs_leg(k+1,:k+1)

            call coeffnorm(k,c)
            term_sum = 0._wp

            do alpha=1,Q
               node = vecnodes(alpha)
               xjalpha = xj + hj*node/2._wp

               !interpolation V(x)
               ! init_func = HPVAL(xjalpha,nbins+1,massgrid, Vfunc,YP,SIGMA, IER)
               
               !interpolation V(log(x))
               init_func = HPVAL(log(xjalpha),nbins+1,log(massgrid), Vfunc,YP,SIGMA, IER)/xjalpha
               

               term_sum = term_sum + vecweights(alpha)*init_func*phi_pol(k,ak,vecnodes(alpha))
            enddo

            gij(j,k+1) = term_sum/c


            deallocate(ak)
         enddo

         !enforce mass conservation after interpolation + L2 projection
         gij(j,1) = rhodust(j)/(massgrid(j+1)-massgrid(j))

      endif
   enddo


end subroutine L2proj_gij_GQ


end module coala_L2proj_legbasis_GQ
