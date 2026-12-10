!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!--------------------------------------
! MODULE: initiate mass grid
!--------------------------------------
module coala_init_grid  
   implicit none

contains


!-------------------------------------------
!+
!  generate massgrid and massbins in wp precision
!  from smax, smin, rhograin
!+
!-------------------------------------------
subroutine compute_init_grid(nbins,smax,smin,rhograin,unit_m,massgrid,massbins)
   use precision
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: smax,smin,rhograin,unit_m
   real(wp), intent(out) :: massgrid(nbins+1),massbins(nbins)  

   integer  :: j
   real(wp) :: r,pi,massmax,massmin

   pi = 4._wp*atan(1._wp)
   massmax = 4._wp*pi*rhograin*smax**3/3._wp/unit_m
   massmin = 4._wp*pi*rhograin*smin**3/3._wp/unit_m

   r=(massmax/massmin)**(1._wp/real(nbins,wp))
   
   !j==1
   massgrid(1) = massmin
   
   do j=2,nbins+1
      massgrid(j) = r*massgrid(j-1)
   enddo
   
   do j=1,nbins
      massbins(j) = 0.5_wp*(massgrid(j+1)+massgrid(j))
   enddo
      

end subroutine compute_init_grid


!-------------------------------------------
!+
!  generate massgrid and massbins in wp precision
!  from massmin, massmax
!+
!-------------------------------------------
subroutine compute_init_grid_test(nbins,massmax,massmin,massgrid,massbins)
   use precision
   implicit none
   integer,  intent(in)  :: nbins
   real(wp), intent(in)  :: massmax,massmin
   real(wp), intent(out) :: massgrid(nbins+1),massbins(nbins)  

   integer  :: j
   real(wp) :: r


   r=(massmax/massmin)**(1._wp/real(nbins,wp))
   
   !j==1
   massgrid(1) = massmin
   
   do j=2,nbins+1
      massgrid(j) = r*massgrid(j-1)
   enddo
   
   do j=1,nbins
      massbins(j) = 0.5_wp*(massgrid(j+1)+massgrid(j))
   enddo
      

end subroutine compute_init_grid_test


end module coala_init_grid

