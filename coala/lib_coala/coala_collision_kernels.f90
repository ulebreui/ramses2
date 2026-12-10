!***********************************************************************************
! Coala code
! Copyright(C) Maxime Lombart <maxime.lombart@cea.fr>
! and other code contributors
! Licensed under CeCILL 2.1 License, see LICENCE for more information
!***********************************************************************************


!-------------------------------------------
! MODULE: kernel functions
!-------------------------------------------

module coala_collision_kernels
   use precision
   implicit none

contains


!> @brief Compute constant kernel 
!!
!! @param[in]    K0    constant value of the kernel function (used to adapt to code unit)
!! @param[in]    u     mass variable (colliding grain of mass u)
!! @param[in]    v     mass variable (colliding grain of mass v)
!! @return       res   evaluate constant kernel
real(wp) function kconst(K0,u,v) result(res)
   implicit none 
   real(wp), intent(in)  :: K0,u,v

   res = K0
   
end function

!> @brief Compute additive kernel 
!!
!! @param[in]    K0    constant value of the kernel function (used to adapt to code unit)
!! @param[in]    u     mass variable (colliding grain of mass u)
!! @param[in]    v     mass variable (colliding grain of mass v)
!! @return       res   evaluate additive kernel at u and v
real(wp) function kadd(K0,u,v) result(res)
   implicit none 
   real(wp), intent(in)  :: K0,u,v

   res = K0*(u+v)
   
end function

!> @brief Compute multiplicative kernel 
!!
!! @param[in]    K0    constant value of the kernel function (used to adapt to code unit)
!! @param[in]    u     mass variable (colliding grain of mass u)
!! @param[in]    v     mass variable (colliding grain of mass v)
!! @return       res   evaluate multiplicative kernel at u and v
real(wp) function kmul(K0,u,v) result(res)
   implicit none 
   real(wp), intent(in)  :: K0,u,v

   res = K0*u*v
   
end function

!> @brief Compute collision kernel from turbulence motion (see Paruta et al., 2016)
!!
!! @param[in]    K0    constant value of the kernel function (used to adapt to code unit)
!! @param[in]    u     mass variable (colliding grain of mass u)
!! @param[in]    v     mass variable (colliding grain of mass v)
!! @return       res   turbulent collision kernel at u and v
real(wp) function kdv(K0,u,v) result(res)
   implicit none 
   real(wp), intent(in)  :: K0,u,v

   res = K0*(u**(1._wp/3._wp) + v**(1._wp/3._wp))**2
   
end function

!> @brief Compute kernels at u and v
!!
!! @param[in]    kernel    select the collisional kernel function
!! @param[in]    K0        constant value of the kernel function (used to adapt to code unit)
!! @param[in]    u         mass variable (colliding grain of mass u)
!! @param[in]    v         mass variable (colliding grain of mass v)
!! @return       res       evaluate kernel at u and v
real(wp) function func_kernel(kernel,K0,u,v) result(res)
   implicit none 
   integer,  intent(in) :: kernel
   real(wp), intent(in) :: K0,u,v

   select case (kernel) 
   case (0)
      res = kconst(K0,u,v)
   case (1)
      res = kadd(K0,u,v)
   case (2)
      res = kmul(K0,u,v)
   case (3)
      res = kdv(K0,u,v)
   end select
   
end function


end module coala_collision_kernels