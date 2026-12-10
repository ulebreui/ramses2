module coala_commons
use precision
implicit none

  ! COALA library. Do not touch :)
  real(wp), dimension(:),               allocatable :: massgrid,massbins,massgridk0,massbinsk0,massmeanlog
  real(wp), dimension(:),               allocatable :: vecnodes,vecweights
  real(wp), dimension(:,:),             allocatable :: mat_coeffs_leg
  real(wp), dimension(:,:,:),           allocatable :: tabflux_coag_k0,tabflux_frag_T1_k0,tabflux_frag_T2_k0
  real(wp), dimension(:,:,:,:,:),       allocatable :: tabflux_coag
  real(wp), dimension(:,:,:,:,:,:),     allocatable :: tabintflux_coag

end module coala_commons

