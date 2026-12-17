subroutine condinit(r,g,x,q,dx,nn)
  use amr_parameters, only: ndim,nvector,flen
  use amr_commons, only: run_t,global_t
  use hydro_parameters, only: nvar
  use input_hydro_condinit_module, only: region_condinit
  implicit none
  type(run_t) :: r
  type(global_t) :: g
  integer :: nn
  real(kind=8) :: x(nvector,ndim),q(nvector,nvar),dx
  logical, save :: initialized=.false.
  real(kind=8), save :: velocity_gradient(2)=0d0
  integer, parameter :: outer_region(2)=[2,7]
  character(len=flen) :: input_file
  integer :: unit,ios,clump,region,cell
  real(kind=8) :: centre(3),offset(3),radius_squared
  namelist /contraction_ic/ velocity_gradient

  ! A missing group leaves the ordinary region initial conditions intact.
  if (.not.initialized) then
     call get_command_argument(1,input_file,status=ios)
     if (ios/=0) error stop 'Supply the contraction test namelist as argument 1'
     open(newunit=unit,file=trim(input_file),status='old',action='read',iostat=ios)
     if (ios/=0) error stop 'Cannot open the contraction test namelist'
     read(unit,nml=contraction_ic,iostat=ios)
     close(unit)
     if (ios>0) error stop 'Invalid CONTRACTION_IC namelist'
     initialized=.true.
  endif

  call region_condinit(r,g,x,q,dx,nn)
  if (all(velocity_gradient==0d0)) return

  ! The test uses an ambient region and five nested spheres for each clump.
  do clump=1,2
     region=outer_region(clump)
     centre=[r%x_center(region),r%y_center(region),r%z_center(region)]
     radius_squared=(0.5d0*r%length_x(region))**2
     do cell=1,nn
        offset=x(cell,1:3)-centre
        if (sum(offset**2)<radius_squared)q(cell,2:4)=velocity_gradient(clump)*offset
     end do
  end do
end subroutine condinit
