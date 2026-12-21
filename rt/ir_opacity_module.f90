module ir_opacity_module
  ! Grey Planck and Rosseland mean opacities of the IR group, from the table of
  ! Vaytet et al. (2013, A&A 557, A90): dust (Semenov et al. 2003, Draine 2003)
  ! below 1500 K, molecular gas (Ferguson et al. 2005) up to 3200 K, atomic gas
  ! (Badnell et al. 2005) above. Used with rt_use_vaytet_opacities=.true.
  ! The table is read once per process at start-up and is read-only afterwards.
  !-------------------------------------------------------------------------
  implicit none
  private
  public load_ir_opacities, ir_planck_opacity, ir_rosseland_opacity

  integer::nx=0, ny=0, nz=0                   ! Points in density, gas and radiation temperature
  real(kind=8)::dx, dy, dz                    ! Steps in log10 rho, log10 T, log10 T_rad
  real(kind=8),allocatable,dimension(:)::x, y, z    ! log10 rho [g cm-3], log10 T, log10 T_rad [K]
  real(kind=8),allocatable,dimension(:,:,:)::planck, rosseland ! log10 kappa [cm2 g-1]

contains
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
subroutine load_ir_opacities(filename, verbose, ok)
  ! Read the table of grey Planck and Rosseland mean opacities from filename
  ! (Fortran unformatted: header, the three axes, then the Planck and the
  ! Rosseland means, log10 kappa on nx*ny*nz points). ok is .false. on error.
  !-------------------------------------------------------------------------
  character(len=*),intent(in)::filename
  logical,intent(in)::verbose
  logical,intent(out)::ok
  !-------------------------------------------------------------------------
  integer::ilun, ios
  real(kind=8),dimension(6)::bounds
  !-------------------------------------------------------------------------
  ok=.false.
  if(allocated(x))deallocate(x, y, z, planck, rosseland)
  open(newunit=ilun, file=trim(filename), form='unformatted', status='old', &
       & action='read', iostat=ios)
  if(ios/=0)then
     write(*,*)'Error: cannot open the IR opacity table '//trim(filename)
     return
  endif
  read(ilun, iostat=ios) nx, ny, nz, dx, dy, dz, bounds
  if(ios==0 .and. min(nx, ny, nz)<2) ios=1
  if(ios==0)then
     allocate(x(nx), y(ny), z(nz), planck(nx,ny,nz), rosseland(nx,ny,nz))
     read(ilun, iostat=ios) x
  endif
  if(ios==0) read(ilun, iostat=ios) y
  if(ios==0) read(ilun, iostat=ios) z
  if(ios==0) read(ilun, iostat=ios) planck
  if(ios==0) read(ilun, iostat=ios) rosseland
  close(ilun)
  if(ios/=0)then
     write(*,*)'Error: cannot read the IR opacity table '//trim(filename)
     return
  endif
  ok=.true.
  if(verbose)then
     write(*,'(" IR opacities: Vaytet et al. 2013, A&A, 557, A90 (dust, molecular and atomic gas)")')
     write(*,'(" IR opacities: read ",A,": ",I0," x ",I0," x ",I0," points")') &
          & trim(filename), nx, ny, nz
     write(*,'(" IR opacities: log10 rho [g/cm3] from ",F7.2," to ",F7.2,", log10 T [K] from ",F7.2," to ",F7.2)') &
          & x(1), x(nx), y(1), y(ny)
  endif
end subroutine load_ir_opacities
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
function ir_planck_opacity(rho, T)
  ! Planck mean opacity [cm2 g-1] at density rho [g cm-3] and temperature T [K]
  ! (gas and radiation temperatures both set to T)
  !-------------------------------------------------------------------------
  real(kind=8),intent(in)::rho, T
  real(kind=8)::ir_planck_opacity
  !-------------------------------------------------------------------------
  ir_planck_opacity = lookup(planck, rho, T)
end function ir_planck_opacity
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
function ir_rosseland_opacity(rho, T)
  ! Rosseland mean opacity [cm2 g-1] at density rho [g cm-3] and temperature T [K]
  ! (gas and radiation temperatures both set to T)
  !-------------------------------------------------------------------------
  real(kind=8),intent(in)::rho, T
  real(kind=8)::ir_rosseland_opacity
  !-------------------------------------------------------------------------
  ir_rosseland_opacity = lookup(rosseland, rho, T)
end function ir_rosseland_opacity
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
function lookup(table, rho, T)
  ! Trilinear interpolation of log10 kappa in (log10 rho, log10 T, log10 T),
  ! extrapolated linearly from the edge cells outside the table
  !-------------------------------------------------------------------------
  real(kind=8),dimension(:,:,:),intent(in)::table
  real(kind=8),intent(in)::rho, T
  real(kind=8)::lookup
  !-------------------------------------------------------------------------
  integer::i, j, k
  real(kind=8)::lx, ly, fx, fy, fz, c00, c10, c01, c11, c0, c1
  !-------------------------------------------------------------------------
  lx = log10(rho)
  ly = log10(T)
  ! Lower corner of the table cell, in [1, n-1]
  i = min(max(floor((lx-x(1))/dx)+1, 1), nx-1)
  j = min(max(floor((ly-y(1))/dy)+1, 1), ny-1)
  k = min(max(floor((ly-z(1))/dz)+1, 1), nz-1)
  fx = (lx-x(i)) / (x(i+1)-x(i))
  fy = (ly-y(j)) / (y(j+1)-y(j))
  fz = (ly-z(k)) / (z(k+1)-z(k))
  c00 = table(i,j  ,k  )*(1d0-fx) + table(i+1,j  ,k  )*fx
  c10 = table(i,j+1,k  )*(1d0-fx) + table(i+1,j+1,k  )*fx
  c01 = table(i,j  ,k+1)*(1d0-fx) + table(i+1,j  ,k+1)*fx
  c11 = table(i,j+1,k+1)*(1d0-fx) + table(i+1,j+1,k+1)*fx
  c0 = c00*(1d0-fy) + c10*fy
  c1 = c01*(1d0-fy) + c11*fy
  lookup = 10d0**(c0*(1d0-fz) + c1*fz)
end function lookup
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
end module ir_opacity_module
