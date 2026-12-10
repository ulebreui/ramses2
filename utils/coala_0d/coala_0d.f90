program coala_0d
  !---------------------------------------------------------
  ! 0D reference for the RAMSES II COALA driver test
  ! (utils/py/check_coala_mf.py). Calls the COALA library
  ! directly (no RAMSES code): builds the coagulation table
  ! from the mass grid and K0 given in the input file, then
  ! integrates coala_coag_k0 over the given time steps with
  ! the given relative velocities.
  !
  ! Input  (coala_0d_input.txt, written by check_coala_mf.py):
  !   nbins Q kernel
  !   K0 eps_rhodust
  !   massgrid(1:nbins+1)
  !   massbins(1:nbins)
  !   rhodust(1:nbins)            initial dust densities
  !   dv(i,j), one line per i     relative velocities
  !   ndt                         number of time steps
  !   dt(k) iout(k), k=1..ndt     time step, 1 if an output follows
  ! Output (coala_0d_output.txt): one line per output, rhodust(1:nbins)
  !
  ! Build (from ramses2/utils/coala_0d, after make ... COALA=1 in bin/):
  !   gfortran -O2 -I../../bin coala_0d.f90 <library objects> -o coala_0d
  ! (see the Makefile in this folder)
  !---------------------------------------------------------
  use precision, only: wp
  use coala_GQLeg_nodes_weights, only: GQLeg_nodes_weights_compute
  use coala_polynomials_legendre, only: compute_mat_coeffs
  use coala_generate_tabflux_tabintflux, only: compute_coagtabflux_GQ_fixed_k0
  use coala_interface, only: coala_coag_k0
  implicit none
  integer::nbins,Q,kernel,ndt,k,i,iout
  integer,parameter::kpol=0
  real(wp)::K0,eps_rhodust,dt
  real(wp),allocatable::massgrid(:),massbins(:),rho(:),rhonew(:),dv(:,:)
  real(wp),allocatable::vecnodes(:),vecweights(:),mat_coeffs_leg(:,:),tabflux(:,:,:)

  open(10,file='coala_0d_input.txt',status='old')
  read(10,*)nbins,Q,kernel
  read(10,*)K0,eps_rhodust
  allocate(massgrid(nbins+1),massbins(nbins),rho(nbins),rhonew(nbins),dv(nbins,nbins))
  read(10,*)massgrid
  read(10,*)massbins
  read(10,*)rho
  do i=1,nbins
     read(10,*)dv(i,1:nbins)
  end do

  allocate(vecnodes(Q),vecweights(Q),mat_coeffs_leg(kpol+1,kpol+1),tabflux(nbins,nbins,nbins))
  call GQLeg_nodes_weights_compute(Q,vecnodes,vecweights)
  call compute_mat_coeffs(kpol,mat_coeffs_leg)
  call compute_coagtabflux_GQ_fixed_k0(kernel,K0,Q,vecnodes,vecweights,nbins,kpol,massgrid,mat_coeffs_leg,tabflux)

  open(11,file='coala_0d_output.txt',status='replace')
  read(10,*)ndt
  do k=1,ndt
     read(10,*)dt,iout
     call coala_coag_k0(eps_rhodust,nbins,massgrid,massbins,tabflux,rho,dv,dt,rhonew)
     rho=rhonew
     if(iout==1)write(11,'(1000ES24.16)')rho
  end do
  close(10)
  close(11)

end program coala_0d
