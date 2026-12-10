!===============================================================================
! 0D test of the hybrid solver (multifluid/mf_hybrid.f90, module coag_hybrid)
! Same setup and output format as chimera/test_coag_hybrid.f90, with the
! v_frag_hyb array of the RAMSES_ISM version: compare with
!   python3 compare_fortran_python.py --fortran-output hybrid_0d_output.txt \
!           --chimera chimera_new.py
! Build ramses2 first (mf_hybrid.o, amr_parameters.o and .mod files in ../../bin).
!===============================================================================
program hybrid_0d
  use amr_parameters, only: dp
  use coag_hybrid
  implicit none
  integer, parameter :: nd = 20
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp) :: rho_dust(nd), dv(nd,nd), v_frag(nd,nd), dv_hyb(nd+1), v_frag_hyb(nd+1)
  real(dp) :: rhograin, rho_L, rho_L_m_L, m_L, s_L, sL0
  integer  :: i, ifrag, nsub
  logical  :: frag

  rhograin = 2.3_dp
  do ifrag = 1, 2
     frag       = (ifrag == 1)
     rho_dust   = 1.0e-20_dp / nd
     dv         = 50.0_dp
     v_frag     = 100.0_dp
     dv_hyb     = 50.0_dp
     v_frag_hyb = 100.0_dp
     sL0        = 2.0e-2_dp
     rho_L      = 1.0e-22_dp
     rho_L_m_L  = rho_L * 4.0_dp/3.0_dp*pi*rhograin*sL0**3

     call solve_coagulation_hybrid(1.0e14_dp, nd, rho_dust, dv, v_frag,          &
                                   rhograin, 5.0e-7_dp, 1.0e-2_dp, frag,         &
                                   -3.5_dp, 0.1_dp, 1.0e-40_dp,                  &
                                   .true., rho_L, rho_L_m_L, v_frag_hyb, dv_hyb, &
                                   m_L, s_L, nsub)

     write(*,'(a,l1,a,i0)') 'fragmentation = ', frag, '   substeps = ', nsub
     do i = 1, nd
        write(*,'(i4,1x,es17.10)') i, rho_dust(i)
     end do
     write(*,'(a,es17.10)') 'rho_L     ', rho_L
     write(*,'(a,es17.10)') 'rho_L_m_L ', rho_L_m_L
     write(*,'(a,es17.10)') 's_L       ', s_L
     write(*,'(a,es17.10)') 'total     ', sum(rho_dust) + rho_L
     write(*,*)
  end do
end program hybrid_0d
