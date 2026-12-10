module coala_parameters
  use precision 
  implicit none

  integer  :: order_growth = 0  ! Order of the DG polynomials (order of scheme - 1)
  integer  :: Q_intGQ      = 5 ! Nombre de points pour Gauss quadrature
  real(wp) :: coeff_CFL    = 3e-1_wp ! CFL coefficient for coala DG scheme time solver
  real(wp) :: eps_gij      = 1e-30_wp !  value threshold for g function in coag/frag equation


  real(wp) :: K0 = 1.0d0
  integer  :: kernel=3

  real(wp) :: frac_mass_fragments = 0.1       !mass fraction of  mass of colliding grains represented by fragments, m_frag = frac_mass_fragments*(y+z)
  real(wp) :: beta_frag           = -11.0/6.0 !power law of MRN in mass

end module
