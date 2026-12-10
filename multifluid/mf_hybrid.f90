!===============================================================================
!
! Hybrid coagulation/fragmentation solver:
!   - S population : ndust log-spaced bins (Smoluchowski, SHARK-like scheme)
!   - L population : monodisperse, described by rho_L and rho_L*m_L
!
! Index conventions :
!   bins            idust = 0..ndust-1     ->  1..ndust
!   bin edges sdb   0..ndust               ->  1..ndust+1
!   K1, dv_hyb      [0..ndust-1] S-L, [ndust] L-L
!                                          ->  (1..ndust) S-L, (ndust+1) L-L
!   coag_bin = -1 (leak towards L)         ->  logical flag "leak"
!===============================================================================
module coag_hybrid
  use amr_parameters, only: dp
  implicit none
  private

  real(dp), parameter         :: pi = 3.14159265358979323846_dp
  real(dp), parameter, public :: CFL_SAFETY_FACTOR = 0.1_dp  ! max fraction of a bin's mass changed per substep

  public :: solve_coagulation_hybrid
  public :: compute_rates, compute_cfl, update
  public :: compute_fragments, compute_kernel, compute_kernel_hybrid

contains

  !-----------------------------------------------------------------------------
  ! d(rho_dust)/dt from pairwise collisions (+ exchanges with L if hybrid)
  !-----------------------------------------------------------------------------
  subroutine compute_rates(ndust, K0, K1, rho_dust, dv, eta, massmin, mdust,      &
                           v_frag, fragment_dist, binmax_frag_coef, slope_frag, fragmentation, &
                           hybrid, rho_L, rho_L_m_L, dv_hyb, v_frag_hyb,           &
                           drhodt, leak_1, leak_2, exchange_1, exchange_2,         &
                           drho_Ldt, drho_Lm_Ldt)
    integer,  intent(in)  :: ndust
    real(dp), intent(in)  :: K0(ndust,ndust), K1(ndust+1)
    real(dp), intent(in)  :: rho_dust(ndust), dv(ndust,ndust), v_frag(ndust,ndust)
    real(dp), intent(in)  :: eta, massmin, mdust(ndust)
    real(dp), intent(in)  :: fragment_dist(ndust,ndust)
    real(dp), intent(in)  :: binmax_frag_coef, slope_frag
    logical,  intent(in)  :: fragmentation, hybrid
    real(dp), intent(in)  :: rho_L, rho_L_m_L, dv_hyb(ndust+1), v_frag_hyb(ndust+1)
    real(dp), intent(out) :: drhodt(ndust)
    real(dp), intent(out) :: leak_1, leak_2, exchange_1, exchange_2
    real(dp), intent(out) :: drho_Ldt, drho_Lm_Ldt

    integer  :: idust, jdust, coag_bin, frag_bin
    real(dp) :: collision_rate, pfrag, pcoag, x
    real(dp) :: combined_mass, biggest_fragment, rbin, log_eta
    real(dp) :: m_L, fraction_frag, rate_LL
    real(dp) :: psi_frag, q, m_f, m_maxS, m_frag_L
    logical  :: leak

    drhodt      = 0.0_dp
    leak_1      = 0.0_dp
    leak_2      = 0.0_dp
    exchange_1  = 0.0_dp
    exchange_2  = 0.0_dp
    drho_Ldt    = 0.0_dp
    drho_Lm_Ldt = 0.0_dp

    m_L     = rho_L_m_L / rho_L
    log_eta = log10(eta)

    !--- S-S collisions -------------------------------------------------------
    do idust = 1, ndust
       do jdust = 1, idust
          collision_rate = K0(idust,jdust) * dv(idust,jdust)            &
                         * rho_dust(idust) * rho_dust(jdust)            &
                         / (mdust(jdust) * mdust(idust))
          if (idust == jdust) collision_rate = 0.5_dp * collision_rate

          pfrag = 0.0_dp
          pcoag = 1.0_dp
          if (fragmentation) then
             x     = 1.5_dp * (v_frag(idust,jdust) / dv(idust,jdust))**2
             pfrag = (x + 1.0_dp) * exp(-x)
             if (pfrag < 1.0e-10_dp) pfrag = 0.0_dp
             pcoag = 1.0_dp - pfrag
             !if (hybrid) pfrag = 0.0_dp      ! as in Python (pcoag is NOT reset to 1)
          end if

          combined_mass    = mdust(idust) + mdust(jdust)
          biggest_fragment = binmax_frag_coef * combined_mass

          ! Target bin of the coagulation product (kept real to avoid int overflow)
          rbin = real(floor(log10(combined_mass / massmin) / log_eta), dp)
          leak = .false.
          if (hybrid .and. rbin > real(ndust-1, dp)) then
             leak     = .true.
             coag_bin = 0
          else
             coag_bin = int(max(min(rbin, real(ndust-1, dp)), 0.0_dp)) + 1
          end if

          ! Bin of the largest fragment
          rbin     = real(floor(log10(biggest_fragment / massmin) / log_eta), dp)
          frag_bin = int(max(min(rbin, real(ndust-1, dp)), 0.0_dp)) + 1

          ! Losses from i and j
          drhodt(idust) = drhodt(idust) - collision_rate * (pcoag + pfrag) * mdust(idust)
          drhodt(jdust) = drhodt(jdust) - collision_rate * (pcoag + pfrag) * mdust(jdust)

          ! Coagulation gain (or leak towards L)
          if (.not. leak) then
             drhodt(coag_bin) = drhodt(coag_bin) + collision_rate * pcoag * combined_mass
          else
             leak_1 = leak_1 + collision_rate * pcoag * combined_mass
             leak_2 = leak_2 + collision_rate * pcoag * combined_mass**2
          end if

          ! Fragmentation gain
          if (pfrag > 0.0_dp) then
             drhodt(:) = drhodt(:) + pfrag * fragment_dist(:,frag_bin) * combined_mass * collision_rate
          end if
       end do
    end do

    !--- Hybrid part: S-L and L-L ---------------------------------------------
    if (hybrid) then
       do idust = 1, ndust
          collision_rate = K1(idust) * dv_hyb(idust)                     &
                         * rho_dust(idust) * rho_L / (m_L * mdust(idust))
          if (fragmentation) then
             x     = 1.5_dp * (v_frag_hyb(idust) / dv_hyb(idust))**2
             pcoag = 1.0_dp - (x + 1.0_dp) * exp(-x)   ! S+L fragmentation dropped -> rest bounces
             if (pcoag > 1.0_dp - 1.0e-10_dp) pcoag = 1.0_dp
             collision_rate = collision_rate * pcoag
          end if
          drhodt(idust) = drhodt(idust) - collision_rate * mdust(idust)
          exchange_1    = exchange_1 + collision_rate * mdust(idust)
          exchange_2    = exchange_2 + collision_rate * (mdust(idust)**2 + 2.0_dp*mdust(idust)*m_L)
       end do
       drho_Ldt    = leak_1 + exchange_1
       drho_Lm_Ldt = leak_2 + exchange_2

       x     = 1.5_dp * (v_frag_hyb(ndust+1) / dv_hyb(ndust+1))**2       
       pfrag = (x + 1.0_dp) * exp(-x)
       if (.not. fragmentation) pfrag = 0.0_dp
       pcoag = 1.0_dp - pfrag

       fraction_frag = 1.0_dp
       psi_frag      = 1.0_dp
       rate_LL       = K1(ndust+1) * dv_hyb(ndust+1)
       if (pfrag > 0.0_dp) then
          ! Fraction f of the fragment mass below m_max,S (goes to S); 1-f stays in L
          q      = 4.0_dp + slope_frag
          m_f    = 2.0_dp * binmax_frag_coef * m_L
          m_maxS = massmin * eta**ndust
          if (m_f > m_maxS) then
             fraction_frag = (m_maxS**(q/3.0_dp) - massmin**(q/3.0_dp)) &
                           / (m_f**(q/3.0_dp)    - massmin**(q/3.0_dp))
             ! Mass-weighted mean mass of the fragments kept in L
             m_frag_L = q/(q + 3.0_dp) * (m_f**((q + 3.0_dp)/3.0_dp) - m_maxS**((q + 3.0_dp)/3.0_dp)) &
                                       / (m_f**(q/3.0_dp)            - m_maxS**(q/3.0_dp))
             psi_frag = 1.0_dp - (1.0_dp - fraction_frag) * m_frag_L / m_L
          end if
          rbin     = real(floor(log10(binmax_frag_coef * 2.0_dp * m_L / massmin) / log_eta), dp)
          frag_bin = int(max(min(rbin, real(ndust-1, dp)), 0.0_dp)) + 1
          drhodt(:) = drhodt(:) + fraction_frag * pfrag * fragment_dist(:,frag_bin) &
                                * rho_L**2 / m_L * rate_LL
          drho_Ldt  = drho_Ldt  - fraction_frag * pfrag * rho_L**2 / m_L * rate_LL
       end if
       drho_Lm_Ldt = drho_Lm_Ldt + rho_L**2 * rate_LL * (pcoag - pfrag * psi_frag)
    end if

  end subroutine compute_rates

  !-----------------------------------------------------------------------------
  ! Largest timestep keeping every density change under CFL_SAFETY_FACTOR
  !-----------------------------------------------------------------------------
  function compute_cfl(dtlim, ndust, rho_dust, drhodt, rho_L, rho_L_m_L, &
                       drho_Ldt, drho_Lm_Ldt, hybrid) result(dt_growth)
    integer,  intent(in) :: ndust
    real(dp), intent(in) :: dtlim, rho_dust(ndust), drhodt(ndust)
    real(dp), intent(in) :: rho_L, rho_L_m_L, drho_Ldt, drho_Lm_Ldt
    logical,  intent(in) :: hybrid
    real(dp) :: dt_growth
    integer  :: idust

    dt_growth = dtlim
    do idust = 1, ndust
       if (drhodt(idust) < 0.0_dp) &
          dt_growth = min(CFL_SAFETY_FACTOR * rho_dust(idust) / (-drhodt(idust)), dt_growth)
    end do
    if (hybrid) then
       if (drho_Ldt < 0.0_dp) &
          dt_growth = min(CFL_SAFETY_FACTOR * rho_L / (-drho_Ldt), dt_growth)
       if (drho_Lm_Ldt < 0.0_dp) &
          dt_growth = min(CFL_SAFETY_FACTOR * rho_L_m_L / (-drho_Lm_Ldt), dt_growth)
    end if
  end function compute_cfl

  !-----------------------------------------------------------------------------
  ! Explicit Euler step, densities floored at smalleps
  !-----------------------------------------------------------------------------
  subroutine update(dt_growth, ndust, rho_dust, rho_L, rho_L_m_L, hybrid, drhodt, &
                    drho_Ldt, drho_Lm_Ldt, time, smalleps, eta, massmin)
    integer,  intent(in)    :: ndust
    real(dp), intent(in)    :: dt_growth, drhodt(ndust), drho_Ldt, drho_Lm_Ldt
    real(dp), intent(in)    :: smalleps, eta, massmin
    logical,  intent(in)    :: hybrid
    real(dp), intent(inout) :: rho_dust(ndust), rho_L, rho_L_m_L, time
    real(dp) :: massmax

    massmax  = massmin * eta**ndust
    rho_dust = max(rho_dust + dt_growth * drhodt, smalleps)
    if (hybrid) then
       rho_L     = max(rho_L     + dt_growth * drho_Ldt,    smalleps)
       rho_L_m_L = max(rho_L_m_L + dt_growth * drho_Lm_Ldt, smalleps * massmax)
    end if
    time = time + dt_growth
  end subroutine update

  !-----------------------------------------------------------------------------
  ! alpha(i,k): fraction of fragmented mass (collision landing in bin k)
  ! ending up in bin i, for n(s) ~ s^slope_frag.
  ! Column-major: alpha(:,k) is contiguous, which is how it is used.
  !-----------------------------------------------------------------------------
  subroutine compute_fragments(ndust, slope_frag, sdb, alpha)
    integer,  intent(in)  :: ndust
    real(dp), intent(in)  :: slope_frag, sdb(ndust+1)
    real(dp), intent(out) :: alpha(ndust,ndust)
    integer  :: idust, kdust
    real(dp) :: p

    alpha = 0.0_dp
    p     = 4.0_dp + slope_frag
    do kdust = 1, ndust
       do idust = 1, kdust
          if (slope_frag /= -4.0_dp) then
             alpha(idust,kdust) = (sdb(idust+1)**p - sdb(idust)**p) &
                                / (sdb(kdust+1)**p - sdb(1)**p)
          else
             ! Same as Python (0-based kdust -> kdust-1 here)
             if (kdust == 1) then
                alpha(idust,kdust) = 1.0_dp
             else
                alpha(idust,kdust) = 1.0_dp / real(kdust-1, dp)
             end if
          end if
       end do
    end do
  end subroutine compute_fragments

  !-----------------------------------------------------------------------------
  ! Geometric kernels
  !-----------------------------------------------------------------------------
  subroutine compute_kernel(ndust, sdust, K0)
    integer,  intent(in)  :: ndust
    real(dp), intent(in)  :: sdust(ndust)
    real(dp), intent(out) :: K0(ndust,ndust)
    integer :: idust, jdust
    do jdust = 1, ndust
       do idust = 1, ndust
          K0(idust,jdust) = pi * (sdust(idust) + sdust(jdust))**2
       end do
    end do
  end subroutine compute_kernel

  subroutine compute_kernel_hybrid(ndust, sdust, s_L, K1)
    integer,  intent(in)  :: ndust
    real(dp), intent(in)  :: sdust(ndust), s_L
    real(dp), intent(out) :: K1(ndust+1)
    integer :: idust
    do idust = 1, ndust
       K1(idust) = pi * (sdust(idust) + s_L)**2
    end do
    K1(ndust+1) = 4.0_dp * pi * s_L**2
  end subroutine compute_kernel_hybrid

  !-----------------------------------------------------------------------------
  ! Driver: evolve rho_dust (and rho_L, rho_L_m_L if hybrid) over dt
  ! with CFL-limited explicit Euler substeps.
  !
  ! In/out : rho_dust, rho_L, rho_L_m_L      Out : m_L, s_L (and optionally nsub)
  !-----------------------------------------------------------------------------
  subroutine solve_coagulation_hybrid(dt, ndust, rho_dust, dv, v_frag,            &
                                      rhograin, smin, smax, fragmentation,       &
                                      slope_frag, binmax_frag_coef, smallr,      &
                                      hybrid, rho_L, rho_L_m_L, v_frag_hyb,      &
                                      dv_hyb, m_L, s_L, nsub)
    integer,  intent(in)    :: ndust
    real(dp), intent(in)    :: dt
    real(dp), intent(inout) :: rho_dust(ndust)
    real(dp), intent(in)    :: dv(ndust,ndust), v_frag(ndust,ndust)
    real(dp), intent(in)    :: rhograin, smin, smax
    logical,  intent(in)    :: fragmentation, hybrid
    real(dp), intent(in)    :: slope_frag, binmax_frag_coef, smallr
    real(dp), intent(inout) :: rho_L, rho_L_m_L
    real(dp), intent(in)    :: v_frag_hyb(ndust+1), dv_hyb(ndust+1)
    real(dp), intent(out)   :: m_L, s_L
    integer,  intent(out), optional :: nsub

    real(dp) :: sdb(ndust+1), sdust(ndust), mdust(ndust)
    real(dp) :: K0(ndust,ndust), K1(ndust+1), fragment_dist(ndust,ndust)
    real(dp) :: drhodt(ndust)
    real(dp) :: leak_1, leak_2, exchange_1, exchange_2, drho_Ldt, drho_Lm_Ldt
    real(dp) :: time, dt_growth, massmin, zeta, eta, lsmin, dls, vol_fac
    integer  :: i, isub

    ! Bin edges (np.logspace) and centres
    lsmin = log10(smin)
    dls   = (log10(smax) - lsmin) / real(ndust, dp)
    do i = 1, ndust+1
       sdb(i) = 10.0_dp**(lsmin + real(i-1, dp) * dls)
    end do
    sdust = sqrt(sdb(2:ndust+1) * sdb(1:ndust))

    vol_fac = 4.0_dp / 3.0_dp * pi * rhograin
    massmin = vol_fac * smin**3
    mdust   = vol_fac * sdust**3

    zeta = (smax / smin)**(1.0_dp / real(ndust, dp))
    eta  = zeta**3

    m_L = rho_L_m_L / rho_L
    s_L = (m_L / vol_fac)**(1.0_dp / 3.0_dp)

    call compute_kernel(ndust, sdust, K0)
    call compute_fragments(ndust, slope_frag, sdb, fragment_dist)

    time = 0.0_dp
    isub = 0
    do while (time < dt)
       call compute_kernel_hybrid(ndust, sdust, s_L, K1)
       call compute_rates(ndust, K0, K1, rho_dust, dv, eta, massmin, mdust,      &
                          v_frag, fragment_dist, binmax_frag_coef,slope_frag, fragmentation, &
                          hybrid, rho_L, rho_L_m_L, dv_hyb, v_frag_hyb,           &
                          drhodt, leak_1, leak_2, exchange_1, exchange_2,         &
                          drho_Ldt, drho_Lm_Ldt)
       dt_growth = compute_cfl(dt - time, ndust, rho_dust, drhodt, rho_L, rho_L_m_L, &
                               drho_Ldt, drho_Lm_Ldt, hybrid)
       call update(dt_growth, ndust, rho_dust, rho_L, rho_L_m_L, hybrid, drhodt, &
                   drho_Ldt, drho_Lm_Ldt, time, smallr, eta, massmin)
       m_L  = rho_L_m_L / rho_L
       s_L  = (m_L / vol_fac)**(1.0_dp / 3.0_dp)
       isub = isub + 1
    end do

    if (present(nsub)) nsub = isub
  end subroutine solve_coagulation_hybrid

end module coag_hybrid