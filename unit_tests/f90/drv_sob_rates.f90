program drv_sob_rates
    use set_kind_module
    use line_mod, only: sob_line_fraction
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, parameter :: nd = 6, nc = 3, np = 3, ns = 2
    real(kind=ldp) :: source(nd), chi(nd), chil(nd), eta(nd), velocity(nd), sigma(nd), radius(nd)
    real(kind=ldp) :: impact(np), weights(nd, np), line_chi(nd, ns), line_eta(nd, ns), correction(nd, ns)
    real(kind=ldp) :: intensity(nd), beta(nd), rate(nd, ns), own_chi(nd, ns), own_eta(nd, ns)
    real(kind=ldp) :: intensity_chi(nd), intensity_eta(nd), continuum(nd, ns), old_rate(nd, ns), old_j(nd)
    real(kind=ldp) :: saved_j(nd), saved_chi(nd), saved_eta(nd), plus_j(nd), minus_j(nd)
    real(kind=ldp) :: field_error, rate_error, chi_error, eta_error, step_chi, step_eta, fraction
    integer :: i, mode, profile
    logical :: finite, old_finite

    do i = 1, nd
        radius(i) = 1.0e5_ldp - (i - 1)*1.0e4_ldp
    end do
    velocity = 3000.0_ldp
    impact = [0.0_ldp, 1.0e4_ldp, 2.0e4_ldp]
    weights = 1.0_ldp/np
    chi = 1.0e-4_ldp
    source = 2.0e-4_ldp
    correction(:, 1) = 1.1_ldp
    correction(:, 2) = 0.9_ldp
    fraction = sob_line_fraction(0.0_ldp, 4.880720084140149e-308_ldp, &
        11.23408979924297_ldp/29.20162681623270_ldp, 0)
    write(*, '(a,es25.16)') 'FRACTION ', fraction
    write(*, '(a,3es25.16)') 'NORMAL ', &
        sob_line_fraction(4.0_ldp, 10.0_ldp, 0.7_ldp, 1), &
        sob_line_fraction(3.0_ldp, 10.0_ldp, 0.7_ldp, 1), &
        sob_line_fraction(0.0_ldp, 1.0e-10_ldp, 0.7_ldp, 1)
    write(*, '(a,es25.16)') 'GROUP_SUM ', fraction + &
        sob_line_fraction(4.880720084140149e-308_ldp, 4.880720084140149e-308_ldp, &
        1.0_ldp - fraction, 0)
    do profile = 1, 3
        sigma = real(1 - profile, kind=ldp)
        do mode = 1, 6
            chil = 1.0e8_ldp
            line_chi(:, 1) = 0.6_ldp*chil
            line_chi(:, 2) = 0.4_ldp*chil
            line_eta(:, 1) = 2.0e4_ldp
            line_eta(:, 2) = 3.0e4_ldp
            if (mode == 2) line_eta = 0.0_ldp
            if (mode == 3) line_eta(:, 1) = 0.0_ldp
            if (mode == 4) then
                chil = 0.0_ldp
                line_chi = 0.0_ldp
            end if
            if (mode == 5) then
                chil = 1.0e-6_ldp
                line_chi(:, 1) = 0.6_ldp*chil
                line_chi(:, 2) = 0.4_ldp*chil
            end if
            if (mode == 6) then
                chil = -1.0e4_ldp
                line_chi(:, 1) = 0.6_ldp*chil
                line_chi(:, 2) = 0.4_ldp*chil
            end if
            eta = sum(line_eta*correction, dim=2)
            call sobjbar_sim(source, chi, chil, eta, velocity, sigma, radius, impact, weights, &
                intensity, beta, rate, own_chi, own_eta, intensity_chi, intensity_eta, continuum, &
                line_chi, line_eta, correction, 1.0_ldp, .false., 0.0_ldp, 0.0_ldp, .true., &
                1, nc, np, nd, ns, 'LINEAR')
            old_rate = rate*line_eta
            old_j = intensity
            old_finite = all(ieee_is_finite(old_rate)) .and. all(ieee_is_finite(old_j))
            call evaluate()
            finite = all(ieee_is_finite(rate)) .and. all(ieee_is_finite(intensity)) .and. &
                all(ieee_is_finite(own_chi)) .and. all(ieee_is_finite(own_eta)) .and. &
                all(ieee_is_finite(intensity_chi)) .and. all(ieee_is_finite(intensity_eta))
            saved_j = intensity
            saved_chi = intensity_chi
            saved_eta = intensity_eta
            field_error = 0.0_ldp
            rate_error = 0.0_ldp
            if (mode == 1) then
                field_error = maxval(abs(intensity - old_j))/maxval(abs(old_j))
                rate_error = maxval(abs(rate - old_rate))/maxval(abs(old_rate))
            end if
            step_chi = 1.0e-4_ldp*max(1.0e5_ldp, maxval(abs(chil)))
            chil = chil + step_chi
            call evaluate()
            plus_j = intensity
            chil = chil - 2.0_ldp*step_chi
            call evaluate()
            minus_j = intensity
            chil = chil + step_chi
            chi_error = maxval(abs((plus_j - minus_j)/(2.0_ldp*step_chi) - saved_chi))/ &
                max(1.0e-30_ldp, maxval(abs(saved_chi)))
            step_eta = 1.0e-4_ldp*max(1.0_ldp, maxval(abs(eta)))
            eta = eta + step_eta
            call evaluate()
            plus_j = intensity
            eta = eta - 2.0_ldp*step_eta
            call evaluate()
            minus_j = intensity
            eta_error = maxval(abs((plus_j - minus_j)/(2.0_ldp*step_eta) - saved_eta))/ &
                max(1.0e-30_ldp, maxval(abs(saved_eta)))
            write(*, '(a,2i3,2l3,4es25.16)') 'CASE ', profile, mode, finite, old_finite, &
                field_error, rate_error, chi_error, eta_error
        end do
    end do
contains
    subroutine evaluate()
        implicit none
        call sobjbar_sim_core(source, chi, chil, eta, velocity, sigma, radius, impact, weights, &
            intensity, beta, rate, own_chi, own_eta, intensity_chi, intensity_eta, continuum, &
            line_chi, line_eta, correction, 1.0_ldp, .false., 0.0_ldp, 0.0_ldp, .true., &
            1, nc, np, nd, ns, 'LINEAR', .true.)
    end subroutine evaluate
end program drv_sob_rates
