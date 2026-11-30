! SPDX-License-Identifier: MIT
program test_location_scale_nonfinite
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, &
        ieee_negative_inf, ieee_quiet_nan, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_rayleigh, only : rayleigh_pdf, rayleigh_logpdf
    use scifort_kstwobign, only : kstwobign_pdf, kstwobign_logpdf
    use scifort_arcsine, only : arcsine_isf, arcsine_ppf, arcsine_cdf
    use test_checks, only : check_true, check_close
    implicit none
    real(dp) :: posinf, neginf, nan, q, x
    integer :: failures

    failures = 0
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    call check_true('rayleigh density positive infinity', &
        rayleigh_pdf(posinf) == 0.0_dp, failures)
    call check_true('rayleigh log density positive infinity', &
        rayleigh_logpdf(posinf) == neginf, failures)
    call check_true('kolmogorov density positive infinity', &
        kstwobign_pdf(posinf) == 0.0_dp, failures)
    call check_true('kolmogorov log density positive infinity', &
        kstwobign_logpdf(posinf) == neginf, failures)
    call check_true('rayleigh negative infinity', rayleigh_logpdf(neginf) == neginf, failures)
    call check_true('kolmogorov negative infinity', kstwobign_logpdf(neginf) == neginf, failures)
    call check_true('rayleigh NaN retained', ieee_is_nan(rayleigh_logpdf(nan)), failures)
    call check_true('kolmogorov NaN retained', ieee_is_nan(kstwobign_pdf(nan)), failures)
    call check_true('rayleigh invalid scale precedes endpoint', &
        ieee_is_nan(rayleigh_logpdf(posinf, scale=-1.0_dp)), failures)
    call check_true('kolmogorov invalid scale precedes endpoint', &
        ieee_is_nan(kstwobign_pdf(posinf, scale=-1.0_dp)), failures)
    call check_true('rayleigh standardized overflow', &
        rayleigh_logpdf(huge(1.0_dp), scale=0.5_dp) == neginf, failures)
    call check_true('kolmogorov standardized overflow', &
        kstwobign_pdf(huge(1.0_dp), scale=0.5_dp) == 0.0_dp, failures)
    call check_close('rayleigh ordinary log density', rayleigh_logpdf(1.0_dp), &
        -0.5_dp, 0.0_dp, 1.0e-15_dp, failures)
    q = 1.0_dp - 1.0e-8_dp
    x = arcsine_isf(q)
    call check_true('arcsine complementary quantile identity', &
        x == arcsine_ppf(1.0_dp-q), failures)
    call check_true('arcsine near-one ISF stays above support endpoint', x > 0.0_dp, failures)
    call check_close('arcsine lower-tail complement round trip', arcsine_cdf(x), &
        1.0_dp-q, 0.0_dp, 2.0e-15_dp, failures)
    if (failures /= 0) error stop 1
    print '(a)', 'location-scale nonfinite regressions: PASS'
end program test_location_scale_nonfinite
