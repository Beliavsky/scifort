! SPDX-License-Identifier: MIT
program test_discrete_nonfinite
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_betanbinom, only : betanbinom_cdf, betanbinom_sf, &
        betanbinom_logcdf, betanbinom_logsf
    use scifort_yulesimon, only : yulesimon_cdf, yulesimon_sf, yulesimon_logcdf, yulesimon_logsf
    use scifort_zipfian, only : zipfian_cdf, zipfian_sf, zipfian_logcdf, zipfian_logsf
    use scifort_skellam, only : skellam_cdf, skellam_sf, skellam_logcdf, skellam_logsf
    use test_checks, only : check_close, check_true
    implicit none
    real(dp) :: nan, posinf, neginf, large, x(5), lower(5), upper(5)
    integer :: failures
    failures=0
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    posinf=ieee_value(0.0_dp,ieee_positive_inf)
    neginf=ieee_value(0.0_dp,ieee_negative_inf)
    large=2.0_dp*real(huge(0),dp)
    x=[neginf,-0.25_dp,0.0_dp,1.75_dp,posinf]
    lower=betanbinom_cdf(x,3.0_dp,2.0_dp,4.0_dp)
    upper=betanbinom_sf(x,3.0_dp,2.0_dp,4.0_dp)
    call check_close('negative infinity CDF',lower(1),0.0_dp,0.0_dp,0.0_dp,failures)
    call check_close('negative fraction CDF',lower(2),0.0_dp,0.0_dp,0.0_dp,failures)
    call check_close('mass at zero CDF',lower(3),1.0_dp/14.0_dp,2e-15_dp,2e-14_dp,failures)
    call check_close('floor to one CDF',lower(4),1.0_dp/6.0_dp,2e-15_dp,2e-14_dp,failures)
    call check_close('positive infinity CDF',lower(5),1.0_dp,0.0_dp,0.0_dp,failures)
    call check_true('CDF/SF complements',all(abs(lower+upper-1.0_dp)<2e-15_dp),failures)
    call check_true('NaN CDF',ieee_is_nan(betanbinom_cdf(nan,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_true('NaN SF',ieee_is_nan(betanbinom_sf(nan,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_true('NaN logCDF',ieee_is_nan(betanbinom_logcdf(nan,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_true('NaN logSF',ieee_is_nan(betanbinom_logsf(nan,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_close('positive infinity logCDF',betanbinom_logcdf(posinf,3.0_dp,2.0_dp,4.0_dp), &
        0.0_dp,0.0_dp,0.0_dp,failures)
    call check_true('positive infinity logSF', &
        betanbinom_logsf(posinf,3.0_dp,2.0_dp,4.0_dp)==neginf,failures)
    call check_true('negative infinity logCDF', &
        betanbinom_logcdf(neginf,3.0_dp,2.0_dp,4.0_dp)==neginf,failures)
    call check_close('negative infinity logSF',betanbinom_logsf(neginf,3.0_dp,2.0_dp,4.0_dp), &
        0.0_dp,0.0_dp,0.0_dp,failures)
    call check_true('oversized finite CDF', &
        ieee_is_nan(betanbinom_cdf(large,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_true('oversized finite SF', &
        ieee_is_nan(betanbinom_sf(large,3.0_dp,2.0_dp,4.0_dp)),failures)
    call check_true('infinite location CDF', &
        ieee_is_nan(betanbinom_cdf(0.0_dp,3.0_dp,2.0_dp,4.0_dp,posinf)),failures)
    call check_true('infinite location SF', &
        ieee_is_nan(betanbinom_sf(0.0_dp,3.0_dp,2.0_dp,4.0_dp,neginf)),failures)
    call check_close('negative fraction shifted CDF',betanbinom_cdf(1.75_dp,3.0_dp,2.0_dp,4.0_dp,2.0_dp), &
        0.0_dp,0.0_dp,0.0_dp,failures)
    call check_close('integer overload CDF',betanbinom_cdf(1,3,2.0_dp,4.0_dp), &
        lower(4),0.0_dp,0.0_dp,failures)
    call check_tails('Yule-Simon',yulesimon_cdf([neginf,posinf,nan],2.0_dp), &
        yulesimon_sf([neginf,posinf,nan],2.0_dp),yulesimon_logcdf([neginf,posinf,nan],2.0_dp), &
        yulesimon_logsf([neginf,posinf,nan],2.0_dp),failures)
    call check_tails('Zipfian',zipfian_cdf([neginf,posinf,nan],2.0_dp,5.0_dp), &
        zipfian_sf([neginf,posinf,nan],2.0_dp,5.0_dp), &
        zipfian_logcdf([neginf,posinf,nan],2.0_dp,5.0_dp), &
        zipfian_logsf([neginf,posinf,nan],2.0_dp,5.0_dp),failures)
    call check_tails('Skellam',skellam_cdf([neginf,posinf,nan],2.0_dp,3.0_dp), &
        skellam_sf([neginf,posinf,nan],2.0_dp,3.0_dp), &
        skellam_logcdf([neginf,posinf,nan],2.0_dp,3.0_dp), &
        skellam_logsf([neginf,posinf,nan],2.0_dp,3.0_dp),failures)
    call check_close('Skellam negative fraction floor',skellam_cdf(-0.25_dp,2.0_dp,3.0_dp), &
        skellam_cdf(-1.0_dp,2.0_dp,3.0_dp),0.0_dp,0.0_dp,failures)
    call check_true('Skellam oversized finite CDF',ieee_is_nan(skellam_cdf(large,2.0_dp,3.0_dp)),failures)
    call check_true('Skellam oversized finite SF',ieee_is_nan(skellam_sf(-large,2.0_dp,3.0_dp)),failures)
    if(failures/=0) error stop 1
    print '(a)', 'test_discrete_nonfinite: PASS'
contains
    subroutine check_tails(label,cdf,sf,lc,ls,failures)
        character(*), intent(in) :: label !! family name to identify a failure
        real(dp), intent(in) :: cdf(3) !! lower tails for negative infinity, positive infinity and NaN
        real(dp), intent(in) :: sf(3) !! upper tails at the same observations
        real(dp), intent(in) :: lc(3) !! logarithmic lower tails at the same observations
        real(dp), intent(in) :: ls(3) !! logarithmic upper tails at the same observations
        integer, intent(inout) :: failures !! running failure count
        call check_true(label//' CDF limits',cdf(1)==0.0_dp.and.cdf(2)==1.0_dp,failures)
        call check_true(label//' SF limits',sf(1)==1.0_dp.and.sf(2)==0.0_dp,failures)
        call check_true(label//' logCDF limits',lc(1)==neginf.and.lc(2)==0.0_dp,failures)
        call check_true(label//' logSF limits',ls(1)==0.0_dp.and.ls(2)==neginf,failures)
        call check_true(label//' NaN propagation',all(ieee_is_nan([cdf(3),sf(3),lc(3),ls(3)])),failures)
    end subroutine check_tails
end program test_discrete_nonfinite
