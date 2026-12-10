! SPDX-License-Identifier: MIT
program test_hypothesis_edf_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int, c_int64_t
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_goodness_of_fit, only : ks_1samp, ks_2samp, cramervonmises, &
        cramervonmises_2samp, goodness_of_fit, kstest_result, significance_result, goodness_of_fit_result
    use scifort_hypothesis_extended, only : obrientransform
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_normal, only : normal_cdf
    use scifort_exponential, only : exponential_cdf
    use scifort_uniform, only : uniform_cdf
    use scifort_c_api_generated_hypothesis_edf
    implicit none
    real(c_double) :: x(8,2), y(9,2), packed(16,2), transformed(16,2)
    real(c_double) :: statistic(2), pvalue(2), location(2), params(6), fit(2,2), null(7,2)
    real(c_double), allocatable :: a(:), b(:), expected(:)
    integer(c_int) :: sign(2), native_status(2), flags(6), lengths(2), status
    integer(c_int) :: family, alternative, method, policy, test, options
    integer(c_int64_t) :: state(6), expected_state(6)
    type(rng_state) :: native
    type(kstest_result) :: kr
    type(significance_result) :: cr
    type(goodness_of_fit_result) :: gr
    character(len=9) :: alt
    character(len=8) :: dist, stat, meth
    integer :: i, j, g

    do i=1,8
        x(i,1) = 0.2_c_double+real(mod(5*i,9),c_double)/10
    end do
    x(:,2) = x(:,1)**2
    do i=1,9
        y(i,1) = 0.15_c_double+real(mod(7*i,11),c_double)/10
    end do
    y(:,2) = y(:,1)**2
    packed(1:8,:) = x
    packed(9:16,:) = x+0.1_c_double
    lengths = [8,8]
    do policy=0,1
        if (policy == 1) then
            x(2,1) = ieee_value(0.0_c_double,ieee_quiet_nan)
            y(3,2) = x(2,1)
            packed(2,1) = x(2,1)
        end if
        do family=0,2
            dist = 'norm'
            if (family == 1) dist = 'expon'
            if (family == 2) dist = 'uniform'
            do alternative=0,2
                alt = 'two-sided'
                if (alternative == 1) alt = 'less'
                if (alternative == 2) alt = 'greater'
                do method=0,3
                    meth = 'auto'
                    if (method == 1) meth = 'exact'
                    if (method == 2) meth = 'approx'
                    if (method == 3) meth = 'asymp'
                    call scifort_ks_1samp_slices_f64(8_c_int,2_c_int,x,family,0.1_c_double, &
                        1.7_c_double,alternative,method,policy,statistic,pvalue,location,sign,status)
                    call success()
                    do j=1,2
                        call prepare(j,policy)
                        kr = ks_1samp(a,cdf,alt,trim(meth))
                        call check(statistic(j),kr%statistic)
                        call check(pvalue(j),kr%pvalue)
                        call check(location(j),kr%statistic_location)
                        if (sign(j) /= kr%statistic_sign) error stop 'KS1 sign'
                    end do
                    if (method == 2) cycle
                    call scifort_ks_2samp_slices_f64(8_c_int,9_c_int,2_c_int,x,y,alternative, &
                        method,policy,statistic,pvalue,location,sign,status)
                    call success()
                    do j=1,2
                        call prepare(j,policy)
                        kr = ks_2samp(a,b,alt,trim(meth))
                        call check(statistic(j),kr%statistic)
                        call check(pvalue(j),kr%pvalue)
                        call check(location(j),kr%statistic_location)
                        if (sign(j) /= kr%statistic_sign) error stop 'KS2 sign'
                    end do
                end do
            end do
            call scifort_cramervonmises_slices_f64(8_c_int,2_c_int,x,family,0.1_c_double, &
                1.7_c_double,policy,statistic,pvalue,status)
            call success()
            do j=1,2
                call prepare(j,policy)
                cr = cramervonmises(a,cdf)
                call check(statistic(j),cr%statistic)
                call check(pvalue(j),cr%pvalue)
            end do
            do test=0,3
                stat = 'ad'
                if (test == 1) stat = 'ks'
                if (test == 2) stat = 'cvm'
                if (test == 3) stat = 'filliben'
                do options=0,2
                    call rng_seed(native,12345_c_int64_t)
                    call rng_get_state(native,state)
                    flags = 0
                    params = ieee_value(0.0_c_double,ieee_quiet_nan)
                    if (options == 1) then
                        flags(1:2) = 1
                        params(1:2) = [0.0_c_double,1.0_c_double]
                    else if (options == 2) then
                        flags(3:6) = 1
                        params(3:6) = [0.0_c_double,1.2_c_double,0.1_c_double,1.4_c_double]
                    end if
                    call scifort_goodness_of_fit_slices_f64(8_c_int,2_c_int,6_c_int,2_c_int,7_c_int, &
                        x,state,family,test,7_c_int,flags,params,policy,2_c_int, &
                        statistic,pvalue,native_status,fit,null,status)
                    call success()
                    do j=1,2
                        call prepare(j,policy)
                        if (options == 0) then
                            gr = goodness_of_fit(a,trim(dist),native,trim(stat),7)
                        else if (options == 1) then
                            gr = goodness_of_fit(a,trim(dist),native,trim(stat),7, &
                                known_loc=0.0_c_double,known_scale=1.0_c_double)
                        else
                            gr = goodness_of_fit(a,trim(dist),native,trim(stat),7, &
                                fit_loc=0.0_c_double,fit_scale=1.2_c_double, &
                                guess_loc=0.1_c_double,guess_scale=1.4_c_double)
                        end if
                        call check(statistic(j),gr%statistic)
                        call check(pvalue(j),gr%pvalue)
                        if (native_status(j) /= gr%status) error stop 'MC numerical status'
                        do i=1,2
                            call check(fit(i,j),gr%fit_params(i))
                        end do
                        if (gr%status == 0) then
                            do i=1,7
                                call check(null(i,j),gr%null_distribution(i))
                            end do
                        else
                            if (any(.not. ieee_is_nan(null(:,j)))) error stop 'invalid MC null buffer'
                        end if
                    end do
                    call rng_get_state(native,expected_state)
                    if (any(state /= expected_state)) error stop 'MC stream advancement'
                end do
            end do
        end do
        do method=0,3
            if (method == 2) cycle
            meth = 'auto'
            if (method == 1) meth = 'exact'
            if (method == 3) meth = 'asymp'
            call scifort_cramervonmises_2samp_slices_f64(8_c_int,9_c_int,2_c_int,x,y, &
                method,policy,statistic,pvalue,status)
            call success()
            do j=1,2
                call prepare(j,policy)
                cr = cramervonmises_2samp(a,b,trim(meth))
                call check(statistic(j),cr%statistic)
                call check(pvalue(j),cr%pvalue)
            end do
        end do
        call scifort_obrientransform_slices_f64(16_c_int,2_c_int,2_c_int,packed,lengths,policy, &
            transformed,status)
        call success()
        do j=1,2
            do g=1,2
                a = packed(8*g-7:8*g,j)
                if (policy == 1) then
                    expected = unpack(obrientransform(pack(a,.not. ieee_is_nan(a))), &
                        .not. ieee_is_nan(a),ieee_value(0.0_c_double,ieee_quiet_nan))
                else
                    expected = obrientransform(a)
                end if
                do i=1,8
                    call check(transformed(8*g-8+i,j),expected(i))
                end do
            end do
        end do
    end do
    print '(a)', 'EDF native/C: PASS'
contains
    function cdf(value) result(probability)
        real(c_double), intent(in) :: value !! observation to evaluate against the selected reference
        real(c_double) :: probability
        select case (family)
        case (0)
            probability = normal_cdf(value,0.1_c_double,1.7_c_double)
        case (1)
            probability = exponential_cdf(value,0.1_c_double,1.7_c_double)
        case (2)
            probability = uniform_cdf(value,0.1_c_double,1.7_c_double)
        end select
    end function cdf
    subroutine prepare(column,nan_policy)
        integer, intent(in) :: column !! test batch column, 1 or 2
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently
        a = x(:,column)
        b = y(:,column)
        if (nan_policy == 1) then
            a = pack(x(:,column),.not. ieee_is_nan(x(:,column)))
            b = pack(y(:,column),.not. ieee_is_nan(y(:,column)))
        end if
    end subroutine prepare
    subroutine success()
        if (status /= 0) error stop 'unexpected EDF C call status'
    end subroutine success
    subroutine check(actual,reference)
        real(c_double), intent(in) :: actual !! C adapter result
        real(c_double), intent(in) :: reference !! direct native result
        if (ieee_is_nan(actual) .and. ieee_is_nan(reference)) return
        if (actual /= reference) error stop 'EDF native/C disagreement'
    end subroutine check
end program test_hypothesis_edf_c_api
