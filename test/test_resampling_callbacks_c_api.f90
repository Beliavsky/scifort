! SPDX-License-Identifier: MIT
program test_resampling_callbacks_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int, c_int64_t, c_ptr, c_funloc, c_null_ptr
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_resampling, only : bootstrap, bootstrap_percentile, permutation_test, &
        bootstrap_result, permutation_test_result
    use scifort_c_api_generated_resampling_callbacks
    implicit none
    real(c_double) :: x(4,1), y(4,1), statistic(1), se(1), low(1), high(1), pvalue(1), draws(11,1)
    integer(c_int64_t) :: state(6), expected(6)
    integer(c_int) :: count(1), native_status(1), exact(1), status
    integer :: mode
    type(rng_state) :: native
    type(bootstrap_result) :: br
    type(permutation_test_result) :: pr
    x(:,1) = [1.0_dp,3.0_dp,2.0_dp,6.0_dp]
    y(:,1) = [2.0_dp,4.0_dp,3.0_dp,7.0_dp]
    do mode=1,4
        call rng_seed(native,77)
        call rng_get_state(native,state)
        select case(mode)
        case(1)
            call scifort_bootstrap_one_callback_slices_f64( &
                4,1,11,x,state,c_funloc(c_one),c_null_ptr,11,0,0.9_dp,0,0,0, &
                statistic,se,low,high,count,native_status,draws,status)
            call rng_seed(native,77)
            br = bootstrap(x(:,1),one,native,11,0.9_dp,method='bca')
        case(2)
            call scifort_bootstrap_two_callback_slices_f64( &
                4,4,1,11,x,y,state,c_funloc(c_two),c_null_ptr,11,0,0.9_dp,0,0,0, &
                statistic,se,low,high,count,native_status,draws,status)
            call rng_seed(native,77)
            br = bootstrap(x(:,1),y(:,1),two,native,11,0.9_dp,method='bca')
        case(3)
            call scifort_bootstrap_percentile_callback_slices_f64( &
                4,1,11,x,state,c_funloc(c_one),c_null_ptr,11,0.9_dp,0, &
                statistic,se,low,high,count,native_status,draws,status)
            call rng_seed(native,77)
            br = bootstrap_percentile(x(:,1),one,native,11,0.9_dp)
        case(4)
            call scifort_permutation_test_callback_slices_f64( &
                4,4,1,11,x,y,state,c_funloc(c_two),c_null_ptr,11,0,0,0, &
                statistic,pvalue,count,native_status,exact,draws,status)
            call rng_seed(native,77)
            pr = permutation_test(x(:,1),y(:,1),two,native,11)
        end select
        if (status /= 0 .or. native_status(1) /= 0) error stop 1
        if (mode /= 4) then
            call same(statistic(1),br%statistic)
            call same(se(1),br%standard_error)
            call same(low(1),br%confidence_low)
            call same(high(1),br%confidence_high)
            if (count(1) /= br%n_resamples) error stop 2
            if (any(draws(:,1) /= br%bootstrap_distribution)) error stop 3
        else
            call same(statistic(1),pr%statistic)
            call same(pvalue(1),pr%pvalue)
            if (count(1) /= pr%n_resamples) error stop 4
            if (exact(1) /= merge(1,0,pr%exact)) error stop 5
            if (any(draws(:,1) /= pr%null_distribution)) error stop 6
        end if
        call rng_get_state(native,expected)
        if (any(state /= expected)) error stop 7
    end do
    print '(a)', 'test_resampling_callbacks_c_api: PASS'
contains
    pure function one(x) result(value)
        real(dp), intent(in) :: x(:) !! observation vector; unrestricted length
        real(dp) :: value
        value = sum(x*x)
    end function
    pure function two(x,y) result(value)
        real(dp), intent(in) :: x(:) !! first observations; unrestricted length
        real(dp), intent(in) :: y(:) !! independent second observations; unrestricted length
        real(dp) :: value
        value = one(x)-one(y)
    end function
    pure function c_one(n,x,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: n !! number of observations, >= 0
        real(c_double), intent(in) :: x(*) !! borrowed observations; first n entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = one(x(1:n))
    end function
    pure function c_two(nx,x,ny,y,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: nx !! first observation count, >= 0
        real(c_double), intent(in) :: x(*) !! first observations; first nx entries
        integer(c_int), value, intent(in) :: ny !! independent second observation count, >= 0
        real(c_double), intent(in) :: y(*) !! second observations; first ny entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = two(x(1:nx),y(1:ny))
    end function
    subroutine same(actual,expected)
        real(dp), intent(in) :: actual !! computed value
        real(dp), intent(in) :: expected !! direct native value
        if (ieee_is_nan(actual) .and. ieee_is_nan(expected)) return
        if (actual /= expected) error stop 8
    end subroutine
end program test_resampling_callbacks_c_api
