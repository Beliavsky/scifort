! SPDX-License-Identifier: MIT
program test_resampling_simulation_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_int64_t, c_double, &
        c_ptr, c_funloc, c_null_ptr
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state, rng_uniform
    use scifort_rng_c_bridge, only : rng_load_c_state, rng_store_c_state
    use scifort_resampling, only : monte_carlo_test, power, monte_carlo_test_result, power_result
    use scifort_c_api_generated_resampling_simulation
    implicit none
    type(rng_state) :: native
    type(monte_carlo_test_result) :: mr
    type(power_result) :: pr
    real(dp) :: x(3,1), y(2,1), observed(1), pvalue(1), simulated(11,1), rejection(1)
    integer(c_int64_t) :: state(6), expected(6)
    integer :: mode, count(1), numerical(1), status
    x(:,1) = [0.2_dp,0.5_dp,0.7_dp]
    y(:,1) = [0.4_dp,0.8_dp]
    do mode=1,4
        call rng_seed(native,77)
        call rng_get_state(native,state)
        select case(mode)
        case(1)
            call scifort_monte_carlo_one_callbacks_f64( &
                3,1,11,x,state,c_funloc(c_one),c_null_ptr,11,0, &
                c_funloc(c_generate),c_null_ptr,0,observed,pvalue,count,numerical,simulated,status)
            call rng_seed(native,77)
            mr = monte_carlo_test(x(:,1),generate,one,native,11)
        case(2)
            call scifort_monte_carlo_two_callbacks_f64( &
                3,2,1,11,x,y,state,c_funloc(c_two),c_null_ptr,11,0, &
                c_funloc(c_generate),c_null_ptr,c_funloc(c_generate),c_null_ptr, &
                0,observed,pvalue,count,numerical,simulated,status)
            call rng_seed(native,77)
            mr = monte_carlo_test(x(:,1),y(:,1),generate,generate,two,native,11)
        case(3)
            call scifort_power_one_callbacks_f64( &
                1,11,[3],state,c_funloc(c_generate),c_null_ptr,c_funloc(c_one),c_null_ptr, &
                11,0.5_dp,rejection,count,numerical,simulated,status)
            call rng_seed(native,77)
            pr = power(generate,one,3,native,0.5_dp,11)
        case(4)
            call scifort_power_two_callbacks_f64( &
                1,11,[3],[2],state,c_funloc(c_generate),c_null_ptr, &
                c_funloc(c_generate),c_null_ptr,c_funloc(c_two),c_null_ptr, &
                11,0.5_dp,rejection,count,numerical,simulated,status)
            call rng_seed(native,77)
            pr = power(generate,generate,two,3,2,native,0.5_dp,11)
        end select
        if (status /= 0 .or. numerical(1) /= 0) error stop 1
        if (mode <= 2) then
            if (observed(1) /= mr%statistic .or. pvalue(1) /= mr%pvalue) error stop 2
            if (any(simulated(:,1) /= mr%null_distribution)) error stop 3
            if (count(1) /= mr%n_resamples) error stop 4
        else
            if (rejection(1) /= pr%power) error stop 5
            if (any(simulated(:,1) /= pr%pvalues)) error stop 6
            if (count(1) /= pr%n_resamples) error stop 7
        end if
        call rng_get_state(native,expected)
        if (any(state /= expected)) error stop 8
    end do
    print '(a)', 'test_resampling_simulation_c_api: PASS'
contains
    recursive subroutine generate(state,values)
        type(rng_state), intent(inout) :: state !! explicit caller stream
        real(dp), intent(out) :: values(:) !! generated observations; unrestricted length
        integer :: i
        do i=1,size(values)
            values(i) = rng_uniform(state)
        end do
    end subroutine
    pure function one(x) result(value)
        real(dp), intent(in) :: x(:) !! unrestricted observations; nonempty in this test
        real(dp) :: value
        value = sum(x)/real(size(x),dp)
    end function
    pure function two(x,y) result(value)
        real(dp), intent(in) :: x(:) !! first observations; independent unrestricted length
        real(dp), intent(in) :: y(:) !! second observations; independent unrestricted length
        real(dp) :: value
        value = one(x)-one(y)
    end function
    function c_generate(n,state,values,context) result(status) bind(c)
        integer(c_int), value, intent(in) :: n !! requested vector length, >= 0
        integer(c_int64_t), intent(inout) :: state(*) !! serialized stream components, first six
        real(c_double), intent(out) :: values(*) !! generated observations, first n entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        integer(c_int) :: status
        type(rng_state) :: stream
        integer :: decoded
        call rng_load_c_state(state(1:6),stream,decoded)
        status = decoded
        if (status /= 0) return
        call generate(stream,values(1:n))
        call rng_store_c_state(stream,state(1:6))
    end function
    pure function c_one(n,x,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: n !! sample length, > 0 in this test
        real(c_double), intent(in) :: x(*) !! borrowed observations, first n entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = one(x(1:n))
    end function
    pure function c_two(nx,x,ny,y,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: nx !! first length, > 0 in this test
        real(c_double), intent(in) :: x(*) !! first observations, first nx entries
        integer(c_int), value, intent(in) :: ny !! independent second length, > 0
        real(c_double), intent(in) :: y(*) !! second observations, first ny entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = two(x(1:nx),y(1:ny))
    end function
end program
