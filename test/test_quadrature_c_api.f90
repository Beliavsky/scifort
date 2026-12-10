! SPDX-License-Identifier: MIT
program test_quadrature_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_ptr, c_funloc, c_null_ptr
    use scifort_kinds, only : dp
    use scifort_integrate_quadrature, only : trapezoid, simpson, cumulative_trapezoid, &
        cumulative_simpson, romb, fixed_quad, newton_cotes
    use scifort_c_api_generated_quadrature
    implicit none
    real(dp) :: x(5)=[0.0_dp,.25_dp,.5_dp,.75_dp,1.0_dp], y(5)
    real(dp) :: value, native_value, values(5), weights(5), error_coeff, native_error
    real(dp), allocatable :: expected(:)
    integer :: status, native_status
    y = exp(x)
    call scifort_trapezoid_f64(5,5,y,x,99.0_dp,value,status)
    native_value = trapezoid(y,x,status=native_status)
    call check(status == native_status .and. value == native_value)
    call scifort_simpson_f64(5,5,y,x,99.0_dp,value,status)
    native_value = simpson(y,x,status=native_status)
    call check(status == native_status .and. value == native_value)
    call scifort_romb_f64(5,y,.25_dp,value,status)
    native_value = romb(y,dx=.25_dp,status=native_status)
    call check(status == native_status .and. value == native_value)
    call scifort_cumulative_trapezoid_f64(5,5,5,y,x,99.0_dp,1,0.0_dp,values,status)
    expected = cumulative_trapezoid(y,x,initial=0.0_dp,status=native_status)
    call check(status == native_status .and. all(values == expected))
    call scifort_cumulative_simpson_f64(5,5,5,y,x,99.0_dp,1,2.5_dp,values,status)
    expected = cumulative_simpson(y,x,initial=2.5_dp,status=native_status)
    call check(status == native_status .and. all(values == expected))
    call scifort_fixed_quad_f64(c_funloc(callback),c_null_ptr,0.0_dp,1.0_dp,5,value,status)
    native_value = fixed_quad(polynomial,0.0_dp,1.0_dp,n=5,status=native_status)
    call check(status == native_status .and. value == native_value)
    call scifort_newton_cotes_order_f64(5,weights,error_coeff,status)
    call newton_cotes(4,expected,native_error,native_status)
    call check(status == native_status .and. error_coeff == native_error)
    call check(all(weights == expected))
    x = [0.0_dp,.3_dp,1.1_dp,2.7_dp,4.0_dp]
    call scifort_newton_cotes_nodes_f64(5,x,0,weights,error_coeff,status)
    call newton_cotes(x,expected,native_error,status=native_status)
    call check(status == native_status .and. error_coeff == native_error)
    call check(all(weights == expected))
    print '(a)', 'test_quadrature_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! assertion expected to hold
        if (.not. condition) error stop 'native/C quadrature mismatch'
    end subroutine
    function polynomial(t) result(value)
        real(dp), intent(in) :: t !! integration point
        real(dp) :: value
        value = t**8
    end function
    function callback(t,context) result(value) bind(c)
        real(c_double), value, intent(in) :: t !! integration point
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = polynomial(t)
    end function
end program
