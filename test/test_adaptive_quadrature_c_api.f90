! SPDX-License-Identifier: MIT
program test_adaptive_quadrature_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int, c_ptr, c_funloc, c_null_ptr
    use scifort_kinds, only : dp
    use scifort_integrate_quadpack, only : quad
    use scifort_integrate_quad_vec, only : quad_vec
    use scifort_c_api_generated_adaptive_quadrature
    implicit none
    character(len=8), parameter :: names(7)=[character(len=8) :: &
        'cos','sin','alg','alg-loga','alg-logb','alg-log','cauchy']
    real(dp) :: points(3)=[.25_dp,.5_dp,.75_dp], value, error, native_value, native_error
    real(dp) :: values(2), native_values(2)
    integer :: status, neval, native_status, native_neval, i
    call scifort_quad_f64(3,c_funloc(callback),c_null_ptr,0.0_dp,1.0_dp,points, &
        1.e-8_dp,1.e-8_dp,50,1,0,.5_dp,.2_dp,50,50,value,error,neval,status)
    call quad(integrand,0.0_dp,1.0_dp,native_value,native_error,points=points, &
        epsabs=1.e-8_dp,epsrel=1.e-8_dp,neval=native_neval,status=native_status)
    call check(status == native_status .and. neval == native_neval)
    call check(value == native_value .and. error == native_error)
    do i = 1, 7
        call scifort_quad_f64(0,c_funloc(callback),c_null_ptr,0.0_dp,1.0_dp,points, &
            1.e-8_dp,1.e-8_dp,50,0,i,.5_dp,.2_dp,50,50,value,error,neval,status)
        call quad(integrand,0.0_dp,1.0_dp,native_value,native_error,weight=trim(names(i)), &
            wvar=.5_dp,wvar2=.2_dp,epsabs=1.e-8_dp,epsrel=1.e-8_dp,neval=native_neval,status=native_status)
        call check(status == native_status .and. neval == native_neval)
        call check(value == native_value .and. error == native_error)
    end do
    call scifort_quad_vec_f64(0,2,c_funloc(vector_callback),c_null_ptr,0.0_dp,1.0_dp,points, &
        1.e-12_dp,1.e-8_dp,100,0,0,values,error,neval,status)
    call quad_vec(vector_integrand,0.0_dp,1.0_dp,native_values,native_error,epsabs=1.e-12_dp, &
        epsrel=1.e-8_dp,limit=100,neval=native_neval,status=native_status)
    call check(status == native_status .and. neval == native_neval)
    call check(all(values == native_values) .and. error == native_error)
    print '(a)', 'test_adaptive_quadrature_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! assertion expected to hold
        if (.not. condition) error stop 'adaptive native/C mismatch'
    end subroutine
    function integrand(x) result(value)
        real(dp), intent(in) :: x !! integration point
        real(dp) :: value
        value = x*x
    end function
    subroutine vector_integrand(x,values)
        real(dp), intent(in) :: x !! integration point
        real(dp), intent(out) :: values(:) !! shape (2); square and cube
        values = [x*x,x*x*x]
    end subroutine
    function callback(x,context) result(value) bind(c)
        real(c_double), value, intent(in) :: x !! integration point
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = integrand(x)
    end function
    function vector_callback(x,n,values,context) result(status) bind(c)
        real(c_double), value, intent(in) :: x !! integration point
        integer(c_int), value, intent(in) :: n !! component count, two
        real(c_double), intent(out) :: values(*) !! first n component values
        type(c_ptr), value, intent(in) :: context !! unused caller context
        integer(c_int) :: status
        call vector_integrand(x,values(1:n))
        status = 0
    end function
end program
