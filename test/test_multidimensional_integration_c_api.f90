! SPDX-License-Identifier: MIT
program test_multidimensional_integration_c_api
    use, intrinsic :: iso_c_binding, only : c_double,c_int,c_int64_t,c_ptr,c_funloc,c_null_ptr
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state,rng_seed
    use scifort_rng_c_bridge, only : rng_store_c_state
    use scifort_integrate_tanhsinh, only : tanhsinh
    use scifort_integrate_qmc_quad, only : qmc_quad
    use scifort_integrate_cubature, only : cubature
    use scifort_c_api_generated_multidimensional_integration
    implicit none
    real(dp) :: a(2)=[0.0_dp,0.0_dp],b(2)=[1.0_dp,1.0_dp],points(2,3)
    real(dp) :: value,error,nvalue,nerror,values(2),errors(2),nvalues(2),nerrors(2)
    integer :: count,ncount,subdiv,nsubdiv,status,nstatus,rule
    integer(c_int64_t) :: state(6),expected_state(6)
    type(rng_state) :: native_state
    character(len=16), parameter :: rules(4)=[character(len=16) :: 'gk21','gk15','gauss-kronrod','genz-malik']
    call scifort_tanhsinh_f64(c_funloc(scalar_callback),c_null_ptr,0.0_dp,1.0_dp,10,2, &
        0.0_dp,epsilon(1.0_dp)**.75_dp,value,error,count,status)
    call tanhsinh(square,0.0_dp,1.0_dp,nvalue,nerror,nfev=ncount,status=nstatus)
    call check(status == nstatus .and. count == ncount)
    call check(value == nvalue .and. error == nerror)
    call rng_seed(native_state,17)
    call rng_store_c_state(native_state,state)
    call scifort_qmc_quad_f64(2,c_funloc(point_callback),c_null_ptr,a,b,state,4,64,value,error,count,status)
    call qmc_quad(product_point,a,b,nvalue,nerror,native_state,4,64,ncount,nstatus)
    call rng_store_c_state(native_state,expected_state)
    call check(status == nstatus .and. count == ncount)
    call check(value == nvalue .and. error == nerror .and. all(state == expected_state))
    points(:,1) = [.25_dp,.75_dp]
    points(:,2) = [.5_dp,.5_dp]
    points(:,3) = [.8_dp,.1_dp]
    do rule = 0, 3
        call scifort_cubature_f64(2,3,c_funloc(point_callback),c_null_ptr,a,b,points,1, &
            rule,1.e-8_dp,0.0_dp,100,value,error,count,subdiv,status)
        call cubature(product_point,a,b,nvalue,nerror,rule=trim(rules(rule+1)), &
            max_subdivisions=100,points=points,neval=ncount,subdivisions=nsubdiv,status=nstatus)
        call check(status == nstatus .and. count == ncount .and. subdiv == nsubdiv)
        call check(value == nvalue .and. error == nerror)
    end do
    call scifort_cubature_vec_f64(2,3,2,c_funloc(vector_callback),c_null_ptr,a,b,points,1, &
        3,1.e-8_dp,0.0_dp,100,values,errors,count,subdiv,status)
    call cubature(vector_point,a,b,nvalues,nerrors,rule='genz-malik',max_subdivisions=100, &
        points=points,neval=ncount,subdivisions=nsubdiv,status=nstatus)
    call check(status == nstatus .and. count == ncount .and. subdiv == nsubdiv)
    call check(all(values == nvalues) .and. all(errors == nerrors))
    print '(a)', 'test_multidimensional_integration_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! assertion expected to hold
        if (.not. condition) error stop 'multidimensional native/C mismatch'
    end subroutine
    function square(x) result(value)
        real(dp), intent(in) :: x !! evaluation point
        real(dp) :: value
        value = x*x
    end function
    function product_point(x) result(value)
        real(dp), intent(in) :: x(:) !! coordinates; unrestricted length
        real(dp) :: value
        value = product(x)
    end function
    subroutine vector_point(x,values)
        !! d=size(x)>=1; values has two entries.
        real(dp), intent(in) :: x(:) !! shape (d); coordinates
        real(dp), intent(out) :: values(:) !! shape (2); product and coordinate sum
        values = [product(x),sum(x)]
    end subroutine
    function scalar_callback(x,context) result(value) bind(c)
        real(c_double), value, intent(in) :: x !! evaluation point
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = square(x)
    end function
    function point_callback(n,x,context) result(value) bind(c)
        integer(c_int), value, intent(in) :: n !! coordinate count
        real(c_double), intent(in) :: x(*) !! first n borrowed coordinates
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = product_point(x(1:n))
    end function
    function vector_callback(n,x,m,values,context) result(status) bind(c)
        integer(c_int), value, intent(in) :: n !! coordinate count
        real(c_double), intent(in) :: x(*) !! first n borrowed coordinates
        integer(c_int), value, intent(in) :: m !! component count, two
        real(c_double), intent(out) :: values(*) !! first m component values
        type(c_ptr), value, intent(in) :: context !! unused caller context
        integer(c_int) :: status
        call vector_point(x(1:n),values(1:m))
        status = 0
    end function
end program
