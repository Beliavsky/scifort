! SPDX-License-Identifier: MIT
program nested_integration_native
    use, intrinsic :: iso_c_binding, only : c_double, c_int, c_ptr, c_null_ptr, c_funloc
    use scifort_kinds, only : dp
    use scifort_integrate_nested, only : dblquad, tplquad, nquad
    use scifort_integrate_lebedev, only : lebedev_rule
    use scifort_c_api_generated_nested_integration
    implicit none
    integer, parameter :: orders(*) = [3,5,7,9,11,13,15,17,19,21,23,25,27,29,31, &
        35,41,47,53,59,65,71,77,83,89,95,101,107,113,119,125,131]
    real(dp) :: value,error
    real(c_double) :: c_value,c_error
    real(dp), allocatable :: x(:,:),w(:)
    real(c_double), allocatable :: cx(:,:),cw(:)
    integer :: status,i
    integer(c_int) :: c_status,count,used
    call dblquad(f2,0.0_dp,1.0_dp,lower,upper,value,error,status=status)
    call scifort_dblquad_f64(c_funloc(cf2),c_null_ptr,0.0_c_double,1.0_c_double, &
        c_funloc(clower),c_null_ptr,c_funloc(cupper),c_null_ptr, &
        1.49e-8_c_double,1.49e-8_c_double,50_c_int,c_value,c_error,c_status)
    if (status /= c_status .or. value /= c_value .or. error /= c_error) error stop 1
    call tplquad(f3,0.0_dp,1.0_dp,lower,upper,lower2,upper2,value,error,status=status)
    call scifort_tplquad_f64(c_funloc(cf3),c_null_ptr,0.0_c_double,1.0_c_double, &
        c_funloc(clower),c_null_ptr,c_funloc(cupper),c_null_ptr, &
        c_funloc(clower2),c_null_ptr,c_funloc(cupper2),c_null_ptr, &
        1.49e-8_c_double,1.49e-8_c_double,50_c_int,c_value,c_error,c_status)
    if (status /= c_status .or. value /= c_value .or. error /= c_error) error stop 2
    call nquad(fn,2,bounds,value,error,status=status)
    call scifort_nquad_f64(c_funloc(cfn),c_null_ptr,2_c_int,c_funloc(cbounds),c_null_ptr, &
        1.49e-8_c_double,1.49e-8_c_double,50_c_int,c_value,c_error,c_status)
    if (status /= c_status .or. value /= c_value .or. error /= c_error) error stop 3
    do i=1,size(orders)
        call lebedev_rule(orders(i),x,w,status)
        call scifort_lebedev_size(int(orders(i),c_int),count,c_status)
        if (status /= c_status .or. count /= size(w)) error stop 4
        allocate(cx(3,count),cw(count))
        call scifort_lebedev_rule_f64(3_c_int,count,int(orders(i),c_int),cx,cw,used,c_status)
        if (c_status /= 0 .or. used /= count) error stop 5
        if (any(cx /= x) .or. any(cw /= w)) error stop 6
        deallocate(cx,cw)
    end do
    print '(a)', 'native/C exact agreement: PASS'
contains
    function f2(y,x) result(v)
        real(dp), intent(in) :: y !! inner coordinate
        real(dp), intent(in) :: x !! outer coordinate
        real(dp) :: v
        v=x+2*y
    end function
    function f3(z,y,x) result(v)
        real(dp), intent(in) :: z !! inner coordinate
        real(dp), intent(in) :: y !! middle coordinate
        real(dp), intent(in) :: x !! outer coordinate
        real(dp) :: v
        v=x+2*y+3*z
    end function
    function lower(x) result(v)
        real(dp), intent(in) :: x !! outer coordinate
        real(dp) :: v
        v=x
    end function
    function upper(x) result(v)
        real(dp), intent(in) :: x !! outer coordinate
        real(dp) :: v
        v=2*x
    end function
    function lower2(x,y) result(v)
        real(dp), intent(in) :: x !! outer coordinate
        real(dp), intent(in) :: y !! middle coordinate
        real(dp) :: v
        v=x+y
    end function
    function upper2(x,y) result(v)
        real(dp), intent(in) :: x !! outer coordinate
        real(dp), intent(in) :: y !! middle coordinate
        real(dp) :: v
        v=2*x+y
    end function
    function fn(x) result(v)
        !! d=size(x)>=1, set by integration caller.
        real(dp), intent(in) :: x(:) !! shape (d); point coordinates
        real(dp) :: v
        v=product(x)
    end function
    subroutine bounds(axis,x,a,b)
        !! d=size(x)>=1; axis=1..d; only x(axis+1:d) is defined.
        integer, intent(in) :: axis !! one-based integration axis
        real(dp), intent(in) :: x(:) !! shape (d); point workspace
        real(dp), intent(out) :: a !! lower bound
        real(dp), intent(out) :: b !! upper bound
        a=0
        b=1
        if (axis < size(x)) b=x(axis+1)
    end subroutine
    function cf2(y,x,context) result(v) bind(c)
        real(c_double), value, intent(in) :: y !! inner coordinate
        real(c_double), value, intent(in) :: x !! outer coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=f2(y,x)
    end function
    function cf3(z,y,x,context) result(v) bind(c)
        real(c_double), value, intent(in) :: z !! inner coordinate
        real(c_double), value, intent(in) :: y !! middle coordinate
        real(c_double), value, intent(in) :: x !! outer coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=f3(z,y,x)
    end function
    function clower(x,context) result(v) bind(c)
        real(c_double), value, intent(in) :: x !! outer coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=lower(x)
    end function
    function cupper(x,context) result(v) bind(c)
        real(c_double), value, intent(in) :: x !! outer coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=upper(x)
    end function
    function clower2(x,y,context) result(v) bind(c)
        real(c_double), value, intent(in) :: x !! outer coordinate
        real(c_double), value, intent(in) :: y !! middle coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=lower2(x,y)
    end function
    function cupper2(x,y,context) result(v) bind(c)
        real(c_double), value, intent(in) :: x !! outer coordinate
        real(c_double), value, intent(in) :: y !! middle coordinate
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=upper2(x,y)
    end function
    function cfn(n,x,context) result(v) bind(c)
        integer(c_int), value, intent(in) :: n !! point dimension
        real(c_double), intent(in) :: x(n) !! point coordinates
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        real(c_double) :: v
        v=fn(x)
    end function
    function cbounds(axis,n,x,a,b,context) result(s) bind(c)
        integer(c_int), value, intent(in) :: axis !! one-based axis
        integer(c_int), value, intent(in) :: n !! point dimension
        real(c_double), intent(in) :: x(n) !! only outer coordinates may be read
        real(c_double), intent(out) :: a !! lower bound
        real(c_double), intent(out) :: b !! upper bound
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: s
        call bounds(int(axis),x,a,b)
        s=0
    end function
end program
