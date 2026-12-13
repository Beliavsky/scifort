! SPDX-License-Identifier: MIT
program test_interpolate_piecewise_invalid
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only: dp
    use scifort_interpolate_piecewise, only: ppoly, bpoly, ppoly_type, bpoly_type, &
        complex_ppoly_type, complex_bpoly_type, piecewise_native_real_roots
    implicit none
    real(dp) :: coefficients(3), c(2,1), x(2), not_a_number, infinity
    real(dp), allocatable :: roots(:)
    integer :: minimum_order
    type(ppoly_type) :: p, dp_bad
    type(bpoly_type) :: b, db_bad
    type(complex_ppoly_type) :: cp, dcp_bad
    type(complex_bpoly_type) :: cb, dcb_bad

    coefficients=[1.0_dp,0.0_dp,-1.0_dp]
    not_a_number=ieee_value(0.0_dp,ieee_quiet_nan)
    infinity=ieee_value(0.0_dp,ieee_positive_inf)
    roots=piecewise_native_real_roots(coefficients,-2.0_dp,2.0_dp)
    call check(size(roots)==2,'ordinary roots')
    call check(maxval(abs(roots-[-1.0_dp,1.0_dp]))<1.0e-12_dp,'ordinary root values')
    roots=piecewise_native_real_roots(coefficients(:0),-2.0_dp,2.0_dp)
    call check(size(roots)==0,'empty coefficient vector')
    roots=piecewise_native_real_roots([not_a_number],-2.0_dp,2.0_dp)
    call check(size(roots)==0,'NaN coefficient')
    roots=piecewise_native_real_roots([infinity],-2.0_dp,2.0_dp)
    call check(size(roots)==0,'infinite coefficient')
    roots=piecewise_native_real_roots(coefficients,not_a_number,2.0_dp)
    call check(size(roots)==0,'NaN bound')
    roots=piecewise_native_real_roots(coefficients,-2.0_dp,infinity)
    call check(size(roots)==0,'infinite bound')
    roots=piecewise_native_real_roots(coefficients,2.0_dp,-2.0_dp)
    call check(size(roots)==0,'reversed bounds')

    x=[0.0_dp,1.0_dp]
    c(:,1)=[1.0_dp,2.0_dp]
    p=ppoly(c,x)
    b=bpoly(c,x)
    cp=ppoly(cmplx(c,c,dp),x)
    cb=bpoly(cmplx(c,c,dp),x)
    minimum_order=-huge(minimum_order)-1
    dp_bad=p%derivative(minimum_order)
    call check(.not.dp_bad%valid(),'power derivative minimum order')
    dp_bad=p%antiderivative(minimum_order)
    call check(.not.dp_bad%valid(),'power antiderivative minimum order')
    db_bad=b%derivative(minimum_order)
    call check(.not.db_bad%valid(),'Bernstein derivative minimum order')
    db_bad=b%antiderivative(minimum_order)
    call check(.not.db_bad%valid(),'Bernstein antiderivative minimum order')
    dcp_bad=cp%derivative(minimum_order)
    call check(.not.dcp_bad%valid(),'complex power derivative minimum order')
    dcp_bad=cp%antiderivative(minimum_order)
    call check(.not.dcp_bad%valid(),'complex power antiderivative minimum order')
    dcb_bad=cb%derivative(minimum_order)
    call check(.not.dcb_bad%valid(),'complex Bernstein derivative minimum order')
    dcb_bad=cb%antiderivative(minimum_order)
    call check(.not.dcb_bad%valid(),'complex Bernstein antiderivative minimum order')
    dp_bad=p%antiderivative(huge(minimum_order))
    call check(.not.dp_bad%valid(),'power antiderivative extent overflow')
    db_bad=b%antiderivative(huge(minimum_order))
    call check(.not.db_bad%valid(),'Bernstein antiderivative extent overflow')
    dcp_bad=cp%antiderivative(huge(minimum_order))
    call check(.not.dcp_bad%valid(),'complex power antiderivative extent overflow')
    dcb_bad=cb%antiderivative(huge(minimum_order))
    call check(.not.dcb_bad%valid(),'complex Bernstein antiderivative extent overflow')
    call check(p%valid().and.b%valid().and.cp%valid().and.cb%valid(),'sources preserved')
    print '(a)', 'test_interpolate_piecewise_invalid: PASS'
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion being verified
        character(len=*), intent(in) :: label !! behavior under test
        if (.not.condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_interpolate_piecewise_invalid
