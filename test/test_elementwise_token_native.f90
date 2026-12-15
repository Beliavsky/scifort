! SPDX-License-Identifier: MIT
program test_elementwise_token_native
    use scifort_kinds, only : dp
    use scifort_elementwise_token_native, only : token_argument, token_argument_from, &
        find_root_typed, find_minimum_typed, bracket_root_typed, bracket_minimum_typed, &
        find_root_indexed, find_minimum_indexed, bracket_root_indexed, bracket_minimum_indexed
    use scifort_optimize_root_scalar, only : find_root_result, bracket_root_result
    use scifort_optimize_minimize_scalar, only : find_minimum_result, bracket_minimum_result
    implicit none
    type(token_argument) :: args(2), invalid(1)
    type(find_root_result), allocatable :: roots(:)
    type(find_minimum_result), allocatable :: minima(:)
    type(bracket_root_result), allocatable :: rb(:)
    type(bracket_minimum_result), allocatable :: mb(:)
    real(dp) :: expected(6), brackets(2,6), triples(3,6), starts(6)
    integer :: i,mode,calls,row(2),high_shape(15)

    calls=0
    row=[1,2]
    args(1)=token_argument_from(row,[2,1])
    args(2)=token_argument_from([10,20,30],[3])
    row=99
    expected=[1.1_dp,1.2_dp,2.1_dp,2.2_dp,3.1_dp,3.2_dp]
    do i=1,6
        brackets(:,i)=[-5.0_dp,5.0_dp]
        triples(:,i)=[-10.0_dp,0.0_dp,10.0_dp]
    end do
    do mode=1,2
        if (mode==1) then
            call find_root_typed(root,brackets,[2,3],args,roots)
            call find_minimum_typed(objective,triples,[2,3],args,minima)
            starts=-5.0_dp
            call bracket_root_typed(root,starts,[2,3],args,rb,xr0=5.0_dp)
            starts=0.0_dp
            call bracket_minimum_typed(objective,starts,[2,3],args,mb, &
                xl0=-10.0_dp,xr0=10.0_dp)
        else
            call find_root_indexed(root,brackets,[2,3],args,roots)
            call find_minimum_indexed(objective,triples,[2,3],args,minima)
            starts=-5.0_dp
            call bracket_root_indexed(root,starts,[2,3],args,rb,xr0=5.0_dp)
            starts=0.0_dp
            call bracket_minimum_indexed(objective,starts,[2,3],args,mb, &
                xl0=-10.0_dp,xr0=10.0_dp)
        end if
        if (.not.all(roots%success)) error stop 'token root status'
        if (any(abs(roots%x-expected)>1.e-10_dp)) error stop 'token root values'
        if (.not.all(minima%success)) error stop 'token minimum status'
        if (any(abs(minima%x-expected)>1.e-6_dp)) error stop 'token minimum values'
        if (.not.all(rb%success)) error stop 'token root bracket status'
        if (any(rb%xl>expected).or.any(rb%xr<expected)) error stop 'token root bracket bounds'
        if (.not.all(mb%success)) error stop 'token minimum bracket status'
        if (any(mb%fm>mb%fl).or.any(mb%fm>mb%fr)) error stop 'token minimum bracket ordering'
    end do
    calls=0
    call find_root_typed(root,brackets,[2,3],invalid,roots)
    if (calls/=0.or.any(roots%success)) error stop 'invalid token owner evaluated'
    invalid(1)=token_argument_from([1,2],[3])
    if (invalid(1)%status==0) error stop 'mismatched token shape accepted'
    call find_root_indexed(root,brackets,[2,3],invalid,roots)
    if (calls/=0.or.any(roots%success)) error stop 'malformed token owner evaluated'
    high_shape=1
    high_shape(15)=2
    args(1)=token_argument_from([1,2],high_shape)
    args(2)=token_argument_from([10],[integer ::])
    mode=1
    call find_root_typed(root,brackets(:,1:2),high_shape,args,roots)
    if (any(abs(roots%x-expected(1:2))>1.e-10_dp)) error stop 'rank-fifteen token values'
    mode=2
    call find_root_indexed(root,brackets(:,1:2),high_shape,args,roots)
    if (any(abs(roots%x-expected(1:2))>1.e-10_dp)) error stop 'rank-fifteen source indices'
    print '(a)', 'test_elementwise_token_native: PASS'
contains
    subroutine root(x,identifiers,fx)
        !! m=size(x)>=0; two independently broadcast parameter rows.
        real(dp), intent(in) :: x(:) !! shape (m); packed active points
        integer, intent(in) :: identifiers(:,:) !! shape (2,m); tokens or one-based offsets
        real(dp), intent(out) :: fx(:) !! shape (m); root objective
        calls=calls+1
        if (mode==1) then
            fx=x-0.1_dp*sum(identifiers,dim=1)
        else
            fx=x-0.1_dp*identifiers(1,:)-real(identifiers(2,:),dp)
        end if
    end subroutine root

    subroutine objective(x,identifiers,fx)
        !! m=size(x)>=0; two independently broadcast parameter rows.
        real(dp), intent(in) :: x(:) !! shape (m); packed active points
        integer, intent(in) :: identifiers(:,:) !! shape (2,m); tokens or one-based offsets
        real(dp), intent(out) :: fx(:) !! shape (m); squared root objective
        call root(x,identifiers,fx)
        fx=fx**2
    end subroutine objective
end program test_elementwise_token_native
