! SPDX-License-Identifier: MIT
program test_elementwise_argument_native
    use scifort_kinds, only : dp
    use scifort_elementwise_argument_native, only : real_argument, real_argument_from, &
        find_root_arguments, find_minimum_arguments, bracket_root_arguments, &
        bracket_minimum_arguments
    use scifort_optimize_root_scalar, only : find_root_result, bracket_root_result
    use scifort_optimize_minimize_scalar, only : find_minimum_result, bracket_minimum_result
    implicit none
    type(real_argument) :: args(2), invalid(1), empty(0)
    type(find_root_result), allocatable :: roots(:)
    type(find_minimum_result), allocatable :: minima(:)
    type(bracket_root_result), allocatable :: rb(:)
    type(bracket_minimum_result), allocatable :: mb(:)
    real(dp) :: expected(6), brackets(2,6), triples(3,6), starts(6)
    integer :: i, calls

    calls=0
    args(1)=real_argument_from(reshape([0.1_dp,0.2_dp],[2,1]))
    args(2)=real_argument_from([1.0_dp,2.0_dp,3.0_dp])
    expected=[1.1_dp,1.2_dp,2.1_dp,2.2_dp,3.1_dp,3.2_dp]
    do i=1,6
        brackets(:,i)=[-5.0_dp,5.0_dp]
        triples(:,i)=[-10.0_dp,0.0_dp,10.0_dp]
    end do
    call find_root_arguments(root,brackets,[2,3],args,roots)
    if (.not.all(roots%success)) error stop 'argument-list root status'
    if (any(abs(roots%x-expected)>1.e-10_dp)) error stop 'argument-list root values'
    call find_minimum_arguments(objective,triples,[2,3],args,minima)
    if (.not.all(minima%success)) error stop 'argument-list minimum status'
    if (any(abs(minima%x-expected)>1.e-6_dp)) error stop 'argument-list minimum values'
    starts=-5.0_dp
    call bracket_root_arguments(root,starts,[2,3],args,rb,xr0=5.0_dp)
    if (.not.all(rb%success)) error stop 'argument-list root bracket status'
    if (any(rb%xl>expected).or.any(rb%xr<expected)) error stop 'root bracket containment'
    starts=0.0_dp
    call bracket_minimum_arguments(objective,starts,[2,3],args,mb, &
        xl0=-10.0_dp,xr0=10.0_dp)
    if (.not.all(mb%success)) error stop 'argument-list minimum bracket status'
    if (any(mb%fm>mb%fl).or.any(mb%fm>mb%fr)) error stop 'minimum bracket ordering'
    calls=0
    call find_root_arguments(root,brackets,[2,3],invalid,roots)
    if (calls/=0.or.any(roots%success)) error stop 'uninitialized argument evaluated'
    call find_root_arguments(root,brackets,[2,3],empty,roots)
    if (calls/=0.or.any(roots%success)) error stop 'empty argument list evaluated'
    args(1)=real_argument_from([1.0_dp,2.0_dp,3.0_dp,4.0_dp])
    call find_root_arguments(root,brackets,[2,3],args,roots)
    if (calls/=0.or.any(roots%success)) error stop 'incompatible argument evaluated'
    print '(a)', 'test_elementwise_argument_native: PASS'
contains
    subroutine root(x,parameters,fx)
        !! n=size(x)>=0; two independently broadcast parameter rows.
        real(dp), intent(in) :: x(:) !! shape (n); active objective points
        real(dp), intent(in) :: parameters(:,:) !! shape (2,n); paired parameters
        real(dp), intent(out) :: fx(:) !! shape (n); objective values
        calls=calls+1
        fx=x-sum(parameters,dim=1)
    end subroutine root

    subroutine objective(x,parameters,fx)
        !! n=size(x)>=0; two independently broadcast parameter rows.
        real(dp), intent(in) :: x(:) !! shape (n); active objective points
        real(dp), intent(in) :: parameters(:,:) !! shape (2,n); paired parameters
        real(dp), intent(out) :: fx(:) !! shape (n); squared deviations
        calls=calls+1
        fx=(x-sum(parameters,dim=1))**2
    end subroutine objective
end program test_elementwise_argument_native
