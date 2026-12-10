! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nested_integration_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_integrate_nested, only : dblquad, tplquad, nquad
    use scifort_integrate_lebedev, only : lebedev_rule
    implicit none
    private
    public :: nested_dblquad, nested_tplquad, nested_nquad
    public :: nested_lebedev_size, nested_lebedev_rule
    abstract interface
        function integrand_2d(y, x) result(value)
            import :: dp
            implicit none
            real(dp), intent(in) :: y !! inner integration coordinate
            real(dp), intent(in) :: x !! outer integration coordinate
            real(dp) :: value
        end function integrand_2d

        function integrand_3d(z, y, x) result(value)
            import :: dp
            implicit none
            real(dp), intent(in) :: z !! innermost integration coordinate
            real(dp), intent(in) :: y !! middle integration coordinate
            real(dp), intent(in) :: x !! outer integration coordinate
            real(dp) :: value
        end function integrand_3d

        function bound_1d(x) result(value)
            import :: dp
            implicit none
            real(dp), intent(in) :: x !! outer integration coordinate
            real(dp) :: value
        end function bound_1d

        function bound_2d(x, y) result(value)
            import :: dp
            implicit none
            real(dp), intent(in) :: x !! outer integration coordinate
            real(dp), intent(in) :: y !! middle integration coordinate
            real(dp) :: value
        end function bound_2d

        function integrand_nd(x) result(value)
            !! d = size(x) >= 1, fixed by the integration caller.
            import :: dp
            implicit none
            real(dp), intent(in) :: x(:) !! shape (d); coordinates, with x(1) integrated innermost
            real(dp) :: value
        end function integrand_nd

        subroutine bounds_nd(axis, x, lower, upper)
            !! d = size(x) >= 1; 1 <= axis <= d; only x(axis+1:d) is defined.
            import :: dp
            implicit none
            integer, intent(in) :: axis !! integration axis, 1 innermost and size(x) outermost
            real(dp), intent(in) :: x(:) !! shape (d); workspace; only outer coordinates may be read
            real(dp), intent(out) :: lower !! lower bound for this axis; may be infinite
            real(dp), intent(out) :: upper !! upper bound for this axis; may be infinite
        end subroutine bounds_nd
    end interface
contains
    recursive subroutine nested_dblquad(f,a,b,gfun,hfun,epsabs,epsrel,limit, &
            value,abserr,status)
        !! Invoke native dblquad with explicit tolerance and workspace options.
        procedure(integrand_2d) :: f !! caller integrand; innermost coordinate first
        real(dp), intent(in) :: a !! outer lower bound, possibly infinite
        real(dp), intent(in) :: b !! outer upper bound, possibly infinite; reversal permitted
        procedure(bound_1d) :: gfun !! lower y bound as a function of x
        procedure(bound_1d) :: hfun !! upper y bound as a function of x
        real(dp), intent(in) :: epsabs !! absolute tolerance passed to each integration level
        real(dp), intent(in) :: epsrel !! relative tolerance passed to each integration level
        integer, intent(in) :: limit !! maximum adaptive subintervals per level, positive
        real(dp), intent(out) :: value !! native integral estimate
        real(dp), intent(out) :: abserr !! largest native error estimate across levels
        integer, intent(out) :: status !! native QUADPACK status; 6 invalid workspace
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        status = 6
        if (limit < 1 .or. 4_int64*int(limit,int64) > int(huge(0),int64)) return
        call dblquad(f,a,b,gfun,hfun,value,abserr, &
            epsabs,epsrel,limit,status)
    end subroutine

    recursive subroutine nested_tplquad(f,a,b,gfun,hfun,qfun,rfun,epsabs,epsrel,limit, &
            value,abserr,status)
        !! Invoke native tplquad with explicit tolerance and workspace options.
        procedure(integrand_3d) :: f !! caller integrand; innermost coordinate first
        real(dp), intent(in) :: a !! outer lower bound, possibly infinite
        real(dp), intent(in) :: b !! outer upper bound, possibly infinite; reversal permitted
        procedure(bound_1d) :: gfun !! lower y bound as a function of x
        procedure(bound_1d) :: hfun !! upper y bound as a function of x
        procedure(bound_2d) :: qfun !! lower z bound as a function of x and y
        procedure(bound_2d) :: rfun !! upper z bound as a function of x and y
        real(dp), intent(in) :: epsabs !! absolute tolerance passed to each integration level
        real(dp), intent(in) :: epsrel !! relative tolerance passed to each integration level
        integer, intent(in) :: limit !! maximum adaptive subintervals per level, positive
        real(dp), intent(out) :: value !! native integral estimate
        real(dp), intent(out) :: abserr !! largest native error estimate across levels
        integer, intent(out) :: status !! native QUADPACK status; 6 invalid workspace
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        status = 6
        if (limit < 1 .or. 4_int64*int(limit,int64) > int(huge(0),int64)) return
        call tplquad(f,a,b,gfun,hfun,qfun,rfun,value,abserr, &
            epsabs,epsrel,limit,status)
    end subroutine

    recursive subroutine nested_nquad(f,ndim,ranges,epsabs,epsrel,limit, &
            value,abserr,status)
        !! Invoke native nquad with explicit tolerance and workspace options.
        procedure(integrand_nd) :: f !! caller integrand; innermost coordinate first
        integer, intent(in) :: ndim !! number of integration dimensions, >=1
        procedure(bounds_nd) :: ranges !! axis bounds; only outer coordinates in its point vector may be read
        real(dp), intent(in) :: epsabs !! absolute tolerance passed to each integration level
        real(dp), intent(in) :: epsrel !! relative tolerance passed to each integration level
        integer, intent(in) :: limit !! maximum adaptive subintervals per level, positive
        real(dp), intent(out) :: value !! native integral estimate
        real(dp), intent(out) :: abserr !! largest native error estimate across levels
        integer, intent(out) :: status !! native QUADPACK status; 6 invalid workspace
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        status = 6
        if (limit < 1 .or. 4_int64*int(limit,int64) > int(huge(0),int64)) return
        call nquad(f,ndim,ranges,value,abserr, &
            epsabs,epsrel,limit,status)
    end subroutine

    subroutine nested_lebedev_size(order,count,status)
        !! Query native node count without duplicating the native order/size table.
        integer, intent(in) :: order !! native supported algebraic order
        integer, intent(out) :: count !! required number of nodes; zero on failure
        integer, intent(out) :: status !! 0 success; 2 invalid order; 3 allocation failure
        real(dp), allocatable :: x(:,:),w(:)
        count = 0
        call lebedev_rule(order,x,w,status)
        if (status == 0) count = size(w)
    end subroutine

    subroutine nested_lebedev_rule(order,points,weights,n_used,status)
        !! Copy native points and weights into caller-owned exact-size storage.
        !! @dimension r = size(points,1)
        !! @require r >= 0
        !! @dimension m = size(weights)
        !! @require m >= 0
        !! Success requires r=3 and m equal to the native count for order.
        integer, intent(in) :: order !! native supported algebraic order
        real(dp), intent(out) :: points(:,:) !! shape (r,m); Cartesian unit-sphere node columns
        real(dp), intent(out) :: weights(:) !! shape (m); surface weights summing to 4*pi
        integer, intent(out) :: n_used !! number of nodes copied; zero on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 invalid order; 3 allocation failure
        real(dp), allocatable :: x(:,:),w(:)
        n_used = 0
        status = 1
        if (size(points,1) /= 3 .or. size(points,2) /= size(weights)) return
        call lebedev_rule(order,x,w,status)
        if (status /= 0) return
        status = 1
        if (size(weights) /= size(w)) return
        points = x
        weights = w
        n_used = size(w)
        status = 0
    end subroutine
end module
