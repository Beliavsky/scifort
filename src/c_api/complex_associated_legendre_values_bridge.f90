! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_associated_legendre_values_bridge
    !! Scalar, derivative and table transport for existing Legendre and spherical functions.
    use scifort_kinds, only : dp
    use scifort_associated_legendre, only : &
        native_legendre_p => legendre_p, &
        native_assoc_legendre_p => assoc_legendre_p, &
        native_legendre_p_derivatives => legendre_p_derivatives, &
        native_assoc_legendre_p_derivatives => assoc_legendre_p_derivatives, &
        native_legendre_p_all => legendre_p_all, &
        native_assoc_legendre_p_all => assoc_legendre_p_all, &
        native_lqn => lqn, &
        native_lqmn => lqmn
    implicit none
    private
    public :: values_legendre_p
    public :: values_assoc_legendre_p
    public :: values_legendre_p_derivatives
    public :: values_assoc_legendre_p_derivatives
    public :: values_legendre_p_all
    public :: values_assoc_legendre_p_all
    public :: values_lqn
    public :: values_lqmn
contains

    pure subroutine values_legendre_p(n, z, value, status)
        !! Transport legendre_p without changing the native numerical convention.
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        complex(dp), allocatable, intent(out) :: value(:) !! shape (one); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (size(z) /= 1) return
        allocate(value(1))
        value(1) = native_legendre_p(n=n, z=z(1))
        status = 0
    end subroutine values_legendre_p

    pure subroutine values_assoc_legendre_p(n, m, z, branch_cut, norm, value, status)
        !! Transport assoc_legendre_p without changing the native numerical convention.
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        integer, intent(in) :: m !! integer order; table requests use the nonnegative maximum
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        integer, intent(in) :: branch_cut !! branch convention, 2 or 3; Python default 2
        logical, intent(in) :: norm !! use spherical normalization; Python default false
        complex(dp), allocatable, intent(out) :: value(:) !! shape (one); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (m < -32766 .or. m > 32766) return
        if (size(z) /= 1) return
        allocate(value(1))
        value(1) = native_assoc_legendre_p(n=n, m=m, z=z(1), branch_cut=branch_cut, norm=norm)
        status = 0
    end subroutine values_assoc_legendre_p

    pure subroutine values_legendre_p_derivatives(n, z, diff_n, values, status)
        !! Transport legendre_p_derivatives without changing the native numerical convention.
        !! Required extent: derivative_count = diff_n+1.
        !! @dimension derivative_count = size(values)
        !! @require derivative_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        integer, intent(in) :: diff_n !! highest derivative order, 0..32766
        complex(dp), allocatable, intent(out) :: values(:) !! shape (derivative_count); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (diff_n < 0 .or. diff_n > 32766) return
        if (size(z) /= 1) return
        allocate(values(0:diff_n))
        call native_legendre_p_derivatives( &
            n=n, z=z(1), diff_n=diff_n, values=values)
        status = 0
    end subroutine values_legendre_p_derivatives

    pure subroutine values_assoc_legendre_p_derivatives(n, m, z, diff_n, branch_cut, norm, values, status)
        !! Transport assoc_legendre_p_derivatives without changing the native numerical convention.
        !! Required extent: derivative_count = diff_n+1.
        !! @dimension derivative_count = size(values)
        !! @require derivative_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        integer, intent(in) :: m !! integer order; table requests use the nonnegative maximum
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        integer, intent(in) :: diff_n !! highest derivative order, 0..32766
        integer, intent(in) :: branch_cut !! branch convention, 2 or 3; Python default 2
        logical, intent(in) :: norm !! use spherical normalization; Python default false
        complex(dp), allocatable, intent(out) :: values(:) !! shape (derivative_count); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (m < -32766 .or. m > 32766) return
        if (diff_n < 0 .or. diff_n > 32766) return
        if (size(z) /= 1) return
        allocate(values(0:diff_n))
        call native_assoc_legendre_p_derivatives( &
            n=n, m=m, z=z(1), diff_n=diff_n, branch_cut=branch_cut, norm=norm, values=values)
        status = 0
    end subroutine values_assoc_legendre_p_derivatives

    pure subroutine values_legendre_p_all(n, z, diff_n, values, status)
        !! Transport legendre_p_all without changing the native numerical convention.
        !! Required extent: derivative_count = diff_n+1.
        !! Required extent: degree_count = n+1.
        !! @dimension derivative_count = size(values,1)
        !! @require derivative_count >= 1
        !! @dimension degree_count = size(values,2)
        !! @require degree_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        integer, intent(in) :: diff_n !! highest derivative order, 0..32766
        complex(dp), allocatable, intent(out) :: values(:, :) !! shape (derivative_count,degree_count); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < 0 .or. n > 32766) return
        if (diff_n < 0 .or. diff_n > 32766) return
        if (size(z) /= 1) return
        call native_legendre_p_all( &
            n=n, z=z(1), diff_n=diff_n, &
            values=values, status=status)
    end subroutine values_legendre_p_all

    pure subroutine values_assoc_legendre_p_all(n, m, z, diff_n, branch_cut, norm, values, status)
        !! Transport assoc_legendre_p_all without changing the native numerical convention.
        !! Required extent: derivative_count = diff_n+1.
        !! Required extent: degree_count = n+1.
        !! Required extent: order_count = 2*m+1.
        !! @dimension derivative_count = size(values,1)
        !! @require derivative_count >= 1
        !! @dimension degree_count = size(values,2)
        !! @require degree_count >= 1
        !! @dimension order_count = size(values,3)
        !! @require order_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        integer, intent(in) :: m !! integer order; table requests use the nonnegative maximum
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        integer, intent(in) :: diff_n !! highest derivative order, 0..32766
        integer, intent(in) :: branch_cut !! branch convention, 2 or 3; Python default 2
        logical, intent(in) :: norm !! use spherical normalization; Python default false
        complex(dp), allocatable, intent(out) :: values(:, :, :) !! shape (derivative_count,degree_count,order_count)
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < 0 .or. n > 32766) return
        if (m < 0 .or. m > 32766) return
        if (diff_n < 0 .or. diff_n > 32766) return
        if (size(z) /= 1) return
        call native_assoc_legendre_p_all( &
            n=n, m=m, z=z(1), diff_n=diff_n, branch_cut=branch_cut, norm=norm, &
            values=values, status=status)
    end subroutine values_assoc_legendre_p_all

    pure subroutine values_lqn(n, z, qn, qnd, status)
        !! Transport lqn without changing the native numerical convention.
        !! Required extent: degree_count = n+1.
        !! @dimension degree_count = size(qn)
        !! @require degree_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        complex(dp), allocatable, intent(out) :: qn(:) !! shape (degree_count); native-order result
        complex(dp), allocatable, intent(out) :: qnd(:) !! shape (degree_count); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (n < 0 .or. n > 32766) return
        if (size(z) /= 1) return
        call native_lqn( &
            n=n, z=z(1), &
            qn=qn, qnd=qnd, status=status)
    end subroutine values_lqn

    pure subroutine values_lqmn(m, n, z, qmn, qmnd, status)
        !! Transport lqmn without changing the native numerical convention.
        !! Required extent: order_count = m+1.
        !! Required extent: degree_count = n+1.
        !! @dimension order_count = size(qmn,1)
        !! @require order_count >= 1
        !! @dimension degree_count = size(qmn,2)
        !! @require degree_count >= 1
        !! @dimension one = size(z)
        !! @require one >= 1
        integer, intent(in) :: m !! integer order; table requests use the nonnegative maximum
        integer, intent(in) :: n !! integer degree; table requests require nonnegative values
        complex(dp), intent(in) :: z(:) !! shape (one); one complex evaluation argument; one = 1
        complex(dp), allocatable, intent(out) :: qmn(:, :) !! shape (order_count,degree_count); native-order result
        complex(dp), allocatable, intent(out) :: qmnd(:, :) !! shape (order_count,degree_count); native-order result
        integer, intent(out) :: status !! 0 success; 1 invalid request; native NaNs retained

        status = 1
        if (m < 0 .or. m > 32766) return
        if (n < 0 .or. n > 32766) return
        if (size(z) /= 1) return
        call native_lqmn( &
            m=m, n=n, z=z(1), &
            qmn=qmn, qmnd=qmnd, status=status)
    end subroutine values_lqmn

end module scifort_complex_associated_legendre_values_bridge
