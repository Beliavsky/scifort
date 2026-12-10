! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_quadrature_bridge
    use scifort_kinds, only : dp
    use scifort_integrate_quadrature, only : trapezoid, simpson, romb, &
        cumulative_trapezoid, cumulative_simpson, fixed_quad, newton_cotes
    implicit none
    private
    public :: quadrature_trapezoid, quadrature_simpson, quadrature_romb
    public :: quadrature_cumulative_trapezoid, quadrature_cumulative_simpson
    public :: quadrature_fixed_quad, quadrature_newton_cotes_order, quadrature_newton_cotes_nodes
    abstract interface
        function integrand(x) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x !! integration point
            real(dp) :: value
        end function
    end interface
contains

    subroutine quadrature_trapezoid(y, x, dx, value, status)
        !! @dimension n = size(y)
        !! @require n >= 0
        !! @dimension p = size(x)
        !! @require p >= 0
        !! Integrate sampled data using the native trapezoid rule.
        !! n=size(y)>=0; p=size(x) is zero to omit coordinates, otherwise p=n.
        real(dp), intent(in) :: y(:) !! shape (n); sampled values in integration order
        real(dp), intent(in) :: x(:) !! shape (p); coordinates, or empty for uniform spacing
        real(dp), intent(in) :: dx !! spacing used only when coordinates are omitted
        real(dp), intent(out) :: value !! native integral, possibly NaN
        integer, intent(out) :: status !! 0 success; 1 shape; 2 argument; 3 numerical failure
        status = 1
        if (size(x) /= 0 .and. size(x) /= size(y)) return
        if (size(x) == 0) then
            value = trapezoid(y, dx=dx, status=status)
        else
            value = trapezoid(y, x=x, status=status)
        end if
    end subroutine

    subroutine quadrature_simpson(y, x, dx, value, status)
        !! @dimension n = size(y)
        !! @require n >= 0
        !! @dimension p = size(x)
        !! @require p >= 0
        !! Integrate sampled data using the native simpson rule.
        !! n=size(y)>=0; p=size(x) is zero to omit coordinates, otherwise p=n.
        real(dp), intent(in) :: y(:) !! shape (n); sampled values in integration order
        real(dp), intent(in) :: x(:) !! shape (p); coordinates, or empty for uniform spacing
        real(dp), intent(in) :: dx !! spacing used only when coordinates are omitted
        real(dp), intent(out) :: value !! native integral, possibly NaN
        integer, intent(out) :: status !! 0 success; 1 shape; 2 argument; 3 numerical failure
        status = 1
        if (size(x) /= 0 .and. size(x) /= size(y)) return
        if (size(x) == 0) then
            value = simpson(y, dx=dx, status=status)
        else
            value = simpson(y, x=x, status=status)
        end if
    end subroutine

    subroutine quadrature_romb(y, dx, value, status)
        !! @dimension n = size(y)
        !! @require n >= 0
        !! Integrate equally spaced samples by native Romberg extrapolation.
        !! n=size(y); successful calls require n=2**k+1, k>=0.
        real(dp), intent(in) :: y(:) !! shape (n); equally spaced sampled values
        real(dp), intent(in) :: dx !! sample spacing
        real(dp), intent(out) :: value !! native integral, NaN for invalid count
        integer, intent(out) :: status !! 0 success; 1 invalid sample count
        value = romb(y, dx=dx, status=status)
    end subroutine

    subroutine quadrature_cumulative_trapezoid(y, x, dx, has_initial, initial, values, status)
        !! @dimension n = size(y)
        !! @require n >= 0
        !! @dimension p = size(x)
        !! @require p >= 0
        !! @dimension m = size(values)
        !! @require m >= 0
        !! Evaluate native cumulative_trapezoid in caller-owned storage.
        !! n=size(y)>=1; p=size(x) is zero or n; m=size(values)=n-1+has_initial.
        !! has_initial is 0 or 1; invalid input leaves values undefined.
        real(dp), intent(in) :: y(:) !! shape (n); sampled values in integration order
        real(dp), intent(in) :: x(:) !! shape (p); coordinates, or empty for uniform spacing
        real(dp), intent(in) :: dx !! spacing used only when coordinates are omitted
        integer, intent(in) :: has_initial !! 1 supplies initial, 0 omits it
        real(dp), intent(in) :: initial !! native initial value; ignored when omitted
        real(dp), intent(out) :: values(:) !! shape (m); cumulative integrals
        integer, intent(out) :: status !! 0 success; 1 shape; 2 argument; 3 numerical failure
        real(dp), allocatable :: result_values(:)
        status = 2
        if (has_initial /= 0 .and. has_initial /= 1) return
        status = 1
        if (size(y) < 1) return
        if (size(x) /= 0 .and. size(x) /= size(y)) return
        if (size(values) /= size(y)-1+has_initial) return
        if (size(x) == 0) then
            if (has_initial == 1) then
                result_values = cumulative_trapezoid(y, dx=dx, initial=initial, status=status)
            else
                result_values = cumulative_trapezoid(y, dx=dx, status=status)
            end if
        else
            if (has_initial == 1) then
                result_values = cumulative_trapezoid(y, x=x, initial=initial, status=status)
            else
                result_values = cumulative_trapezoid(y, x=x, status=status)
            end if
        end if
        if (status == 0) values = result_values
    end subroutine

    subroutine quadrature_cumulative_simpson(y, x, dx, has_initial, initial, values, status)
        !! @dimension n = size(y)
        !! @require n >= 0
        !! @dimension p = size(x)
        !! @require p >= 0
        !! @dimension m = size(values)
        !! @require m >= 0
        !! Evaluate native cumulative_simpson in caller-owned storage.
        !! n=size(y)>=1; p=size(x) is zero or n; m=size(values)=n-1+has_initial.
        !! has_initial is 0 or 1; invalid input leaves values undefined.
        real(dp), intent(in) :: y(:) !! shape (n); sampled values in integration order
        real(dp), intent(in) :: x(:) !! shape (p); coordinates, or empty for uniform spacing
        real(dp), intent(in) :: dx !! spacing used only when coordinates are omitted
        integer, intent(in) :: has_initial !! 1 supplies initial, 0 omits it
        real(dp), intent(in) :: initial !! native initial value; ignored when omitted
        real(dp), intent(out) :: values(:) !! shape (m); cumulative integrals
        integer, intent(out) :: status !! 0 success; 1 shape; 2 argument; 3 numerical failure
        real(dp), allocatable :: result_values(:)
        status = 2
        if (has_initial /= 0 .and. has_initial /= 1) return
        status = 1
        if (size(y) < 1) return
        if (size(x) /= 0 .and. size(x) /= size(y)) return
        if (size(values) /= size(y)-1+has_initial) return
        if (size(x) == 0) then
            if (has_initial == 1) then
                result_values = cumulative_simpson(y, dx=dx, initial=initial, status=status)
            else
                result_values = cumulative_simpson(y, dx=dx, status=status)
            end if
        else
            if (has_initial == 1) then
                result_values = cumulative_simpson(y, x=x, initial=initial, status=status)
            else
                result_values = cumulative_simpson(y, x=x, status=status)
            end if
        end if
        if (status == 0) values = result_values
    end subroutine

    recursive subroutine quadrature_fixed_quad(f, a, b, order, value, status)
        !! Integrate a scalar callback with the native fixed Gauss-Legendre rule.
        procedure(integrand) :: f !! caller integrand, invoked synchronously
        real(dp), intent(in) :: a !! finite lower integration bound
        real(dp), intent(in) :: b !! finite upper integration bound; reversal permitted
        integer, intent(in) :: order !! quadrature order, >=1
        real(dp), intent(out) :: value !! native quadrature value; no error estimate
        integer, intent(out) :: status !! 0 success; 2 invalid argument; 3 numerical failure
        value = fixed_quad(f, a, b, n=order, status=status)
    end subroutine

    subroutine quadrature_newton_cotes_order(weights, error_coeff, status)
        !! @dimension m = size(weights)
        !! @require m >= 0
        !! Compute the native equally spaced Newton-Cotes rule.
        !! m=size(weights)>=2; rule order is m-1; relative nodes are 0:m-1.
        real(dp), intent(out) :: weights(:) !! shape (m); integration weights
        real(dp), intent(out) :: error_coeff !! leading derivative error coefficient
        integer, intent(out) :: status !! 0 success; 2 invalid order; 3 numerical failure
        real(dp), allocatable :: w(:)
        status = 2
        if (size(weights) < 2) return
        call newton_cotes(size(weights)-1, w, error_coeff, status)
        if (size(w) == size(weights)) weights = w
    end subroutine

    subroutine quadrature_newton_cotes_nodes(nodes, equal, weights, error_coeff, status)
        !! @dimension m = size(nodes)
        !! @require m >= 0
        !! Compute the native Newton-Cotes rule for caller relative nodes.
        !! m=size(nodes)>=2; size(weights)=m. Endpoints must be 0 and m-1.
        !! Guard short vectors before the native endpoint expression indexes them.
        real(dp), intent(in) :: nodes(:) !! shape (m); relative node positions
        integer, intent(in) :: equal !! 1 requests equal-spacing rule; 0 auto-detects it
        real(dp), intent(out) :: weights(:) !! shape (m); integration weights
        real(dp), intent(out) :: error_coeff !! leading derivative error coefficient
        integer, intent(out) :: status !! 0 success; 1 shape; 2 argument; 3 numerical failure
        real(dp), allocatable :: w(:)
        status = 1
        if (size(weights) /= size(nodes)) return
        status = 2
        if (size(nodes) < 2) return
        if (equal /= 0 .and. equal /= 1) return
        call newton_cotes(nodes, w, error_coeff, equal=equal == 1, status=status)
        if (size(w) == size(weights)) weights = w
    end subroutine
end module
