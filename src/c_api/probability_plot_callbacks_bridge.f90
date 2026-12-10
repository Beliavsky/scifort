! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_probability_plot_callbacks_bridge
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_probability_plot, only : native_probplot => probplot, &
        native_ppcc_max => ppcc_max, native_ppcc_plot => ppcc_plot
    implicit none
    private
    public :: callbacks_probplot, callbacks_ppcc_max, callbacks_ppcc_plot
    abstract interface
        function parameter_ppf(probability, params) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: probability !! probability at which to evaluate the inverse CDF
            real(dp), intent(in) :: params(:) !! caller-defined parameters; unrestricted length
            real(dp) :: value
        end function
    end interface
contains

    recursive subroutine callbacks_probplot(x, params, ppf_func, fit, quantiles, ordered, slope, intercept, r, status)
        !! Form a custom-PPF probability plot, preserving native numerical NaNs/infinities.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension p = size(params)
        !! @require p >= 0
        !! @when n == 0: outputs are empty, slope/intercept NaN and r zero
        !! Outputs match n; params has unrestricted length, including zero, as defined by the callback.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations
        procedure(parameter_ppf) :: ppf_func !! caller inverse CDF of probability and parameters
        real(dp), intent(in) :: params(:) !! shape (p); callback-defined parameters; empty permitted
        integer, intent(in) :: fit !! 1 to fit a line, 0 to return only quantiles/order statistics
        real(dp), intent(out) :: quantiles(:) !! shape (n); theoretical quantiles
        real(dp), intent(out) :: ordered(:) !! shape (n); sorted observations
        real(dp), intent(out) :: slope !! fitted slope; NaN when disabled or undefined
        real(dp), intent(out) :: intercept !! fitted intercept; NaN when disabled or undefined
        real(dp), intent(out) :: r !! Pearson correlation; zero for empty input
        integer, intent(out) :: status !! 0 valid call; 1 mismatched outputs; 2 invalid option/count
        real(dp), allocatable :: q(:), y(:)

        status = 1
        if (size(quantiles) /= size(x) .or. size(ordered) /= size(x)) return
        status = 2
        if (fit /= 0 .and. fit /= 1) return
        call native_probplot(x, q, y, slope, intercept, r, ppf=ppf_func, sparams=params, fit=fit == 1)
        quantiles = q
        ordered = y
        status = 0
    end subroutine callbacks_probplot

    recursive subroutine callbacks_ppcc_max(x, bracket, ppf_func, shape, status)
        !! Find a native PPCC shape maximum after rejecting unsafe search inputs.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension b = size(bracket)
        !! @require b >= 0
        !! Require n>=2 finite nonconstant data; b=0 uses the default, otherwise b=2 or 3.
        !! Nonempty brackets are finite and strictly increasing; three entries fix outer limits.
        real(dp), intent(in) :: x(:) !! shape (n); finite nonconstant sample, n>=2
        real(dp), intent(in) :: bracket(:) !! shape (b); empty default or increasing search bracket
        procedure(parameter_ppf) :: ppf_func !! caller inverse CDF of probability and parameters
        real(dp), intent(out) :: shape !! native search result; no new convergence guarantee
        integer, intent(out) :: status !! 0 valid call; 2 invalid sample/bracket
        integer :: i

        status = 2
        if (size(x) < 2) return
        if (.not. all(ieee_is_finite(x))) return
        if (maxval(x) == minval(x)) return
        if (.not. all(ieee_is_finite(bracket))) return
        select case (size(bracket))
        case (0)
            shape = native_ppcc_max(x, ppf=ppf_func)
        case (2,3)
            do i = 2, size(bracket)
                if (bracket(i) <= bracket(i-1)) return
            end do
            shape = native_ppcc_max(x, brack=bracket, ppf=ppf_func)
        case default
            return
        end select
        status = 0
    end subroutine callbacks_ppcc_max

    recursive subroutine callbacks_ppcc_plot(x, lower, upper, ppf_func, grid, correlations, n_used, status)
        !! Evaluate PPCC on a custom-PPF shape grid in caller-owned storage.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension g = size(grid)
        !! @require g >= 0
        !! @when n == 0: correlations are zero at all g requested shape values
        !! PPF callbacks receive one shape parameter; valid calls use all g entries, including g=0.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations, possibly empty
        real(dp), intent(in) :: lower !! finite lower shape bound
        real(dp), intent(in) :: upper !! finite upper shape bound, greater than lower
        procedure(parameter_ppf) :: ppf_func !! caller inverse CDF of probability and parameters
        real(dp), intent(out) :: grid(:) !! shape (g); allocated-by-caller shape grid
        real(dp), intent(out) :: correlations(:) !! shape (g); probability-plot correlations
        integer, intent(out) :: n_used !! number of initialized grid entries on success
        integer, intent(out) :: status !! 0 valid call; 1 mismatched buffers; 2 invalid bounds
        real(dp), allocatable :: a(:), b(:)

        status = 1
        if (size(correlations) /= size(grid)) return
        status = 2
        if (.not. ieee_is_finite(lower) .or. .not. ieee_is_finite(upper)) return
        if (upper <= lower) return
        call native_ppcc_plot(x, lower, upper, a, b, ppf=ppf_func, n=size(grid))
        grid = a
        correlations = b
        n_used = size(a)
        status = 0
    end subroutine callbacks_ppcc_plot
end module
