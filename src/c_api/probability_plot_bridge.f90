! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_probability_plot_bridge
    !! Nonterminating adapters for the native named-distribution probability plots.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_probability_plot, only : native_probplot => probplot, &
        native_ppcc_max => ppcc_max, native_ppcc_plot => ppcc_plot, &
        native_boxcox_normplot => boxcox_normplot, native_yeojohnson_normplot => yeojohnson_normplot
    implicit none
    private
    public :: plot_probplot, plot_ppcc_max, plot_ppcc_plot
    public :: plot_boxcox_normplot, plot_yeojohnson_normplot
contains
    subroutine plot_probplot(x, params, distribution, fit, quantiles, ordered, slope, intercept, r, status)
        !! Form a named probability plot, preserving native numerical NaNs/infinities.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension p = size(params)
        !! @require p >= 0
        !! @when n == 0: outputs are empty, slope/intercept NaN and r zero
        !! Outputs match n; parameter count is 0:2 for IDs 1:5 and 1:3 for IDs 6:10.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations
        integer, intent(in) :: distribution !! named-distribution ID in [1,10]; see API table
        real(dp), intent(in) :: params(:) !! shape (p); shapes followed by optional loc and scale
        integer, intent(in) :: fit !! 1 to fit a line, 0 to return only quantiles/order statistics
        real(dp), intent(out) :: quantiles(:) !! shape (n); theoretical quantiles
        real(dp), intent(out) :: ordered(:) !! shape (n); sorted observations
        real(dp), intent(out) :: slope !! fitted slope; NaN when disabled or undefined
        real(dp), intent(out) :: intercept !! fitted intercept; NaN when disabled or undefined
        real(dp), intent(out) :: r !! Pearson correlation; zero for empty input
        integer, intent(out) :: status !! 0 valid call; 1 mismatched outputs; 2 invalid option/count
        real(dp), allocatable :: q(:), y(:)
        character(len=12) :: name
        integer :: nshapes

        status = 1
        if (size(quantiles) /= size(x) .or. size(ordered) /= size(x)) return
        status = 2
        name = distribution_name(distribution)
        if (len_trim(name) == 0) return
        if (fit /= 0 .and. fit /= 1) return
        nshapes = 0
        if (distribution >= 6) nshapes = 1
        if (size(params) < nshapes .or. size(params) > nshapes+2) return
        call native_probplot(x, q, y, slope, intercept, r, dist=name, sparams=params, fit=fit == 1)
        quantiles = q
        ordered = y
        status = 0
    end subroutine plot_probplot

    subroutine plot_ppcc_max(x, bracket, distribution, shape, status)
        !! Find a native PPCC shape maximum after rejecting unsafe search inputs.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension b = size(bracket)
        !! @require b >= 0
        !! Require n>=2 finite nonconstant data; b=0 uses the default, otherwise b=2 or 3.
        !! Nonempty brackets are finite and strictly increasing; three entries fix outer limits.
        real(dp), intent(in) :: x(:) !! shape (n); finite nonconstant sample, n>=2
        real(dp), intent(in) :: bracket(:) !! shape (b); empty default or increasing search bracket
        integer, intent(in) :: distribution !! one-shape distribution ID in [6,10]
        real(dp), intent(out) :: shape !! native search result; no new convergence guarantee
        integer, intent(out) :: status !! 0 valid call; 2 invalid distribution/sample/bracket
        character(len=12) :: name
        integer :: i

        status = 2
        name = distribution_name(distribution)
        if (distribution < 6 .or. len_trim(name) == 0) return
        if (size(x) < 2) return
        if (.not. all(ieee_is_finite(x))) return
        if (maxval(x) == minval(x)) return
        if (.not. all(ieee_is_finite(bracket))) return
        select case (size(bracket))
        case (0)
            shape = native_ppcc_max(x, dist=name)
        case (2,3)
            do i = 2, size(bracket)
                if (bracket(i) <= bracket(i-1)) return
            end do
            shape = native_ppcc_max(x, brack=bracket, dist=name)
        case default
            return
        end select
        status = 0
    end subroutine plot_ppcc_max

    subroutine plot_ppcc_plot(x, lower, upper, distribution, grid, correlations, n_used, status)
        !! Evaluate PPCC on a named-distribution shape grid in caller-owned storage.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension g = size(grid)
        !! @require g >= 0
        !! @when n == 0: correlations are zero at all g requested shape values
        !! Matching outputs have capacity g; valid calls use all g entries, including g=0.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations, possibly empty
        real(dp), intent(in) :: lower !! finite lower shape bound
        real(dp), intent(in) :: upper !! finite upper shape bound, greater than lower
        integer, intent(in) :: distribution !! one-shape distribution ID in [6,10]
        real(dp), intent(out) :: grid(:) !! shape (g); allocated-by-caller shape grid
        real(dp), intent(out) :: correlations(:) !! shape (g); probability-plot correlations
        integer, intent(out) :: n_used !! number of initialized grid entries on success
        integer, intent(out) :: status !! 0 valid call; 1 mismatched buffers; 2 invalid option/bounds
        real(dp), allocatable :: a(:), b(:)
        character(len=12) :: name

        status = 1
        if (size(correlations) /= size(grid)) return
        status = 2
        name = distribution_name(distribution)
        if (distribution < 6 .or. len_trim(name) == 0) return
        if (.not. ieee_is_finite(lower) .or. .not. ieee_is_finite(upper)) return
        if (upper <= lower) return
        call native_ppcc_plot(x, lower, upper, a, b, dist=name, n=size(grid))
        grid = a
        correlations = b
        n_used = size(a)
        status = 0
    end subroutine plot_ppcc_plot

    subroutine plot_boxcox_normplot(x, lower, upper, grid, correlations, n_used, status)
        !! Evaluate the native boxcox normality plot in caller-owned buffers.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension g = size(grid)
        !! @require g >= 0
        !! @when n == 0: n_used is zero and all capacity entries are NaN
        !! Matching outputs have capacity g; only entries 1:n_used are meaningful.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations; positive when nonempty
        real(dp), intent(in) :: lower !! finite lower power bound for nonempty samples
        real(dp), intent(in) :: upper !! finite upper power bound, greater than lower when nonempty
        real(dp), intent(out) :: grid(:) !! shape (g); transform-power buffer
        real(dp), intent(out) :: correlations(:) !! shape (g); normality correlations
        integer, intent(out) :: n_used !! initialized prefix length; zero for empty sample
        integer, intent(out) :: status !! 0 valid call; 1 mismatched buffers; 2 invalid bounds/data

        call normplot_buffers(x, lower, upper, grid, correlations, n_used, status, .false.)
    end subroutine plot_boxcox_normplot

    subroutine plot_yeojohnson_normplot(x, lower, upper, grid, correlations, n_used, status)
        !! Evaluate the native yeojohnson normality plot in caller-owned buffers.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension g = size(grid)
        !! @require g >= 0
        !! @when n == 0: n_used is zero and all capacity entries are NaN
        !! Matching outputs have capacity g; only entries 1:n_used are meaningful.
        real(dp), intent(in) :: x(:) !! shape (n); sample observations
        real(dp), intent(in) :: lower !! finite lower power bound for nonempty samples
        real(dp), intent(in) :: upper !! finite upper power bound, greater than lower when nonempty
        real(dp), intent(out) :: grid(:) !! shape (g); transform-power buffer
        real(dp), intent(out) :: correlations(:) !! shape (g); normality correlations
        integer, intent(out) :: n_used !! initialized prefix length; zero for empty sample
        integer, intent(out) :: status !! 0 valid call; 1 mismatched buffers; 2 invalid bounds/data

        call normplot_buffers(x, lower, upper, grid, correlations, n_used, status, .true.)
    end subroutine plot_yeojohnson_normplot

    subroutine normplot_buffers(x, lower, upper, grid, correlations, n_used, status, is_yj)
        !! Share the two normality-plot buffer/validation paths without altering native numerics.
        !! n=size(x)>=0 and g=size(grid)>=0; correlations must have shape (g).
        !! Empty samples give n_used=0 and NaN capacity entries before checking bounds/data.
        real(dp), intent(in) :: x(:) !! shape (n); sample, positive for nonempty Box-Cox
        real(dp), intent(in) :: lower !! finite lower transform power for nonempty samples
        real(dp), intent(in) :: upper !! finite upper transform power, greater than lower
        real(dp), intent(out) :: grid(:) !! shape (g); power buffer, meaningful through n_used
        real(dp), intent(out) :: correlations(:) !! shape (g); matching correlation buffer
        integer, intent(out) :: n_used !! valid prefix length on success
        integer, intent(out) :: status !! 0 valid call; 1 mismatched lengths; 2 invalid bounds/data
        logical, intent(in) :: is_yj !! select Yeo-Johnson; otherwise use Box-Cox
        real(dp), allocatable :: a(:), b(:)

        status = 1
        if (size(correlations) /= size(grid)) return
        if (size(x) == 0) then
            grid = quiet_nan(0.0_dp)
            correlations = quiet_nan(0.0_dp)
            n_used = 0
            status = 0
            return
        end if
        status = 2
        if (.not. ieee_is_finite(lower) .or. .not. ieee_is_finite(upper)) return
        if (upper <= lower) return
        if (.not. is_yj) then
            if (any(x <= 0.0_dp)) return
        end if
        if (is_yj) then
            call native_yeojohnson_normplot(x, lower, upper, a, b, n=size(grid))
        else
            call native_boxcox_normplot(x, lower, upper, a, b, n=size(grid))
        end if
        grid = a
        correlations = b
        n_used = size(a)
        status = 0
    end subroutine normplot_buffers

    pure function distribution_name(id) result(name)
        !! Map stable IDs to native names; unsupported IDs give an empty name.
        integer, intent(in) :: id !! distribution ID in [1,10] for a supported name
        character(len=12) :: name

        select case (id)
        case (1)
            name = 'norm'
        case (2)
            name = 'logistic'
        case (3)
            name = 'expon'
        case (4)
            name = 'laplace'
        case (5)
            name = 'cauchy'
        case (6)
            name = 'tukeylambda'
        case (7)
            name = 'weibull_min'
        case (8)
            name = 't'
        case (9)
            name = 'loggamma'
        case (10)
            name = 'gamma'
        case default
            name = ''
        end select
    end function distribution_name
end module scifort_probability_plot_bridge
