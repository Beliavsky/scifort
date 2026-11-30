! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_zipfian_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_zipfian, only : &
        native_pmf => zipfian_pmf, &
        native_logpmf => zipfian_logpmf, &
        native_cdf => zipfian_cdf, &
        native_sf => zipfian_sf, &
        native_logcdf => zipfian_logcdf, &
        native_logsf => zipfian_logsf, &
        native_ppf => zipfian_ppf, &
        native_isf => zipfian_isf
    implicit none
    private
    public :: zipfian_pmf
    public :: zipfian_logpmf
    public :: zipfian_cdf
    public :: zipfian_sf
    public :: zipfian_logcdf
    public :: zipfian_logsf
    public :: zipfian_ppf
    public :: zipfian_isf
contains

    pure elemental function zipfian_pmf(k, a, n, loc) result(y)
        !! Evaluate native zipfian pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, a, n, loc)
    end function zipfian_pmf

    pure elemental function zipfian_logpmf(k, a, n, loc) result(y)
        !! Evaluate native zipfian logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, a, n, loc)
    end function zipfian_logpmf

    pure elemental function zipfian_cdf(k, a, n, loc) result(y)
        !! Evaluate native zipfian cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); shifted floor is used
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, a, n, loc)
    end function zipfian_cdf

    pure elemental function zipfian_sf(k, a, n, loc) result(y)
        !! Evaluate native zipfian sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); shifted floor is used
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, a, n, loc)
    end function zipfian_sf

    pure elemental function zipfian_logcdf(k, a, n, loc) result(y)
        !! Evaluate native zipfian logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, a, n, loc)
    end function zipfian_logcdf

    pure elemental function zipfian_logsf(k, a, n, loc) result(y)
        !! Evaluate native zipfian logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, a, n, loc)
    end function zipfian_logsf

    pure elemental function zipfian_ppf(q, a, n, loc) result(y)
        !! Evaluate native zipfian ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, a, n, loc)
    end function zipfian_ppf

    pure elemental function zipfian_isf(q, a, n, loc) result(y)
        !! Evaluate native zipfian isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, a, n, loc)
    end function zipfian_isf
end module scifort_zipfian_probability_bridge
