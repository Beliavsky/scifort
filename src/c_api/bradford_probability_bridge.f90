! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_bradford_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_bradford, only : &
        native_pdf => bradford_pdf, &
        native_logpdf => bradford_logpdf, &
        native_cdf => bradford_cdf, &
        native_sf => bradford_sf, &
        native_logcdf => bradford_logcdf, &
        native_logsf => bradford_logsf, &
        native_ppf => bradford_ppf, &
        native_isf => bradford_isf
    implicit none
    private
    public :: bradford_pdf
    public :: bradford_logpdf
    public :: bradford_cdf
    public :: bradford_sf
    public :: bradford_logcdf
    public :: bradford_logsf
    public :: bradford_ppf
    public :: bradford_isf
contains

    pure elemental function bradford_pdf(x, c, loc, scale) result(y)
        !! Evaluate native bradford pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function bradford_pdf

    pure elemental function bradford_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native bradford logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function bradford_logpdf

    pure elemental function bradford_cdf(x, c, loc, scale) result(y)
        !! Evaluate native bradford cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function bradford_cdf

    pure elemental function bradford_sf(x, c, loc, scale) result(y)
        !! Evaluate native bradford sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function bradford_sf

    pure elemental function bradford_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native bradford logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function bradford_logcdf

    pure elemental function bradford_logsf(x, c, loc, scale) result(y)
        !! Evaluate native bradford logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function bradford_logsf

    pure elemental function bradford_ppf(q, c, loc, scale) result(y)
        !! Evaluate native bradford ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function bradford_ppf

    pure elemental function bradford_isf(q, c, loc, scale) result(y)
        !! Evaluate native bradford isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function bradford_isf
end module scifort_bradford_probability_bridge
