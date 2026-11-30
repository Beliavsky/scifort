! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_johnsonsb_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_johnsonsb, only : &
        native_pdf => johnsonsb_pdf, &
        native_logpdf => johnsonsb_logpdf, &
        native_cdf => johnsonsb_cdf, &
        native_sf => johnsonsb_sf, &
        native_logcdf => johnsonsb_logcdf, &
        native_logsf => johnsonsb_logsf, &
        native_ppf => johnsonsb_ppf, &
        native_isf => johnsonsb_isf
    implicit none
    private
    public :: johnsonsb_pdf
    public :: johnsonsb_logpdf
    public :: johnsonsb_cdf
    public :: johnsonsb_sf
    public :: johnsonsb_logcdf
    public :: johnsonsb_logsf
    public :: johnsonsb_ppf
    public :: johnsonsb_isf
contains

    pure elemental function johnsonsb_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function johnsonsb_pdf

    pure elemental function johnsonsb_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function johnsonsb_logpdf

    pure elemental function johnsonsb_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function johnsonsb_cdf

    pure elemental function johnsonsb_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function johnsonsb_sf

    pure elemental function johnsonsb_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function johnsonsb_logcdf

    pure elemental function johnsonsb_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function johnsonsb_logsf

    pure elemental function johnsonsb_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function johnsonsb_ppf

    pure elemental function johnsonsb_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsb isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function johnsonsb_isf
end module scifort_johnsonsb_probability_bridge
