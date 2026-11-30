! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nakagami_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_nakagami, only : &
        native_pdf => nakagami_pdf, &
        native_logpdf => nakagami_logpdf, &
        native_cdf => nakagami_cdf, &
        native_sf => nakagami_sf, &
        native_logcdf => nakagami_logcdf, &
        native_logsf => nakagami_logsf, &
        native_ppf => nakagami_ppf, &
        native_isf => nakagami_isf
    implicit none
    private
    public :: nakagami_pdf
    public :: nakagami_logpdf
    public :: nakagami_cdf
    public :: nakagami_sf
    public :: nakagami_logcdf
    public :: nakagami_logsf
    public :: nakagami_ppf
    public :: nakagami_isf
contains

    pure elemental function nakagami_pdf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, nu, loc, scale)
    end function nakagami_pdf

    pure elemental function nakagami_logpdf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, nu, loc, scale)
    end function nakagami_logpdf

    pure elemental function nakagami_cdf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, nu, loc, scale)
    end function nakagami_cdf

    pure elemental function nakagami_sf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, nu, loc, scale)
    end function nakagami_sf

    pure elemental function nakagami_logcdf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, nu, loc, scale)
    end function nakagami_logcdf

    pure elemental function nakagami_logsf(x, nu, loc, scale) result(y)
        !! Evaluate native nakagami logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, nu, loc, scale)
    end function nakagami_logsf

    pure elemental function nakagami_ppf(q, nu, loc, scale) result(y)
        !! Evaluate native nakagami ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, nu, loc, scale)
    end function nakagami_ppf

    pure elemental function nakagami_isf(q, nu, loc, scale) result(y)
        !! Evaluate native nakagami isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, nu, loc, scale)
    end function nakagami_isf
end module scifort_nakagami_probability_bridge
