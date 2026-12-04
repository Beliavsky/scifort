! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_score_batch_bridge
    !! SciFort extension: batched standardized log densities/masses and native scores.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_ncf, only : &
        native_ncf => ncf_logpdf_derivatives
    use scifort_nct, only : &
        native_nct => nct_logpdf_derivatives
    use scifort_ncx2, only : &
        native_ncx2 => ncx2_logpdf_derivatives
    use scifort_skellam, only : &
        native_skellam => skellam_logpmf_derivatives
    use scifort_nchypergeom_fisher, only : &
        native_nchypergeom_fisher => nchypergeom_fisher_logpmf_derivative_odds
    use scifort_nchypergeom_wallenius, only : &
        native_nchypergeom_wallenius => nchypergeom_wallenius_logpmf_derivative_odds
    use scifort_gausshyper, only : &
        native_gausshyper => gausshyper_logpdf_derivatives
    use scifort_genhyperbolic, only : &
        native_genhyperbolic => genhyperbolic_logpdf_derivatives
    use scifort_geninvgauss, only : &
        native_geninvgauss => geninvgauss_logpdf_derivatives
    use scifort_norminvgauss, only : &
        native_norminvgauss => norminvgauss_logpdf_derivatives
    use scifort_landau, only : &
        native_landau => landau_logpdf_derivatives
    use scifort_ksone, only : &
        native_ksone => ksone_logpdf_derivative
    use scifort_ksone, only : native_ksone_logpdf => ksone_logpdf
    use scifort_kstwo, only : &
        native_kstwo => kstwo_logpdf_derivative
    use scifort_kstwo, only : native_kstwo_logpdf => kstwo_logpdf
    use scifort_kstwobign, only : &
        native_kstwobign => kstwobign_logpdf_derivative
    use scifort_kstwobign, only : native_kstwobign_logpdf => kstwobign_logpdf
    use scifort_irwinhall, only : &
        native_irwinhall => irwinhall_logpdf_derivative
    use scifort_irwinhall, only : native_irwinhall_logpdf => irwinhall_logpdf
    implicit none
    private
    public :: ncf_logpdf_derivatives
    public :: nct_logpdf_derivatives
    public :: ncx2_logpdf_derivatives
    public :: skellam_logpmf_derivatives
    public :: nchypergeom_fisher_logpmf_derivative_odds
    public :: nchypergeom_wallenius_logpmf_derivative_odds
    public :: gausshyper_logpdf_derivatives
    public :: genhyperbolic_logpdf_derivatives
    public :: geninvgauss_logpdf_derivatives
    public :: norminvgauss_logpdf_derivatives
    public :: landau_logpdf_derivatives
    public :: ksone_logpdf_derivative
    public :: kstwo_logpdf_derivative
    public :: kstwobign_logpdf_derivative
    public :: irwinhall_logpdf_derivative
contains

    pure subroutine ncf_logpdf_derivatives( &
        x, dfn, dfd, nc, &
        logf, ddfn, ddfd, dnc, dx, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(x)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: x(:) !! shape (nbatch); positive standardized observation
        real(dp), intent(in) :: dfn(:) !! shape (nbatch); finite positive numerator degrees of freedom
        real(dp), intent(in) :: dfd(:) !! shape (nbatch); finite positive denominator degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (nbatch); nonnegative noncentrality
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: ddfn(:) !! shape (nbatch); derivative with respect to dfn
        real(dp), intent(out) :: ddfd(:) !! shape (nbatch); derivative with respect to dfd
        real(dp), intent(out) :: dnc(:) !! shape (nbatch); derivative with respect to nc
        real(dp), intent(out) :: dx(:) !! shape (nbatch); derivative with respect to x
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(x,kind=int64) > int(huge(0),int64)) return
        if (size(dfn,kind=int64) > int(huge(0),int64)) return
        if (size(dfd,kind=int64) > int(huge(0),int64)) return
        if (size(nc,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(ddfn,kind=int64) > int(huge(0),int64)) return
        if (size(ddfd,kind=int64) > int(huge(0),int64)) return
        if (size(dnc,kind=int64) > int(huge(0),int64)) return
        if (size(dx,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(x)
        if (size(dfn) /= nbatch) return
        if (size(dfd) /= nbatch) return
        if (size(nc) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(ddfn) /= nbatch) return
        if (size(ddfd) /= nbatch) return
        if (size(dnc) /= nbatch) return
        if (size(dx) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. safe_mixture(nc(j))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                ddfn(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                ddfd(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dnc(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dx(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_ncf( &
                    x(j), dfn(j), dfd(j), nc(j), &
                    logf(j), ddfn(j), ddfd(j), dnc(j), dx(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(ddfn(j)) .or. &
                ieee_is_nan(ddfd(j)) .or. &
                ieee_is_nan(dnc(j)) .or. &
                ieee_is_nan(dx(j)))
        end do
        status = 0
    end subroutine ncf_logpdf_derivatives

    pure subroutine nct_logpdf_derivatives( &
        z, df, nc, &
        logf, ddf, dnc, dz, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: z(:) !! shape (nbatch); standardized observation
        real(dp), intent(in) :: df(:) !! shape (nbatch); positive degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (nbatch); finite noncentrality parameter
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: ddf(:) !! shape (nbatch); derivative with respect to df
        real(dp), intent(out) :: dnc(:) !! shape (nbatch); derivative with respect to nc
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(df,kind=int64) > int(huge(0),int64)) return
        if (size(nc,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(ddf,kind=int64) > int(huge(0),int64)) return
        if (size(dnc,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(df) /= nbatch) return
        if (size(nc) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(ddf) /= nbatch) return
        if (size(dnc) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            call native_nct( &
                z(j), df(j), nc(j), &
                logf(j), ddf(j), dnc(j), dz(j))
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(ddf(j)) .or. &
                ieee_is_nan(dnc(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine nct_logpdf_derivatives

    pure subroutine ncx2_logpdf_derivatives( &
        x, df, nc, &
        logf, ddf, dnc, dx, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(x)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: x(:) !! shape (nbatch); positive standardized observation
        real(dp), intent(in) :: df(:) !! shape (nbatch); positive degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (nbatch); nonnegative noncentrality parameter
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: ddf(:) !! shape (nbatch); derivative of log density with respect to df
        real(dp), intent(out) :: dnc(:) !! shape (nbatch); derivative of log density with respect to nc
        real(dp), intent(out) :: dx(:) !! shape (nbatch); derivative of log density with respect to x
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(x,kind=int64) > int(huge(0),int64)) return
        if (size(df,kind=int64) > int(huge(0),int64)) return
        if (size(nc,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(ddf,kind=int64) > int(huge(0),int64)) return
        if (size(dnc,kind=int64) > int(huge(0),int64)) return
        if (size(dx,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(x)
        if (size(df) /= nbatch) return
        if (size(nc) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(ddf) /= nbatch) return
        if (size(dnc) /= nbatch) return
        if (size(dx) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. safe_mixture(nc(j))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                ddf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dnc(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dx(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_ncx2( &
                    x(j), df(j), nc(j), &
                    logf(j), ddf(j), dnc(j), dx(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(ddf(j)) .or. &
                ieee_is_nan(dnc(j)) .or. &
                ieee_is_nan(dx(j)))
        end do
        status = 0
    end subroutine ncx2_logpdf_derivatives

    pure subroutine skellam_logpmf_derivatives( &
        k, mu1, mu2, &
        logf, dmu1, dmu2, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(k)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: k(:) !! shape (nbatch); integer-valued unshifted observation
        real(dp), intent(in) :: mu1(:) !! shape (nbatch); positive first Poisson mean
        real(dp), intent(in) :: mu2(:) !! shape (nbatch); positive second Poisson mean
        real(dp), intent(out) :: logf(:) !! shape (nbatch); log probability mass
        real(dp), intent(out) :: dmu1(:) !! shape (nbatch); derivative with respect to mu1
        real(dp), intent(out) :: dmu2(:) !! shape (nbatch); derivative with respect to mu2
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(k,kind=int64) > int(huge(0),int64)) return
        if (size(mu1,kind=int64) > int(huge(0),int64)) return
        if (size(mu2,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dmu1,kind=int64) > int(huge(0),int64)) return
        if (size(dmu2,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(k)
        if (size(mu1) /= nbatch) return
        if (size(mu2) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dmu1) /= nbatch) return
        if (size(dmu2) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. safe_skellam(k(j),mu1(j),mu2(j))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dmu1(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dmu2(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_skellam( &
                    k(j), mu1(j), mu2(j), &
                    logf(j), dmu1(j), dmu2(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dmu1(j)) .or. &
                ieee_is_nan(dmu2(j)))
        end do
        status = 0
    end subroutine skellam_logpmf_derivatives

    pure subroutine nchypergeom_fisher_logpmf_derivative_odds( &
        count, m, n, draws, odds, &
        logf, dodds, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(count)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: count(:) !! shape (nbatch); unshifted integer observation
        real(dp), intent(in) :: m(:) !! shape (nbatch); positive integer population size
        real(dp), intent(in) :: n(:) !! shape (nbatch); integer number of Type-I objects
        real(dp), intent(in) :: draws(:) !! shape (nbatch); integer sample size
        real(dp), intent(in) :: odds(:) !! shape (nbatch); strictly positive Type-I odds ratio
        real(dp), intent(out) :: logf(:) !! shape (nbatch); log probability mass
        real(dp), intent(out) :: dodds(:) !! shape (nbatch); derivative of log mass with respect to odds
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(count,kind=int64) > int(huge(0),int64)) return
        if (size(m,kind=int64) > int(huge(0),int64)) return
        if (size(n,kind=int64) > int(huge(0),int64)) return
        if (size(draws,kind=int64) > int(huge(0),int64)) return
        if (size(odds,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dodds,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(count)
        if (size(m) /= nbatch) return
        if (size(n) /= nbatch) return
        if (size(draws) /= nbatch) return
        if (size(odds) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dodds) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. safe_population(m(j))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dodds(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_nchypergeom_fisher( &
                    count(j), m(j), n(j), draws(j), odds(j), &
                    logf(j), dodds(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dodds(j)))
        end do
        status = 0
    end subroutine nchypergeom_fisher_logpmf_derivative_odds

    pure subroutine nchypergeom_wallenius_logpmf_derivative_odds( &
        count, m, n, draws, odds, &
        logf, dodds, point_status, status)
        !! SciFort extension: standardized native score; no location/scale transformation.
        !! @dimension nbatch = size(count)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer. Shape rejection precedes output writes.
        !! Numerical guard failures yield NaNs; all later points are still processed.
        !! See docs/score_batch_c_api.md for integer-workspace guards.
        real(dp), intent(in) :: count(:) !! shape (nbatch); unshifted integer observation
        real(dp), intent(in) :: m(:) !! shape (nbatch); positive integer population size
        real(dp), intent(in) :: n(:) !! shape (nbatch); integer number of Type-I objects
        real(dp), intent(in) :: draws(:) !! shape (nbatch); integer sample size
        real(dp), intent(in) :: odds(:) !! shape (nbatch); strictly positive Type-I odds ratio
        real(dp), intent(out) :: logf(:) !! shape (nbatch); log probability mass
        real(dp), intent(out) :: dodds(:) !! shape (nbatch); derivative of log mass with respect to odds
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(count,kind=int64) > int(huge(0),int64)) return
        if (size(m,kind=int64) > int(huge(0),int64)) return
        if (size(n,kind=int64) > int(huge(0),int64)) return
        if (size(draws,kind=int64) > int(huge(0),int64)) return
        if (size(odds,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dodds,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(count)
        if (size(m) /= nbatch) return
        if (size(n) /= nbatch) return
        if (size(draws) /= nbatch) return
        if (size(odds) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dodds) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. safe_population(m(j)) .or. .not. safe_wallenius(count(j),draws(j))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dodds(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_nchypergeom_wallenius( &
                    count(j), m(j), n(j), draws(j), odds(j), &
                    logf(j), dodds(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dodds(j)))
        end do
        status = 0
    end subroutine nchypergeom_wallenius_logpmf_derivative_odds

    pure logical function safe_mixture(nc) result(ok)
        !! Avoid overflow in native mixture-index conversion, loop limits and margins.
        real(dp), intent(in) :: nc !! candidate noncentrality; invalid native shapes pass through
        real(dp) :: half
        ok = .true.
        if (.not. ieee_is_finite(nc) .or. nc < 0.0_dp) return
        half = 0.5_dp * nc
        ok = half + 100001.0_dp < real(huge(0),dp) .and. &
            half + 10.0_dp * sqrt(max(1.0_dp,half)) + 21.0_dp < real(huge(0),dp)
    end function safe_mixture

    pure logical function safe_skellam(k, mu1, mu2) result(ok)
        !! Conservative bound for integer Bessel orders, squared orders and recurrence products.
        real(dp), intent(in) :: k !! unshifted observation; nonfinite values cannot reach int conversion
        real(dp), intent(in) :: mu1 !! candidate first mean; invalid native shapes pass through
        real(dp), intent(in) :: mu2 !! candidate second mean; invalid native shapes pass through
        real(dp) :: limit, root_limit
        ok = .false.
        if (.not. ieee_is_finite(k)) return
        if (.not. ieee_is_finite(mu1) .or. .not. ieee_is_finite(mu2)) then
            ok = .true.
            return
        end if
        if (mu1 <= 0.0_dp .or. mu2 <= 0.0_dp) then
            ok = .true.
            return
        end if
        limit = sqrt(real(huge(0),dp)) - 4.0_dp
        if (abs(k) > limit) return
        root_limit = 0.5_dp * (limit - abs(k))
        ok = mu1 <= (root_limit * root_limit) / mu2
    end function safe_skellam

    pure logical function safe_population(m) result(ok)
        !! Leave room for a terminal native integer loop increment.
        real(dp), intent(in) :: m !! candidate population size
        ok = .true.
        if (ieee_is_finite(m)) ok = m < real(huge(0),dp)
    end function safe_population

    pure logical function safe_wallenius(count, draws) result(ok)
        !! Protect count conversion and the native arrays with bounds 0:draws.
        real(dp), intent(in) :: count !! candidate unshifted observation
        real(dp), intent(in) :: draws !! candidate number of sequential draws
        ok = .true.
        if (ieee_is_finite(count)) ok = abs(count) <= real(huge(0),dp)
        if (ieee_is_finite(draws)) ok = ok .and. draws < real(huge(0),dp)
    end function safe_wallenius
    pure subroutine gausshyper_logpdf_derivatives( &
        q, a, b, c, z, &
        logf, da, db, dc, dz_shape, dq, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(q)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: q(:) !! shape (nbatch); standardized observation strictly inside (0,1)
        real(dp), intent(in) :: a(:) !! shape (nbatch); positive first beta-shape parameter
        real(dp), intent(in) :: b(:) !! shape (nbatch); positive second beta-shape parameter
        real(dp), intent(in) :: c(:) !! shape (nbatch); finite hypergeometric tilt exponent
        real(dp), intent(in) :: z(:) !! shape (nbatch); finite tilt parameter greater than -1
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: da(:) !! shape (nbatch); derivative with respect to a
        real(dp), intent(out) :: db(:) !! shape (nbatch); derivative with respect to b
        real(dp), intent(out) :: dc(:) !! shape (nbatch); derivative with respect to c
        real(dp), intent(out) :: dz_shape(:) !! shape (nbatch); derivative with respect to z
        real(dp), intent(out) :: dq(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(q,kind=int64) > int(huge(0),int64)) return
        if (size(a,kind=int64) > int(huge(0),int64)) return
        if (size(b,kind=int64) > int(huge(0),int64)) return
        if (size(c,kind=int64) > int(huge(0),int64)) return
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(da,kind=int64) > int(huge(0),int64)) return
        if (size(db,kind=int64) > int(huge(0),int64)) return
        if (size(dc,kind=int64) > int(huge(0),int64)) return
        if (size(dz_shape,kind=int64) > int(huge(0),int64)) return
        if (size(dq,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(q)
        if (size(a) /= nbatch) return
        if (size(b) /= nbatch) return
        if (size(c) /= nbatch) return
        if (size(z) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(da) /= nbatch) return
        if (size(db) /= nbatch) return
        if (size(dc) /= nbatch) return
        if (size(dz_shape) /= nbatch) return
        if (size(dq) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_beta_shapes(a(j),b(j)))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                da(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                db(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dc(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz_shape(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dq(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_gausshyper( &
                    q(j), a(j), b(j), c(j), z(j), &
                    logf(j), da(j), db(j), dc(j), dz_shape(j), dq(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(da(j)) .or. &
                ieee_is_nan(db(j)) .or. &
                ieee_is_nan(dc(j)) .or. &
                ieee_is_nan(dz_shape(j)) .or. &
                ieee_is_nan(dq(j)))
        end do
        status = 0
    end subroutine gausshyper_logpdf_derivatives

    pure subroutine genhyperbolic_logpdf_derivatives( &
        z, p, a, b, &
        logf, dp_shape, da, db, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); standardized observation
        real(dp), intent(in) :: p(:) !! shape (nbatch); real tail shape parameter
        real(dp), intent(in) :: a(:) !! shape (nbatch); positive shape parameter
        real(dp), intent(in) :: b(:) !! shape (nbatch); skew shape constrained by a and p
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: dp_shape(:) !! shape (nbatch); derivative with respect to p
        real(dp), intent(out) :: da(:) !! shape (nbatch); derivative with respect to a
        real(dp), intent(out) :: db(:) !! shape (nbatch); derivative with respect to b
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(p,kind=int64) > int(huge(0),int64)) return
        if (size(a,kind=int64) > int(huge(0),int64)) return
        if (size(b,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dp_shape,kind=int64) > int(huge(0),int64)) return
        if (size(da,kind=int64) > int(huge(0),int64)) return
        if (size(db,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(p) /= nbatch) return
        if (size(a) /= nbatch) return
        if (size(b) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dp_shape) /= nbatch) return
        if (size(da) /= nbatch) return
        if (size(db) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_hyperbolic(z(j),p(j),a(j),b(j)))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dp_shape(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                da(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                db(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_genhyperbolic( &
                    z(j), p(j), a(j), b(j), &
                    logf(j), dp_shape(j), da(j), db(j), dz(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dp_shape(j)) .or. &
                ieee_is_nan(da(j)) .or. &
                ieee_is_nan(db(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine genhyperbolic_logpdf_derivatives

    pure subroutine geninvgauss_logpdf_derivatives( &
        z, p, b, &
        logf, dp_shape, db_shape, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); positive standardized observation
        real(dp), intent(in) :: p(:) !! shape (nbatch); real shape parameter
        real(dp), intent(in) :: b(:) !! shape (nbatch); strictly positive shape parameter
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: dp_shape(:) !! shape (nbatch); derivative with respect to p
        real(dp), intent(out) :: db_shape(:) !! shape (nbatch); derivative with respect to b
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to z
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(p,kind=int64) > int(huge(0),int64)) return
        if (size(b,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dp_shape,kind=int64) > int(huge(0),int64)) return
        if (size(db_shape,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(p) /= nbatch) return
        if (size(b) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dp_shape) /= nbatch) return
        if (size(db_shape) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_bessel(p(j),b(j),.true.))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dp_shape(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                db_shape(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_geninvgauss( &
                    z(j), p(j), b(j), &
                    logf(j), dp_shape(j), db_shape(j), dz(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dp_shape(j)) .or. &
                ieee_is_nan(db_shape(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine geninvgauss_logpdf_derivatives

    pure subroutine norminvgauss_logpdf_derivatives( &
        z, a, b, &
        logf, da, db, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); standardized observation
        real(dp), intent(in) :: a(:) !! shape (nbatch); positive tail shape with abs(b) < a
        real(dp), intent(in) :: b(:) !! shape (nbatch); skew shape satisfying abs(b) < a
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: da(:) !! shape (nbatch); derivative with respect to a
        real(dp), intent(out) :: db(:) !! shape (nbatch); derivative with respect to b
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to z
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(a,kind=int64) > int(huge(0),int64)) return
        if (size(b,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(da,kind=int64) > int(huge(0),int64)) return
        if (size(db,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(a) /= nbatch) return
        if (size(b) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(da) /= nbatch) return
        if (size(db) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_bessel(1.0_dp,a(j)*hypot(1.0_dp,z(j)),.false.))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                da(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                db(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                call native_norminvgauss( &
                    z(j), a(j), b(j), &
                    logf(j), da(j), db(j), dz(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(da(j)) .or. &
                ieee_is_nan(db(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine norminvgauss_logpdf_derivatives

    pure subroutine landau_logpdf_derivatives( &
        z, &
        logf, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); standardized observation
        real(dp), intent(out) :: logf(:) !! shape (nbatch); standardized log density
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative of standardized log density with respect to z
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(logf) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            call native_landau( &
                z(j), &
                logf(j), dz(j))
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine landau_logpdf_derivatives

    pure subroutine ksone_logpdf_derivative( &
        x, n, &
        logf, dx, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(x)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: x(:) !! shape (nbatch); standardized interior point
        real(dp), intent(in) :: n(:) !! shape (nbatch); positive integer sample size
        real(dp), intent(out) :: logf(:) !! shape (nbatch); native standardized log density
        real(dp), intent(out) :: dx(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(x,kind=int64) > int(huge(0),int64)) return
        if (size(n,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dx,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(x)
        if (size(n) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dx) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_count(x(j),n(j)))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dx(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                logf(j) = native_ksone_logpdf(x(j), n(j))
                dx(j) = native_ksone(x(j), n(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dx(j)))
        end do
        status = 0
    end subroutine ksone_logpdf_derivative

    pure subroutine kstwo_logpdf_derivative( &
        z, n, &
        logf, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); standardized interior point
        real(dp), intent(in) :: n(:) !! shape (nbatch); positive integer sample size
        real(dp), intent(out) :: logf(:) !! shape (nbatch); native standardized log density
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(n,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(n) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_count(z(j),n(j)))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                logf(j) = native_kstwo_logpdf(z(j), n(j))
                dz(j) = native_kstwo(z(j), n(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine kstwo_logpdf_derivative

    pure subroutine kstwobign_logpdf_derivative( &
        z, &
        logf, dz, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(z)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: z(:) !! shape (nbatch); positive standardized variate
        real(dp), intent(out) :: logf(:) !! shape (nbatch); native standardized log density
        real(dp), intent(out) :: dz(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(z,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dz,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(z)
        if (size(logf) /= nbatch) return
        if (size(dz) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (ieee_is_finite(z(j)) .and. z(j) > 0.0_dp)) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dz(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                logf(j) = native_kstwobign_logpdf(z(j))
                dz(j) = native_kstwobign(z(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dz(j)))
        end do
        status = 0
    end subroutine kstwobign_logpdf_derivative

    pure subroutine irwinhall_logpdf_derivative( &
        x, n, &
        logf, dx, point_status, status)
        !! SciFort extension: native standardized log density and score for each slice.
        !! @dimension nbatch = size(x)
        !! @require nbatch >= 0
        !! All arrays have matching extents; empty batches are allowed.
        !! Lengths fit default integer; shape errors precede output writes.
        !! Native behavior and integer/quadrature guards: docs/score_batch_c_api.md.
        real(dp), intent(in) :: x(:) !! shape (nbatch); standardized interior point
        real(dp), intent(in) :: n(:) !! shape (nbatch); positive integer number of summed uniforms
        real(dp), intent(out) :: logf(:) !! shape (nbatch); native standardized log density
        real(dp), intent(out) :: dx(:) !! shape (nbatch); derivative with respect to standardized observation
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 any NaN
        integer, intent(out) :: status !! 0 processed; 1 mismatched or excessive array lengths
        integer :: nbatch, j

        status = 1
        if (size(x,kind=int64) > int(huge(0),int64)) return
        if (size(n,kind=int64) > int(huge(0),int64)) return
        if (size(logf,kind=int64) > int(huge(0),int64)) return
        if (size(dx,kind=int64) > int(huge(0),int64)) return
        if (size(point_status,kind=int64) > int(huge(0),int64)) return
        nbatch = size(x)
        if (size(n) /= nbatch) return
        if (size(logf) /= nbatch) return
        if (size(dx) /= nbatch) return
        if (size(point_status) /= nbatch) return
        do j = 1, nbatch
            if (.not. (safe_score_count(x(j),n(j)))) then
                logf(j) = ieee_value(0.0_dp,ieee_quiet_nan)
                dx(j) = ieee_value(0.0_dp,ieee_quiet_nan)
            else
                logf(j) = native_irwinhall_logpdf(x(j), n(j))
                dx(j) = native_irwinhall(x(j), n(j))
            end if
            point_status(j) = merge(1,0, &
                ieee_is_nan(logf(j)) .or. &
                ieee_is_nan(dx(j)))
        end do
        status = 0
    end subroutine irwinhall_logpdf_derivative

    pure logical function safe_score_count(x, n) result(ok)
        !! Guard native FLOOR/INT conversion and n+1/n+2 workspace arithmetic.
        real(dp), intent(in) :: x !! standardized observation; must be finite
        real(dp), intent(in) :: n !! integer-valued shape in [1,huge(0)-3]
        ok = .false.
        if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(n)) return
        ok = n >= 1.0_dp .and. n <= real(huge(0)-3,dp) .and. n == aint(n)
    end function safe_score_count

    pure logical function safe_score_beta_shapes(a, b) result(ok)
        !! Avoid overflow in the native double-exponential truncation bound.
        real(dp), intent(in) :: a !! candidate first beta shape
        real(dp), intent(in) :: b !! candidate second beta shape
        real(dp) :: minimum_shape
        minimum_shape = 64.0_dp / huge(1.0_dp)
        ok = .true.
        if (ieee_is_finite(a) .and. a > 0.0_dp) ok = a >= minimum_shape
        if (ieee_is_finite(b) .and. b > 0.0_dp) ok = ok .and. b >= minimum_shape
    end function safe_score_beta_shapes

    pure logical function safe_score_bessel(nu, x, order_moment) result(ok)
        !! Bound native quadrature segment counts before CEILING converts to integer.
        real(dp), intent(in) :: nu !! candidate Bessel order
        real(dp), intent(in) :: x !! candidate positive Bessel argument
        logical, intent(in) :: order_moment !! whether an order derivative needs quadrature
        real(dp) :: order, ratio, tmax, width
        ok = .true.
        if (.not. ieee_is_finite(nu) .or. .not. ieee_is_finite(x) .or. x <= 0.0_dp) return
        order = abs(nu) + 1.0_dp
        if (.not. order_moment) then
            if (x >= max(12.0_dp,0.5_dp*order*order+8.0_dp)) return
        end if
        ok = .false.
        if (x < 2.0_dp / huge(1.0_dp)) return
        if (x < 1.0_dp) then
            if (order > huge(1.0_dp)*x) return
        end if
        ratio = order / x
        tmax = max(100.0_dp,asinh(ratio)+10.0_dp,log(2.0_dp/min(x,1.0_dp))+10.0_dp)
        width = min(0.5_dp,4.0_dp/sqrt(max(1.0_dp,hypot(x,order))))
        ok = tmax / width < real(huge(0)-1,dp)
    end function safe_score_bessel

    pure logical function safe_score_hyperbolic(z, p, a, b) result(ok)
        !! Review both normalizing and observation Bessel quadrature workspaces.
        real(dp), intent(in) :: z !! standardized observation
        real(dp), intent(in) :: p !! tail shape
        real(dp), intent(in) :: a !! positive tail parameter
        real(dp), intent(in) :: b !! skew parameter with abs(b) <= a
        real(dp) :: d2
        ok = .true.
        if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b)) return
        d2 = (a-b)*(a+b)
        if (d2 <= 0.0_dp) return
        ok = safe_score_bessel(p,sqrt(d2),.true.) .and. &
            safe_score_bessel(p-0.5_dp,a*hypot(1.0_dp,z),.true.)
    end function safe_score_hyperbolic
end module scifort_score_batch_bridge
