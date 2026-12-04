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
    implicit none
    private
    public :: ncf_logpdf_derivatives
    public :: nct_logpdf_derivatives
    public :: ncx2_logpdf_derivatives
    public :: skellam_logpmf_derivatives
    public :: nchypergeom_fisher_logpmf_derivative_odds
    public :: nchypergeom_wallenius_logpmf_derivative_odds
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
end module scifort_score_batch_bridge
