! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_distribution_batch_bridge
    !! SciFort extension: per-parameter probability, score and paired-sampling batches.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state
    use scifort_poisson_binom, only : native_0 => poisson_binom_pmf
    use scifort_poisson_binom, only : native_1 => poisson_binom_logpmf
    use scifort_poisson_binom, only : native_2 => poisson_binom_cdf
    use scifort_poisson_binom, only : native_3 => poisson_binom_sf
    use scifort_poisson_binom, only : native_4 => poisson_binom_logcdf
    use scifort_poisson_binom, only : native_5 => poisson_binom_logsf
    use scifort_poisson_binom, only : native_6 => poisson_binom_ppf
    use scifort_poisson_binom, only : native_7 => poisson_binom_isf
    use scifort_poisson_binom, only : native_8 => poisson_binom_logpmf_derivative_p
    use scifort_normal_inverse_gamma, only : native_9 => normal_inverse_gamma_pdf
    use scifort_normal_inverse_gamma, only : native_10 => normal_inverse_gamma_logpdf
    use scifort_normal_inverse_gamma, only : native_11 => normal_inverse_gamma_rvs
    implicit none
    private
    public :: poisson_binom_pmf
    public :: poisson_binom_logpmf
    public :: poisson_binom_cdf
    public :: poisson_binom_sf
    public :: poisson_binom_logcdf
    public :: poisson_binom_logsf
    public :: poisson_binom_ppf
    public :: poisson_binom_isf
    public :: poisson_binom_logpmf_derivative_p
    public :: normal_inverse_gamma_pdf
    public :: normal_inverse_gamma_logpdf
    public :: normal_inverse_gamma_rvs
contains

    pure subroutine poisson_binom_pmf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_0(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_pmf

    pure subroutine poisson_binom_logpmf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_1(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_logpmf

    pure subroutine poisson_binom_cdf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_2(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_cdf

    pure subroutine poisson_binom_sf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_3(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_sf

    pure subroutine poisson_binom_logcdf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_4(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_logcdf

    pure subroutine poisson_binom_logsf( &
        k, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: k(:) !! shape (nbatch); real observation; tail methods floor after shifting
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(k,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_5(k(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_logsf

    pure subroutine poisson_binom_ppf( &
        probability, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: probability(:) !! shape (nbatch); tail probabilities in [0,1]
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(probability,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_6(probability(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_ppf

    pure subroutine poisson_binom_isf( &
        probability, p, loc, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: probability(:) !! shape (nbatch); tail probabilities in [0,1]
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (nbatch); finite support shifts
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(probability,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(loc,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_7(probability(j),p(:,j),loc(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine poisson_binom_isf

    pure subroutine poisson_binom_logpmf_derivative_p( &
        count, p, logf, dpvec, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension n = size(p,1)
        !! @require n >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Require n < huge(0), so native probability tables of length n+1 fit default integer.
        real(dp), intent(in) :: count(:) !! shape (nbatch); unshifted integer-valued observations
        real(dp), intent(in) :: p(:, :) !! shape (n,nbatch); finite Bernoulli probabilities in [0,1]
        real(dp), intent(out) :: logf(:) !! shape (nbatch); native log probability mass
        real(dp), intent(out) :: dpvec(:, :) !! shape (n,nbatch); native derivatives of log mass with respect to p
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: n, nbatch, j

        status = 1
        n = size(p,1)
        nbatch = size(p,2)
        if (n < 1 .or. n == huge(0)) return
        if (size(count,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= n) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(logf,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(dpvec,1) /= n) return
        if (size(dpvec,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call native_8(count(j),p(:,j),logf(j),dpvec(:,j))
            point_status(j) = merge(1,0,ieee_is_nan(logf(j)) .or. any(ieee_is_nan(dpvec(:,j))))
        end do
        status = 0
    end subroutine poisson_binom_logpmf_derivative_p

    pure subroutine normal_inverse_gamma_pdf( &
        x, s2, mu, lmbda, a, b, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension nbatch = size(mu)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        real(dp), intent(in) :: x(:) !! shape (nbatch); normal components or paired samples
        real(dp), intent(in) :: s2(:) !! shape (nbatch); variance components or paired samples
        real(dp), intent(in) :: mu(:) !! shape (nbatch); finite normal locations
        real(dp), intent(in) :: lmbda(:) !! shape (nbatch); finite positive normal precision multipliers
        real(dp), intent(in) :: a(:) !! shape (nbatch); finite positive inverse-gamma shapes
        real(dp), intent(in) :: b(:) !! shape (nbatch); finite positive inverse-gamma scales
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: nbatch, j

        status = 1
        nbatch = size(mu)
        if (size(x,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(s2,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(mu,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(lmbda,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(a,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(b,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_9(x(j),s2(j),mu(j),lmbda(j),a(j),b(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine normal_inverse_gamma_pdf

    pure subroutine normal_inverse_gamma_logpdf( &
        x, s2, mu, lmbda, a, b, value, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension nbatch = size(mu)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        real(dp), intent(in) :: x(:) !! shape (nbatch); normal components or paired samples
        real(dp), intent(in) :: s2(:) !! shape (nbatch); variance components or paired samples
        real(dp), intent(in) :: mu(:) !! shape (nbatch); finite normal locations
        real(dp), intent(in) :: lmbda(:) !! shape (nbatch); finite positive normal precision multipliers
        real(dp), intent(in) :: a(:) !! shape (nbatch); finite positive inverse-gamma shapes
        real(dp), intent(in) :: b(:) !! shape (nbatch); finite positive inverse-gamma scales
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: nbatch, j

        status = 1
        nbatch = size(mu)
        if (size(x,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(s2,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(mu,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(lmbda,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(a,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(b,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = native_10(x(j),s2(j),mu(j),lmbda(j),a(j),b(j))
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine normal_inverse_gamma_logpdf

    subroutine normal_inverse_gamma_rvs( &
        state, mu, lmbda, a, b, x, s2, point_status, status)
        !! SciFort extension: preserve native evaluations and process every parameter slice.
        !! @dimension nbatch = size(mu)
        !! @require nbatch >= 0
        !! Matching final batch extents are required; empty batches are allowed.
        !! Event and full capacities fit default integer, including empty batches.
        !! Shape/workspace guards precede evaluation and preserve output storage on rejection.
        !! Per-point flags indicate NaNs only; infinities and support zeros remain native results.
        !! Native paired draws run in column order; invalid parameters retain native state behavior.
        type(rng_state), intent(inout) :: state !! initialized stream, advanced in slice order
        real(dp), intent(in) :: mu(:) !! shape (nbatch); finite normal locations
        real(dp), intent(in) :: lmbda(:) !! shape (nbatch); finite positive normal precision multipliers
        real(dp), intent(in) :: a(:) !! shape (nbatch); finite positive inverse-gamma shapes
        real(dp), intent(in) :: b(:) !! shape (nbatch); finite positive inverse-gamma scales
        real(dp), intent(out) :: x(:) !! shape (nbatch); normal components or paired samples
        real(dp), intent(out) :: s2(:) !! shape (nbatch); variance components or paired samples
        integer, intent(out) :: point_status(:) !! shape (nbatch); 0 no NaN outputs; 1 at least one native NaN
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or workspace capacity
        integer :: nbatch, j

        status = 1
        nbatch = size(mu)
        if (size(mu,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(lmbda,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(a,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(b,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(x,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(s2,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call native_11(state,x(j),s2(j),mu(j),lmbda(j),a(j),b(j))
            point_status(j) = merge(1,0,ieee_is_nan(x(j)) .or. ieee_is_nan(s2(j)))
        end do
        status = 0
    end subroutine normal_inverse_gamma_rvs

    pure function valid_capacity(extents) result(valid)
        !! q=size(extents), q>=0; reject negative extents and products above huge(0).
        integer, intent(in) :: extents(:) !! shape (q); candidate extents including zero
        logical :: valid
        integer(int64) :: count, extent, maximum
        integer :: j
        valid = .false.
        count = 1_int64
        maximum = int(huge(0),int64)
        do j = 1, size(extents)
            extent = int(extents(j),int64)
            if (extent < 0_int64) return
            if (extent > 0_int64) then
                if (count > maximum/extent) return
            end if
            count = count*extent
        end do
        valid = .true.
    end function valid_capacity
end module scifort_distribution_batch_bridge
