! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_discrete_likelihood_bridge
    !! Stateless adapters for ordinary native discrete likelihoods.
    use scifort_kinds, only : dp
    use scifort_likelihood, only : &
        native_bernoulli_loglikelihood => bernoulli_loglikelihood, &
        native_bernoulli_nnlf => bernoulli_nnlf, &
        native_poisson_loglikelihood => poisson_loglikelihood, &
        native_poisson_nnlf => poisson_nnlf, &
        native_geometric_loglikelihood => geometric_loglikelihood, &
        native_geometric_nnlf => geometric_nnlf, &
        native_binomial_loglikelihood => binomial_loglikelihood, &
        native_binomial_nnlf => binomial_nnlf, &
        native_negative_binomial_loglikelihood => negative_binomial_loglikelihood, &
        native_negative_binomial_nnlf => negative_binomial_nnlf, &
        native_randint_loglikelihood => randint_loglikelihood, &
        native_randint_nnlf => randint_nnlf, &
        native_planck_loglikelihood => planck_loglikelihood, &
        native_planck_nnlf => planck_nnlf, &
        native_dlaplace_loglikelihood => dlaplace_loglikelihood, &
        native_dlaplace_nnlf => dlaplace_nnlf, &
        native_logser_loglikelihood => logser_loglikelihood, &
        native_logser_nnlf => logser_nnlf, &
        native_betabinom_loglikelihood => betabinom_loglikelihood, &
        native_betabinom_nnlf => betabinom_nnlf, &
        native_hypergeom_loglikelihood => hypergeom_loglikelihood, &
        native_hypergeom_nnlf => hypergeom_nnlf, &
        native_nhypergeom_loglikelihood => nhypergeom_loglikelihood, &
        native_nhypergeom_nnlf => nhypergeom_nnlf, &
        native_boltzmann_loglikelihood => boltzmann_loglikelihood, &
        native_boltzmann_nnlf => boltzmann_nnlf, &
        native_betanbinom_loglikelihood => betanbinom_loglikelihood, &
        native_betanbinom_nnlf => betanbinom_nnlf, &
        native_yulesimon_loglikelihood => yulesimon_loglikelihood, &
        native_yulesimon_nnlf => yulesimon_nnlf, &
        native_zipf_loglikelihood => zipf_loglikelihood, &
        native_zipf_nnlf => zipf_nnlf, &
        native_zipfian_loglikelihood => zipfian_loglikelihood, &
        native_zipfian_nnlf => zipfian_nnlf, &
        native_skellam_loglikelihood => skellam_loglikelihood, &
        native_skellam_nnlf => skellam_nnlf, &
        native_nchypergeom_fisher_loglikelihood => nchypergeom_fisher_loglikelihood, &
        native_nchypergeom_fisher_nnlf => nchypergeom_fisher_nnlf, &
        native_nchypergeom_wallenius_loglikelihood => nchypergeom_wallenius_loglikelihood, &
        native_nchypergeom_wallenius_nnlf => nchypergeom_wallenius_nnlf, &
        native_poisson_binom_loglikelihood => poisson_binom_loglikelihood, &
        native_poisson_binom_nnlf => poisson_binom_nnlf
    implicit none
    private
    public :: likelihood_bernoulli_loglikelihood
    public :: likelihood_bernoulli_loglikelihood_int
    public :: likelihood_bernoulli_nnlf
    public :: likelihood_bernoulli_nnlf_int
    public :: likelihood_poisson_loglikelihood
    public :: likelihood_poisson_loglikelihood_int
    public :: likelihood_poisson_nnlf
    public :: likelihood_poisson_nnlf_int
    public :: likelihood_geometric_loglikelihood
    public :: likelihood_geometric_loglikelihood_int
    public :: likelihood_geometric_nnlf
    public :: likelihood_geometric_nnlf_int
    public :: likelihood_binomial_loglikelihood
    public :: likelihood_binomial_loglikelihood_int
    public :: likelihood_binomial_nnlf
    public :: likelihood_binomial_nnlf_int
    public :: likelihood_negative_binomial_loglikelihood
    public :: likelihood_negative_binomial_loglikelihood_int
    public :: likelihood_negative_binomial_nnlf
    public :: likelihood_negative_binomial_nnlf_int
    public :: likelihood_randint_loglikelihood
    public :: likelihood_randint_loglikelihood_int
    public :: likelihood_randint_nnlf
    public :: likelihood_randint_nnlf_int
    public :: likelihood_planck_loglikelihood
    public :: likelihood_planck_loglikelihood_int
    public :: likelihood_planck_nnlf
    public :: likelihood_planck_nnlf_int
    public :: likelihood_dlaplace_loglikelihood
    public :: likelihood_dlaplace_loglikelihood_int
    public :: likelihood_dlaplace_nnlf
    public :: likelihood_dlaplace_nnlf_int
    public :: likelihood_logser_loglikelihood
    public :: likelihood_logser_loglikelihood_int
    public :: likelihood_logser_nnlf
    public :: likelihood_logser_nnlf_int
    public :: likelihood_betabinom_loglikelihood
    public :: likelihood_betabinom_loglikelihood_int
    public :: likelihood_betabinom_nnlf
    public :: likelihood_betabinom_nnlf_int
    public :: likelihood_hypergeom_loglikelihood
    public :: likelihood_hypergeom_loglikelihood_int
    public :: likelihood_hypergeom_nnlf
    public :: likelihood_hypergeom_nnlf_int
    public :: likelihood_nhypergeom_loglikelihood
    public :: likelihood_nhypergeom_loglikelihood_int
    public :: likelihood_nhypergeom_nnlf
    public :: likelihood_nhypergeom_nnlf_int
    public :: likelihood_boltzmann_loglikelihood
    public :: likelihood_boltzmann_loglikelihood_int
    public :: likelihood_boltzmann_nnlf
    public :: likelihood_boltzmann_nnlf_int
    public :: likelihood_betanbinom_loglikelihood
    public :: likelihood_betanbinom_loglikelihood_int
    public :: likelihood_betanbinom_nnlf
    public :: likelihood_betanbinom_nnlf_int
    public :: likelihood_yulesimon_loglikelihood
    public :: likelihood_yulesimon_loglikelihood_int
    public :: likelihood_yulesimon_nnlf
    public :: likelihood_yulesimon_nnlf_int
    public :: likelihood_zipf_loglikelihood
    public :: likelihood_zipf_loglikelihood_int
    public :: likelihood_zipf_nnlf
    public :: likelihood_zipf_nnlf_int
    public :: likelihood_zipfian_loglikelihood
    public :: likelihood_zipfian_loglikelihood_int
    public :: likelihood_zipfian_nnlf
    public :: likelihood_zipfian_nnlf_int
    public :: likelihood_skellam_loglikelihood
    public :: likelihood_skellam_loglikelihood_int
    public :: likelihood_skellam_nnlf
    public :: likelihood_skellam_nnlf_int
    public :: likelihood_nchypergeom_fisher_loglikelihood
    public :: likelihood_nchypergeom_fisher_loglikelihood_int
    public :: likelihood_nchypergeom_fisher_nnlf
    public :: likelihood_nchypergeom_fisher_nnlf_int
    public :: likelihood_nchypergeom_wallenius_loglikelihood
    public :: likelihood_nchypergeom_wallenius_loglikelihood_int
    public :: likelihood_nchypergeom_wallenius_nnlf
    public :: likelihood_nchypergeom_wallenius_nnlf_int
    public :: likelihood_poisson_binom_loglikelihood
    public :: likelihood_poisson_binom_loglikelihood_int
    public :: likelihood_poisson_binom_nnlf
    public :: likelihood_poisson_binom_nnlf_int
contains

    subroutine likelihood_bernoulli_loglikelihood(data, p, loc, value, status)
        !! Evaluate native bernoulli loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bernoulli_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_bernoulli_loglikelihood

    subroutine likelihood_bernoulli_loglikelihood_int(data, p, loc, value, status)
        !! Evaluate native bernoulli loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bernoulli_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_bernoulli_loglikelihood_int

    subroutine likelihood_bernoulli_nnlf(data, p, loc, value, status)
        !! Evaluate native bernoulli nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bernoulli_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_bernoulli_nnlf

    subroutine likelihood_bernoulli_nnlf_int(data, p, loc, value, status)
        !! Evaluate native bernoulli nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_bernoulli_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_bernoulli_nnlf_int

    subroutine likelihood_poisson_loglikelihood(data, mu, loc, value, status)
        !! Evaluate native poisson loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_loglikelihood(data, mu, loc)
        status = 0
    end subroutine likelihood_poisson_loglikelihood

    subroutine likelihood_poisson_loglikelihood_int(data, mu, loc, value, status)
        !! Evaluate native poisson loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_loglikelihood(data, mu, loc)
        status = 0
    end subroutine likelihood_poisson_loglikelihood_int

    subroutine likelihood_poisson_nnlf(data, mu, loc, value, status)
        !! Evaluate native poisson nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_nnlf(data, mu, loc)
        status = 0
    end subroutine likelihood_poisson_nnlf

    subroutine likelihood_poisson_nnlf_int(data, mu, loc, value, status)
        !! Evaluate native poisson nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_nnlf(data, mu, loc)
        status = 0
    end subroutine likelihood_poisson_nnlf_int

    subroutine likelihood_geometric_loglikelihood(data, p, loc, value, status)
        !! Evaluate native geometric loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geometric_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_geometric_loglikelihood

    subroutine likelihood_geometric_loglikelihood_int(data, p, loc, value, status)
        !! Evaluate native geometric loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geometric_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_geometric_loglikelihood_int

    subroutine likelihood_geometric_nnlf(data, p, loc, value, status)
        !! Evaluate native geometric nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geometric_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_geometric_nnlf

    subroutine likelihood_geometric_nnlf_int(data, p, loc, value, status)
        !! Evaluate native geometric nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_geometric_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_geometric_nnlf_int

    subroutine likelihood_binomial_loglikelihood(data, n, p, loc, value, status)
        !! Evaluate native binomial loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer value
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_binomial_loglikelihood(data, n, p, loc)
        status = 0
    end subroutine likelihood_binomial_loglikelihood

    subroutine likelihood_binomial_loglikelihood_int(data, n, p, loc, value, status)
        !! Evaluate native binomial loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        integer, intent(in) :: n !! number of trials, >= 0
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_binomial_loglikelihood(data, n, p, loc)
        status = 0
    end subroutine likelihood_binomial_loglikelihood_int

    subroutine likelihood_binomial_nnlf(data, n, p, loc, value, status)
        !! Evaluate native binomial nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer value
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_binomial_nnlf(data, n, p, loc)
        status = 0
    end subroutine likelihood_binomial_nnlf

    subroutine likelihood_binomial_nnlf_int(data, n, p, loc, value, status)
        !! Evaluate native binomial nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        integer, intent(in) :: n !! number of trials, >= 0
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_binomial_nnlf(data, n, p, loc)
        status = 0
    end subroutine likelihood_binomial_nnlf_int

    subroutine likelihood_negative_binomial_loglikelihood(data, n, p, loc, value, status)
        !! Evaluate native negative_binomial loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_negative_binomial_loglikelihood(data, n, p, loc)
        status = 0
    end subroutine likelihood_negative_binomial_loglikelihood

    subroutine likelihood_negative_binomial_loglikelihood_int(data, n, p, loc, value, status)
        !! Evaluate native negative_binomial loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_negative_binomial_loglikelihood(data, n, p, loc)
        status = 0
    end subroutine likelihood_negative_binomial_loglikelihood_int

    subroutine likelihood_negative_binomial_nnlf(data, n, p, loc, value, status)
        !! Evaluate native negative_binomial nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_negative_binomial_nnlf(data, n, p, loc)
        status = 0
    end subroutine likelihood_negative_binomial_nnlf

    subroutine likelihood_negative_binomial_nnlf_int(data, n, p, loc, value, status)
        !! Evaluate native negative_binomial nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent count observations
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_negative_binomial_nnlf(data, n, p, loc)
        status = 0
    end subroutine likelihood_negative_binomial_nnlf_int

    subroutine likelihood_randint_loglikelihood(data, low, high, loc, value, status)
        !! Evaluate native randint loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_randint_loglikelihood(data, low, high, loc)
        status = 0
    end subroutine likelihood_randint_loglikelihood

    subroutine likelihood_randint_loglikelihood_int(data, low, high, loc, value, status)
        !! Evaluate native randint loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: low !! integer lower shape bound, inclusive
        integer, intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_randint_loglikelihood(data, low, high, loc)
        status = 0
    end subroutine likelihood_randint_loglikelihood_int

    subroutine likelihood_randint_nnlf(data, low, high, loc, value, status)
        !! Evaluate native randint nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_randint_nnlf(data, low, high, loc)
        status = 0
    end subroutine likelihood_randint_nnlf

    subroutine likelihood_randint_nnlf_int(data, low, high, loc, value, status)
        !! Evaluate native randint nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: low !! integer lower shape bound, inclusive
        integer, intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_randint_nnlf(data, low, high, loc)
        status = 0
    end subroutine likelihood_randint_nnlf_int

    subroutine likelihood_planck_loglikelihood(data, lambda_, loc, value, status)
        !! Evaluate native planck loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_planck_loglikelihood(data, lambda_, loc)
        status = 0
    end subroutine likelihood_planck_loglikelihood

    subroutine likelihood_planck_loglikelihood_int(data, lambda_, loc, value, status)
        !! Evaluate native planck loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_planck_loglikelihood(data, lambda_, loc)
        status = 0
    end subroutine likelihood_planck_loglikelihood_int

    subroutine likelihood_planck_nnlf(data, lambda_, loc, value, status)
        !! Evaluate native planck nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_planck_nnlf(data, lambda_, loc)
        status = 0
    end subroutine likelihood_planck_nnlf

    subroutine likelihood_planck_nnlf_int(data, lambda_, loc, value, status)
        !! Evaluate native planck nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_planck_nnlf(data, lambda_, loc)
        status = 0
    end subroutine likelihood_planck_nnlf_int

    subroutine likelihood_dlaplace_loglikelihood(data, a, loc, value, status)
        !! Evaluate native dlaplace loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dlaplace_loglikelihood(data, a, loc)
        status = 0
    end subroutine likelihood_dlaplace_loglikelihood

    subroutine likelihood_dlaplace_loglikelihood_int(data, a, loc, value, status)
        !! Evaluate native dlaplace loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dlaplace_loglikelihood(data, a, loc)
        status = 0
    end subroutine likelihood_dlaplace_loglikelihood_int

    subroutine likelihood_dlaplace_nnlf(data, a, loc, value, status)
        !! Evaluate native dlaplace nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dlaplace_nnlf(data, a, loc)
        status = 0
    end subroutine likelihood_dlaplace_nnlf

    subroutine likelihood_dlaplace_nnlf_int(data, a, loc, value, status)
        !! Evaluate native dlaplace nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_dlaplace_nnlf(data, a, loc)
        status = 0
    end subroutine likelihood_dlaplace_nnlf_int

    subroutine likelihood_logser_loglikelihood(data, p, loc, value, status)
        !! Evaluate native logser loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logser_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_logser_loglikelihood

    subroutine likelihood_logser_loglikelihood_int(data, p, loc, value, status)
        !! Evaluate native logser loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logser_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_logser_loglikelihood_int

    subroutine likelihood_logser_nnlf(data, p, loc, value, status)
        !! Evaluate native logser nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logser_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_logser_nnlf

    subroutine likelihood_logser_nnlf_int(data, p, loc, value, status)
        !! Evaluate native logser nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_logser_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_logser_nnlf_int

    subroutine likelihood_betabinom_loglikelihood(data, n, a, b, loc, value, status)
        !! Evaluate native betabinom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betabinom_loglikelihood(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betabinom_loglikelihood

    subroutine likelihood_betabinom_loglikelihood_int(data, n, a, b, loc, value, status)
        !! Evaluate native betabinom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: n !! nonnegative number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betabinom_loglikelihood(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betabinom_loglikelihood_int

    subroutine likelihood_betabinom_nnlf(data, n, a, b, loc, value, status)
        !! Evaluate native betabinom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betabinom_nnlf(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betabinom_nnlf

    subroutine likelihood_betabinom_nnlf_int(data, n, a, b, loc, value, status)
        !! Evaluate native betabinom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: n !! nonnegative number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betabinom_nnlf(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betabinom_nnlf_int

    subroutine likelihood_hypergeom_loglikelihood(data, m, n, draws, loc, value, status)
        !! Evaluate native hypergeom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer Type-I count
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypergeom_loglikelihood(data, m, n, draws, loc)
        status = 0
    end subroutine likelihood_hypergeom_loglikelihood

    subroutine likelihood_hypergeom_loglikelihood_int(data, m, n, draws, loc, value, status)
        !! Evaluate native hypergeom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! Type-I count
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypergeom_loglikelihood(data, m, n, draws, loc)
        status = 0
    end subroutine likelihood_hypergeom_loglikelihood_int

    subroutine likelihood_hypergeom_nnlf(data, m, n, draws, loc, value, status)
        !! Evaluate native hypergeom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer Type-I count
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypergeom_nnlf(data, m, n, draws, loc)
        status = 0
    end subroutine likelihood_hypergeom_nnlf

    subroutine likelihood_hypergeom_nnlf_int(data, m, n, draws, loc, value, status)
        !! Evaluate native hypergeom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! Type-I count
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_hypergeom_nnlf(data, m, n, draws, loc)
        status = 0
    end subroutine likelihood_hypergeom_nnlf_int

    subroutine likelihood_nhypergeom_loglikelihood(data, m, n, r, loc, value, status)
        !! Evaluate native nhypergeom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer success count
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nhypergeom_loglikelihood(data, m, n, r, loc)
        status = 0
    end subroutine likelihood_nhypergeom_loglikelihood

    subroutine likelihood_nhypergeom_loglikelihood_int(data, m, n, r, loc, value, status)
        !! Evaluate native nhypergeom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! population size
        integer, intent(in) :: n !! success count
        integer, intent(in) :: r !! failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nhypergeom_loglikelihood(data, m, n, r, loc)
        status = 0
    end subroutine likelihood_nhypergeom_loglikelihood_int

    subroutine likelihood_nhypergeom_nnlf(data, m, n, r, loc, value, status)
        !! Evaluate native nhypergeom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer success count
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nhypergeom_nnlf(data, m, n, r, loc)
        status = 0
    end subroutine likelihood_nhypergeom_nnlf

    subroutine likelihood_nhypergeom_nnlf_int(data, m, n, r, loc, value, status)
        !! Evaluate native nhypergeom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! population size
        integer, intent(in) :: n !! success count
        integer, intent(in) :: r !! failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nhypergeom_nnlf(data, m, n, r, loc)
        status = 0
    end subroutine likelihood_nhypergeom_nnlf_int

    subroutine likelihood_boltzmann_loglikelihood(data, lambda_, n, loc, value, status)
        !! Evaluate native boltzmann loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_boltzmann_loglikelihood(data, lambda_, n, loc)
        status = 0
    end subroutine likelihood_boltzmann_loglikelihood

    subroutine likelihood_boltzmann_loglikelihood_int(data, lambda_, n, loc, value, status)
        !! Evaluate native boltzmann loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        integer, intent(in) :: n !! positive support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_boltzmann_loglikelihood(data, lambda_, n, loc)
        status = 0
    end subroutine likelihood_boltzmann_loglikelihood_int

    subroutine likelihood_boltzmann_nnlf(data, lambda_, n, loc, value, status)
        !! Evaluate native boltzmann nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_boltzmann_nnlf(data, lambda_, n, loc)
        status = 0
    end subroutine likelihood_boltzmann_nnlf

    subroutine likelihood_boltzmann_nnlf_int(data, lambda_, n, loc, value, status)
        !! Evaluate native boltzmann nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        integer, intent(in) :: n !! positive support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_boltzmann_nnlf(data, lambda_, n, loc)
        status = 0
    end subroutine likelihood_boltzmann_nnlf_int

    subroutine likelihood_betanbinom_loglikelihood(data, n, a, b, loc, value, status)
        !! Evaluate native betanbinom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betanbinom_loglikelihood(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betanbinom_loglikelihood

    subroutine likelihood_betanbinom_loglikelihood_int(data, n, a, b, loc, value, status)
        !! Evaluate native betanbinom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betanbinom_loglikelihood(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betanbinom_loglikelihood_int

    subroutine likelihood_betanbinom_nnlf(data, n, a, b, loc, value, status)
        !! Evaluate native betanbinom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betanbinom_nnlf(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betanbinom_nnlf

    subroutine likelihood_betanbinom_nnlf_int(data, n, a, b, loc, value, status)
        !! Evaluate native betanbinom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_betanbinom_nnlf(data, n, a, b, loc)
        status = 0
    end subroutine likelihood_betanbinom_nnlf_int

    subroutine likelihood_yulesimon_loglikelihood(data, alpha, loc, value, status)
        !! Evaluate native yulesimon loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_yulesimon_loglikelihood(data, alpha, loc)
        status = 0
    end subroutine likelihood_yulesimon_loglikelihood

    subroutine likelihood_yulesimon_loglikelihood_int(data, alpha, loc, value, status)
        !! Evaluate native yulesimon loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_yulesimon_loglikelihood(data, alpha, loc)
        status = 0
    end subroutine likelihood_yulesimon_loglikelihood_int

    subroutine likelihood_yulesimon_nnlf(data, alpha, loc, value, status)
        !! Evaluate native yulesimon nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_yulesimon_nnlf(data, alpha, loc)
        status = 0
    end subroutine likelihood_yulesimon_nnlf

    subroutine likelihood_yulesimon_nnlf_int(data, alpha, loc, value, status)
        !! Evaluate native yulesimon nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_yulesimon_nnlf(data, alpha, loc)
        status = 0
    end subroutine likelihood_yulesimon_nnlf_int

    subroutine likelihood_zipf_loglikelihood(data, a, loc, value, status)
        !! Evaluate native zipf loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipf_loglikelihood(data, a, loc)
        status = 0
    end subroutine likelihood_zipf_loglikelihood

    subroutine likelihood_zipf_loglikelihood_int(data, a, loc, value, status)
        !! Evaluate native zipf loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipf_loglikelihood(data, a, loc)
        status = 0
    end subroutine likelihood_zipf_loglikelihood_int

    subroutine likelihood_zipf_nnlf(data, a, loc, value, status)
        !! Evaluate native zipf nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipf_nnlf(data, a, loc)
        status = 0
    end subroutine likelihood_zipf_nnlf

    subroutine likelihood_zipf_nnlf_int(data, a, loc, value, status)
        !! Evaluate native zipf nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipf_nnlf(data, a, loc)
        status = 0
    end subroutine likelihood_zipf_nnlf_int

    subroutine likelihood_zipfian_loglikelihood(data, a, n, loc, value, status)
        !! Evaluate native zipfian loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipfian_loglikelihood(data, a, n, loc)
        status = 0
    end subroutine likelihood_zipfian_loglikelihood

    subroutine likelihood_zipfian_loglikelihood_int(data, a, n, loc, value, status)
        !! Evaluate native zipfian loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! nonnegative power exponent
        integer, intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipfian_loglikelihood(data, a, n, loc)
        status = 0
    end subroutine likelihood_zipfian_loglikelihood_int

    subroutine likelihood_zipfian_nnlf(data, a, n, loc, value, status)
        !! Evaluate native zipfian nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipfian_nnlf(data, a, n, loc)
        status = 0
    end subroutine likelihood_zipfian_nnlf

    subroutine likelihood_zipfian_nnlf_int(data, a, n, loc, value, status)
        !! Evaluate native zipfian nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: a !! nonnegative power exponent
        integer, intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_zipfian_nnlf(data, a, n, loc)
        status = 0
    end subroutine likelihood_zipfian_nnlf_int

    subroutine likelihood_skellam_loglikelihood(data, mu1, mu2, loc, value, status)
        !! Evaluate native skellam loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skellam_loglikelihood(data, mu1, mu2, loc)
        status = 0
    end subroutine likelihood_skellam_loglikelihood

    subroutine likelihood_skellam_loglikelihood_int(data, mu1, mu2, loc, value, status)
        !! Evaluate native skellam loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skellam_loglikelihood(data, mu1, mu2, loc)
        status = 0
    end subroutine likelihood_skellam_loglikelihood_int

    subroutine likelihood_skellam_nnlf(data, mu1, mu2, loc, value, status)
        !! Evaluate native skellam nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skellam_nnlf(data, mu1, mu2, loc)
        status = 0
    end subroutine likelihood_skellam_nnlf

    subroutine likelihood_skellam_nnlf_int(data, mu1, mu2, loc, value, status)
        !! Evaluate native skellam nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_skellam_nnlf(data, mu1, mu2, loc)
        status = 0
    end subroutine likelihood_skellam_nnlf_int

    subroutine likelihood_nchypergeom_fisher_loglikelihood(data, m, n, draws, odds, loc, &
        value, status)
        !! Evaluate native nchypergeom_fisher loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_fisher_loglikelihood(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_fisher_loglikelihood

    subroutine likelihood_nchypergeom_fisher_loglikelihood_int(data, m, n, draws, odds, loc, &
        value, status)
        !! Evaluate native nchypergeom_fisher loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_fisher_loglikelihood(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_fisher_loglikelihood_int

    subroutine likelihood_nchypergeom_fisher_nnlf(data, m, n, draws, odds, loc, value, status)
        !! Evaluate native nchypergeom_fisher nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_fisher_nnlf(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_fisher_nnlf

    subroutine likelihood_nchypergeom_fisher_nnlf_int(data, m, n, draws, odds, loc, value, status)
        !! Evaluate native nchypergeom_fisher nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_fisher_nnlf(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_fisher_nnlf_int

    subroutine likelihood_nchypergeom_wallenius_loglikelihood(data, m, n, draws, odds, loc, &
        value, status)
        !! Evaluate native nchypergeom_wallenius loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_wallenius_loglikelihood(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_wallenius_loglikelihood

    subroutine likelihood_nchypergeom_wallenius_loglikelihood_int(data, m, n, draws, odds, loc, &
        value, status)
        !! Evaluate native nchypergeom_wallenius loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_wallenius_loglikelihood(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_wallenius_loglikelihood_int

    subroutine likelihood_nchypergeom_wallenius_nnlf(data, m, n, draws, odds, loc, value, status)
        !! Evaluate native nchypergeom_wallenius nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_wallenius_nnlf(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_wallenius_nnlf

    subroutine likelihood_nchypergeom_wallenius_nnlf_int(data, m, n, draws, odds, loc, &
        value, status)
        !! Evaluate native nchypergeom_wallenius nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_nchypergeom_wallenius_nnlf(data, m, n, draws, odds, loc)
        status = 0
    end subroutine likelihood_nchypergeom_wallenius_nnlf_int

    subroutine likelihood_poisson_binom_loglikelihood(data, p, loc, value, status)
        !! Evaluate native poisson_binom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! Probability and observation vector lengths are independent.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_binom_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_poisson_binom_loglikelihood

    subroutine likelihood_poisson_binom_loglikelihood_int(data, p, loc, value, status)
        !! Evaluate native poisson_binom loglikelihood; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! Probability and observation vector lengths are independent.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_binom_loglikelihood(data, p, loc)
        status = 0
    end subroutine likelihood_poisson_binom_loglikelihood_int

    subroutine likelihood_poisson_binom_nnlf(data, p, loc, value, status)
        !! Evaluate native poisson_binom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! Probability and observation vector lengths are independent.
        real(dp), intent(in) :: data(:) !! shape (nobs); independent lattice observations
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_binom_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_poisson_binom_nnlf

    subroutine likelihood_poisson_binom_nnlf_int(data, p, loc, value, status)
        !! Evaluate native poisson_binom nnlf; retain numerical NaN/infinity.
        !! @dimension nobs = size(data)
        !! @require nobs >= 0
        !! Empty data contributes zero even when parameters are invalid.
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! Probability and observation vector lengths are independent.
        integer, intent(in) :: data(:) !! shape (nobs); independent integer observations
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp), intent(out) :: value !! native result, retaining NaN, infinity and signed zero
        integer, intent(out) :: status !! 0 completed call; generated wrapper rejects negative lengths

        value = native_poisson_binom_nnlf(data, p, loc)
        status = 0
    end subroutine likelihood_poisson_binom_nnlf_int
end module scifort_discrete_likelihood_bridge
