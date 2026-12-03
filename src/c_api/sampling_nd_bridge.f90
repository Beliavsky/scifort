! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_sampling_nd_bridge
    !! SciFort extension: sample-specific parameters over existing native stream contracts.
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_sampling_bridge, only : sample_normal
    use scifort_sampling_bridge, only : sample_uniform
    use scifort_sampling_bridge, only : sample_exponential
    use scifort_sampling_bridge, only : sample_laplace
    use scifort_sampling_bridge, only : sample_logistic
    use scifort_sampling_bridge, only : sample_cauchy
    use scifort_sampling_bridge, only : sample_rayleigh
    use scifort_sampling_bridge, only : sample_gamma
    use scifort_sampling_bridge, only : sample_chi2
    use scifort_sampling_bridge, only : sample_t
    use scifort_sampling_bridge, only : sample_lognormal
    use scifort_sampling_bridge, only : sample_weibull
    use scifort_sampling_bridge, only : sample_pareto
    use scifort_sampling_bridge, only : sample_beta
    use scifort_sampling_bridge, only : sample_f
    use scifort_sampling_bridge, only : sample_gumbel_r
    use scifort_sampling_bridge, only : sample_gumbel_l
    use scifort_sampling_bridge, only : sample_powerlaw
    use scifort_sampling_bridge, only : sample_triang
    use scifort_sampling_bridge, only : sample_genpareto
    use scifort_sampling_bridge, only : sample_arcsine
    use scifort_sampling_bridge, only : sample_halfnorm
    use scifort_sampling_bridge, only : sample_halfcauchy
    use scifort_sampling_bridge, only : sample_lomax
    use scifort_sampling_bridge, only : sample_chi
    use scifort_sampling_bridge, only : sample_maxwell
    use scifort_sampling_bridge, only : sample_cosine
    use scifort_sampling_bridge, only : sample_semicircular
    use scifort_sampling_bridge, only : sample_anglit
    use scifort_sampling_bridge, only : sample_moyal
    use scifort_sampling_bridge, only : sample_bernoulli
    use scifort_sampling_bridge, only : sample_poisson
    use scifort_sampling_bridge, only : sample_geometric
    use scifort_sampling_bridge, only : sample_binomial
    use scifort_sampling_bridge, only : sample_negative_binomial
    use scifort_sampling_bridge, only : sample_hypsecant
    use scifort_sampling_bridge, only : sample_halflogistic
    use scifort_sampling_bridge, only : sample_invgamma
    use scifort_sampling_bridge, only : sample_invgauss
    use scifort_sampling_bridge, only : sample_levy
    use scifort_sampling_bridge, only : sample_loglaplace
    use scifort_sampling_bridge, only : sample_bradford
    use scifort_sampling_bridge, only : sample_truncexpon
    use scifort_sampling_bridge, only : sample_fisk
    use scifort_sampling_bridge, only : sample_dweibull
    use scifort_sampling_bridge, only : sample_alpha
    use scifort_sampling_bridge, only : sample_fatiguelife
    use scifort_sampling_bridge, only : sample_genlogistic
    use scifort_sampling_bridge, only : sample_gennorm
    use scifort_sampling_bridge, only : sample_nakagami
    use scifort_sampling_bridge, only : sample_powernorm
    use scifort_sampling_bridge, only : sample_loggamma
    use scifort_sampling_bridge, only : sample_wald
    use scifort_sampling_bridge, only : sample_gompertz
    use scifort_sampling_bridge, only : sample_invweibull
    use scifort_sampling_bridge, only : sample_betaprime
    use scifort_sampling_bridge, only : sample_burr12
    use scifort_sampling_bridge, only : sample_genhalflogistic
    use scifort_sampling_bridge, only : sample_exponpow
    use scifort_sampling_bridge, only : sample_exponweib
    use scifort_sampling_bridge, only : sample_powerlognorm
    use scifort_sampling_bridge, only : sample_levy_l
    use scifort_sampling_bridge, only : sample_weibull_max
    use scifort_sampling_bridge, only : sample_rdist
    use scifort_sampling_bridge, only : sample_skewcauchy
    use scifort_sampling_bridge, only : sample_dgamma
    use scifort_sampling_bridge, only : sample_laplace_asymmetric
    use scifort_sampling_bridge, only : sample_truncnorm
    use scifort_sampling_bridge, only : sample_loguniform
    use scifort_sampling_bridge, only : sample_foldnorm
    use scifort_sampling_bridge, only : sample_foldcauchy
    use scifort_sampling_bridge, only : sample_recipinvgauss
    use scifort_sampling_bridge, only : sample_truncpareto
    use scifort_sampling_bridge, only : sample_exponnorm
    use scifort_sampling_bridge, only : sample_johnsonsb
    use scifort_sampling_bridge, only : sample_johnsonsu
    use scifort_sampling_bridge, only : sample_trapezoid
    use scifort_sampling_bridge, only : sample_burr
    use scifort_sampling_bridge, only : sample_mielke
    use scifort_sampling_bridge, only : sample_gibrat
    use scifort_sampling_bridge, only : sample_wrapcauchy
    use scifort_sampling_bridge, only : sample_genextreme
    use scifort_sampling_bridge, only : sample_kappa3
    use scifort_sampling_bridge, only : sample_kappa4
    use scifort_sampling_bridge, only : sample_truncweibull_min
    use scifort_sampling_bridge, only : sample_gengamma
    use scifort_sampling_bridge, only : sample_halfgennorm
    use scifort_sampling_bridge, only : sample_argus
    use scifort_sampling_bridge, only : sample_erlang
    use scifort_sampling_bridge, only : sample_crystalball
    use scifort_sampling_bridge, only : sample_jf_skew_t
    use scifort_sampling_bridge, only : sample_pearson3
    use scifort_sampling_bridge, only : sample_rel_breitwigner
    use scifort_sampling_bridge, only : sample_genexpon
    use scifort_sampling_bridge, only : sample_skewnorm
    use scifort_sampling_bridge, only : sample_tukeylambda
    use scifort_sampling_bridge, only : sample_rice
    use scifort_sampling_bridge, only : sample_dpareto_lognorm
    use scifort_sampling_bridge, only : sample_vonmises
    use scifort_sampling_bridge, only : sample_vonmises_line
    use scifort_sampling_bridge, only : sample_kstwobign
    use scifort_sampling_bridge, only : sample_irwinhall
    use scifort_sampling_bridge, only : sample_ksone
    use scifort_sampling_bridge, only : sample_kstwo
    use scifort_sampling_bridge, only : sample_ncx2
    use scifort_sampling_bridge, only : sample_ncf
    use scifort_sampling_bridge, only : sample_randint
    use scifort_sampling_bridge, only : sample_planck
    use scifort_sampling_bridge, only : sample_dlaplace
    use scifort_sampling_bridge, only : sample_logser
    use scifort_sampling_bridge, only : sample_betabinom
    use scifort_sampling_bridge, only : sample_hypergeom
    use scifort_sampling_bridge, only : sample_nhypergeom
    use scifort_sampling_bridge, only : sample_boltzmann
    use scifort_sampling_bridge, only : sample_betanbinom
    use scifort_sampling_bridge, only : sample_yulesimon
    use scifort_sampling_bridge, only : sample_zipf
    use scifort_sampling_bridge, only : sample_zipfian
    use scifort_sampling_bridge, only : sample_geninvgauss
    use scifort_sampling_bridge, only : sample_norminvgauss
    use scifort_sampling_bridge, only : sample_skellam
    use scifort_sampling_bridge, only : sample_genhyperbolic
    use scifort_sampling_bridge, only : sample_nchypergeom_fisher
    use scifort_sampling_bridge, only : sample_nct
    use scifort_sampling_bridge, only : sample_gausshyper
    use scifort_sampling_bridge, only : sample_landau
    use scifort_sampling_bridge, only : sample_nchypergeom_wallenius
    use scifort_sampling_bridge, only : sample_poisson_binom
    use scifort_sampling_bridge, only : sample_levy_stable
    use scifort_sampling_bridge, only : sample_studentized_range
    implicit none
    private
    public :: sample_normal_nd
    public :: sample_uniform_nd
    public :: sample_exponential_nd
    public :: sample_laplace_nd
    public :: sample_logistic_nd
    public :: sample_cauchy_nd
    public :: sample_rayleigh_nd
    public :: sample_gamma_nd
    public :: sample_chi2_nd
    public :: sample_t_nd
    public :: sample_lognormal_nd
    public :: sample_weibull_nd
    public :: sample_pareto_nd
    public :: sample_beta_nd
    public :: sample_f_nd
    public :: sample_gumbel_r_nd
    public :: sample_gumbel_l_nd
    public :: sample_powerlaw_nd
    public :: sample_triang_nd
    public :: sample_genpareto_nd
    public :: sample_arcsine_nd
    public :: sample_halfnorm_nd
    public :: sample_halfcauchy_nd
    public :: sample_lomax_nd
    public :: sample_chi_nd
    public :: sample_maxwell_nd
    public :: sample_cosine_nd
    public :: sample_semicircular_nd
    public :: sample_anglit_nd
    public :: sample_moyal_nd
    public :: sample_bernoulli_nd
    public :: sample_poisson_nd
    public :: sample_geometric_nd
    public :: sample_binomial_nd
    public :: sample_negative_binomial_nd
    public :: sample_hypsecant_nd
    public :: sample_halflogistic_nd
    public :: sample_invgamma_nd
    public :: sample_invgauss_nd
    public :: sample_levy_nd
    public :: sample_loglaplace_nd
    public :: sample_bradford_nd
    public :: sample_truncexpon_nd
    public :: sample_fisk_nd
    public :: sample_dweibull_nd
    public :: sample_alpha_nd
    public :: sample_fatiguelife_nd
    public :: sample_genlogistic_nd
    public :: sample_gennorm_nd
    public :: sample_nakagami_nd
    public :: sample_powernorm_nd
    public :: sample_loggamma_nd
    public :: sample_wald_nd
    public :: sample_gompertz_nd
    public :: sample_invweibull_nd
    public :: sample_betaprime_nd
    public :: sample_burr12_nd
    public :: sample_genhalflogistic_nd
    public :: sample_exponpow_nd
    public :: sample_exponweib_nd
    public :: sample_powerlognorm_nd
    public :: sample_levy_l_nd
    public :: sample_weibull_max_nd
    public :: sample_rdist_nd
    public :: sample_skewcauchy_nd
    public :: sample_dgamma_nd
    public :: sample_laplace_asymmetric_nd
    public :: sample_truncnorm_nd
    public :: sample_loguniform_nd
    public :: sample_foldnorm_nd
    public :: sample_foldcauchy_nd
    public :: sample_recipinvgauss_nd
    public :: sample_truncpareto_nd
    public :: sample_exponnorm_nd
    public :: sample_johnsonsb_nd
    public :: sample_johnsonsu_nd
    public :: sample_trapezoid_nd
    public :: sample_burr_nd
    public :: sample_mielke_nd
    public :: sample_gibrat_nd
    public :: sample_wrapcauchy_nd
    public :: sample_genextreme_nd
    public :: sample_kappa3_nd
    public :: sample_kappa4_nd
    public :: sample_truncweibull_min_nd
    public :: sample_gengamma_nd
    public :: sample_halfgennorm_nd
    public :: sample_argus_nd
    public :: sample_erlang_nd
    public :: sample_crystalball_nd
    public :: sample_jf_skew_t_nd
    public :: sample_pearson3_nd
    public :: sample_rel_breitwigner_nd
    public :: sample_genexpon_nd
    public :: sample_skewnorm_nd
    public :: sample_tukeylambda_nd
    public :: sample_rice_nd
    public :: sample_dpareto_lognorm_nd
    public :: sample_vonmises_nd
    public :: sample_vonmises_line_nd
    public :: sample_kstwobign_nd
    public :: sample_irwinhall_nd
    public :: sample_ksone_nd
    public :: sample_kstwo_nd
    public :: sample_ncx2_nd
    public :: sample_ncf_nd
    public :: sample_randint_nd
    public :: sample_planck_nd
    public :: sample_dlaplace_nd
    public :: sample_logser_nd
    public :: sample_betabinom_nd
    public :: sample_hypergeom_nd
    public :: sample_nhypergeom_nd
    public :: sample_boltzmann_nd
    public :: sample_betanbinom_nd
    public :: sample_yulesimon_nd
    public :: sample_zipf_nd
    public :: sample_zipfian_nd
    public :: sample_geninvgauss_nd
    public :: sample_norminvgauss_nd
    public :: sample_skellam_nd
    public :: sample_genhyperbolic_nd
    public :: sample_nchypergeom_fisher_nd
    public :: sample_nct_nd
    public :: sample_gausshyper_nd
    public :: sample_landau_nd
    public :: sample_nchypergeom_wallenius_nd
    public :: sample_poisson_binom_nd
    public :: sample_levy_stable_nd
    public :: sample_studentized_range_nd
contains

    subroutine sample_normal_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_normal(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_normal_nd

    subroutine sample_uniform_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_uniform(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_uniform_nd

    subroutine sample_exponential_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_exponential(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_exponential_nd

    subroutine sample_laplace_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_laplace(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_laplace_nd

    subroutine sample_logistic_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_logistic(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_logistic_nd

    subroutine sample_cauchy_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_cauchy(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_cauchy_nd

    subroutine sample_rayleigh_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_rayleigh(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_rayleigh_nd

    subroutine sample_gamma_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gamma(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gamma_nd

    subroutine sample_chi2_nd(state, samples, df, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: df(:) !! shape (n_samples); degrees of freedom
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_chi2(state, samples(j:j), df(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_chi2_nd

    subroutine sample_t_nd(state, samples, df, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: df(:) !! shape (n_samples); degrees of freedom
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_t(state, samples(j:j), df(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_t_nd

    subroutine sample_lognormal_nd(state, samples, s, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: s(:) !! shape (n_samples); positive lognormal shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(s) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_lognormal(state, samples(j:j), s(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_lognormal_nd

    subroutine sample_weibull_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Weibull shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_weibull(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_weibull_nd

    subroutine sample_pareto_nd(state, samples, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_pareto(state, samples(j:j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_pareto_nd

    subroutine sample_beta_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_beta(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_beta_nd

    subroutine sample_f_nd(state, samples, dfn, dfd, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: dfn(:) !! shape (n_samples); numerator degrees of freedom
        real(dp), intent(in) :: dfd(:) !! shape (n_samples); denominator degrees of freedom
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(dfn) /= n_samples) return
        if (size(dfd) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_f(state, samples(j:j), dfn(j), dfd(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_f_nd

    subroutine sample_gumbel_r_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gumbel_r(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gumbel_r_nd

    subroutine sample_gumbel_l_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gumbel_l(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gumbel_l_nd

    subroutine sample_powerlaw_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); finite positive shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_powerlaw(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_powerlaw_nd

    subroutine sample_triang_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); standardized mode in [0, 1]
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_triang(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_triang_nd

    subroutine sample_genpareto_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); finite shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genpareto(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genpareto_nd

    subroutine sample_arcsine_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_arcsine(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_arcsine_nd

    subroutine sample_halfnorm_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_halfnorm(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_halfnorm_nd

    subroutine sample_halfcauchy_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_halfcauchy(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_halfcauchy_nd

    subroutine sample_lomax_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_lomax(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_lomax_nd

    subroutine sample_chi_nd(state, samples, df, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: df(:) !! shape (n_samples); degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_chi(state, samples(j:j), df(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_chi_nd

    subroutine sample_maxwell_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_maxwell(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_maxwell_nd

    subroutine sample_cosine_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_cosine(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_cosine_nd

    subroutine sample_semicircular_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_semicircular(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_semicircular_nd

    subroutine sample_anglit_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_anglit(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_anglit_nd

    subroutine sample_moyal_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_moyal(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_moyal_nd

    subroutine sample_bernoulli_nd(state, samples, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:) !! shape (n_samples); success probability
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p) /= n_samples) return
        do j = 1, n_samples
            call sample_bernoulli(state, samples(j:j), p(j), loc(j))
        end do
        status = 0
    end subroutine sample_bernoulli_nd

    subroutine sample_poisson_nd(state, samples, mu, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: mu(:) !! shape (n_samples); Poisson mean
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(mu) /= n_samples) return
        do j = 1, n_samples
            call sample_poisson(state, samples(j:j), mu(j), loc(j))
        end do
        status = 0
    end subroutine sample_poisson_nd

    subroutine sample_geometric_nd(state, samples, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:) !! shape (n_samples); success probability
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p) /= n_samples) return
        do j = 1, n_samples
            call sample_geometric(state, samples(j:j), p(j), loc(j))
        end do
        status = 0
    end subroutine sample_geometric_nd

    subroutine sample_binomial_nd(state, samples, n, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); trial count or success shape
        real(dp), intent(in) :: p(:) !! shape (n_samples); success probability
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(p) /= n_samples) return
        do j = 1, n_samples
            call sample_binomial(state, samples(j:j), n(j), p(j), loc(j))
        end do
        status = 0
    end subroutine sample_binomial_nd

    subroutine sample_negative_binomial_nd(state, samples, n, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); trial count or success shape
        real(dp), intent(in) :: p(:) !! shape (n_samples); success probability
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location or support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(p) /= n_samples) return
        do j = 1, n_samples
            call sample_negative_binomial(state, samples(j:j), n(j), p(j), loc(j))
        end do
        status = 0
    end subroutine sample_negative_binomial_nd

    subroutine sample_hypsecant_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_hypsecant(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_hypsecant_nd

    subroutine sample_halflogistic_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_halflogistic(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_halflogistic_nd

    subroutine sample_invgamma_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_invgamma(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_invgamma_nd

    subroutine sample_invgauss_nd(state, samples, mu_shape, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: mu_shape(:) !! shape (n_samples); positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(mu_shape) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_invgauss(state, samples(j:j), mu_shape(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_invgauss_nd

    subroutine sample_levy_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_levy(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_levy_nd

    subroutine sample_loglaplace_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive log-Laplace shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_loglaplace(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_loglaplace_nd

    subroutine sample_bradford_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Bradford shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_bradford(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_bradford_nd

    subroutine sample_truncexpon_nd(state, samples, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive standardized upper endpoint
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_truncexpon(state, samples(j:j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_truncexpon_nd

    subroutine sample_fisk_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Fisk shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_fisk(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_fisk_nd

    subroutine sample_dweibull_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive double-Weibull shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_dweibull(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_dweibull_nd

    subroutine sample_alpha_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive alpha shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_alpha(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_alpha_nd

    subroutine sample_fatiguelife_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive fatigue-life shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_fatiguelife(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_fatiguelife_nd

    subroutine sample_genlogistic_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genlogistic(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genlogistic_nd

    subroutine sample_gennorm_nd(state, samples, beta, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: beta(:) !! shape (n_samples); positive generalized-normal shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(beta) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gennorm(state, samples(j:j), beta(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gennorm_nd

    subroutine sample_nakagami_nd(state, samples, nu, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: nu(:) !! shape (n_samples); positive Nakagami shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(nu) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_nakagami(state, samples(j:j), nu(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_nakagami_nd

    subroutine sample_powernorm_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive power-normal shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_powernorm(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_powernorm_nd

    subroutine sample_loggamma_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive log-gamma shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_loggamma(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_loggamma_nd

    subroutine sample_wald_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_wald(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_wald_nd

    subroutine sample_gompertz_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Gompertz shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gompertz(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gompertz_nd

    subroutine sample_invweibull_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_invweibull(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_invweibull_nd

    subroutine sample_betaprime_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive first beta-prime shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second beta-prime shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_betaprime(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_betaprime_nd

    subroutine sample_burr12_nd(state, samples, c, d, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive first Burr-XII shape parameter
        real(dp), intent(in) :: d(:) !! shape (n_samples); positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(d) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_burr12(state, samples(j:j), c(j), d(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_burr12_nd

    subroutine sample_genhalflogistic_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genhalflogistic(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genhalflogistic_nd

    subroutine sample_exponpow_nd(state, samples, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive exponential-power shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_exponpow(state, samples(j:j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_exponpow_nd

    subroutine sample_exponweib_nd(state, samples, a, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive exponentiation shape parameter
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Weibull shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_exponweib(state, samples(j:j), a(j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_exponweib_nd

    subroutine sample_powerlognorm_nd(state, samples, c, s, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive power shape parameter
        real(dp), intent(in) :: s(:) !! shape (n_samples); positive lognormal shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(s) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_powerlognorm(state, samples(j:j), c(j), s(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_powerlognorm_nd

    subroutine sample_levy_l_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); upper support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_levy_l(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_levy_l_nd

    subroutine sample_weibull_max_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); upper support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_weibull_max(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_weibull_max_nd

    subroutine sample_rdist_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive R-distribution shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); center of support required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive half-width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_rdist(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_rdist_nd

    subroutine sample_skewcauchy_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_skewcauchy(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_skewcauchy_nd

    subroutine sample_dgamma_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive finite shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_dgamma(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_dgamma_nd

    subroutine sample_laplace_asymmetric_nd(state, samples, kappa, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: kappa(:) !! shape (n_samples); positive finite asymmetry parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(kappa) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_laplace_asymmetric(state, samples(j:j), kappa(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_laplace_asymmetric_nd

    subroutine sample_truncnorm_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); finite standardized lower truncation point
        real(dp), intent(in) :: b(:) !! shape (n_samples); finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc(:) !! shape (n_samples); parent-normal location required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); parent-normal standard deviation required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_truncnorm(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_truncnorm_nd

    subroutine sample_loguniform_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive finite standardized lower endpoint
        real(dp), intent(in) :: b(:) !! shape (n_samples); finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_loguniform(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_loguniform_nd

    subroutine sample_foldnorm_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); nonnegative finite folding offset
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_foldnorm(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_foldnorm_nd

    subroutine sample_foldcauchy_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); nonnegative finite folding offset
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_foldcauchy(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_foldcauchy_nd

    subroutine sample_recipinvgauss_nd(state, samples, mu_shape, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: mu_shape(:) !! shape (n_samples); positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(mu_shape) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_recipinvgauss(state, samples(j:j), mu_shape(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_recipinvgauss_nd

    subroutine sample_truncpareto_nd(state, samples, b, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: b(:) !! shape (n_samples); finite nonzero Pareto exponent
        real(dp), intent(in) :: c(:) !! shape (n_samples); standardized upper endpoint greater than one
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_truncpareto(state, samples(j:j), b(j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_truncpareto_nd

    subroutine sample_exponnorm_nd(state, samples, k, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: k(:) !! shape (n_samples); positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc(:) !! shape (n_samples); normal-component location required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); normal-component scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(k) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_exponnorm(state, samples(j:j), k(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_exponnorm_nd

    subroutine sample_johnsonsb_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); finite first Johnson SB shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_johnsonsb(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_johnsonsb_nd

    subroutine sample_johnsonsu_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); finite first Johnson SU shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_johnsonsu(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_johnsonsu_nd

    subroutine sample_trapezoid_nd(state, samples, c, d, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d(:) !! shape (n_samples); standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support width required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(d) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_trapezoid(state, samples(j:j), c(j), d(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_trapezoid_nd

    subroutine sample_burr_nd(state, samples, c, d, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive finite first Burr shape parameter
        real(dp), intent(in) :: d(:) !! shape (n_samples); positive finite second Burr shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(d) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_burr(state, samples(j:j), c(j), d(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_burr_nd

    subroutine sample_mielke_nd(state, samples, k, s, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: k(:) !! shape (n_samples); positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s(:) !! shape (n_samples); positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(k) /= n_samples) return
        if (size(s) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_mielke(state, samples(j:j), k(j), s(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_mielke_nd

    subroutine sample_gibrat_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gibrat(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gibrat_nd

    subroutine sample_wrapcauchy_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive angular scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_wrapcauchy(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_wrapcauchy_nd

    subroutine sample_genextreme_nd(state, samples, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genextreme(state, samples(j:j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genextreme_nd

    subroutine sample_kappa3_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive finite kappa-3 shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_kappa3(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_kappa3_nd

    subroutine sample_kappa4_nd(state, samples, h, k, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: h(:) !! shape (n_samples); finite first kappa-4 shape parameter
        real(dp), intent(in) :: k(:) !! shape (n_samples); finite second kappa-4 shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(h) /= n_samples) return
        if (size(k) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_kappa4(state, samples(j:j), h(j), k(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_kappa4_nd

    subroutine sample_truncweibull_min_nd(state, samples, c, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive finite Weibull shape parameter
        real(dp), intent(in) :: a(:) !! shape (n_samples); standardized lower truncation point, >= 0
        real(dp), intent(in) :: b(:) !! shape (n_samples); standardized upper truncation point, > a
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_truncweibull_min(state, samples(j:j), c(j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_truncweibull_min_nd

    subroutine sample_gengamma_nd(state, samples, a, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive finite gamma-shape parameter
        real(dp), intent(in) :: c(:) !! shape (n_samples); finite nonzero power parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gengamma(state, samples(j:j), a(j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gengamma_nd

    subroutine sample_halfgennorm_nd(state, samples, beta, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: beta(:) !! shape (n_samples); positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(beta) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_halfgennorm(state, samples(j:j), beta(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_halfgennorm_nd

    subroutine sample_argus_nd(state, samples, chi, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: chi(:) !! shape (n_samples); positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); support width, > 0 required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(chi) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_argus(state, samples(j:j), chi(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_argus_nd

    subroutine sample_erlang_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_erlang(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_erlang_nd

    subroutine sample_crystalball_nd(state, samples, beta, m, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: beta(:) !! shape (n_samples); positive tail-transition magnitude
        real(dp), intent(in) :: m(:) !! shape (n_samples); power-law exponent, > 1
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(beta) /= n_samples) return
        if (size(m) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_crystalball(state, samples(j:j), beta(j), m(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_crystalball_nd

    subroutine sample_jf_skew_t_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive left-shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive right-shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_jf_skew_t(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_jf_skew_t_nd

    subroutine sample_pearson3_nd(state, samples, skew, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: skew(:) !! shape (n_samples); finite Pearson III skewness parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(skew) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_pearson3(state, samples(j:j), skew(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_pearson3_nd

    subroutine sample_rel_breitwigner_nd(state, samples, rho, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: rho(:) !! shape (n_samples); positive resonance-to-width ratio
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(rho) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_rel_breitwigner(state, samples(j:j), rho(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_rel_breitwigner_nd

    subroutine sample_genexpon_nd(state, samples, a, b, c, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive first rate parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second rate parameter
        real(dp), intent(in) :: c(:) !! shape (n_samples); positive decay parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genexpon(state, samples(j:j), a(j), b(j), c(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genexpon_nd

    subroutine sample_skewnorm_nd(state, samples, a, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); finite skewness parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_skewnorm(state, samples(j:j), a(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_skewnorm_nd

    subroutine sample_tukeylambda_nd(state, samples, lam, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: lam(:) !! shape (n_samples); finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(lam) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_tukeylambda(state, samples(j:j), lam(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_tukeylambda_nd

    subroutine sample_rice_nd(state, samples, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: b(:) !! shape (n_samples); nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_rice(state, samples(j:j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_rice_nd

    subroutine sample_dpareto_lognorm_nd(state, samples, u, s, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: u(:) !! shape (n_samples); finite lognormal location shape parameter
        real(dp), intent(in) :: s(:) !! shape (n_samples); positive lognormal scale shape parameter
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive upper-Pareto shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive outer scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(u) /= n_samples) return
        if (size(s) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_dpareto_lognorm(state, samples(j:j), u(j), s(j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_dpareto_lognorm_nd

    subroutine sample_vonmises_nd(state, samples, kappa, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: kappa(:) !! shape (n_samples); nonnegative concentration parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); circular location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive angular scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(kappa) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_vonmises(state, samples(j:j), kappa(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_vonmises_nd

    subroutine sample_vonmises_line_nd(state, samples, kappa, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: kappa(:) !! shape (n_samples); nonnegative concentration parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support center required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive angular scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(kappa) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_vonmises_line(state, samples(j:j), kappa(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_vonmises_line_nd

    subroutine sample_kstwobign_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_kstwobign(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_kstwobign_nd

    subroutine sample_irwinhall_nd(state, samples, n, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer number of summed uniforms
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_irwinhall(state, samples(j:j), n(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_irwinhall_nd

    subroutine sample_ksone_nd(state, samples, n, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer sample-size shape parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_ksone(state, samples(j:j), n(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_ksone_nd

    subroutine sample_kstwo_nd(state, samples, n, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer sample size
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support location required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive support scale required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_kstwo(state, samples(j:j), n(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_kstwo_nd

    subroutine sample_ncx2_nd(state, samples, df, nc, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: df(:) !! shape (n_samples); positive degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (n_samples); nonnegative noncentrality parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(nc) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_ncx2(state, samples(j:j), df(j), nc(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_ncx2_nd

    subroutine sample_ncf_nd(state, samples, dfn, dfd, nc, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: dfn(:) !! shape (n_samples); positive numerator degrees of freedom
        real(dp), intent(in) :: dfd(:) !! shape (n_samples); positive denominator degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (n_samples); nonnegative noncentrality parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support endpoint required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(dfn) /= n_samples) return
        if (size(dfd) /= n_samples) return
        if (size(nc) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_ncf(state, samples(j:j), dfn(j), dfd(j), nc(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_ncf_nd

    subroutine sample_randint_nd(state, samples, low, high, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: low(:) !! shape (n_samples); integer lower shape bound, inclusive
        real(dp), intent(in) :: high(:) !! shape (n_samples); integer upper shape bound, exclusive
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(low) /= n_samples) return
        if (size(high) /= n_samples) return
        do j = 1, n_samples
            call sample_randint(state, samples(j:j), low(j), high(j), loc(j))
        end do
        status = 0
    end subroutine sample_randint_nd

    subroutine sample_planck_nd(state, samples, lambda_, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: lambda_(:) !! shape (n_samples); positive exponential rate
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(lambda_) /= n_samples) return
        do j = 1, n_samples
            call sample_planck(state, samples(j:j), lambda_(j), loc(j))
        end do
        status = 0
    end subroutine sample_planck_nd

    subroutine sample_dlaplace_nd(state, samples, a, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive discrete-Laplace rate
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        do j = 1, n_samples
            call sample_dlaplace(state, samples(j:j), a(j), loc(j))
        end do
        status = 0
    end subroutine sample_dlaplace_nd

    subroutine sample_logser_nd(state, samples, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:) !! shape (n_samples); probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p) /= n_samples) return
        do j = 1, n_samples
            call sample_logser(state, samples(j:j), p(j), loc(j))
        end do
        status = 0
    end subroutine sample_logser_nd

    subroutine sample_betabinom_nd(state, samples, n, a, b, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); nonnegative integer number of trials
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive first beta shape
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second beta shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        do j = 1, n_samples
            call sample_betabinom(state, samples(j:j), n(j), a(j), b(j), loc(j))
        end do
        status = 0
    end subroutine sample_betabinom_nd

    subroutine sample_hypergeom_nd(state, samples, m, n, draws, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: m(:) !! shape (n_samples); positive integer population size
        real(dp), intent(in) :: n(:) !! shape (n_samples); integer Type-I count
        real(dp), intent(in) :: draws(:) !! shape (n_samples); integer sample size
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(m) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(draws) /= n_samples) return
        do j = 1, n_samples
            call sample_hypergeom(state, samples(j:j), m(j), n(j), draws(j), loc(j))
        end do
        status = 0
    end subroutine sample_hypergeom_nd

    subroutine sample_nhypergeom_nd(state, samples, m, n, r, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: m(:) !! shape (n_samples); nonnegative integer population size
        real(dp), intent(in) :: n(:) !! shape (n_samples); integer success count
        real(dp), intent(in) :: r(:) !! shape (n_samples); integer failures required
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(m) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(r) /= n_samples) return
        do j = 1, n_samples
            call sample_nhypergeom(state, samples(j:j), m(j), n(j), r(j), loc(j))
        end do
        status = 0
    end subroutine sample_nhypergeom_nd

    subroutine sample_boltzmann_nd(state, samples, lambda_, n, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: lambda_(:) !! shape (n_samples); positive exponential rate
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer support size
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(lambda_) /= n_samples) return
        if (size(n) /= n_samples) return
        do j = 1, n_samples
            call sample_boltzmann(state, samples(j:j), lambda_(j), n(j), loc(j))
        end do
        status = 0
    end subroutine sample_boltzmann_nd

    subroutine sample_betanbinom_nd(state, samples, n, a, b, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer success count
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive first beta shape
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second beta shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        do j = 1, n_samples
            call sample_betanbinom(state, samples(j:j), n(j), a(j), b(j), loc(j))
        end do
        status = 0
    end subroutine sample_betanbinom_nd

    subroutine sample_yulesimon_nd(state, samples, alpha, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: alpha(:) !! shape (n_samples); positive Yule-Simon shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(alpha) /= n_samples) return
        do j = 1, n_samples
            call sample_yulesimon(state, samples(j:j), alpha(j), loc(j))
        end do
        status = 0
    end subroutine sample_yulesimon_nd

    subroutine sample_zipf_nd(state, samples, a, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); power exponent, strictly greater than one
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        do j = 1, n_samples
            call sample_zipf(state, samples(j:j), a(j), loc(j))
        end do
        status = 0
    end subroutine sample_zipf_nd

    subroutine sample_zipfian_nd(state, samples, a, n, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); nonnegative power exponent
        real(dp), intent(in) :: n(:) !! shape (n_samples); positive integer upper support bound
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(n) /= n_samples) return
        do j = 1, n_samples
            call sample_zipfian(state, samples(j:j), a(j), n(j), loc(j))
        end do
        status = 0
    end subroutine sample_zipfian_nd

    subroutine sample_geninvgauss_nd(state, samples, p, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:) !! shape (n_samples); real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b(:) !! shape (n_samples); strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_geninvgauss(state, samples(j:j), p(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_geninvgauss_nd

    subroutine sample_norminvgauss_nd(state, samples, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b(:) !! shape (n_samples); skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_norminvgauss(state, samples(j:j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_norminvgauss_nd

    subroutine sample_skellam_nd(state, samples, mu1, mu2, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: mu1(:) !! shape (n_samples); positive first Poisson mean
        real(dp), intent(in) :: mu2(:) !! shape (n_samples); positive second Poisson mean
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lattice shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(mu1) /= n_samples) return
        if (size(mu2) /= n_samples) return
        do j = 1, n_samples
            call sample_skellam(state, samples(j:j), mu1(j), mu2(j), loc(j))
        end do
        status = 0
    end subroutine sample_skellam_nd

    subroutine sample_genhyperbolic_nd(state, samples, p, a, b, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:) !! shape (n_samples); real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive generalized-hyperbolic shape
        real(dp), intent(in) :: b(:) !! shape (n_samples); generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_genhyperbolic(state, samples(j:j), p(j), a(j), b(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_genhyperbolic_nd

    subroutine sample_nchypergeom_fisher_nd(state, samples, m, n, draws, odds, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: m(:) !! shape (n_samples); positive integer population size
        real(dp), intent(in) :: n(:) !! shape (n_samples); integer number of Type-I objects
        real(dp), intent(in) :: draws(:) !! shape (n_samples); integer sample size
        real(dp), intent(in) :: odds(:) !! shape (n_samples); strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(m) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(draws) /= n_samples) return
        if (size(odds) /= n_samples) return
        do j = 1, n_samples
            call sample_nchypergeom_fisher(state, samples(j:j), m(j), n(j), draws(j), odds(j), loc(j))
        end do
        status = 0
    end subroutine sample_nchypergeom_fisher_nd

    subroutine sample_nct_nd(state, samples, df, nc, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: df(:) !! shape (n_samples); positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc(:) !! shape (n_samples); finite noncentrality parameter
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(nc) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_nct(state, samples(j:j), df(j), nc(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_nct_nd

    subroutine sample_gausshyper_nd(state, samples, a, b, c, z, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: a(:) !! shape (n_samples); positive first beta-shape parameter
        real(dp), intent(in) :: b(:) !! shape (n_samples); positive second beta-shape parameter
        real(dp), intent(in) :: c(:) !! shape (n_samples); finite hypergeometric tilt exponent
        real(dp), intent(in) :: z(:) !! shape (n_samples); finite tilt parameter greater than -1
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(a) /= n_samples) return
        if (size(b) /= n_samples) return
        if (size(c) /= n_samples) return
        if (size(z) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_gausshyper(state, samples(j:j), a(j), b(j), c(j), z(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_gausshyper_nd

    subroutine sample_landau_nd(state, samples, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: loc(:) !! shape (n_samples); location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_landau(state, samples(j:j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_landau_nd

    subroutine sample_nchypergeom_wallenius_nd(state, samples, m, n, draws, odds, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: m(:) !! shape (n_samples); positive integer population size
        real(dp), intent(in) :: n(:) !! shape (n_samples); integer number of Type-I objects
        real(dp), intent(in) :: draws(:) !! shape (n_samples); integer sample size
        real(dp), intent(in) :: odds(:) !! shape (n_samples); strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(m) /= n_samples) return
        if (size(n) /= n_samples) return
        if (size(draws) /= n_samples) return
        if (size(odds) /= n_samples) return
        do j = 1, n_samples
            call sample_nchypergeom_wallenius(state, samples(j:j), m(j), n(j), draws(j), odds(j), loc(j))
        end do
        status = 0
    end subroutine sample_nchypergeom_wallenius_nd

    subroutine sample_poisson_binom_nd(state, samples, p, loc, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! @dimension n_prob = size(p,1)
        !! @require n_prob >= 0
        !! p has n_samples columns; n_prob*n_samples must fit default integer. Empty probability rows are permitted.
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: p(:, :) !! shape (n_prob,n_samples); Bernoulli success probabilities in [0,1]
        real(dp), intent(in) :: loc(:) !! shape (n_samples); support shift required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(p,2) /= n_samples) return
        if (int(size(p,1),int64)*int(n_samples,int64) > int(huge(0),int64)) return
        do j = 1, n_samples
            call sample_poisson_binom(state, samples(j:j), p(:,j), loc(j))
        end do
        status = 0
    end subroutine sample_poisson_binom_nd

    subroutine sample_levy_stable_nd(state, samples, alpha, beta, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: alpha(:) !! shape (n_samples); stability shape parameter in (0,2]
        real(dp), intent(in) :: beta(:) !! shape (n_samples); skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc(:) !! shape (n_samples); S1 location parameter required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(alpha) /= n_samples) return
        if (size(beta) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_levy_stable(state, samples(j:j), alpha(j), beta(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_levy_stable_nd

    subroutine sample_studentized_range_nd(state, samples, k, df, loc, scale, status)
        !! SciFort extension: draw in parameter-array order using only the supplied state.
        !! @dimension n_samples = size(loc)
        !! @require n_samples >= 0
        !! Every ordinary parameter and samples has n_samples elements; n_samples=0 consumes no draws.
        !! Shape errors return before changing samples or state. Numerical invalidity follows the vector sampler.
        type(rng_state), intent(inout) :: state !! explicit stream advanced sequentially by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated variates in parameter order
        real(dp), intent(in) :: k(:) !! shape (n_samples); number-of-means shape parameter, > 1
        real(dp), intent(in) :: df(:) !! shape (n_samples); degrees of freedom, > 0
        real(dp), intent(in) :: loc(:) !! shape (n_samples); lower support location required at this boundary
        real(dp), intent(in) :: scale(:) !! shape (n_samples); positive scale parameter required at this boundary
        integer, intent(out) :: status !! 0 completed; 1 inconsistent shapes or matrix product overflow
        integer :: n_samples, j

        status = 1
        n_samples = size(loc)
        if (size(samples) /= n_samples) return
        if (size(k) /= n_samples) return
        if (size(df) /= n_samples) return
        if (size(scale) /= n_samples) return
        do j = 1, n_samples
            call sample_studentized_range(state, samples(j:j), k(j), df(j), loc(j), scale(j))
        end do
        status = 0
    end subroutine sample_studentized_range_nd

end module scifort_sampling_nd_bridge
