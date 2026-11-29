! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_sampling_bridge
    !! Thin adapters for native univariate batch sampling; state is never hidden.
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state
    use scifort_random_variates, only : &
        native_normal_rvs_array => normal_rvs_array, &
        native_uniform_rvs_array => uniform_rvs_array, &
        native_exponential_rvs_array => exponential_rvs_array, &
        native_laplace_rvs_array => laplace_rvs_array, &
        native_logistic_rvs_array => logistic_rvs_array, &
        native_cauchy_rvs_array => cauchy_rvs_array, &
        native_rayleigh_rvs_array => rayleigh_rvs_array, &
        native_gamma_rvs_array => gamma_rvs_array, &
        native_chi2_rvs_array => chi2_rvs_array, &
        native_t_rvs_array => t_rvs_array, &
        native_lognormal_rvs_array => lognormal_rvs_array, &
        native_weibull_rvs_array => weibull_rvs_array, &
        native_pareto_rvs_array => pareto_rvs_array, &
        native_beta_rvs_array => beta_rvs_array, &
        native_f_rvs_array => f_rvs_array, &
        native_gumbel_r_rvs_array => gumbel_r_rvs_array, &
        native_gumbel_l_rvs_array => gumbel_l_rvs_array, &
        native_powerlaw_rvs_array => powerlaw_rvs_array, &
        native_triang_rvs_array => triang_rvs_array, &
        native_genpareto_rvs_array => genpareto_rvs_array, &
        native_arcsine_rvs_array => arcsine_rvs_array, &
        native_halfnorm_rvs_array => halfnorm_rvs_array, &
        native_halfcauchy_rvs_array => halfcauchy_rvs_array, &
        native_lomax_rvs_array => lomax_rvs_array, &
        native_chi_rvs_array => chi_rvs_array, &
        native_maxwell_rvs_array => maxwell_rvs_array, &
        native_cosine_rvs_array => cosine_rvs_array, &
        native_semicircular_rvs_array => semicircular_rvs_array, &
        native_anglit_rvs_array => anglit_rvs_array, &
        native_moyal_rvs_array => moyal_rvs_array, &
        native_bernoulli_rvs_array => bernoulli_rvs_array, &
        native_poisson_rvs_array => poisson_rvs_array, &
        native_geometric_rvs_array => geometric_rvs_array, &
        native_binomial_rvs_array => binomial_rvs_array, &
        native_negative_binomial_rvs_array => negative_binomial_rvs_array, &
        native_hypsecant_rvs_array => hypsecant_rvs_array, &
        native_halflogistic_rvs_array => halflogistic_rvs_array, &
        native_invgamma_rvs_array => invgamma_rvs_array, &
        native_invgauss_rvs_array => invgauss_rvs_array, &
        native_levy_rvs_array => levy_rvs_array, &
        native_loglaplace_rvs_array => loglaplace_rvs_array, &
        native_bradford_rvs_array => bradford_rvs_array, &
        native_truncexpon_rvs_array => truncexpon_rvs_array, &
        native_fisk_rvs_array => fisk_rvs_array, &
        native_dweibull_rvs_array => dweibull_rvs_array, &
        native_alpha_rvs_array => alpha_rvs_array, &
        native_fatiguelife_rvs_array => fatiguelife_rvs_array, &
        native_genlogistic_rvs_array => genlogistic_rvs_array, &
        native_gennorm_rvs_array => gennorm_rvs_array, &
        native_nakagami_rvs_array => nakagami_rvs_array, &
        native_powernorm_rvs_array => powernorm_rvs_array, &
        native_loggamma_rvs_array => loggamma_rvs_array, &
        native_wald_rvs_array => wald_rvs_array, &
        native_gompertz_rvs_array => gompertz_rvs_array, &
        native_invweibull_rvs_array => invweibull_rvs_array, &
        native_betaprime_rvs_array => betaprime_rvs_array, &
        native_burr12_rvs_array => burr12_rvs_array, &
        native_genhalflogistic_rvs_array => genhalflogistic_rvs_array, &
        native_exponpow_rvs_array => exponpow_rvs_array, &
        native_exponweib_rvs_array => exponweib_rvs_array, &
        native_powerlognorm_rvs_array => powerlognorm_rvs_array, &
        native_levy_l_rvs_array => levy_l_rvs_array, &
        native_weibull_max_rvs_array => weibull_max_rvs_array, &
        native_rdist_rvs_array => rdist_rvs_array, &
        native_skewcauchy_rvs_array => skewcauchy_rvs_array, &
        native_dgamma_rvs_array => dgamma_rvs_array, &
        native_laplace_asymmetric_rvs_array => laplace_asymmetric_rvs_array, &
        native_truncnorm_rvs_array => truncnorm_rvs_array, &
        native_loguniform_rvs_array => loguniform_rvs_array, &
        native_foldnorm_rvs_array => foldnorm_rvs_array, &
        native_foldcauchy_rvs_array => foldcauchy_rvs_array, &
        native_recipinvgauss_rvs_array => recipinvgauss_rvs_array, &
        native_truncpareto_rvs_array => truncpareto_rvs_array, &
        native_exponnorm_rvs_array => exponnorm_rvs_array, &
        native_johnsonsb_rvs_array => johnsonsb_rvs_array, &
        native_johnsonsu_rvs_array => johnsonsu_rvs_array, &
        native_trapezoid_rvs_array => trapezoid_rvs_array, &
        native_burr_rvs_array => burr_rvs_array, &
        native_mielke_rvs_array => mielke_rvs_array, &
        native_gibrat_rvs_array => gibrat_rvs_array, &
        native_wrapcauchy_rvs_array => wrapcauchy_rvs_array, &
        native_genextreme_rvs_array => genextreme_rvs_array, &
        native_kappa3_rvs_array => kappa3_rvs_array, &
        native_kappa4_rvs_array => kappa4_rvs_array, &
        native_truncweibull_min_rvs_array => truncweibull_min_rvs_array, &
        native_gengamma_rvs_array => gengamma_rvs_array, &
        native_halfgennorm_rvs_array => halfgennorm_rvs_array, &
        native_argus_rvs_array => argus_rvs_array, &
        native_erlang_rvs_array => erlang_rvs_array, &
        native_crystalball_rvs_array => crystalball_rvs_array, &
        native_jf_skew_t_rvs_array => jf_skew_t_rvs_array, &
        native_pearson3_rvs_array => pearson3_rvs_array, &
        native_rel_breitwigner_rvs_array => rel_breitwigner_rvs_array, &
        native_genexpon_rvs_array => genexpon_rvs_array, &
        native_skewnorm_rvs_array => skewnorm_rvs_array, &
        native_tukeylambda_rvs_array => tukeylambda_rvs_array, &
        native_rice_rvs_array => rice_rvs_array, &
        native_dpareto_lognorm_rvs_array => dpareto_lognorm_rvs_array, &
        native_vonmises_rvs_array => vonmises_rvs_array, &
        native_vonmises_line_rvs_array => vonmises_line_rvs_array, &
        native_kstwobign_rvs_array => kstwobign_rvs_array, &
        native_irwinhall_rvs_array => irwinhall_rvs_array, &
        native_ksone_rvs_array => ksone_rvs_array, &
        native_kstwo_rvs_array => kstwo_rvs_array, &
        native_ncx2_rvs_array => ncx2_rvs_array, &
        native_ncf_rvs_array => ncf_rvs_array, &
        native_randint_rvs_array => randint_rvs_array, &
        native_planck_rvs_array => planck_rvs_array, &
        native_dlaplace_rvs_array => dlaplace_rvs_array, &
        native_logser_rvs_array => logser_rvs_array, &
        native_betabinom_rvs_array => betabinom_rvs_array, &
        native_hypergeom_rvs_array => hypergeom_rvs_array, &
        native_nhypergeom_rvs_array => nhypergeom_rvs_array, &
        native_boltzmann_rvs_array => boltzmann_rvs_array, &
        native_betanbinom_rvs_array => betanbinom_rvs_array, &
        native_yulesimon_rvs_array => yulesimon_rvs_array, &
        native_zipf_rvs_array => zipf_rvs_array, &
        native_zipfian_rvs_array => zipfian_rvs_array, &
        native_geninvgauss_rvs_array => geninvgauss_rvs_array, &
        native_norminvgauss_rvs_array => norminvgauss_rvs_array, &
        native_skellam_rvs_array => skellam_rvs_array, &
        native_genhyperbolic_rvs_array => genhyperbolic_rvs_array, &
        native_nchypergeom_fisher_rvs_array => nchypergeom_fisher_rvs_array, &
        native_nct_rvs_array => nct_rvs_array, &
        native_gausshyper_rvs_array => gausshyper_rvs_array, &
        native_landau_rvs_array => landau_rvs_array, &
        native_nchypergeom_wallenius_rvs_array => nchypergeom_wallenius_rvs_array, &
        native_poisson_binom_rvs_array => poisson_binom_rvs_array, &
        native_levy_stable_rvs_array => levy_stable_rvs_array, &
        native_studentized_range_rvs_array => studentized_range_rvs_array
    implicit none
    private
    public :: sample_normal
    public :: sample_uniform
    public :: sample_exponential
    public :: sample_laplace
    public :: sample_logistic
    public :: sample_cauchy
    public :: sample_rayleigh
    public :: sample_gamma
    public :: sample_chi2
    public :: sample_t
    public :: sample_lognormal
    public :: sample_weibull
    public :: sample_pareto
    public :: sample_beta
    public :: sample_f
    public :: sample_gumbel_r
    public :: sample_gumbel_l
    public :: sample_powerlaw
    public :: sample_triang
    public :: sample_genpareto
    public :: sample_arcsine
    public :: sample_halfnorm
    public :: sample_halfcauchy
    public :: sample_lomax
    public :: sample_chi
    public :: sample_maxwell
    public :: sample_cosine
    public :: sample_semicircular
    public :: sample_anglit
    public :: sample_moyal
    public :: sample_bernoulli
    public :: sample_poisson
    public :: sample_geometric
    public :: sample_binomial
    public :: sample_negative_binomial
    public :: sample_hypsecant
    public :: sample_halflogistic
    public :: sample_invgamma
    public :: sample_invgauss
    public :: sample_levy
    public :: sample_loglaplace
    public :: sample_bradford
    public :: sample_truncexpon
    public :: sample_fisk
    public :: sample_dweibull
    public :: sample_alpha
    public :: sample_fatiguelife
    public :: sample_genlogistic
    public :: sample_gennorm
    public :: sample_nakagami
    public :: sample_powernorm
    public :: sample_loggamma
    public :: sample_wald
    public :: sample_gompertz
    public :: sample_invweibull
    public :: sample_betaprime
    public :: sample_burr12
    public :: sample_genhalflogistic
    public :: sample_exponpow
    public :: sample_exponweib
    public :: sample_powerlognorm
    public :: sample_levy_l
    public :: sample_weibull_max
    public :: sample_rdist
    public :: sample_skewcauchy
    public :: sample_dgamma
    public :: sample_laplace_asymmetric
    public :: sample_truncnorm
    public :: sample_loguniform
    public :: sample_foldnorm
    public :: sample_foldcauchy
    public :: sample_recipinvgauss
    public :: sample_truncpareto
    public :: sample_exponnorm
    public :: sample_johnsonsb
    public :: sample_johnsonsu
    public :: sample_trapezoid
    public :: sample_burr
    public :: sample_mielke
    public :: sample_gibrat
    public :: sample_wrapcauchy
    public :: sample_genextreme
    public :: sample_kappa3
    public :: sample_kappa4
    public :: sample_truncweibull_min
    public :: sample_gengamma
    public :: sample_halfgennorm
    public :: sample_argus
    public :: sample_erlang
    public :: sample_crystalball
    public :: sample_jf_skew_t
    public :: sample_pearson3
    public :: sample_rel_breitwigner
    public :: sample_genexpon
    public :: sample_skewnorm
    public :: sample_tukeylambda
    public :: sample_rice
    public :: sample_dpareto_lognorm
    public :: sample_vonmises
    public :: sample_vonmises_line
    public :: sample_kstwobign
    public :: sample_irwinhall
    public :: sample_ksone
    public :: sample_kstwo
    public :: sample_ncx2
    public :: sample_ncf
    public :: sample_randint
    public :: sample_planck
    public :: sample_dlaplace
    public :: sample_logser
    public :: sample_betabinom
    public :: sample_hypergeom
    public :: sample_nhypergeom
    public :: sample_boltzmann
    public :: sample_betanbinom
    public :: sample_yulesimon
    public :: sample_zipf
    public :: sample_zipfian
    public :: sample_geninvgauss
    public :: sample_norminvgauss
    public :: sample_skellam
    public :: sample_genhyperbolic
    public :: sample_nchypergeom_fisher
    public :: sample_nct
    public :: sample_gausshyper
    public :: sample_landau
    public :: sample_nchypergeom_wallenius
    public :: sample_poisson_binom
    public :: sample_levy_stable
    public :: sample_studentized_range
contains

    subroutine sample_normal(state, samples, loc, scale)
        !! Draw native normal samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_normal_rvs_array(state, samples, loc, scale)
    end subroutine sample_normal

    subroutine sample_uniform(state, samples, loc, scale)
        !! Draw native uniform samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_uniform_rvs_array(state, samples, loc, scale)
    end subroutine sample_uniform

    subroutine sample_exponential(state, samples, loc, scale)
        !! Draw native exponential samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_exponential_rvs_array(state, samples, loc, scale)
    end subroutine sample_exponential

    subroutine sample_laplace(state, samples, loc, scale)
        !! Draw native laplace samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_laplace_rvs_array(state, samples, loc, scale)
    end subroutine sample_laplace

    subroutine sample_logistic(state, samples, loc, scale)
        !! Draw native logistic samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_logistic_rvs_array(state, samples, loc, scale)
    end subroutine sample_logistic

    subroutine sample_cauchy(state, samples, loc, scale)
        !! Draw native cauchy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_cauchy_rvs_array(state, samples, loc, scale)
    end subroutine sample_cauchy

    subroutine sample_rayleigh(state, samples, loc, scale)
        !! Draw native rayleigh samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_rayleigh_rvs_array(state, samples, loc, scale)
    end subroutine sample_rayleigh

    subroutine sample_gamma(state, samples, a, loc, scale)
        !! Draw native gamma samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gamma_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_gamma

    subroutine sample_chi2(state, samples, df, loc, scale)
        !! Draw native chi2 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: df !! degrees of freedom
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_chi2_rvs_array(state, samples, df, loc, scale)
    end subroutine sample_chi2

    subroutine sample_t(state, samples, df, loc, scale)
        !! Draw native t samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: df !! degrees of freedom
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_t_rvs_array(state, samples, df, loc, scale)
    end subroutine sample_t

    subroutine sample_lognormal(state, samples, s, loc, scale)
        !! Draw native lognormal samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: s !! positive lognormal shape
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_lognormal_rvs_array(state, samples, s, loc, scale)
    end subroutine sample_lognormal

    subroutine sample_weibull(state, samples, c, loc, scale)
        !! Draw native weibull samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive Weibull shape
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_weibull_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_weibull

    subroutine sample_pareto(state, samples, b, loc, scale)
        !! Draw native pareto samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: b !! positive second shape parameter
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_pareto_rvs_array(state, samples, b, loc, scale)
    end subroutine sample_pareto

    subroutine sample_beta(state, samples, a, b, loc, scale)
        !! Draw native beta samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! positive second shape parameter
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_beta_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_beta

    subroutine sample_f(state, samples, dfn, dfd, loc, scale)
        !! Draw native f samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: dfn !! numerator degrees of freedom
        real(dp), intent(in) :: dfd !! denominator degrees of freedom
        real(dp), intent(in) :: loc !! location or support shift required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_f_rvs_array(state, samples, dfn, dfd, loc, scale)
    end subroutine sample_f

    subroutine sample_gumbel_r(state, samples, loc, scale)
        !! Draw native gumbel_r samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gumbel_r_rvs_array(state, samples, loc, scale)
    end subroutine sample_gumbel_r

    subroutine sample_gumbel_l(state, samples, loc, scale)
        !! Draw native gumbel_l samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gumbel_l_rvs_array(state, samples, loc, scale)
    end subroutine sample_gumbel_l

    subroutine sample_powerlaw(state, samples, a, loc, scale)
        !! Draw native powerlaw samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! finite positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_powerlaw_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_powerlaw

    subroutine sample_triang(state, samples, c, loc, scale)
        !! Draw native triang samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_triang_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_triang

    subroutine sample_genpareto(state, samples, c, loc, scale)
        !! Draw native genpareto samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genpareto_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_genpareto

    subroutine sample_arcsine(state, samples, loc, scale)
        !! Draw native arcsine samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_arcsine_rvs_array(state, samples, loc, scale)
    end subroutine sample_arcsine

    subroutine sample_halfnorm(state, samples, loc, scale)
        !! Draw native halfnorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_halfnorm_rvs_array(state, samples, loc, scale)
    end subroutine sample_halfnorm

    subroutine sample_halfcauchy(state, samples, loc, scale)
        !! Draw native halfcauchy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_halfcauchy_rvs_array(state, samples, loc, scale)
    end subroutine sample_halfcauchy

    subroutine sample_lomax(state, samples, c, loc, scale)
        !! Draw native lomax samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_lomax_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_lomax

    subroutine sample_chi(state, samples, df, loc, scale)
        !! Draw native chi samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: df !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_chi_rvs_array(state, samples, df, loc, scale)
    end subroutine sample_chi

    subroutine sample_maxwell(state, samples, loc, scale)
        !! Draw native maxwell samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_maxwell_rvs_array(state, samples, loc, scale)
    end subroutine sample_maxwell

    subroutine sample_cosine(state, samples, loc, scale)
        !! Draw native cosine samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_cosine_rvs_array(state, samples, loc, scale)
    end subroutine sample_cosine

    subroutine sample_semicircular(state, samples, loc, scale)
        !! Draw native semicircular samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_semicircular_rvs_array(state, samples, loc, scale)
    end subroutine sample_semicircular

    subroutine sample_anglit(state, samples, loc, scale)
        !! Draw native anglit samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_anglit_rvs_array(state, samples, loc, scale)
    end subroutine sample_anglit

    subroutine sample_moyal(state, samples, loc, scale)
        !! Draw native moyal samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_moyal_rvs_array(state, samples, loc, scale)
    end subroutine sample_moyal

    subroutine sample_bernoulli(state, samples, p, loc)
        !! Draw native bernoulli samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p !! success probability
        real(dp), intent(in) :: loc !! location or support shift required at this boundary

        call native_bernoulli_rvs_array(state, samples, p, loc)
    end subroutine sample_bernoulli

    subroutine sample_poisson(state, samples, mu, loc)
        !! Draw native poisson samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: mu !! Poisson mean
        real(dp), intent(in) :: loc !! location or support shift required at this boundary

        call native_poisson_rvs_array(state, samples, mu, loc)
    end subroutine sample_poisson

    subroutine sample_geometric(state, samples, p, loc)
        !! Draw native geometric samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p !! success probability
        real(dp), intent(in) :: loc !! location or support shift required at this boundary

        call native_geometric_rvs_array(state, samples, p, loc)
    end subroutine sample_geometric

    subroutine sample_binomial(state, samples, n, p, loc)
        !! Draw native binomial samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! trial count or success shape
        real(dp), intent(in) :: p !! success probability
        real(dp), intent(in) :: loc !! location or support shift required at this boundary

        call native_binomial_rvs_array(state, samples, n, p, loc)
    end subroutine sample_binomial

    subroutine sample_negative_binomial(state, samples, n, p, loc)
        !! Draw native negative_binomial samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! trial count or success shape
        real(dp), intent(in) :: p !! success probability
        real(dp), intent(in) :: loc !! location or support shift required at this boundary

        call native_negative_binomial_rvs_array(state, samples, n, p, loc)
    end subroutine sample_negative_binomial

    subroutine sample_hypsecant(state, samples, loc, scale)
        !! Draw native hypsecant samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_hypsecant_rvs_array(state, samples, loc, scale)
    end subroutine sample_hypsecant

    subroutine sample_halflogistic(state, samples, loc, scale)
        !! Draw native halflogistic samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_halflogistic_rvs_array(state, samples, loc, scale)
    end subroutine sample_halflogistic

    subroutine sample_invgamma(state, samples, a, loc, scale)
        !! Draw native invgamma samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive inverse-gamma shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_invgamma_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_invgamma

    subroutine sample_invgauss(state, samples, mu_shape, loc, scale)
        !! Draw native invgauss samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: mu_shape !! positive inverse-Gaussian shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_invgauss_rvs_array(state, samples, mu_shape, loc, scale)
    end subroutine sample_invgauss

    subroutine sample_levy(state, samples, loc, scale)
        !! Draw native levy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_levy_rvs_array(state, samples, loc, scale)
    end subroutine sample_levy

    subroutine sample_loglaplace(state, samples, c, loc, scale)
        !! Draw native loglaplace samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive log-Laplace shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_loglaplace_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_loglaplace

    subroutine sample_bradford(state, samples, c, loc, scale)
        !! Draw native bradford samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive Bradford shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_bradford_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_bradford

    subroutine sample_truncexpon(state, samples, b, loc, scale)
        !! Draw native truncexpon samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: b !! positive standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_truncexpon_rvs_array(state, samples, b, loc, scale)
    end subroutine sample_truncexpon

    subroutine sample_fisk(state, samples, c, loc, scale)
        !! Draw native fisk samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive Fisk shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_fisk_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_fisk

    subroutine sample_dweibull(state, samples, c, loc, scale)
        !! Draw native dweibull samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive double-Weibull shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_dweibull_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_dweibull

    subroutine sample_alpha(state, samples, a, loc, scale)
        !! Draw native alpha samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive alpha shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_alpha_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_alpha

    subroutine sample_fatiguelife(state, samples, c, loc, scale)
        !! Draw native fatiguelife samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive fatigue-life shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_fatiguelife_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_fatiguelife

    subroutine sample_genlogistic(state, samples, c, loc, scale)
        !! Draw native genlogistic samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive generalized-logistic shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genlogistic_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_genlogistic

    subroutine sample_gennorm(state, samples, beta, loc, scale)
        !! Draw native gennorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: beta !! positive generalized-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gennorm_rvs_array(state, samples, beta, loc, scale)
    end subroutine sample_gennorm

    subroutine sample_nakagami(state, samples, nu, loc, scale)
        !! Draw native nakagami samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: nu !! positive Nakagami shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_nakagami_rvs_array(state, samples, nu, loc, scale)
    end subroutine sample_nakagami

    subroutine sample_powernorm(state, samples, c, loc, scale)
        !! Draw native powernorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive power-normal shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_powernorm_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_powernorm

    subroutine sample_loggamma(state, samples, c, loc, scale)
        !! Draw native loggamma samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive log-gamma shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_loggamma_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_loggamma

    subroutine sample_wald(state, samples, loc, scale)
        !! Draw native wald samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_wald_rvs_array(state, samples, loc, scale)
    end subroutine sample_wald

    subroutine sample_gompertz(state, samples, c, loc, scale)
        !! Draw native gompertz samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive Gompertz shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gompertz_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_gompertz

    subroutine sample_invweibull(state, samples, c, loc, scale)
        !! Draw native invweibull samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive inverse-Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_invweibull_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_invweibull

    subroutine sample_betaprime(state, samples, a, b, loc, scale)
        !! Draw native betaprime samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive first beta-prime shape parameter
        real(dp), intent(in) :: b !! positive second beta-prime shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_betaprime_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_betaprime

    subroutine sample_burr12(state, samples, c, d, loc, scale)
        !! Draw native burr12 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive first Burr-XII shape parameter
        real(dp), intent(in) :: d !! positive second Burr-XII shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_burr12_rvs_array(state, samples, c, d, loc, scale)
    end subroutine sample_burr12

    subroutine sample_genhalflogistic(state, samples, c, loc, scale)
        !! Draw native genhalflogistic samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive generalized half-logistic shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genhalflogistic_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_genhalflogistic

    subroutine sample_exponpow(state, samples, b, loc, scale)
        !! Draw native exponpow samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: b !! positive exponential-power shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_exponpow_rvs_array(state, samples, b, loc, scale)
    end subroutine sample_exponpow

    subroutine sample_exponweib(state, samples, a, c, loc, scale)
        !! Draw native exponweib samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive exponentiation shape parameter
        real(dp), intent(in) :: c !! positive Weibull shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_exponweib_rvs_array(state, samples, a, c, loc, scale)
    end subroutine sample_exponweib

    subroutine sample_powerlognorm(state, samples, c, s, loc, scale)
        !! Draw native powerlognorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive power shape parameter
        real(dp), intent(in) :: s !! positive lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_powerlognorm_rvs_array(state, samples, c, s, loc, scale)
    end subroutine sample_powerlognorm

    subroutine sample_levy_l(state, samples, loc, scale)
        !! Draw native levy_l samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_levy_l_rvs_array(state, samples, loc, scale)
    end subroutine sample_levy_l

    subroutine sample_weibull_max(state, samples, c, loc, scale)
        !! Draw native weibull_max samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive Weibull-maximum shape parameter
        real(dp), intent(in) :: loc !! upper support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_weibull_max_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_weibull_max

    subroutine sample_rdist(state, samples, c, loc, scale)
        !! Draw native rdist samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive R-distribution shape parameter
        real(dp), intent(in) :: loc !! center of support required at this boundary
        real(dp), intent(in) :: scale !! positive half-width required at this boundary

        call native_rdist_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_rdist

    subroutine sample_skewcauchy(state, samples, a, loc, scale)
        !! Draw native skewcauchy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_skewcauchy_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_skewcauchy

    subroutine sample_dgamma(state, samples, a, loc, scale)
        !! Draw native dgamma samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_dgamma_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_dgamma

    subroutine sample_laplace_asymmetric(state, samples, kappa, loc, scale)
        !! Draw native laplace_asymmetric samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: kappa !! positive finite asymmetry parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_laplace_asymmetric_rvs_array(state, samples, kappa, loc, scale)
    end subroutine sample_laplace_asymmetric

    subroutine sample_truncnorm(state, samples, a, b, loc, scale)
        !! Draw native truncnorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! finite standardized lower truncation point
        real(dp), intent(in) :: b !! finite standardized upper truncation point greater than a
        real(dp), intent(in) :: loc !! parent-normal location required at this boundary
        real(dp), intent(in) :: scale !! parent-normal standard deviation required at this boundary

        call native_truncnorm_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_truncnorm

    subroutine sample_loguniform(state, samples, a, b, loc, scale)
        !! Draw native loguniform samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive finite standardized lower endpoint
        real(dp), intent(in) :: b !! finite standardized upper endpoint greater than a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_loguniform_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_loguniform

    subroutine sample_foldnorm(state, samples, c, loc, scale)
        !! Draw native foldnorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_foldnorm_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_foldnorm

    subroutine sample_foldcauchy(state, samples, c, loc, scale)
        !! Draw native foldcauchy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_foldcauchy_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_foldcauchy

    subroutine sample_recipinvgauss(state, samples, mu_shape, loc, scale)
        !! Draw native recipinvgauss samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: mu_shape !! positive reciprocal inverse-Gaussian shape
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_recipinvgauss_rvs_array(state, samples, mu_shape, loc, scale)
    end subroutine sample_recipinvgauss

    subroutine sample_truncpareto(state, samples, b, c, loc, scale)
        !! Draw native truncpareto samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: b !! finite nonzero Pareto exponent
        real(dp), intent(in) :: c !! standardized upper endpoint greater than one
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_truncpareto_rvs_array(state, samples, b, c, loc, scale)
    end subroutine sample_truncpareto

    subroutine sample_exponnorm(state, samples, k, loc, scale)
        !! Draw native exponnorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: k !! positive exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location required at this boundary
        real(dp), intent(in) :: scale !! normal-component scale required at this boundary

        call native_exponnorm_rvs_array(state, samples, k, loc, scale)
    end subroutine sample_exponnorm

    subroutine sample_johnsonsb(state, samples, a, b, loc, scale)
        !! Draw native johnsonsb samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! finite first Johnson SB shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SB shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_johnsonsb_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_johnsonsb

    subroutine sample_johnsonsu(state, samples, a, b, loc, scale)
        !! Draw native johnsonsu samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_johnsonsu_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_johnsonsu

    subroutine sample_trapezoid(state, samples, c, d, loc, scale)
        !! Draw native trapezoid samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! standardized left plateau edge in [0,1]
        real(dp), intent(in) :: d !! standardized right plateau edge in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive support width required at this boundary

        call native_trapezoid_rvs_array(state, samples, c, d, loc, scale)
    end subroutine sample_trapezoid

    subroutine sample_burr(state, samples, c, d, loc, scale)
        !! Draw native burr samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_burr_rvs_array(state, samples, c, d, loc, scale)
    end subroutine sample_burr

    subroutine sample_mielke(state, samples, k, s, loc, scale)
        !! Draw native mielke samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: k !! positive finite beta-kappa first shape parameter
        real(dp), intent(in) :: s !! positive finite beta-kappa second shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_mielke_rvs_array(state, samples, k, s, loc, scale)
    end subroutine sample_mielke

    subroutine sample_gibrat(state, samples, loc, scale)
        !! Draw native gibrat samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gibrat_rvs_array(state, samples, loc, scale)
    end subroutine sample_gibrat

    subroutine sample_wrapcauchy(state, samples, c, loc, scale)
        !! Draw native wrapcauchy samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary

        call native_wrapcauchy_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_wrapcauchy

    subroutine sample_genextreme(state, samples, c, loc, scale)
        !! Draw native genextreme samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! finite generalized-extreme-value shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genextreme_rvs_array(state, samples, c, loc, scale)
    end subroutine sample_genextreme

    subroutine sample_kappa3(state, samples, a, loc, scale)
        !! Draw native kappa3 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive finite kappa-3 shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_kappa3_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_kappa3

    subroutine sample_kappa4(state, samples, h, k, loc, scale)
        !! Draw native kappa4 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: h !! finite first kappa-4 shape parameter
        real(dp), intent(in) :: k !! finite second kappa-4 shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_kappa4_rvs_array(state, samples, h, k, loc, scale)
    end subroutine sample_kappa4

    subroutine sample_truncweibull_min(state, samples, c, a, b, loc, scale)
        !! Draw native truncweibull_min samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: c !! positive finite Weibull shape parameter
        real(dp), intent(in) :: a !! standardized lower truncation point, >= 0
        real(dp), intent(in) :: b !! standardized upper truncation point, > a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_truncweibull_min_rvs_array(state, samples, c, a, b, loc, scale)
    end subroutine sample_truncweibull_min

    subroutine sample_gengamma(state, samples, a, c, loc, scale)
        !! Draw native gengamma samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive finite gamma-shape parameter
        real(dp), intent(in) :: c !! finite nonzero power parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gengamma_rvs_array(state, samples, a, c, loc, scale)
    end subroutine sample_gengamma

    subroutine sample_halfgennorm(state, samples, beta, loc, scale)
        !! Draw native halfgennorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: beta !! positive finite generalized-normal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_halfgennorm_rvs_array(state, samples, beta, loc, scale)
    end subroutine sample_halfgennorm

    subroutine sample_argus(state, samples, chi, loc, scale)
        !! Draw native argus samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: chi !! positive finite ARGUS shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! support width, > 0 required at this boundary

        call native_argus_rvs_array(state, samples, chi, loc, scale)
    end subroutine sample_argus

    subroutine sample_erlang(state, samples, a, loc, scale)
        !! Draw native erlang samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_erlang_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_erlang

    subroutine sample_crystalball(state, samples, beta, m, loc, scale)
        !! Draw native crystalball samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: beta !! positive tail-transition magnitude
        real(dp), intent(in) :: m !! power-law exponent, > 1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_crystalball_rvs_array(state, samples, beta, m, loc, scale)
    end subroutine sample_crystalball

    subroutine sample_jf_skew_t(state, samples, a, b, loc, scale)
        !! Draw native jf_skew_t samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_jf_skew_t_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_jf_skew_t

    subroutine sample_pearson3(state, samples, skew, loc, scale)
        !! Draw native pearson3 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_pearson3_rvs_array(state, samples, skew, loc, scale)
    end subroutine sample_pearson3

    subroutine sample_rel_breitwigner(state, samples, rho, loc, scale)
        !! Draw native rel_breitwigner samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: rho !! positive resonance-to-width ratio
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_rel_breitwigner_rvs_array(state, samples, rho, loc, scale)
    end subroutine sample_rel_breitwigner

    subroutine sample_genexpon(state, samples, a, b, c, loc, scale)
        !! Draw native genexpon samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive first rate parameter
        real(dp), intent(in) :: b !! positive second rate parameter
        real(dp), intent(in) :: c !! positive decay parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genexpon_rvs_array(state, samples, a, b, c, loc, scale)
    end subroutine sample_genexpon

    subroutine sample_skewnorm(state, samples, a, loc, scale)
        !! Draw native skewnorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! finite skewness parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_skewnorm_rvs_array(state, samples, a, loc, scale)
    end subroutine sample_skewnorm

    subroutine sample_tukeylambda(state, samples, lam, loc, scale)
        !! Draw native tukeylambda samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: lam !! finite Tukey lambda shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_tukeylambda_rvs_array(state, samples, lam, loc, scale)
    end subroutine sample_tukeylambda

    subroutine sample_rice(state, samples, b, loc, scale)
        !! Draw native rice samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_rice_rvs_array(state, samples, b, loc, scale)
    end subroutine sample_rice

    subroutine sample_dpareto_lognorm(state, samples, u, s, a, b, loc, scale)
        !! Draw native dpareto_lognorm samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: u !! finite lognormal location shape parameter
        real(dp), intent(in) :: s !! positive lognormal scale shape parameter
        real(dp), intent(in) :: a !! positive upper-Pareto shape parameter
        real(dp), intent(in) :: b !! positive lower-Pareto shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive outer scale required at this boundary

        call native_dpareto_lognorm_rvs_array(state, samples, u, s, a, b, loc, scale)
    end subroutine sample_dpareto_lognorm

    subroutine sample_vonmises(state, samples, kappa, loc, scale)
        !! Draw native vonmises samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! circular location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary

        call native_vonmises_rvs_array(state, samples, kappa, loc, scale)
    end subroutine sample_vonmises

    subroutine sample_vonmises_line(state, samples, kappa, loc, scale)
        !! Draw native vonmises_line samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: kappa !! nonnegative concentration parameter
        real(dp), intent(in) :: loc !! support center required at this boundary
        real(dp), intent(in) :: scale !! positive angular scale required at this boundary

        call native_vonmises_line_rvs_array(state, samples, kappa, loc, scale)
    end subroutine sample_vonmises_line

    subroutine sample_kstwobign(state, samples, loc, scale)
        !! Draw native kstwobign samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_kstwobign_rvs_array(state, samples, loc, scale)
    end subroutine sample_kstwobign

    subroutine sample_irwinhall(state, samples, n, loc, scale)
        !! Draw native irwinhall samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! positive integer number of summed uniforms
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_irwinhall_rvs_array(state, samples, n, loc, scale)
    end subroutine sample_irwinhall

    subroutine sample_ksone(state, samples, n, loc, scale)
        !! Draw native ksone samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! positive integer sample-size shape parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_ksone_rvs_array(state, samples, n, loc, scale)
    end subroutine sample_ksone

    subroutine sample_kstwo(state, samples, n, loc, scale)
        !! Draw native kstwo samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced per generated sample
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated finite-sample two-sided KS observations
        real(dp), intent(in) :: n !! positive integer sample size
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive support scale required at this boundary

        call native_kstwo_rvs_array(state, samples, n, loc, scale)
    end subroutine sample_kstwo

    subroutine sample_ncx2(state, samples, df, nc, loc, scale)
        !! Draw native ncx2 samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_ncx2_rvs_array(state, samples, df, nc, loc, scale)
    end subroutine sample_ncx2

    subroutine sample_ncf(state, samples, dfn, dfd, nc, loc, scale)
        !! Draw native ncf samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_ncf_rvs_array(state, samples, dfn, dfd, nc, loc, scale)
    end subroutine sample_ncf

    subroutine sample_randint(state, samples, low, high, loc)
        !! Draw native randint samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_randint_rvs_array(state, samples, low, high, loc)
    end subroutine sample_randint

    subroutine sample_planck(state, samples, lambda_, loc)
        !! Draw native planck samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_planck_rvs_array(state, samples, lambda_, loc)
    end subroutine sample_planck

    subroutine sample_dlaplace(state, samples, a, loc)
        !! Draw native dlaplace samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_dlaplace_rvs_array(state, samples, a, loc)
    end subroutine sample_dlaplace

    subroutine sample_logser(state, samples, p, loc)
        !! Draw native logser samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_logser_rvs_array(state, samples, p, loc)
    end subroutine sample_logser

    subroutine sample_betabinom(state, samples, n, a, b, loc)
        !! Draw native betabinom samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_betabinom_rvs_array(state, samples, n, a, b, loc)
    end subroutine sample_betabinom

    subroutine sample_hypergeom(state, samples, m, n, draws, loc)
        !! Draw native hypergeom samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer Type-I count
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_hypergeom_rvs_array(state, samples, m, n, draws, loc)
    end subroutine sample_hypergeom

    subroutine sample_nhypergeom(state, samples, m, n, r, loc)
        !! Draw native nhypergeom samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer success count
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_nhypergeom_rvs_array(state, samples, m, n, r, loc)
    end subroutine sample_nhypergeom

    subroutine sample_boltzmann(state, samples, lambda_, n, loc)
        !! Draw native boltzmann samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_boltzmann_rvs_array(state, samples, lambda_, n, loc)
    end subroutine sample_boltzmann

    subroutine sample_betanbinom(state, samples, n, a, b, loc)
        !! Draw native betanbinom samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_betanbinom_rvs_array(state, samples, n, a, b, loc)
    end subroutine sample_betanbinom

    subroutine sample_yulesimon(state, samples, alpha, loc)
        !! Draw native yulesimon samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_yulesimon_rvs_array(state, samples, alpha, loc)
    end subroutine sample_yulesimon

    subroutine sample_zipf(state, samples, a, loc)
        !! Draw native zipf samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_zipf_rvs_array(state, samples, a, loc)
    end subroutine sample_zipf

    subroutine sample_zipfian(state, samples, a, n, loc)
        !! Draw native zipfian samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_zipfian_rvs_array(state, samples, a, n, loc)
    end subroutine sample_zipfian

    subroutine sample_geninvgauss(state, samples, p, b, loc, scale)
        !! Draw native geninvgauss samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p !! real generalized-inverse-Gaussian shape
        real(dp), intent(in) :: b !! strictly positive generalized-inverse-Gaussian shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_geninvgauss_rvs_array(state, samples, p, b, loc, scale)
    end subroutine sample_geninvgauss

    subroutine sample_norminvgauss(state, samples, a, b, loc, scale)
        !! Draw native norminvgauss samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive normal-inverse-Gaussian tail shape
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_norminvgauss_rvs_array(state, samples, a, b, loc, scale)
    end subroutine sample_norminvgauss

    subroutine sample_skellam(state, samples, mu1, mu2, loc)
        !! Draw native skellam samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary

        call native_skellam_rvs_array(state, samples, mu1, mu2, loc)
    end subroutine sample_skellam

    subroutine sample_genhyperbolic(state, samples, p, a, b, loc, scale)
        !! Draw native genhyperbolic samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p !! real generalized-hyperbolic tail shape
        real(dp), intent(in) :: a !! positive generalized-hyperbolic shape
        real(dp), intent(in) :: b !! generalized-hyperbolic skew shape
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_genhyperbolic_rvs_array(state, samples, p, a, b, loc, scale)
    end subroutine sample_genhyperbolic

    subroutine sample_nchypergeom_fisher(state, samples, m, n, draws, odds, loc)
        !! Draw native nchypergeom_fisher samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_nchypergeom_fisher_rvs_array(state, samples, m, n, draws, odds, loc)
    end subroutine sample_nchypergeom_fisher

    subroutine sample_nct(state, samples, df, nc, loc, scale)
        !! Draw native nct samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: df !! positive noncentral-t degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_nct_rvs_array(state, samples, df, nc, loc, scale)
    end subroutine sample_nct

    subroutine sample_gausshyper(state, samples, a, b, c, z, loc, scale)
        !! Draw native gausshyper samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_gausshyper_rvs_array(state, samples, a, b, c, z, loc, scale)
    end subroutine sample_gausshyper

    subroutine sample_landau(state, samples, loc, scale)
        !! Draw native landau samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: loc !! location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_landau_rvs_array(state, samples, loc, scale)
    end subroutine sample_landau

    subroutine sample_nchypergeom_wallenius(state, samples, m, n, draws, odds, loc)
        !! Draw native nchypergeom_wallenius samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by sequential draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_nchypergeom_wallenius_rvs_array(state, samples, m, n, draws, odds, loc)
    end subroutine sample_nchypergeom_wallenius

    subroutine sample_poisson_binom(state, samples, p, loc)
        !! Draw native poisson_binom samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        !! @dimension n_prob = size(p)
        !! @require n_prob >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by Bernoulli draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: p(:) !! shape (n_prob); Bernoulli success probabilities in [0,1]
        real(dp), intent(in) :: loc !! support shift required at this boundary

        call native_poisson_binom_rvs_array(state, samples, p, loc)
    end subroutine sample_poisson_binom

    subroutine sample_levy_stable(state, samples, alpha, beta, loc, scale)
        !! Draw native levy_stable samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: alpha !! stability shape parameter in (0,2]
        real(dp), intent(in) :: beta !! skewness shape parameter in [-1,1]
        real(dp), intent(in) :: loc !! S1 location parameter required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_levy_stable_rvs_array(state, samples, alpha, beta, loc, scale)
    end subroutine sample_levy_stable

    subroutine sample_studentized_range(state, samples, k, df, loc, scale)
        !! Draw native studentized_range samples without changing the native stream contract.
        !! @dimension n_samples = size(samples)
        !! @require n_samples >= 0
        type(rng_state), intent(inout) :: state !! explicit RNG state advanced by valid draws
        real(dp), intent(out) :: samples(:) !! shape (n_samples); generated random variates
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter required at this boundary

        call native_studentized_range_rvs_array(state, samples, k, df, loc, scale)
    end subroutine sample_studentized_range
end module scifort_sampling_bridge
