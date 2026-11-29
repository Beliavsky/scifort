! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors

! Deterministic bounded maximum-likelihood fitting. Equal lower and upper bounds
! fix a parameter. The optimizer is a projected coordinate/pattern search with
! optional integer coordinates and no hidden global state.

module scifort_fit
    use scifort_censored, only : censored_data, censored_data_valid, censored_size, &
        normal_censored_nnlf, exponential_censored_nnlf, weibull_censored_nnlf, &
        lognormal_censored_nnlf, gamma_censored_nnlf, beta_censored_nnlf, logistic_censored_nnlf, &
        gumbel_r_censored_nnlf, gumbel_l_censored_nnlf, laplace_censored_nnlf, &
        cauchy_censored_nnlf, halfcauchy_censored_nnlf, halflogistic_censored_nnlf, &
        rayleigh_censored_nnlf, weibull_max_censored_nnlf
    use scifort_censored, only : gibrat_censored_nnlf
    use scifort_censored, only : halfnorm_censored_nnlf
    use scifort_censored, only : hypsecant_censored_nnlf
    use scifort_censored, only : fisk_censored_nnlf
    use scifort_censored, only : burr_censored_nnlf
    use scifort_censored, only : burr12_censored_nnlf
    use scifort_censored, only : uniform_censored_nnlf
    use scifort_censored, only : genlogistic_censored_nnlf
    use scifort_censored, only : gompertz_censored_nnlf
    use scifort_censored, only : invweibull_censored_nnlf
    use scifort_censored, only : moyal_censored_nnlf
    use scifort_censored, only : levy_censored_nnlf
    use scifort_censored, only : levy_l_censored_nnlf
    use scifort_censored, only : bradford_censored_nnlf
    use scifort_censored, only : triang_censored_nnlf
    use scifort_censored, only : trapezoid_censored_nnlf
    use scifort_censored, only : dgamma_censored_nnlf
    use scifort_censored, only : dweibull_censored_nnlf
    use scifort_censored, only : loggamma_censored_nnlf
    use scifort_censored, only : invgamma_censored_nnlf
    use scifort_censored, only : betaprime_censored_nnlf
    use scifort_censored, only : maxwell_censored_nnlf
    use scifort_censored, only : powernorm_censored_nnlf
    use scifort_censored, only : powerlognorm_censored_nnlf
    use scifort_censored, only : skewcauchy_censored_nnlf
    use scifort_censored, only : exponpow_censored_nnlf
    use scifort_censored, only : exponweib_censored_nnlf
    use scifort_censored, only : mielke_censored_nnlf
    use scifort_censored, only : fatiguelife_censored_nnlf
    use scifort_censored, only : johnsonsu_censored_nnlf
    use scifort_censored, only : genexpon_censored_nnlf
    use scifort_censored, only : cosine_censored_nnlf
    use scifort_censored, only : anglit_censored_nnlf
    use scifort_censored, only : semicircular_censored_nnlf
    use scifort_censored, only : truncexpon_censored_nnlf
    use scifort_censored, only : johnsonsb_censored_nnlf
    use scifort_censored, only : kappa3_censored_nnlf
    use scifort_censored, only : loguniform_censored_nnlf
    use scifort_censored, only : truncpareto_censored_nnlf
    use scifort_censored, only : genhalflogistic_censored_nnlf
    use scifort_censored, only : foldnorm_censored_nnlf
    use scifort_censored, only : foldcauchy_censored_nnlf
    use scifort_censored, only : genpareto_censored_nnlf
    use scifort_censored, only : alpha_censored_nnlf
    use scifort_censored, only : genextreme_censored_nnlf
    use scifort_censored, only : crystalball_censored_nnlf
    use scifort_censored, only : argus_censored_nnlf
    use scifort_censored, only : pearson3_censored_nnlf
    use scifort_censored, only : kappa4_censored_nnlf
    use scifort_censored, only : gausshyper_censored_nnlf
    use scifort_censored, only : irwinhall_censored_nnlf
    use scifort_censored, only : vonmises_line_censored_nnlf
    use scifort_censored, only : exponnorm_censored_nnlf
    use scifort_censored, only : skewnorm_censored_nnlf
    use scifort_censored, only : dpareto_lognorm_censored_nnlf
    use scifort_censored, only : ncx2_censored_nnlf
    use scifort_censored, only : rice_censored_nnlf
    use scifort_censored, only : ncf_censored_nnlf
    use scifort_censored, only : kstwobign_censored_nnlf
    use scifort_censored, only : wrapcauchy_censored_nnlf
    use scifort_censored, only : rel_breitwigner_censored_nnlf
    use scifort_censored, only : geninvgauss_censored_nnlf
    use scifort_censored, only : norminvgauss_censored_nnlf
    use scifort_censored, only : genhyperbolic_censored_nnlf
    use scifort_censored, only : tukeylambda_censored_nnlf
    use scifort_censored, only : ksone_censored_nnlf
    use scifort_censored, only : vonmises_censored_nnlf
    use scifort_censored, only : nct_censored_nnlf
    use scifort_censored, only : landau_censored_nnlf
    use scifort_censored, only : kstwo_censored_nnlf
    use scifort_censored, only : levy_stable_censored_nnlf
    use scifort_censored, only : studentized_range_censored_nnlf
    use scifort_censored, only : gengamma_censored_nnlf
    use scifort_censored, only : truncnorm_censored_nnlf
    use scifort_censored, only : truncweibull_min_censored_nnlf
    use scifort_censored, only : invgauss_censored_nnlf
    use scifort_censored, only : wald_censored_nnlf
    use scifort_censored, only : recipinvgauss_censored_nnlf
    use scifort_censored, only : t_censored_nnlf
    use scifort_censored, only : f_censored_nnlf
    use scifort_censored, only : jf_skew_t_censored_nnlf
    use scifort_censored, only : chi2_censored_nnlf
    use scifort_censored, only : chi_censored_nnlf
    use scifort_censored, only : nakagami_censored_nnlf
    use scifort_censored, only : gennorm_censored_nnlf
    use scifort_censored, only : halfgennorm_censored_nnlf
    use scifort_censored, only : rdist_censored_nnlf
    use scifort_censored, only : powerlaw_censored_nnlf
    use scifort_censored, only : arcsine_censored_nnlf
    use scifort_censored, only : lomax_censored_nnlf
    use scifort_censored, only : pareto_censored_nnlf
    use scifort_censored, only : loglaplace_censored_nnlf
    use scifort_censored, only : laplace_asymmetric_censored_nnlf
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_likelihood, only : normal_nnlf, &
        uniform_nnlf, &
        exponential_nnlf, &
        laplace_nnlf, &
        logistic_nnlf, &
        cauchy_nnlf, &
        rayleigh_nnlf, &
        gamma_nnlf, &
        chi2_nnlf, &
        t_nnlf, &
        lognormal_nnlf, &
        weibull_nnlf, &
        pareto_nnlf, &
        beta_nnlf, &
        f_nnlf, &
        bernoulli_nnlf, &
        poisson_nnlf, &
        geometric_nnlf, &
        binomial_nnlf, &
        negative_binomial_nnlf, &
        gumbel_r_nnlf, gumbel_l_nnlf, powerlaw_nnlf, triang_nnlf, genpareto_nnlf, &
        arcsine_nnlf, halfnorm_nnlf, halfcauchy_nnlf, lomax_nnlf, &
        chi_nnlf, maxwell_nnlf, cosine_nnlf, semicircular_nnlf, &
        anglit_nnlf, moyal_nnlf, hypsecant_nnlf, halflogistic_nnlf, &
        invgamma_nnlf, invgauss_nnlf, levy_nnlf, loglaplace_nnlf, &
        bradford_nnlf, truncexpon_nnlf, fisk_nnlf, dweibull_nnlf, &
        alpha_nnlf, fatiguelife_nnlf, genlogistic_nnlf, gennorm_nnlf, &
        nakagami_nnlf, powernorm_nnlf, loggamma_nnlf, wald_nnlf, &
        gompertz_nnlf, invweibull_nnlf, betaprime_nnlf, burr12_nnlf, &
        genhalflogistic_nnlf, exponpow_nnlf, exponweib_nnlf, powerlognorm_nnlf, &
        levy_l_nnlf, weibull_max_nnlf, rdist_nnlf, skewcauchy_nnlf, &
        dgamma_nnlf, laplace_asymmetric_nnlf, truncnorm_nnlf, loguniform_nnlf, &
        foldnorm_nnlf, foldcauchy_nnlf, recipinvgauss_nnlf, truncpareto_nnlf, &
        exponnorm_nnlf, johnsonsb_nnlf, johnsonsu_nnlf, trapezoid_nnlf, &
        burr_nnlf, mielke_nnlf, gibrat_nnlf, wrapcauchy_nnlf, &
        genextreme_nnlf, kappa3_nnlf, kappa4_nnlf, truncweibull_min_nnlf, &
        gengamma_nnlf, halfgennorm_nnlf, argus_nnlf, erlang_nnlf, &
        crystalball_nnlf, jf_skew_t_nnlf, pearson3_nnlf, rel_breitwigner_nnlf, &
        genexpon_nnlf, skewnorm_nnlf, tukeylambda_nnlf, rice_nnlf, &
        dpareto_lognorm_nnlf, vonmises_nnlf, vonmises_line_nnlf, kstwobign_nnlf, &
        irwinhall_nnlf, ksone_nnlf, ncx2_nnlf, ncf_nnlf, &
        randint_nnlf, planck_nnlf, dlaplace_nnlf, logser_nnlf, &
        betabinom_nnlf, hypergeom_nnlf, nhypergeom_nnlf, boltzmann_nnlf, &
        betanbinom_nnlf, yulesimon_nnlf, zipf_nnlf, zipfian_nnlf, &
        geninvgauss_nnlf, norminvgauss_nnlf, skellam_nnlf, genhyperbolic_nnlf, &
        nchypergeom_fisher_nnlf, nct_nnlf, gausshyper_nnlf, landau_nnlf, &
        nchypergeom_wallenius_nnlf, poisson_binom_nnlf, kstwo_nnlf, &
        levy_stable_nnlf, studentized_range_nnlf
    use scifort_math, only : quiet_nan
    implicit none
    private

    integer, parameter, public :: fit_status_success = 0
    integer, parameter, public :: fit_status_max_iter = 1
    integer, parameter, public :: fit_status_invalid_input = 2
    integer, parameter, public :: fit_status_no_finite_objective = 3
    integer, parameter, public :: fit_status_no_finite_mle = 4

    integer, parameter :: family_normal = 1
    integer, parameter :: family_uniform = 2
    integer, parameter :: family_exponential = 3
    integer, parameter :: family_laplace = 4
    integer, parameter :: family_logistic = 5
    integer, parameter :: family_cauchy = 6
    integer, parameter :: family_rayleigh = 7
    integer, parameter :: family_gamma = 8
    integer, parameter :: family_chi2 = 9
    integer, parameter :: family_t = 10
    integer, parameter :: family_lognormal = 11
    integer, parameter :: family_weibull = 12
    integer, parameter :: family_pareto = 13
    integer, parameter :: family_beta = 14
    integer, parameter :: family_f = 15
    integer, parameter :: family_bernoulli = 16
    integer, parameter :: family_poisson = 17
    integer, parameter :: family_geometric = 18
    integer, parameter :: family_binomial = 19
    integer, parameter :: family_negative_binomial = 20
    integer, parameter :: family_gumbel_r = 21
    integer, parameter :: family_gumbel_l = 22
    integer, parameter :: family_powerlaw = 23
    integer, parameter :: family_triang = 24
    integer, parameter :: family_genpareto = 25
    integer, parameter :: family_arcsine = 26
    integer, parameter :: family_halfnorm = 27
    integer, parameter :: family_halfcauchy = 28
    integer, parameter :: family_lomax = 29
    integer, parameter :: family_chi = 30
    integer, parameter :: family_maxwell = 31
    integer, parameter :: family_cosine = 32
    integer, parameter :: family_semicircular = 33
    integer, parameter :: family_anglit = 34
    integer, parameter :: family_moyal = 35
    integer, parameter :: family_hypsecant = 36
    integer, parameter :: family_halflogistic = 37
    integer, parameter :: family_invgamma = 38
    integer, parameter :: family_invgauss = 39
    integer, parameter :: family_levy = 40
    integer, parameter :: family_loglaplace = 41
    integer, parameter :: family_bradford = 42
    integer, parameter :: family_truncexpon = 43
    integer, parameter :: family_fisk = 44
    integer, parameter :: family_dweibull = 45
    integer, parameter :: family_alpha = 46
    integer, parameter :: family_fatiguelife = 47
    integer, parameter :: family_genlogistic = 48
    integer, parameter :: family_gennorm = 49
    integer, parameter :: family_nakagami = 50
    integer, parameter :: family_powernorm = 51
    integer, parameter :: family_loggamma = 52
    integer, parameter :: family_wald = 53
    integer, parameter :: family_gompertz = 54
    integer, parameter :: family_invweibull = 55
    integer, parameter :: family_betaprime = 56
    integer, parameter :: family_burr12 = 57
    integer, parameter :: family_genhalflogistic = 58
    integer, parameter :: family_exponpow = 59
    integer, parameter :: family_exponweib = 60
    integer, parameter :: family_powerlognorm = 61
    integer, parameter :: family_levy_l = 62
    integer, parameter :: family_weibull_max = 63
    integer, parameter :: family_rdist = 64
    integer, parameter :: family_skewcauchy = 65
    integer, parameter :: family_dgamma = 66
    integer, parameter :: family_laplace_asymmetric = 67
    integer, parameter :: family_truncnorm = 68
    integer, parameter :: family_loguniform = 69
    integer, parameter :: family_foldnorm = 70
    integer, parameter :: family_foldcauchy = 71
    integer, parameter :: family_recipinvgauss = 72
    integer, parameter :: family_truncpareto = 73
    integer, parameter :: family_exponnorm = 74
    integer, parameter :: family_johnsonsb = 75
    integer, parameter :: family_johnsonsu = 76
    integer, parameter :: family_trapezoid = 77
    integer, parameter :: family_burr = 78
    integer, parameter :: family_mielke = 79
    integer, parameter :: family_gibrat = 80
    integer, parameter :: family_wrapcauchy = 81
    integer, parameter :: family_genextreme = 82
    integer, parameter :: family_kappa3 = 83
    integer, parameter :: family_kappa4 = 84
    integer, parameter :: family_truncweibull_min = 85
    integer, parameter :: family_gengamma = 86
    integer, parameter :: family_halfgennorm = 87
    integer, parameter :: family_argus = 88
    integer, parameter :: family_erlang = 89
    integer, parameter :: family_crystalball = 90
    integer, parameter :: family_jf_skew_t = 91
    integer, parameter :: family_pearson3 = 92
    integer, parameter :: family_rel_breitwigner = 93
    integer, parameter :: family_genexpon = 94
    integer, parameter :: family_skewnorm = 95
    integer, parameter :: family_tukeylambda = 96
    integer, parameter :: family_rice = 97
    integer, parameter :: family_dpareto_lognorm = 98
    integer, parameter :: family_vonmises = 99
    integer, parameter :: family_vonmises_line = 100
    integer, parameter :: family_kstwobign = 101
    integer, parameter :: family_irwinhall = 102
    integer, parameter :: family_ksone = 103
    integer, parameter :: family_ncx2 = 104
    integer, parameter :: family_ncf = 105
    integer, parameter :: family_randint = 106
    integer, parameter :: family_planck = 107
    integer, parameter :: family_dlaplace = 108
    integer, parameter :: family_logser = 109
    integer, parameter :: family_betabinom = 110
    integer, parameter :: family_hypergeom = 111
    integer, parameter :: family_nhypergeom = 112
    integer, parameter :: family_boltzmann = 113
    integer, parameter :: family_betanbinom = 114
    integer, parameter :: family_yulesimon = 115
    integer, parameter :: family_zipf = 116
    integer, parameter :: family_zipfian = 117
    integer, parameter :: family_geninvgauss = 118
    integer, parameter :: family_norminvgauss = 119
    integer, parameter :: family_skellam = 120
    integer, parameter :: family_genhyperbolic = 121
    integer, parameter :: family_nchypergeom_fisher = 122
    integer, parameter :: family_nct = 123
    integer, parameter :: family_gausshyper = 124
    integer, parameter :: family_landau = 125
    integer, parameter :: family_nchypergeom_wallenius = 126
    integer, parameter :: family_poisson_binom = 127
    integer, parameter :: family_kstwo = 128
    integer, parameter :: family_levy_stable = 129
    integer, parameter :: family_studentized_range = 130

    type, public :: fit_result
        real(dp), allocatable :: params(:)
        real(dp) :: nllf = 0.0_dp
        integer :: iterations = 0
        integer :: evaluations = 0
        integer :: status = fit_status_invalid_input
        logical :: success = .false.
    end type fit_result

    public :: normal_fit
    public :: exponential_fit_right_censored
    public :: uniform_fit
    public :: exponential_fit
    public :: laplace_fit
    public :: logistic_fit
    public :: cauchy_fit
    public :: rayleigh_fit
    public :: gamma_fit
    public :: chi2_fit
    public :: t_fit
    public :: lognormal_fit
    public :: weibull_fit
    public :: pareto_fit
    public :: beta_fit
    public :: f_fit
    public :: bernoulli_fit
    public :: poisson_fit
    public :: geometric_fit
    public :: binomial_fit
    public :: negative_binomial_fit
    public :: gumbel_r_fit
    public :: gumbel_l_fit
    public :: powerlaw_fit
    public :: triang_fit
    public :: genpareto_fit
    public :: arcsine_fit
    public :: halfnorm_fit
    public :: halfcauchy_fit
    public :: lomax_fit
    public :: chi_fit
    public :: maxwell_fit
    public :: cosine_fit
    public :: semicircular_fit
    public :: anglit_fit
    public :: moyal_fit
    public :: hypsecant_fit
    public :: halflogistic_fit
    public :: invgamma_fit
    public :: invgauss_fit
    public :: levy_fit
    public :: loglaplace_fit
    public :: bradford_fit
    public :: truncexpon_fit
    public :: fisk_fit
    public :: dweibull_fit
    public :: alpha_fit
    public :: fatiguelife_fit
    public :: genlogistic_fit
    public :: gennorm_fit
    public :: nakagami_fit
    public :: powernorm_fit
    public :: loggamma_fit
    public :: wald_fit
    public :: gompertz_fit
    public :: invweibull_fit
    public :: betaprime_fit
    public :: burr12_fit
    public :: genhalflogistic_fit
    public :: exponpow_fit
    public :: exponweib_fit
    public :: powerlognorm_fit
    public :: levy_l_fit
    public :: weibull_max_fit
    public :: rdist_fit
    public :: skewcauchy_fit
    public :: dgamma_fit
    public :: laplace_asymmetric_fit
    public :: truncnorm_fit
    public :: loguniform_fit
    public :: foldnorm_fit
    public :: foldcauchy_fit
    public :: recipinvgauss_fit
    public :: truncpareto_fit
    public :: exponnorm_fit
    public :: johnsonsb_fit
    public :: johnsonsu_fit
    public :: trapezoid_fit
    public :: burr_fit
    public :: mielke_fit
    public :: gibrat_fit
    public :: wrapcauchy_fit
    public :: genextreme_fit
    public :: kappa3_fit
    public :: kappa4_fit
    public :: truncweibull_min_fit
    public :: gengamma_fit
    public :: halfgennorm_fit
    public :: argus_fit
    public :: erlang_fit
    public :: crystalball_fit
    public :: jf_skew_t_fit
    public :: pearson3_fit
    public :: rel_breitwigner_fit
    public :: genexpon_fit
    public :: skewnorm_fit
    public :: tukeylambda_fit
    public :: rice_fit
    public :: dpareto_lognorm_fit
    public :: vonmises_fit
    public :: vonmises_line_fit
    public :: kstwobign_fit
    public :: irwinhall_fit
    public :: ksone_fit
    public :: kstwo_fit
    public :: levy_stable_fit
    public :: studentized_range_fit
    public :: ncx2_fit
    public :: ncf_fit
    public :: randint_fit
    public :: planck_fit
    public :: dlaplace_fit
    public :: logser_fit
    public :: betabinom_fit
    public :: hypergeom_fit
    public :: nhypergeom_fit
    public :: boltzmann_fit
    public :: betanbinom_fit
    public :: yulesimon_fit
    public :: zipf_fit
    public :: zipfian_fit
    public :: geninvgauss_fit
    public :: norminvgauss_fit
    public :: skellam_fit
    public :: genhyperbolic_fit
    public :: nchypergeom_fisher_fit
    public :: nct_fit
    public :: gausshyper_fit
    public :: landau_fit
    public :: nchypergeom_wallenius_fit
    public :: poisson_binom_fit

    interface bernoulli_fit
        module procedure bernoulli_fit_real
        module procedure bernoulli_fit_int
    end interface bernoulli_fit
    interface poisson_fit
        module procedure poisson_fit_real
        module procedure poisson_fit_int
    end interface poisson_fit
    interface geometric_fit
        module procedure geometric_fit_real
        module procedure geometric_fit_int
    end interface geometric_fit
    interface binomial_fit
        module procedure binomial_fit_real
        module procedure binomial_fit_int
    end interface binomial_fit
    interface negative_binomial_fit
        module procedure negative_binomial_fit_real
        module procedure negative_binomial_fit_int
    end interface negative_binomial_fit
    interface randint_fit
        module procedure randint_fit_real
        module procedure randint_fit_int
    end interface randint_fit
    interface planck_fit
        module procedure planck_fit_real
        module procedure planck_fit_int
    end interface planck_fit
    interface dlaplace_fit
        module procedure dlaplace_fit_real
        module procedure dlaplace_fit_int
    end interface dlaplace_fit
    interface logser_fit
        module procedure logser_fit_real
        module procedure logser_fit_int
    end interface logser_fit
    interface betabinom_fit
        module procedure betabinom_fit_real
        module procedure betabinom_fit_int
    end interface betabinom_fit
    interface hypergeom_fit
        module procedure hypergeom_fit_real
        module procedure hypergeom_fit_int
    end interface hypergeom_fit
    interface nhypergeom_fit
        module procedure nhypergeom_fit_real
        module procedure nhypergeom_fit_int
    end interface nhypergeom_fit
    interface boltzmann_fit
        module procedure boltzmann_fit_real
        module procedure boltzmann_fit_int
    end interface boltzmann_fit

    interface betanbinom_fit
        module procedure betanbinom_fit_real
        module procedure betanbinom_fit_int
    end interface betanbinom_fit
    interface yulesimon_fit
        module procedure yulesimon_fit_real
        module procedure yulesimon_fit_int
    end interface yulesimon_fit
    interface zipf_fit
        module procedure zipf_fit_real
        module procedure zipf_fit_int
    end interface zipf_fit
    interface zipfian_fit
        module procedure zipfian_fit_real
        module procedure zipfian_fit_int
    end interface zipfian_fit

    interface skellam_fit
        module procedure skellam_fit_real
        module procedure skellam_fit_int
    end interface skellam_fit

    interface nchypergeom_fisher_fit
        module procedure nchypergeom_fisher_fit_real
        module procedure nchypergeom_fisher_fit_int
    end interface nchypergeom_fisher_fit

    interface nchypergeom_wallenius_fit
        module procedure nchypergeom_wallenius_fit_real
        module procedure nchypergeom_wallenius_fit_int
    end interface nchypergeom_wallenius_fit

    interface poisson_binom_fit
        module procedure poisson_binom_fit_real
        module procedure poisson_binom_fit_int
    end interface poisson_binom_fit

    interface genlogistic_fit
        module procedure genlogistic_fit, genlogistic_fit_censored
    end interface genlogistic_fit

    interface gompertz_fit
        module procedure gompertz_fit, gompertz_fit_censored
    end interface gompertz_fit

    interface invweibull_fit
        module procedure invweibull_fit, invweibull_fit_censored
    end interface invweibull_fit

    interface moyal_fit
        module procedure moyal_fit, moyal_fit_censored
    end interface moyal_fit

    interface levy_fit
        module procedure levy_fit, levy_fit_censored
    end interface levy_fit

    interface levy_l_fit
        module procedure levy_l_fit, levy_l_fit_censored
    end interface levy_l_fit

    interface bradford_fit
        module procedure bradford_fit, bradford_fit_censored
    end interface bradford_fit

    interface triang_fit
        module procedure triang_fit, triang_fit_censored
    end interface triang_fit

    interface trapezoid_fit
        module procedure trapezoid_fit, trapezoid_fit_censored
    end interface trapezoid_fit

    interface dgamma_fit
        module procedure dgamma_fit, dgamma_fit_censored
    end interface dgamma_fit

    interface dweibull_fit
        module procedure dweibull_fit, dweibull_fit_censored
    end interface dweibull_fit

    interface loggamma_fit
        module procedure loggamma_fit, loggamma_fit_censored
    end interface loggamma_fit

    interface invgamma_fit
        module procedure invgamma_fit, invgamma_fit_censored
    end interface invgamma_fit

    interface betaprime_fit
        module procedure betaprime_fit, betaprime_fit_censored
    end interface betaprime_fit

    interface maxwell_fit
        module procedure maxwell_fit, maxwell_fit_censored
    end interface maxwell_fit

    interface powernorm_fit
        module procedure powernorm_fit, powernorm_fit_censored
    end interface powernorm_fit

    interface powerlognorm_fit
        module procedure powerlognorm_fit, powerlognorm_fit_censored
    end interface powerlognorm_fit

    interface skewcauchy_fit
        module procedure skewcauchy_fit, skewcauchy_fit_censored
    end interface skewcauchy_fit

    interface exponpow_fit
        module procedure exponpow_fit, exponpow_fit_censored
    end interface exponpow_fit

    interface exponweib_fit
        module procedure exponweib_fit, exponweib_fit_censored
    end interface exponweib_fit

    interface mielke_fit
        module procedure mielke_fit, mielke_fit_censored
    end interface mielke_fit

    interface fatiguelife_fit
        module procedure fatiguelife_fit, fatiguelife_fit_censored
    end interface fatiguelife_fit

    interface johnsonsu_fit
        module procedure johnsonsu_fit, johnsonsu_fit_censored
    end interface johnsonsu_fit

    interface genexpon_fit
        module procedure genexpon_fit, genexpon_fit_censored
    end interface genexpon_fit

    interface cosine_fit
        module procedure cosine_fit, cosine_fit_censored
    end interface cosine_fit

    interface anglit_fit
        module procedure anglit_fit, anglit_fit_censored
    end interface anglit_fit

    interface semicircular_fit
        module procedure semicircular_fit, semicircular_fit_censored
    end interface semicircular_fit

    interface truncexpon_fit
        module procedure truncexpon_fit, truncexpon_fit_censored
    end interface truncexpon_fit

    interface johnsonsb_fit
        module procedure johnsonsb_fit, johnsonsb_fit_censored
    end interface johnsonsb_fit

    interface kappa3_fit
        module procedure kappa3_fit, kappa3_fit_censored
    end interface kappa3_fit

    interface loguniform_fit
        module procedure loguniform_fit, loguniform_fit_censored
    end interface loguniform_fit

    interface truncpareto_fit
        module procedure truncpareto_fit, truncpareto_fit_censored
    end interface truncpareto_fit

    interface genhalflogistic_fit
        module procedure genhalflogistic_fit, genhalflogistic_fit_censored
    end interface genhalflogistic_fit

    interface foldnorm_fit
        module procedure foldnorm_fit, foldnorm_fit_censored
    end interface foldnorm_fit

    interface foldcauchy_fit
        module procedure foldcauchy_fit, foldcauchy_fit_censored
    end interface foldcauchy_fit

    interface genpareto_fit
        module procedure genpareto_fit, genpareto_fit_censored
    end interface genpareto_fit

    interface gennorm_fit
        module procedure gennorm_fit, gennorm_fit_censored
    end interface gennorm_fit

    interface halfgennorm_fit
        module procedure halfgennorm_fit, halfgennorm_fit_censored
    end interface halfgennorm_fit

    interface rdist_fit
        module procedure rdist_fit, rdist_fit_censored
    end interface rdist_fit

    interface normal_fit
        module procedure normal_fit, normal_fit_censored
    end interface normal_fit
    interface exponential_fit
        module procedure exponential_fit, exponential_fit_censored
    end interface exponential_fit
    interface weibull_fit
        module procedure weibull_fit, weibull_fit_censored
    end interface weibull_fit

    interface lognormal_fit
        module procedure lognormal_fit, lognormal_fit_censored
    end interface lognormal_fit

    interface gibrat_fit
        module procedure gibrat_fit, gibrat_fit_censored
    end interface gibrat_fit

    interface gamma_fit
        module procedure gamma_fit, gamma_fit_censored
    end interface gamma_fit

    interface erlang_fit
        module procedure erlang_fit, erlang_fit_censored
    end interface erlang_fit

    interface beta_fit
        module procedure beta_fit, beta_fit_censored
    end interface beta_fit

    interface rayleigh_fit
        module procedure rayleigh_fit, rayleigh_fit_censored
    end interface rayleigh_fit

    interface weibull_max_fit
        module procedure weibull_max_fit, weibull_max_fit_censored
    end interface weibull_max_fit

    interface halfcauchy_fit
        module procedure halfcauchy_fit, halfcauchy_fit_censored
    end interface halfcauchy_fit

    interface halfnorm_fit
        module procedure halfnorm_fit, halfnorm_fit_censored
    end interface halfnorm_fit

    interface hypsecant_fit
        module procedure hypsecant_fit, hypsecant_fit_censored
    end interface hypsecant_fit

    interface fisk_fit
        module procedure fisk_fit, fisk_fit_censored
    end interface fisk_fit

    interface burr_fit
        module procedure burr_fit, burr_fit_censored
    end interface burr_fit

    interface burr12_fit
        module procedure burr12_fit, burr12_fit_censored
    end interface burr12_fit

    interface uniform_fit
        module procedure uniform_fit, uniform_fit_censored
    end interface uniform_fit

    interface powerlaw_fit
        module procedure powerlaw_fit, powerlaw_fit_censored
    end interface powerlaw_fit

    interface arcsine_fit
        module procedure arcsine_fit, arcsine_fit_censored
    end interface arcsine_fit

    interface lomax_fit
        module procedure lomax_fit, lomax_fit_censored
    end interface lomax_fit

    interface pareto_fit
        module procedure pareto_fit, pareto_fit_censored
    end interface pareto_fit

    interface loglaplace_fit
        module procedure loglaplace_fit, loglaplace_fit_censored
    end interface loglaplace_fit

    interface laplace_asymmetric_fit
        module procedure laplace_asymmetric_fit, laplace_asymmetric_fit_censored
    end interface laplace_asymmetric_fit

    interface halflogistic_fit
        module procedure halflogistic_fit, halflogistic_fit_censored
    end interface halflogistic_fit

    interface cauchy_fit
        module procedure cauchy_fit, cauchy_fit_censored
    end interface cauchy_fit

    interface laplace_fit
        module procedure laplace_fit, laplace_fit_censored
    end interface laplace_fit

    interface logistic_fit
        module procedure logistic_fit, logistic_fit_censored
    end interface logistic_fit

    interface gumbel_r_fit
        module procedure gumbel_r_fit, gumbel_r_fit_censored
    end interface gumbel_r_fit

    interface gumbel_l_fit
        module procedure gumbel_l_fit, gumbel_l_fit_censored
    end interface gumbel_l_fit

    interface chi2_fit
        module procedure chi2_fit, chi2_fit_censored
    end interface chi2_fit

    interface chi_fit
        module procedure chi_fit, chi_fit_censored
    end interface chi_fit

    interface nakagami_fit
        module procedure nakagami_fit, nakagami_fit_censored
    end interface nakagami_fit

    interface t_fit
        module procedure t_fit, t_fit_censored
    end interface t_fit

    interface f_fit
        module procedure f_fit, f_fit_censored
    end interface f_fit

    interface jf_skew_t_fit
        module procedure jf_skew_t_fit, jf_skew_t_fit_censored
    end interface jf_skew_t_fit

    interface invgauss_fit
        module procedure invgauss_fit, invgauss_fit_censored
    end interface invgauss_fit

    interface wald_fit
        module procedure wald_fit, wald_fit_censored
    end interface wald_fit

    interface recipinvgauss_fit
        module procedure recipinvgauss_fit, recipinvgauss_fit_censored
    end interface recipinvgauss_fit

    interface gengamma_fit
        module procedure gengamma_fit, gengamma_fit_censored
    end interface gengamma_fit

    interface truncnorm_fit
        module procedure truncnorm_fit, truncnorm_fit_censored
    end interface truncnorm_fit

    interface truncweibull_min_fit
        module procedure truncweibull_min_fit, truncweibull_min_fit_censored
    end interface truncweibull_min_fit

    interface alpha_fit
        module procedure alpha_fit, alpha_fit_censored
    end interface alpha_fit

    interface genextreme_fit
        module procedure genextreme_fit, genextreme_fit_censored
    end interface genextreme_fit

    interface crystalball_fit
        module procedure crystalball_fit, crystalball_fit_censored
    end interface crystalball_fit

    interface argus_fit
        module procedure argus_fit, argus_fit_censored
    end interface argus_fit

    interface pearson3_fit
        module procedure pearson3_fit, pearson3_fit_censored
    end interface pearson3_fit

    interface kappa4_fit
        module procedure kappa4_fit, kappa4_fit_censored
    end interface kappa4_fit

    interface gausshyper_fit
        module procedure gausshyper_fit, gausshyper_fit_censored
    end interface gausshyper_fit

    interface irwinhall_fit
        module procedure irwinhall_fit, irwinhall_fit_censored
    end interface irwinhall_fit

    interface vonmises_line_fit
        module procedure vonmises_line_fit, vonmises_line_fit_censored
    end interface vonmises_line_fit

    interface exponnorm_fit
        module procedure exponnorm_fit, exponnorm_fit_censored
    end interface exponnorm_fit

    interface skewnorm_fit
        module procedure skewnorm_fit, skewnorm_fit_censored
    end interface skewnorm_fit

    interface dpareto_lognorm_fit
        module procedure dpareto_lognorm_fit, dpareto_lognorm_fit_censored
    end interface dpareto_lognorm_fit

    interface ncx2_fit
        module procedure ncx2_fit, ncx2_fit_censored
    end interface ncx2_fit

    interface rice_fit
        module procedure rice_fit, rice_fit_censored
    end interface rice_fit

    interface ncf_fit
        module procedure ncf_fit, ncf_fit_censored
    end interface ncf_fit

    interface kstwobign_fit
        module procedure kstwobign_fit, kstwobign_fit_censored
    end interface kstwobign_fit

    interface wrapcauchy_fit
        module procedure wrapcauchy_fit, wrapcauchy_fit_censored
    end interface wrapcauchy_fit

    interface rel_breitwigner_fit
        module procedure rel_breitwigner_fit, rel_breitwigner_fit_censored
    end interface rel_breitwigner_fit

    interface geninvgauss_fit
        module procedure geninvgauss_fit, geninvgauss_fit_censored
    end interface geninvgauss_fit

    interface norminvgauss_fit
        module procedure norminvgauss_fit, norminvgauss_fit_censored
    end interface norminvgauss_fit

    interface genhyperbolic_fit
        module procedure genhyperbolic_fit, genhyperbolic_fit_censored
    end interface genhyperbolic_fit

    interface tukeylambda_fit
        module procedure tukeylambda_fit, tukeylambda_fit_censored
    end interface tukeylambda_fit

    interface ksone_fit
        module procedure ksone_fit, ksone_fit_censored
    end interface ksone_fit

    interface vonmises_fit
        module procedure vonmises_fit, vonmises_fit_censored
    end interface vonmises_fit

    interface nct_fit
        module procedure nct_fit, nct_fit_censored
    end interface nct_fit

    interface landau_fit
        module procedure landau_fit, landau_fit_censored
    end interface landau_fit

    interface kstwo_fit
        module procedure kstwo_fit, kstwo_fit_censored
    end interface kstwo_fit

    interface levy_stable_fit
        module procedure levy_stable_fit, levy_stable_fit_censored
    end interface levy_stable_fit

    interface studentized_range_fit
        module procedure studentized_range_fit, studentized_range_fit_censored
    end interface studentized_range_fit

contains

    subroutine levy_stable_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in alpha, beta, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_levy_stable,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine levy_stable_fit_censored

    subroutine studentized_range_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in k, df, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_studentized_range,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine studentized_range_fit_censored


    subroutine kstwo_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_kstwo,lower,upper,result,guess, &
            [.true., .false., .false.],max_iter,tolerance,data)
    end subroutine kstwo_fit_censored


    subroutine nct_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in df, nc, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_nct,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine nct_fit_censored

    subroutine landau_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_landau,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine landau_fit_censored


    subroutine tukeylambda_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in lam, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_tukeylambda,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine tukeylambda_fit_censored

    subroutine ksone_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_ksone,lower,upper,result,guess, &
            [.true., .false., .false.],max_iter,tolerance,data)
    end subroutine ksone_fit_censored

    subroutine vonmises_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in kappa, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_vonmises,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine vonmises_fit_censored


    subroutine geninvgauss_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in p, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_geninvgauss,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine geninvgauss_fit_censored

    subroutine norminvgauss_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_norminvgauss,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine norminvgauss_fit_censored

    subroutine genhyperbolic_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(5) !! finite lower bounds in p, a, b, loc, scale order
        real(dp), intent(in) :: upper(5) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genhyperbolic,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine genhyperbolic_fit_censored


    subroutine kstwobign_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_kstwobign,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine kstwobign_fit_censored

    subroutine wrapcauchy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_wrapcauchy,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine wrapcauchy_fit_censored

    subroutine rel_breitwigner_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in rho, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_rel_breitwigner,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine rel_breitwigner_fit_censored


    subroutine ncx2_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in df, nc, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_ncx2,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine ncx2_fit_censored

    subroutine rice_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_rice,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine rice_fit_censored

    subroutine ncf_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(5) !! finite lower bounds in dfn, dfd, nc, loc, scale order
        real(dp), intent(in) :: upper(5) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_ncf,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine ncf_fit_censored


    subroutine exponnorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in k, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_exponnorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine exponnorm_fit_censored

    subroutine skewnorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_skewnorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine skewnorm_fit_censored

    subroutine dpareto_lognorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(6) !! finite lower bounds in u, s, a, b, loc, scale order
        real(dp), intent(in) :: upper(6) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(6) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_dpareto_lognorm,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine dpareto_lognorm_fit_censored


    subroutine gausshyper_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(6) !! finite lower bounds in a, b, c, z, loc, scale order
        real(dp), intent(in) :: upper(6) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(6) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_gausshyper,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine gausshyper_fit_censored

    subroutine irwinhall_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_irwinhall,lower,upper,result,guess, &
            [.true., .false., .false.],max_iter,tolerance,data)
    end subroutine irwinhall_fit_censored

    subroutine vonmises_line_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in kappa, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_vonmises_line,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine vonmises_line_fit_censored


    subroutine argus_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in chi, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_argus,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine argus_fit_censored

    subroutine pearson3_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in skew, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_pearson3,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine pearson3_fit_censored

    subroutine kappa4_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in h, k, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_kappa4,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine kappa4_fit_censored


    subroutine alpha_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_alpha,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine alpha_fit_censored

    subroutine genextreme_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genextreme,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine genextreme_fit_censored

    subroutine crystalball_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in beta, m, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_crystalball,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine crystalball_fit_censored


    subroutine gengamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_gengamma,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine gengamma_fit_censored

    subroutine truncnorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_truncnorm,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine truncnorm_fit_censored

    subroutine truncweibull_min_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(5) !! finite lower bounds in c, a, b, loc, scale order
        real(dp), intent(in) :: upper(5) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_truncweibull_min,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine truncweibull_min_fit_censored


    subroutine invgauss_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in mu_shape, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_invgauss,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine invgauss_fit_censored

    subroutine wald_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_wald,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine wald_fit_censored

    subroutine recipinvgauss_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in mu_shape, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_recipinvgauss,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine recipinvgauss_fit_censored


    subroutine t_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in df, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_t,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine t_fit_censored

    subroutine f_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in dfn, dfd, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_f,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine f_fit_censored

    subroutine jf_skew_t_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equality fixes parameters
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! initial parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_jf_skew_t,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine jf_skew_t_fit_censored


    subroutine chi2_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in df, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_chi2,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine chi2_fit_censored

    subroutine chi_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in df, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_chi,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine chi_fit_censored

    subroutine nakagami_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in nu, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_nakagami,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine nakagami_fit_censored


    subroutine gennorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in beta, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_gennorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine gennorm_fit_censored

    subroutine halfgennorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in beta, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_halfgennorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine halfgennorm_fit_censored

    subroutine rdist_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_rdist,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine rdist_fit_censored


    subroutine foldnorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_foldnorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine foldnorm_fit_censored

    subroutine foldcauchy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_foldcauchy,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine foldcauchy_fit_censored

    subroutine genpareto_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genpareto,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine genpareto_fit_censored


    subroutine loguniform_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_loguniform,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine loguniform_fit_censored

    subroutine truncpareto_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in b, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_truncpareto,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine truncpareto_fit_censored

    subroutine genhalflogistic_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genhalflogistic,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine genhalflogistic_fit_censored


    subroutine truncexpon_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_truncexpon,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine truncexpon_fit_censored

    subroutine johnsonsb_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_johnsonsb,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine johnsonsb_fit_censored

    subroutine kappa3_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_kappa3,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine kappa3_fit_censored


    subroutine cosine_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_cosine,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine cosine_fit_censored

    subroutine anglit_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_anglit,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine anglit_fit_censored

    subroutine semicircular_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_semicircular,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine semicircular_fit_censored


    subroutine fatiguelife_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_fatiguelife,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine fatiguelife_fit_censored

    subroutine johnsonsu_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_johnsonsu,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine johnsonsu_fit_censored

    subroutine genexpon_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(5) !! finite lower bounds in a, b, c, loc, scale order
        real(dp), intent(in) :: upper(5) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genexpon,lower,upper,result,guess, &
            [.false., .false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine genexpon_fit_censored


    subroutine exponpow_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_exponpow,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine exponpow_fit_censored

    subroutine exponweib_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_exponweib,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine exponweib_fit_censored

    subroutine mielke_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in k, s, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_mielke,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine mielke_fit_censored


    subroutine powernorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_powernorm,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine powernorm_fit_censored

    subroutine powerlognorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, s, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_powerlognorm,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine powerlognorm_fit_censored

    subroutine skewcauchy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_skewcauchy,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine skewcauchy_fit_censored


    subroutine invgamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_invgamma,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine invgamma_fit_censored

    subroutine betaprime_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_betaprime,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine betaprime_fit_censored

    subroutine maxwell_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for support endpoint and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_maxwell, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine maxwell_fit_censored


    subroutine rayleigh_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for lower support endpoint and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting lower support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_rayleigh, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine rayleigh_fit_censored

    subroutine weibull_max_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, upper support endpoint, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, upper support endpoint, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_weibull_max, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine weibull_max_fit_censored


    subroutine gumbel_r_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for location and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting location and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_gumbel_r, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine gumbel_r_fit_censored

    subroutine gumbel_l_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for location and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting location and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_gumbel_l, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine gumbel_l_fit_censored

    subroutine halfcauchy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for lower support endpoint and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting lower support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_halfcauchy, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine halfcauchy_fit_censored

    subroutine moyal_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for location and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting location and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_moyal, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine moyal_fit_censored

    subroutine levy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for support endpoint and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_levy, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine levy_fit_censored

    subroutine levy_l_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for support endpoint and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_levy_l, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine levy_l_fit_censored

    subroutine halfnorm_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for support endpoint and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_halfnorm, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine halfnorm_fit_censored

    subroutine hypsecant_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for center and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting center and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_hypsecant, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine hypsecant_fit_censored

    subroutine genlogistic_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_genlogistic,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine genlogistic_fit_censored

    subroutine gompertz_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_gompertz,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine gompertz_fit_censored

    subroutine invweibull_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_invweibull,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine invweibull_fit_censored

    subroutine bradford_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_bradford,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine bradford_fit_censored

    subroutine triang_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_triang,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine triang_fit_censored

    subroutine trapezoid_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_trapezoid,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine trapezoid_fit_censored

    subroutine dgamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_dgamma,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine dgamma_fit_censored

    subroutine dweibull_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_dweibull,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine dweibull_fit_censored

    subroutine loggamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_loggamma,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine loggamma_fit_censored

    subroutine fisk_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_fisk,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine fisk_fit_censored

    subroutine burr_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_burr,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine burr_fit_censored

    subroutine burr12_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_burr12,lower,upper,result,guess, &
            [.false., .false., .false., .false.],max_iter,tolerance,data)
    end subroutine burr12_fit_censored

    subroutine uniform_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_uniform,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine uniform_fit_censored

    subroutine powerlaw_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_powerlaw,lower,upper,result,guess, &
            [.false., .false., .false.],max_iter,tolerance,data)
    end subroutine powerlaw_fit_censored

    subroutine arcsine_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting parameters in bounds order
        integer, intent(in), optional :: max_iter !! maximum sweeps, default 1000
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::],family_arcsine,lower,upper,result,guess, &
            [.false., .false.],max_iter,tolerance,data)
    end subroutine arcsine_fit_censored

    subroutine lomax_fit_censored(data, lower, upper, result, guess, &
            max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_lomax, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine lomax_fit_censored

    subroutine pareto_fit_censored(data, lower, upper, result, guess, &
            max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_pareto, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine pareto_fit_censored

    subroutine loglaplace_fit_censored(data, lower, upper, result, guess, &
            max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, endpoint, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, endpoint, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_loglaplace, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine loglaplace_fit_censored

    subroutine laplace_asymmetric_fit_censored(data, lower, upper, result, guess, &
            max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for kappa, cusp, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting kappa, cusp, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_laplace_asymmetric, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine laplace_asymmetric_fit_censored

    subroutine halflogistic_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for lower support endpoint and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting lower support endpoint and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_halflogistic, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine halflogistic_fit_censored

    subroutine cauchy_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for center and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting center and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_cauchy, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine cauchy_fit_censored

    subroutine laplace_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for center and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting center and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_laplace, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine laplace_fit_censored

    subroutine logistic_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for center and positive scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting center and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_logistic, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine logistic_fit_censored

    subroutine normal_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for mean and standard deviation
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting mean and standard deviation
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_normal, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine normal_fit_censored

    subroutine exponential_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for location and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting location and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_exponential, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine exponential_fit_censored

    subroutine weibull_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        call bounded_fit([real(dp) ::], family_weibull, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine weibull_fit_censored

    subroutine lognormal_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        logical :: fixed_location

        ! Initially require fixed location for the censored lognormal overload.
        fixed_location = .false.
        if (all(ieee_is_finite([lower(2), upper(2)]))) then
            fixed_location = lower(2) == upper(2)
        end if
        if (.not. fixed_location) then
            allocate(result%params(3))
            result%params = nan_value()
            result%nllf = nan_value()
            return
        end if
        call bounded_fit([real(dp) ::], family_lognormal, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine lognormal_fit_censored

    subroutine gibrat_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(2) !! finite lower bounds for location and scale
        real(dp), intent(in) :: upper(2) !! finite upper bounds; location must be fixed
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting location and scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        logical :: fixed_location

        fixed_location = .false.
        if (all(ieee_is_finite([lower(1), upper(1)]))) then
            fixed_location = lower(1) == upper(1)
        end if
        if (.not. fixed_location) then
            allocate(result%params(2))
            result%params = nan_value()
            result%nllf = nan_value()
            return
        end if
        call bounded_fit([real(dp) ::], family_gibrat, lower, upper, result, guess, &
            [.false., .false.], max_iter, tolerance, data)
    end subroutine gibrat_fit_censored

    subroutine gamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; equal bounds fix a parameter
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        logical :: fixed_location, endpoint
        integer :: i

        ! Initially require fixed location for the censored gamma overload.
        fixed_location = .false.
        if (all(ieee_is_finite([lower(2), upper(2)]))) then
            fixed_location = lower(2) == upper(2)
        end if
        endpoint = .false.
        if (fixed_location .and. censored_data_valid(data)) then
            if (allocated(data%uncensored)) endpoint = any(data%uncensored == lower(2))
            if (allocated(data%interval)) then
                do i = 1, size(data%interval,1)
                    if (data%interval(i,1) == data%interval(i,2)) then
                        if (data%interval(i,1) == lower(2)) endpoint = .true.
                    end if
                end do
            end if
        end if
        if (.not. fixed_location .or. endpoint) then
            allocate(result%params(3))
            result%params = nan_value()
            result%nllf = nan_value()
            return
        end if
        call bounded_fit([real(dp) ::], family_gamma, lower, upper, result, guess, &
            [.false., .false., .false.], max_iter, tolerance, data)
    end subroutine gamma_fit_censored

    subroutine erlang_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(3) !! finite lower bounds for shape, location, scale
        real(dp), intent(in) :: upper(3) !! finite upper bounds; location must be fixed
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting shape, location, scale
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance

        ! Preserve gamma's validation, endpoint restriction, and continuous shape search.
        call gamma_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
    end subroutine erlang_fit_censored

    subroutine beta_fit_censored(data, lower, upper, result, guess, max_iter, tolerance)
        implicit none
        type(censored_data), intent(in) :: data !! exact and censored observations
        real(dp), intent(in) :: lower(4) !! finite lower bounds for a, b, location, width
        real(dp), intent(in) :: upper(4) !! finite upper bounds; location and width must be fixed
        type(fit_result), intent(out) :: result !! bounded fit and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting a, b, location, width
        integer, intent(in), optional :: max_iter !! maximum sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! positive relative parameter tolerance
        logical :: valid, endpoint
        real(dp) :: edge, correction
        integer :: i
        valid = .false.
        if (all(ieee_is_finite(lower(3:4))) .and. all(ieee_is_finite(upper(3:4)))) then
            valid = all(lower(3:4) == upper(3:4)) .and. lower(4) > 0.0_dp
            if (lower(3) > 0.0_dp) valid = valid .and. lower(4) <= huge(1.0_dp)-lower(3)
        end if
        endpoint = .false.
        if (valid .and. censored_data_valid(data)) then
            edge = lower(3)+lower(4)
            if (abs(lower(3)) >= lower(4)) then
                correction = (lower(3)-edge)+lower(4)
            else
                correction = (lower(4)-edge)+lower(3)
            end if
            if (allocated(data%uncensored)) then
                endpoint = any(data%uncensored == lower(3))
                if (correction == 0.0_dp) endpoint = endpoint .or. any(data%uncensored == edge)
            end if
            if (allocated(data%interval)) then
                do i = 1, size(data%interval,1)
                    if (data%interval(i,1) /= data%interval(i,2)) cycle
                    if (data%interval(i,1) == lower(3)) endpoint = .true.
                    if (correction == 0.0_dp .and. data%interval(i,1) == edge) endpoint = .true.
                end do
            end if
        end if
        if (.not. valid .or. endpoint) then
            allocate(result%params(4))
            result%params = nan_value()
            result%nllf = nan_value()
            return
        end if
        call bounded_fit([real(dp) ::], family_beta, lower, upper, result, guess, &
            [.false., .false., .false., .false.], max_iter, tolerance, data)
    end subroutine beta_fit_censored

    subroutine exponential_fit_right_censored(data, loc, result)
        implicit none
        type(censored_data), intent(in) :: data !! finite exact values and right censoring only
        real(dp), intent(in) :: loc !! finite fixed lower support endpoint
        type(fit_result), intent(out) :: result !! analytic MLE, params=[loc,scale]; status 4 if absent
        integer :: n, i
        real(dp) :: scale, term, a, b, reference, total, factor

        allocate(result%params(2))
        result%params = nan_value()
        result%nllf = nan_value()
        if (.not. ieee_is_finite(loc)) return
        if (.not. censored_data_valid(data)) return
        if (censored_size(data) == 0) return
        if (allocated(data%left)) then
            if (size(data%left) > 0) return
        end if
        n = 0
        if (allocated(data%uncensored)) n = size(data%uncensored)
        if (allocated(data%interval)) then
            do i = 1, size(data%interval, 1)
                a = data%interval(i,1)
                b = data%interval(i,2)
                if (a == b) then
                    n = n + 1
                else if (ieee_is_finite(b)) then
                    return
                end if
            end do
        end if
        result%status = fit_status_no_finite_mle
        if (n == 0) return
        reference = 0.0_dp
        total = 0.0_dp
        if (allocated(data%uncensored)) then
            do i = 1, size(data%uncensored)
                if (data%uncensored(i) < loc) then
                    result%status = fit_status_no_finite_objective
                    return
                end if
                call accumulate(data%uncensored(i))
            end do
        end if
        if (allocated(data%right)) then
            do i = 1, size(data%right)
                call accumulate(data%right(i))
            end do
        end if
        if (allocated(data%interval)) then
            do i = 1, size(data%interval, 1)
                a = data%interval(i,1)
                b = data%interval(i,2)
                if (a == b .and. a < loc) then
                    result%status = fit_status_no_finite_objective
                    return
                end if
                call accumulate(a)
            end do
        end if
        if (reference == 0.0_dp) return
        factor = total/real(n, dp)
        if (factor > 1.0_dp) then
            if (reference > huge(1.0_dp)/factor) return
        end if
        scale = reference*factor
        if (.not. ieee_is_finite(scale) .or. scale <= 0.0_dp) return
        result%params = [loc, scale]
        result%nllf = exponential_censored_nnlf(data, loc, scale)
        result%evaluations = 1
        result%status = fit_status_no_finite_objective
        if (.not. ieee_is_finite(result%nllf)) return
        result%status = fit_status_success
        result%success = .true.

    contains

        subroutine accumulate(x)
            implicit none
            real(dp), intent(in) :: x !! exact value or right limit; limits below loc add zero
            real(dp) :: magnitude
            if (x <= loc) return
            magnitude = max(abs(x), abs(loc))
            if (magnitude > reference) then
                total = total*(reference/magnitude)
                reference = magnitude
            end if
            if (loc < 0.0_dp .and. x > 0.0_dp) then
                if (x > huge(1.0_dp) + loc) then
                    term = x/reference - loc/reference
                else
                    term = (x - loc)/reference
                end if
            else
                term = (x - loc)/reference
            end if
            total = total + term
        end subroutine accumulate

    end subroutine exponential_fit_right_censored

    subroutine bounded_fit(data, family, lower, upper, result, guess, integral, &
        max_iter, tolerance, censored)
        !! n_params=size(lower), >=1; upper, guess (when present), integral match.
        !! n_obs=size(data), >=0; data may be empty when censored observations are supplied.
        !! Family-specific canonical parameter counts and ordering apply.
        real(dp), intent(in) :: data(:) !! shape (n_obs); observations passed to the family objective
        integer, intent(in) :: family !! internal distribution identifier
        real(dp), intent(in) :: lower(:) !! shape (n_params); finite lower bounds for every parameter
        real(dp), intent(in) :: upper(:) !! shape (n_params); finite upper bounds for every parameter
        type(fit_result), intent(out) :: result !! minimizer, objective, and diagnostics
        real(dp), intent(in), optional :: guess(:) !! shape (n_params); starting vector; midpoint when absent
        logical, intent(in) :: integral(:) !! shape (n_params); true for integer-constrained parameters
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        type(censored_data), intent(in), optional :: censored !! optional censored observations

        real(dp), parameter :: penalty_fraction = 16.0_dp
        logical :: improved
        integer :: i
        integer :: iter
        integer :: iteration_limit
        integer :: n
        integer :: sign_index
        real(dp) :: best
        real(dp) :: candidate
        real(dp), allocatable :: delta(:)
        real(dp), allocatable :: hi(:)
        real(dp), allocatable :: lo(:)
        real(dp) :: penalty
        real(dp), allocatable :: start(:)
        real(dp), allocatable :: step(:)
        real(dp) :: tol
        real(dp), allocatable :: trial(:)
        real(dp), allocatable :: x(:)

        n = size(lower)
        allocate(result%params(n))
        result%params = nan_value()
        result%nllf = nan_value()
        result%iterations = 0
        result%evaluations = 0
        result%status = fit_status_invalid_input
        result%success = .false.

        if (present(censored)) then
            if (.not. censored_data_valid(censored)) return
            if (censored_size(censored) == 0) return
        end if

        if (n == 0 .or. size(upper) /= n .or. size(integral) /= n) return
        if (.not. all(ieee_is_finite(lower)) .or. .not. all(ieee_is_finite(upper))) return
        if (any(lower > upper)) return
        if (present(guess)) then
            if (size(guess) /= n .or. .not. all(ieee_is_finite(guess))) return
        end if

        iteration_limit = 1000
        if (present(max_iter)) iteration_limit = max_iter
        if (iteration_limit <= 0) return
        tol = sqrt(epsilon(1.0_dp))
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol) .or. tol <= 0.0_dp) return

        allocate(lo(n), hi(n), x(n), trial(n), start(n), delta(n), step(n))
        lo = lower
        hi = upper
        do i = 1, n
            if (integral(i)) then
                candidate = lo(i)
                lo(i) = aint(candidate)
                if (lo(i) < candidate) lo(i) = lo(i) + 1.0_dp
                candidate = hi(i)
                hi(i) = aint(candidate)
                if (hi(i) > candidate) hi(i) = hi(i) - 1.0_dp
            end if
        end do
        if (any(lo > hi)) return

        if (present(guess)) then
            x = min(max(guess, lo), hi)
        else
            x = 0.5_dp * (lo + hi)
        end if
        call project_point(x, lo, hi, integral)

        step = 0.0_dp
        do i = 1, n
            if (hi(i) == lo(i)) cycle
            if (integral(i)) then
                step(i) = max(1.0_dp, aint(0.25_dp * (hi(i) - lo(i))))
            else
                step(i) = 0.25_dp * (hi(i) - lo(i))
            end if
        end do

        penalty = huge(1.0_dp) / penalty_fraction
        best = evaluate_family(family, data, x, censored)
        result%evaluations = result%evaluations + 1
        if (.not. ieee_is_finite(best)) best = penalty

        do iter = 1, iteration_limit
            result%iterations = iter
            start = x
            improved = .false.
            do i = 1, n
                if (step(i) == 0.0_dp) cycle
                do sign_index = -1, 1, 2
                    trial = x
                    trial(i) = trial(i) + real(sign_index, dp) * step(i)
                    call project_point(trial, lo, hi, integral)
                    if (all(trial == x)) cycle
                    candidate = evaluate_family(family, data, trial, censored)
                    result%evaluations = result%evaluations + 1
                    if (.not. ieee_is_finite(candidate)) candidate = penalty
                    if (candidate < best) then
                        x = trial
                        best = candidate
                        improved = .true.
                    end if
                end do
            end do

            if (improved) then
                delta = x - start
                trial = x + delta
                call project_point(trial, lo, hi, integral)
                if (.not. all(trial == x)) then
                    candidate = evaluate_family(family, data, trial, censored)
                    result%evaluations = result%evaluations + 1
                    if (.not. ieee_is_finite(candidate)) candidate = penalty
                    if (candidate < best) then
                        x = trial
                        best = candidate
                    end if
                end if
            else
                do i = 1, n
                    if (step(i) == 0.0_dp) cycle
                    if (integral(i)) then
                        if (step(i) <= 1.0_dp) then
                            step(i) = 0.0_dp
                        else
                            step(i) = max(1.0_dp, aint(0.5_dp * step(i)))
                        end if
                    else
                        step(i) = 0.5_dp * step(i)
                        if (step(i) <= tol * (1.0_dp + abs(x(i)))) step(i) = 0.0_dp
                    end if
                end do
            end if

            if (all(step == 0.0_dp)) exit
        end do

        result%params = x
        result%nllf = evaluate_family(family, data, x, censored)
        result%evaluations = result%evaluations + 1
        if (.not. ieee_is_finite(result%nllf) .or. best >= penalty) then
            result%status = fit_status_no_finite_objective
            result%success = .false.
        else if (all(step == 0.0_dp)) then
            result%status = fit_status_success
            result%success = .true.
        else
            result%status = fit_status_max_iter
            result%success = .false.
        end if
    end subroutine bounded_fit

    pure function evaluate_family(family, data, params, censored) result(value)
        !! n_params=size(params), the canonical parameter count for family; n_obs=size(data).
        !! n_obs>=0; data is ignored when censored is present.
        integer, intent(in) :: family !! internal distribution identifier
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations
        real(dp), intent(in) :: params(:) !! shape (n_params); candidate parameters in canonical order
        type(censored_data), intent(in), optional :: censored !! optional censored observations
        real(dp) :: value

        if (present(censored)) then
            select case (family)
            case (family_normal)
                value = normal_censored_nnlf(censored, params(1), params(2))
            case (family_gumbel_r)
                value = gumbel_r_censored_nnlf(censored, params(1), params(2))
            case (family_gumbel_l)
                value = gumbel_l_censored_nnlf(censored, params(1), params(2))
            case (family_rayleigh)
                value = rayleigh_censored_nnlf(censored,params(1),params(2))
            case (family_weibull_max)
                value = weibull_max_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_halfcauchy)
                value = halfcauchy_censored_nnlf(censored, params(1), params(2))
            case (family_moyal)
                value = moyal_censored_nnlf(censored,params(1),params(2))
            case (family_levy)
                value = levy_censored_nnlf(censored,params(1),params(2))
            case (family_levy_l)
                value = levy_l_censored_nnlf(censored,params(1),params(2))
            case (family_halfnorm)
                value = halfnorm_censored_nnlf(censored, params(1), params(2))
            case (family_hypsecant)
                value = hypsecant_censored_nnlf(censored, params(1), params(2))
            case (family_genlogistic)
                value = genlogistic_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_gompertz)
                value = gompertz_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_invweibull)
                value = invweibull_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_bradford)
                value = bradford_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_triang)
                value = triang_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_trapezoid)
                value = trapezoid_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_dgamma)
                value = dgamma_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_dweibull)
                value = dweibull_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_loggamma)
                value = loggamma_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_invgamma)
                value = invgamma_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_betaprime)
                value = betaprime_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_maxwell)
                value = maxwell_censored_nnlf(censored,params(1),params(2))
            case (family_powernorm)
                value = powernorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_powerlognorm)
                value = powerlognorm_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_skewcauchy)
                value = skewcauchy_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_exponpow)
                value = exponpow_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_exponweib)
                value = exponweib_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_mielke)
                value = mielke_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_fatiguelife)
                value = fatiguelife_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_johnsonsu)
                value = johnsonsu_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_genexpon)
                value = genexpon_censored_nnlf(censored,params(1),params(2),params(3), &
                    params(4),params(5))
            case (family_cosine)
                value = cosine_censored_nnlf(censored,params(1),params(2))
            case (family_anglit)
                value = anglit_censored_nnlf(censored,params(1),params(2))
            case (family_semicircular)
                value = semicircular_censored_nnlf(censored,params(1),params(2))
            case (family_truncexpon)
                value = truncexpon_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_johnsonsb)
                value = johnsonsb_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_kappa3)
                value = kappa3_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_loguniform)
                value = loguniform_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_truncpareto)
                value = truncpareto_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_genhalflogistic)
                value = genhalflogistic_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_foldnorm)
                value = foldnorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_foldcauchy)
                value = foldcauchy_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_genpareto)
                value = genpareto_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_alpha)
                value = alpha_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_genextreme)
                value = genextreme_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_crystalball)
                value = crystalball_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_argus)
                value = argus_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_pearson3)
                value = pearson3_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_kappa4)
                value = kappa4_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_gausshyper)
                value = gausshyper_censored_nnlf(censored,params(1),params(2),params(3),params(4),params(5),params(6))
            case (family_irwinhall)
                value = irwinhall_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_vonmises_line)
                value = vonmises_line_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_exponnorm)
                value = exponnorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_skewnorm)
                value = skewnorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_dpareto_lognorm)
                value = dpareto_lognorm_censored_nnlf(censored,params(1),params(2), &
                    params(3),params(4),params(5),params(6))
            case (family_ncx2)
                value = ncx2_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_rice)
                value = rice_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_ncf)
                value = ncf_censored_nnlf(censored,params(1),params(2),params(3),params(4),params(5))
            case (family_kstwobign)
                value = kstwobign_censored_nnlf(censored,params(1),params(2))
            case (family_wrapcauchy)
                value = wrapcauchy_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_rel_breitwigner)
                value = rel_breitwigner_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_geninvgauss)
                value = geninvgauss_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_norminvgauss)
                value = norminvgauss_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_genhyperbolic)
                value = genhyperbolic_censored_nnlf(censored,params(1),params(2),params(3),params(4),params(5))
            case (family_tukeylambda)
                value = tukeylambda_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_ksone)
                value = ksone_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_vonmises)
                value = vonmises_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_nct)
                value = nct_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_landau)
                value = landau_censored_nnlf(censored,params(1),params(2))
            case (family_kstwo)
                value = kstwo_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_levy_stable)
                value = levy_stable_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_studentized_range)
                value = studentized_range_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_gengamma)
                value = gengamma_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_truncnorm)
                value = truncnorm_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_truncweibull_min)
                value = truncweibull_min_censored_nnlf(censored,params(1),params(2),params(3),params(4),params(5))
            case (family_invgauss)
                value = invgauss_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_wald)
                value = wald_censored_nnlf(censored,params(1),params(2))
            case (family_recipinvgauss)
                value = recipinvgauss_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_t)
                value = t_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_f)
                value = f_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_jf_skew_t)
                value = jf_skew_t_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_chi2)
                value = chi2_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_chi)
                value = chi_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_nakagami)
                value = nakagami_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_gennorm)
                value = gennorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_halfgennorm)
                value = halfgennorm_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_rdist)
                value = rdist_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_fisk)
                value = fisk_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_burr)
                value = burr_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_burr12)
                value = burr12_censored_nnlf(censored,params(1),params(2),params(3),params(4))
            case (family_uniform)
                value = uniform_censored_nnlf(censored,params(1),params(2))
            case (family_powerlaw)
                value = powerlaw_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_arcsine)
                value = arcsine_censored_nnlf(censored,params(1),params(2))
            case (family_lomax)
                value = lomax_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_pareto)
                value = pareto_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_loglaplace)
                value = loglaplace_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_laplace_asymmetric)
                value = laplace_asymmetric_censored_nnlf(censored,params(1),params(2),params(3))
            case (family_halflogistic)
                value = halflogistic_censored_nnlf(censored, params(1), params(2))
            case (family_cauchy)
                value = cauchy_censored_nnlf(censored, params(1), params(2))
            case (family_laplace)
                value = laplace_censored_nnlf(censored, params(1), params(2))
            case (family_logistic)
                value = logistic_censored_nnlf(censored, params(1), params(2))
            case (family_exponential)
                value = exponential_censored_nnlf(censored, params(1), params(2))
            case (family_beta)
                value = beta_censored_nnlf(censored, params(1), params(2), params(3), params(4))
            case (family_gamma)
                value = gamma_censored_nnlf(censored, params(1), params(2), params(3))
            case (family_lognormal)
                value = lognormal_censored_nnlf(censored, params(1), params(2), params(3))
            case (family_gibrat)
                value = gibrat_censored_nnlf(censored, params(1), params(2))
            case (family_weibull)
                value = weibull_censored_nnlf(censored, params(1), params(2), params(3))
            case default
                value = nan_value()
            end select
            return
        end if

        select case (family)
        case (family_normal)
            value = normal_nnlf(data, params(1), params(2))
        case (family_uniform)
            value = uniform_nnlf(data, params(1), params(2))
        case (family_exponential)
            value = exponential_nnlf(data, params(1), params(2))
        case (family_laplace)
            value = laplace_nnlf(data, params(1), params(2))
        case (family_logistic)
            value = logistic_nnlf(data, params(1), params(2))
        case (family_cauchy)
            value = cauchy_nnlf(data, params(1), params(2))
        case (family_rayleigh)
            value = rayleigh_nnlf(data, params(1), params(2))
        case (family_gamma)
            value = gamma_nnlf(data, params(1), params(2), params(3))
        case (family_chi2)
            value = chi2_nnlf(data, params(1), params(2), params(3))
        case (family_t)
            value = t_nnlf(data, params(1), params(2), params(3))
        case (family_lognormal)
            value = lognormal_nnlf(data, params(1), params(2), params(3))
        case (family_weibull)
            value = weibull_nnlf(data, params(1), params(2), params(3))
        case (family_pareto)
            value = pareto_nnlf(data, params(1), params(2), params(3))
        case (family_beta)
            value = beta_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_f)
            value = f_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_bernoulli)
            value = bernoulli_nnlf(data, params(1), params(2))
        case (family_poisson)
            value = poisson_nnlf(data, params(1), params(2))
        case (family_geometric)
            value = geometric_nnlf(data, params(1), params(2))
        case (family_binomial)
            value = binomial_nnlf(data, params(1), params(2), params(3))
        case (family_negative_binomial)
            value = negative_binomial_nnlf(data, params(1), params(2), params(3))
        case (family_gumbel_r)
            value = gumbel_r_nnlf(data, params(1), params(2))
        case (family_gumbel_l)
            value = gumbel_l_nnlf(data, params(1), params(2))
        case (family_powerlaw)
            value = powerlaw_nnlf(data, params(1), params(2), params(3))
        case (family_triang)
            value = triang_nnlf(data, params(1), params(2), params(3))
        case (family_genpareto)
            value = genpareto_nnlf(data, params(1), params(2), params(3))
        case (family_arcsine)
            value = arcsine_nnlf(data, params(1), params(2))
        case (family_halfnorm)
            value = halfnorm_nnlf(data, params(1), params(2))
        case (family_halfcauchy)
            value = halfcauchy_nnlf(data, params(1), params(2))
        case (family_lomax)
            value = lomax_nnlf(data, params(1), params(2), params(3))
        case (family_chi)
            value = chi_nnlf(data, params(1), params(2), params(3))
        case (family_maxwell)
            value = maxwell_nnlf(data, params(1), params(2))
        case (family_cosine)
            value = cosine_nnlf(data, params(1), params(2))
        case (family_semicircular)
            value = semicircular_nnlf(data, params(1), params(2))
        case (family_anglit)
            value = anglit_nnlf(data, params(1), params(2))
        case (family_moyal)
            value = moyal_nnlf(data, params(1), params(2))
        case (family_hypsecant)
            value = hypsecant_nnlf(data, params(1), params(2))
        case (family_halflogistic)
            value = halflogistic_nnlf(data, params(1), params(2))
        case (family_invgamma)
            value = invgamma_nnlf(data, params(1), params(2), params(3))
        case (family_invgauss)
            value = invgauss_nnlf(data, params(1), params(2), params(3))
        case (family_levy)
            value = levy_nnlf(data, params(1), params(2))
        case (family_loglaplace)
            value = loglaplace_nnlf(data, params(1), params(2), params(3))
        case (family_bradford)
            value = bradford_nnlf(data, params(1), params(2), params(3))
        case (family_truncexpon)
            value = truncexpon_nnlf(data, params(1), params(2), params(3))
        case (family_fisk)
            value = fisk_nnlf(data, params(1), params(2), params(3))
        case (family_dweibull)
            value = dweibull_nnlf(data, params(1), params(2), params(3))
        case (family_alpha)
            value = alpha_nnlf(data, params(1), params(2), params(3))
        case (family_fatiguelife)
            value = fatiguelife_nnlf(data, params(1), params(2), params(3))
        case (family_genlogistic)
            value = genlogistic_nnlf(data, params(1), params(2), params(3))
        case (family_gennorm)
            value = gennorm_nnlf(data, params(1), params(2), params(3))
        case (family_nakagami)
            value = nakagami_nnlf(data, params(1), params(2), params(3))
        case (family_powernorm)
            value = powernorm_nnlf(data, params(1), params(2), params(3))
        case (family_loggamma)
            value = loggamma_nnlf(data, params(1), params(2), params(3))
        case (family_wald)
            value = wald_nnlf(data, params(1), params(2))
        case (family_gompertz)
            value = gompertz_nnlf(data, params(1), params(2), params(3))
        case (family_invweibull)
            value = invweibull_nnlf(data, params(1), params(2), params(3))
        case (family_betaprime)
            value = betaprime_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_burr12)
            value = burr12_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_genhalflogistic)
            value = genhalflogistic_nnlf(data, params(1), params(2), params(3))
        case (family_exponpow)
            value = exponpow_nnlf(data, params(1), params(2), params(3))
        case (family_exponweib)
            value = exponweib_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_powerlognorm)
            value = powerlognorm_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_levy_l)
            value = levy_l_nnlf(data, params(1), params(2))
        case (family_weibull_max)
            value = weibull_max_nnlf(data, params(1), params(2), params(3))
        case (family_rdist)
            value = rdist_nnlf(data, params(1), params(2), params(3))
        case (family_skewcauchy)
            value = skewcauchy_nnlf(data, params(1), params(2), params(3))
        case (family_dgamma)
            value = dgamma_nnlf(data, params(1), params(2), params(3))
        case (family_laplace_asymmetric)
            value = laplace_asymmetric_nnlf(data, params(1), params(2), params(3))
        case (family_truncnorm)
            value = truncnorm_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_loguniform)
            value = loguniform_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_foldnorm)
            value = foldnorm_nnlf(data, params(1), params(2), params(3))
        case (family_foldcauchy)
            value = foldcauchy_nnlf(data, params(1), params(2), params(3))
        case (family_recipinvgauss)
            value = recipinvgauss_nnlf(data, params(1), params(2), params(3))
        case (family_truncpareto)
            value = truncpareto_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_exponnorm)
            value = exponnorm_nnlf(data, params(1), params(2), params(3))
        case (family_johnsonsb)
            value = johnsonsb_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_johnsonsu)
            value = johnsonsu_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_trapezoid)
            value = trapezoid_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_burr)
            value = burr_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_mielke)
            value = mielke_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_gibrat)
            value = gibrat_nnlf(data, params(1), params(2))
        case (family_wrapcauchy)
            value = wrapcauchy_nnlf(data, params(1), params(2), params(3))
        case (family_genextreme)
            value = genextreme_nnlf(data, params(1), params(2), params(3))
        case (family_kappa3)
            value = kappa3_nnlf(data, params(1), params(2), params(3))
        case (family_kappa4)
            value = kappa4_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_truncweibull_min)
            value = truncweibull_min_nnlf(data, params(1), params(2), params(3), &
                params(4), params(5))
        case (family_gengamma)
            value = gengamma_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_halfgennorm)
            value = halfgennorm_nnlf(data, params(1), params(2), params(3))
        case (family_argus)
            value = argus_nnlf(data, params(1), params(2), params(3))
        case (family_erlang)
            value = erlang_nnlf(data, params(1), params(2), params(3))
        case (family_crystalball)
            value = crystalball_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_jf_skew_t)
            value = jf_skew_t_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_pearson3)
            value = pearson3_nnlf(data, params(1), params(2), params(3))
        case (family_rel_breitwigner)
            value = rel_breitwigner_nnlf(data, params(1), params(2), params(3))
        case (family_genexpon)
            value = genexpon_nnlf(data, params(1), params(2), params(3), params(4), params(5))
        case (family_skewnorm)
            value = skewnorm_nnlf(data, params(1), params(2), params(3))
        case (family_tukeylambda)
            value = tukeylambda_nnlf(data, params(1), params(2), params(3))
        case (family_rice)
            value = rice_nnlf(data, params(1), params(2), params(3))
        case (family_dpareto_lognorm)
            value = dpareto_lognorm_nnlf(data, params(1), params(2), params(3), params(4), &
                params(5), params(6))
        case (family_vonmises)
            value = vonmises_nnlf(data, params(1), params(2), params(3))
        case (family_vonmises_line)
            value = vonmises_line_nnlf(data, params(1), params(2), params(3))
        case (family_kstwobign)
            value = kstwobign_nnlf(data, params(1), params(2))
        case (family_irwinhall)
            value = irwinhall_nnlf(data, params(1), params(2), params(3))
        case (family_ksone)
            value = ksone_nnlf(data, params(1), params(2), params(3))
        case (family_kstwo)
            value = kstwo_nnlf(data, params(1), params(2), params(3))
        case (family_levy_stable)
            value = levy_stable_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_studentized_range)
            value = studentized_range_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_ncx2)
            value = ncx2_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_ncf)
            value = ncf_nnlf(data, params(1), params(2), params(3), params(4), params(5))
        case (family_randint)
            value = randint_nnlf(data, params(1), params(2), params(3))
        case (family_planck)
            value = planck_nnlf(data, params(1), params(2))
        case (family_dlaplace)
            value = dlaplace_nnlf(data, params(1), params(2))
        case (family_logser)
            value = logser_nnlf(data, params(1), params(2))
        case (family_betabinom)
            value = betabinom_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_hypergeom)
            value = hypergeom_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_nhypergeom)
            value = nhypergeom_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_boltzmann)
            value = boltzmann_nnlf(data, params(1), params(2), params(3))
        case (family_betanbinom)
            value = betanbinom_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_yulesimon)
            value = yulesimon_nnlf(data, params(1), params(2))
        case (family_zipf)
            value = zipf_nnlf(data, params(1), params(2))
        case (family_zipfian)
            value = zipfian_nnlf(data, params(1), params(2), params(3))
        case (family_geninvgauss)
            value = geninvgauss_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_norminvgauss)
            value = norminvgauss_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_skellam)
            value = skellam_nnlf(data, params(1), params(2), params(3))
        case (family_genhyperbolic)
            value = genhyperbolic_nnlf(data, params(1), params(2), params(3), params(4), params(5))
        case (family_nchypergeom_fisher)
            value = nchypergeom_fisher_nnlf(data, params(1), params(2), params(3), params(4), params(5))
        case (family_nct)
            value = nct_nnlf(data, params(1), params(2), params(3), params(4))
        case (family_gausshyper)
            value = gausshyper_nnlf(data, params(1), params(2), params(3), params(4), params(5), params(6))
        case (family_landau)
            value = landau_nnlf(data, params(1), params(2))
        case (family_nchypergeom_wallenius)
            value = nchypergeom_wallenius_nnlf(data,params(1),params(2),params(3),params(4),params(5))
        case (family_poisson_binom)
            if (size(params) >= 2) then
                value = poisson_binom_nnlf(data,params(1:size(params)-1),params(size(params)))
            else
                value = nan_value()
            end if
        case default
            value = nan_value()
        end select
    end function evaluate_family

    pure subroutine project_point(point, lower, upper, integral)
        !! n_params=size(point); lower, upper and integral must have the same length.
        !! Empty vectors are permitted; there are then no coordinates to project.
        real(dp), intent(inout) :: point(:) !! shape (n_params); candidate vector to project in place
        real(dp), intent(in) :: lower(:) !! shape (n_params); effective lower bounds
        real(dp), intent(in) :: upper(:) !! shape (n_params); effective upper bounds
        logical, intent(in) :: integral(:) !! shape (n_params); integer-coordinate mask

        integer :: i

        point = min(max(point, lower), upper)
        do i = 1, size(point)
            if (integral(i)) point(i) = anint(point(i))
        end do
        point = min(max(point, lower), upper)
    end subroutine project_point

    subroutine normal_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_normal, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine normal_fit
    subroutine uniform_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_uniform, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine uniform_fit
    subroutine exponential_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_exponential, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine exponential_fit
    subroutine laplace_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_laplace, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine laplace_fit
    subroutine logistic_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_logistic, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine logistic_fit
    subroutine cauchy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_cauchy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine cauchy_fit
    subroutine rayleigh_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_rayleigh, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine rayleigh_fit
    subroutine gamma_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_gamma, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gamma_fit
    subroutine chi2_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_chi2, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine chi2_fit
    subroutine t_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_t, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine t_fit
    subroutine lognormal_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_lognormal, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine lognormal_fit
    subroutine weibull_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_weibull, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine weibull_fit
    subroutine pareto_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_pareto, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine pareto_fit
    subroutine beta_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(4) = [.false., .false., .false., .false.]

        call bounded_fit(data, family_beta, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine beta_fit
    subroutine f_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in canonical parameter order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in canonical parameter order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(4) = [.false., .false., .false., .false.]

        call bounded_fit(data, family_f, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine f_fit
    subroutine gumbel_r_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_gumbel_r, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gumbel_r_fit

    subroutine gumbel_l_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_gumbel_l, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gumbel_l_fit

    subroutine powerlaw_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_powerlaw, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine powerlaw_fit

    subroutine triang_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_triang, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine triang_fit

    subroutine genpareto_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_genpareto, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine genpareto_fit

    subroutine arcsine_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_arcsine, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine arcsine_fit

    subroutine halfnorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_halfnorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine halfnorm_fit

    subroutine halfcauchy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_halfcauchy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine halfcauchy_fit

    subroutine lomax_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_lomax, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine lomax_fit

    subroutine chi_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in df, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in df, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_chi, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine chi_fit

    subroutine maxwell_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_maxwell, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine maxwell_fit

    subroutine cosine_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_cosine, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine cosine_fit

    subroutine semicircular_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_semicircular, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine semicircular_fit

    subroutine anglit_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_anglit, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine anglit_fit

    subroutine moyal_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_moyal, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine moyal_fit

    subroutine hypsecant_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_hypsecant, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine hypsecant_fit

    subroutine halflogistic_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_halflogistic, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine halflogistic_fit

    subroutine bernoulli_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .true.]

        call bounded_fit(data, family_bernoulli, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine bernoulli_fit_real
    subroutine bernoulli_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        call bernoulli_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine bernoulli_fit_int
    subroutine poisson_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in mu, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in mu, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .true.]

        call bounded_fit(data, family_poisson, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine poisson_fit_real
    subroutine poisson_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in mu, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in mu, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        call poisson_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine poisson_fit_int
    subroutine geometric_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .true.]

        call bounded_fit(data, family_geometric, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine geometric_fit_real
    subroutine geometric_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        call geometric_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine geometric_fit_int
    subroutine binomial_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, p, loc order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in n, p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.true., .false., .true.]

        call bounded_fit(data, family_binomial, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine binomial_fit_real
    subroutine binomial_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, p, loc order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in n, p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        call binomial_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine binomial_fit_int
    subroutine negative_binomial_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, p, loc order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in n, p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.true., .false., .true.]

        call bounded_fit(data, family_negative_binomial, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine negative_binomial_fit_real
    subroutine negative_binomial_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in n, p, loc order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in n, p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        call negative_binomial_fit_real(real(data, dp), lower, upper, result, guess, &
            max_iter, tolerance)
    end subroutine negative_binomial_fit_int

    subroutine invgamma_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_invgamma, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine invgamma_fit

    subroutine invgauss_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in mu, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in mu, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_invgauss, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine invgauss_fit

    subroutine levy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_levy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine levy_fit

    subroutine loglaplace_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_loglaplace, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine loglaplace_fit


    subroutine bradford_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_bradford, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine bradford_fit

    subroutine truncexpon_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_truncexpon, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine truncexpon_fit

    subroutine fisk_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_fisk, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine fisk_fit

    subroutine dweibull_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance

        logical, parameter :: integral(3) = [.false., .false., .false.]

        call bounded_fit(data, family_dweibull, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine dweibull_fit

    subroutine alpha_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_alpha, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine alpha_fit

    subroutine fatiguelife_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_fatiguelife, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine fatiguelife_fit

    subroutine genlogistic_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_genlogistic, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine genlogistic_fit

    subroutine gennorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in beta, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in beta, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_gennorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gennorm_fit

    subroutine nakagami_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in nu, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in nu, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_nakagami, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine nakagami_fit

    subroutine powernorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_powernorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine powernorm_fit

    subroutine loggamma_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_loggamma, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine loggamma_fit

    subroutine wald_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .false.]
        call bounded_fit(data, family_wald, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine wald_fit


    subroutine gompertz_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_gompertz, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gompertz_fit

    subroutine invweibull_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_invweibull, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine invweibull_fit

    subroutine betaprime_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_betaprime, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine betaprime_fit

    subroutine burr12_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in c, d, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_burr12, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine burr12_fit

    subroutine genhalflogistic_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_genhalflogistic, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine genhalflogistic_fit

    subroutine exponpow_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_exponpow, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine exponpow_fit

    subroutine exponweib_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_exponweib, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine exponweib_fit

    subroutine powerlognorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, s, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in c, s, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_powerlognorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine powerlognorm_fit

    subroutine levy_l_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .false.]
        call bounded_fit(data, family_levy_l, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine levy_l_fit

    subroutine weibull_max_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_weibull_max, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine weibull_max_fit

    subroutine rdist_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_rdist, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine rdist_fit

    subroutine skewcauchy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_skewcauchy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine skewcauchy_fit

    pure function nan_value() result(value)
        real(dp) :: value

        value = quiet_nan(0.0_dp)
    end function nan_value


    subroutine dgamma_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_dgamma, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine dgamma_fit

    subroutine laplace_asymmetric_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in kappa, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in kappa, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_laplace_asymmetric, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine laplace_asymmetric_fit

    subroutine truncnorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_truncnorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine truncnorm_fit

    subroutine loguniform_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_loguniform, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine loguniform_fit

    subroutine foldnorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_foldnorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine foldnorm_fit

    subroutine foldcauchy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_foldcauchy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine foldcauchy_fit

    subroutine recipinvgauss_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in mu, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in mu, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_recipinvgauss, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine recipinvgauss_fit

    subroutine truncpareto_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in b, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in b, c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_truncpareto, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine truncpareto_fit

    subroutine exponnorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in K, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in K, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_exponnorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine exponnorm_fit

    subroutine johnsonsb_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_johnsonsb, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine johnsonsb_fit

    subroutine johnsonsu_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_johnsonsu, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine johnsonsu_fit

    subroutine trapezoid_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in c, d, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_trapezoid, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine trapezoid_fit

    subroutine burr_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in c, d, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in c, d, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_burr, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine burr_fit

    subroutine mielke_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in k, s, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in k, s, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_mielke, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine mielke_fit

    subroutine gibrat_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! finite lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! finite upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .false.]
        call bounded_fit(data, family_gibrat, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gibrat_fit

    subroutine wrapcauchy_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_wrapcauchy, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine wrapcauchy_fit

    subroutine genextreme_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in c, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_genextreme, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine genextreme_fit

    subroutine kappa3_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_kappa3, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine kappa3_fit

    subroutine kappa4_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in h, k, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in h, k, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_kappa4, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine kappa4_fit

    subroutine truncweibull_min_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(5) !! finite lower bounds in c, a, b, loc, scale order
        real(dp), intent(in) :: upper(5) !! finite upper bounds in c, a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5) = [.false., .false., .false., .false., .false.]
        call bounded_fit(data, family_truncweibull_min, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine truncweibull_min_fit

    subroutine gengamma_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, c, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_gengamma, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine gengamma_fit

    subroutine halfgennorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in beta, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in beta, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_halfgennorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine halfgennorm_fit

    subroutine argus_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in chi, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in chi, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_argus, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine argus_fit

    subroutine erlang_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_erlang, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine erlang_fit


    subroutine crystalball_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in beta, m, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in beta, m, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_crystalball, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine crystalball_fit

    subroutine jf_skew_t_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! finite lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! finite upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_jf_skew_t, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine jf_skew_t_fit

    subroutine pearson3_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in skew, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in skew, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_pearson3, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine pearson3_fit

    subroutine rel_breitwigner_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! finite lower bounds in rho, loc, scale order
        real(dp), intent(in) :: upper(3) !! finite upper bounds in rho, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_rel_breitwigner, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine rel_breitwigner_fit

    subroutine genexpon_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in a, b, c, loc, scale order
        real(dp), intent(in) :: upper(5) !! upper bounds in a, b, c, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5) = [.false., .false., .false., .false., .false.]
        call bounded_fit(data, family_genexpon, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine genexpon_fit

    subroutine skewnorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in a, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in a, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_skewnorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine skewnorm_fit

    subroutine tukeylambda_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in lambda, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in lambda, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_tukeylambda, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine tukeylambda_fit

    subroutine rice_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in b, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_rice, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine rice_fit


    subroutine dpareto_lognorm_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(6) !! lower bounds in u, s, a, b, loc, scale order
        real(dp), intent(in) :: upper(6) !! upper bounds in u, s, a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(6) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(6) = [.false., .false., .false., .false., .false., .false.]
        call bounded_fit(data, family_dpareto_lognorm, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine dpareto_lognorm_fit

    subroutine vonmises_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent angular observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in kappa, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in kappa, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_vonmises, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine vonmises_fit

    subroutine vonmises_line_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent bounded angular observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in kappa, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in kappa, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .false.]
        call bounded_fit(data, family_vonmises_line, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine vonmises_line_fit

    subroutine kstwobign_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent positive observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .false.]
        call bounded_fit(data, family_kstwobign, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine kstwobign_fit


    subroutine irwinhall_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in n, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.true., .false., .false.]
        call bounded_fit(data, family_irwinhall, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine irwinhall_fit

    subroutine ksone_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in n, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.true., .false., .false.]
        call bounded_fit(data, family_ksone, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine ksone_fit

    subroutine kstwo_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! Sample-size bounds are projected inward to integers; guesses are rounded and clipped.
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent finite-sample two-sided KS observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in n, loc, scale order
        real(dp), intent(in) :: upper(3) !! upper bounds in n, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.true., .false., .false.]
        call bounded_fit(data, family_kstwo, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine kstwo_fit

    subroutine ncx2_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in df, nc, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in df, nc, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_ncx2, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine ncx2_fit

    subroutine ncf_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in dfn, dfd, nc, loc, scale order
        real(dp), intent(in) :: upper(5) !! upper bounds in dfn, dfd, nc, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5) = [.false., .false., .false., .false., .false.]
        call bounded_fit(data, family_ncf, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine ncf_fit


    subroutine randint_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in low, high, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in low, high, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.true., .true., .true.]
        call bounded_fit(data, family_randint, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine randint_fit_real

    subroutine randint_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in low, high, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in low, high, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call randint_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine randint_fit_int

    subroutine planck_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in lambda, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in lambda, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .true.]
        call bounded_fit(data, family_planck, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine planck_fit_real

    subroutine planck_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in lambda, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in lambda, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call planck_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine planck_fit_int

    subroutine dlaplace_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in a, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in a, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .true.]
        call bounded_fit(data, family_dlaplace, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine dlaplace_fit_real

    subroutine dlaplace_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in a, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in a, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call dlaplace_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine dlaplace_fit_int

    subroutine logser_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .true.]
        call bounded_fit(data, family_logser, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine logser_fit_real

    subroutine logser_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in p, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in p, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call logser_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine logser_fit_int


    subroutine betabinom_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in n, a, b, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in n, a, b, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.true., .false., .false., .true.]
        call bounded_fit(data, family_betabinom, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine betabinom_fit_real

    subroutine betabinom_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in n, a, b, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in n, a, b, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call betabinom_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine betabinom_fit_int

    subroutine hypergeom_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in M, n, N, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in M, n, N, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.true., .true., .true., .true.]
        call bounded_fit(data, family_hypergeom, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine hypergeom_fit_real

    subroutine hypergeom_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in M, n, N, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in M, n, N, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call hypergeom_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine hypergeom_fit_int

    subroutine nhypergeom_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in M, n, r, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in M, n, r, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.true., .true., .true., .true.]
        call bounded_fit(data, family_nhypergeom, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine nhypergeom_fit_real

    subroutine nhypergeom_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in M, n, r, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in M, n, r, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call nhypergeom_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine nhypergeom_fit_int

    subroutine boltzmann_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in lambda, N, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in lambda, N, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .true., .true.]
        call bounded_fit(data, family_boltzmann, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine boltzmann_fit_real

    subroutine boltzmann_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in lambda, N, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in lambda, N, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call boltzmann_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine boltzmann_fit_int


    subroutine betanbinom_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in n, a, b, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in n, a, b, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.true., .false., .false., .true.]
        call bounded_fit(data, family_betanbinom, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine betanbinom_fit_real

    subroutine betanbinom_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in n, a, b, loc order
        real(dp), intent(in) :: upper(4) !! upper bounds in n, a, b, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call betanbinom_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine betanbinom_fit_int

    subroutine yulesimon_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in alpha, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in alpha, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .true.]
        call bounded_fit(data, family_yulesimon, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine yulesimon_fit_real

    subroutine yulesimon_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in alpha, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in alpha, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call yulesimon_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine yulesimon_fit_int

    subroutine zipf_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in a, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in a, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .true.]
        call bounded_fit(data, family_zipf, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine zipf_fit_real

    subroutine zipf_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in a, loc order
        real(dp), intent(in) :: upper(2) !! upper bounds in a, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call zipf_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine zipf_fit_int

    subroutine zipfian_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in a, n, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in a, n, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .true., .true.]
        call bounded_fit(data, family_zipfian, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine zipfian_fit_real

    subroutine zipfian_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in a, n, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in a, n, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call zipfian_fit_real(real(data, dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine zipfian_fit_int

    subroutine geninvgauss_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in p, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in p, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_geninvgauss, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine geninvgauss_fit

    subroutine norminvgauss_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in a, b, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_norminvgauss, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine norminvgauss_fit

    subroutine skellam_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in mu1, mu2, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in mu1, mu2, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(3) = [.false., .false., .true.]
        call bounded_fit(data, family_skellam, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine skellam_fit_real

    subroutine skellam_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(3) !! lower bounds in mu1, mu2, loc order
        real(dp), intent(in) :: upper(3) !! upper bounds in mu1, mu2, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(3) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call skellam_fit_real(real(data,dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine skellam_fit_int


    subroutine genhyperbolic_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in p, a, b, loc, scale order
        real(dp), intent(in) :: upper(5) !! upper bounds in p, a, b, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5) = [.false., .false., .false., .false., .false.]
        call bounded_fit(data, family_genhyperbolic, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine genhyperbolic_fit

    subroutine nchypergeom_fisher_fit_real(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in M, n, N, odds, loc order
        real(dp), intent(in) :: upper(5) !! upper bounds in M, n, N, odds, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5) = [.true., .true., .true., .false., .true.]
        call bounded_fit(data, family_nchypergeom_fisher, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine nchypergeom_fisher_fit_real

    subroutine nchypergeom_fisher_fit_int(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in M, n, N, odds, loc order
        real(dp), intent(in) :: upper(5) !! upper bounds in M, n, N, odds, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call nchypergeom_fisher_fit_real(real(data,dp), lower, upper, result, guess, max_iter, tolerance)
    end subroutine nchypergeom_fisher_fit_int

    subroutine nct_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in df, nc, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in df, nc, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]
        call bounded_fit(data, family_nct, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine nct_fit

    subroutine gausshyper_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(6) !! lower bounds in a, b, c, z, loc, scale order
        real(dp), intent(in) :: upper(6) !! upper bounds in a, b, c, z, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(6) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(6) = [.false., .false., .false., .false., .false., .false.]
        call bounded_fit(data, family_gausshyper, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine gausshyper_fit

    subroutine landau_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent observations to fit
        real(dp), intent(in) :: lower(2) !! lower bounds in loc, scale order
        real(dp), intent(in) :: upper(2) !! upper bounds in loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(2) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(2) = [.false., .false.]

        call bounded_fit(data, family_landau, lower, upper, result, guess, integral, max_iter, tolerance)
    end subroutine landau_fit

    subroutine nchypergeom_wallenius_fit_real(data,lower,upper,result,guess,max_iter,tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in M, n, N, odds, loc order
        real(dp), intent(in) :: upper(5) !! upper bounds in M, n, N, odds, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(5)=[.true.,.true.,.true.,.false.,.true.]
        call bounded_fit(data,family_nchypergeom_wallenius,lower,upper,result,guess,integral,max_iter,tolerance)
    end subroutine nchypergeom_wallenius_fit_real

    subroutine nchypergeom_wallenius_fit_int(data,lower,upper,result,guess,max_iter,tolerance)
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(5) !! lower bounds in M, n, N, odds, loc order
        real(dp), intent(in) :: upper(5) !! upper bounds in M, n, N, odds, loc order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(5) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call nchypergeom_wallenius_fit_real(real(data,dp),lower,upper,result,guess,max_iter,tolerance)
    end subroutine nchypergeom_wallenius_fit_int

    subroutine poisson_binom_fit_real(data,lower,upper,result,guess,max_iter,tolerance)
        !! n_params=size(lower); upper and present guess must have length n_params.
        !! The final coordinate is integer loc; n_params>=2 is needed for a finite objective.
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent lattice observations to fit
        real(dp), intent(in) :: lower(:) !! shape (n_params); lower bounds for p(:), then integer loc
        real(dp), intent(in) :: upper(:) !! shape (n_params); upper bounds for p(:), then integer loc
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(:) !! shape (n_params); starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical :: integral(size(lower))
        integral=.false.
        if (size(integral)>0) integral(size(integral))=.true.
        call bounded_fit(data,family_poisson_binom,lower,upper,result,guess,integral,max_iter,tolerance)
    end subroutine poisson_binom_fit_real

    subroutine poisson_binom_fit_int(data,lower,upper,result,guess,max_iter,tolerance)
        !! n_params=size(lower); upper and present guess must have length n_params.
        !! The final coordinate is integer loc; n_params>=2 is needed for a finite objective.
        !! n_obs=size(data); observations are evaluated on the distribution lattice.
        integer, intent(in) :: data(:) !! shape (n_obs); independent integer observations to fit
        real(dp), intent(in) :: lower(:) !! shape (n_params); lower bounds for p(:), then integer loc
        real(dp), intent(in) :: upper(:) !! shape (n_params); upper bounds for p(:), then integer loc
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(:) !! shape (n_params); starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        call poisson_binom_fit_real(real(data,dp),lower,upper,result,guess,max_iter,tolerance)
    end subroutine poisson_binom_fit_int

    subroutine levy_stable_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent Levy-stable observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in alpha, beta, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in alpha, beta, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]

        call bounded_fit(data, family_levy_stable, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine levy_stable_fit

    subroutine studentized_range_fit(data, lower, upper, result, guess, max_iter, tolerance)
        !! n_obs=size(data); native objective determines empty-data behavior.
        real(dp), intent(in) :: data(:) !! shape (n_obs); independent studentized-range observations to fit
        real(dp), intent(in) :: lower(4) !! lower bounds in k, df, loc, scale order
        real(dp), intent(in) :: upper(4) !! upper bounds in k, df, loc, scale order
        type(fit_result), intent(out) :: result !! fitted parameters and optimizer diagnostics
        real(dp), intent(in), optional :: guess(4) !! starting values; midpoint bounds when absent
        integer, intent(in), optional :: max_iter !! maximum optimizer sweeps (default 1000)
        real(dp), intent(in), optional :: tolerance !! relative convergence tolerance
        logical, parameter :: integral(4) = [.false., .false., .false., .false.]

        call bounded_fit(data, family_studentized_range, lower, upper, result, guess, integral, &
            max_iter, tolerance)
    end subroutine studentized_range_fit

end module scifort_fit
