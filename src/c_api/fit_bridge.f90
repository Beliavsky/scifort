! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_fit_bridge
    !! Stateless fitting adapters; derived types remain within native Fortran.
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_censored, only : censored_data, make_censored_data, censored_size
    use scifort_fit, only : fit_result, &
        native_normal => normal_fit, &
        native_exponential => exponential_fit, &
        native_logistic => logistic_fit, &
        native_laplace => laplace_fit, &
        native_cauchy => cauchy_fit, &
        native_rayleigh => rayleigh_fit, &
        native_halfnorm => halfnorm_fit, &
        native_halfcauchy => halfcauchy_fit, &
        native_halflogistic => halflogistic_fit, &
        native_gumbel_r => gumbel_r_fit, &
        native_gumbel_l => gumbel_l_fit, &
        native_uniform => uniform_fit, &
        native_weibull => weibull_fit, &
        native_lognormal => lognormal_fit, &
        native_gamma => gamma_fit, &
        native_beta => beta_fit, &
        native_invgamma => invgamma_fit, &
        native_betaprime => betaprime_fit, &
        native_burr => burr_fit, &
        native_burr12 => burr12_fit, &
        native_chi2 => chi2_fit, &
        native_t => t_fit, &
        native_pareto => pareto_fit, &
        native_f => f_fit, &
        native_powerlaw => powerlaw_fit, &
        native_triang => triang_fit, &
        native_genpareto => genpareto_fit, &
        native_arcsine => arcsine_fit, &
        native_lomax => lomax_fit, &
        native_chi => chi_fit, &
        native_maxwell => maxwell_fit, &
        native_cosine => cosine_fit, &
        native_semicircular => semicircular_fit, &
        native_anglit => anglit_fit, &
        native_moyal => moyal_fit, &
        native_hypsecant => hypsecant_fit, &
        native_invgauss => invgauss_fit, &
        native_levy => levy_fit, &
        native_loglaplace => loglaplace_fit, &
        native_bradford => bradford_fit, &
        native_truncexpon => truncexpon_fit, &
        native_fisk => fisk_fit, &
        native_dweibull => dweibull_fit, &
        native_alpha => alpha_fit, &
        native_fatiguelife => fatiguelife_fit, &
        native_genlogistic => genlogistic_fit, &
        native_gennorm => gennorm_fit, &
        native_nakagami => nakagami_fit, &
        native_powernorm => powernorm_fit, &
        native_loggamma => loggamma_fit, &
        native_wald => wald_fit, &
        native_gompertz => gompertz_fit, &
        native_invweibull => invweibull_fit, &
        native_genhalflogistic => genhalflogistic_fit, &
        native_exponpow => exponpow_fit, &
        native_exponweib => exponweib_fit, &
        native_powerlognorm => powerlognorm_fit, &
        native_levy_l => levy_l_fit, &
        native_weibull_max => weibull_max_fit, &
        native_rdist => rdist_fit, &
        native_skewcauchy => skewcauchy_fit, &
        native_dgamma => dgamma_fit, &
        native_laplace_asymmetric => laplace_asymmetric_fit, &
        native_truncnorm => truncnorm_fit, &
        native_loguniform => loguniform_fit, &
        native_foldnorm => foldnorm_fit, &
        native_foldcauchy => foldcauchy_fit, &
        native_recipinvgauss => recipinvgauss_fit, &
        native_truncpareto => truncpareto_fit, &
        native_exponnorm => exponnorm_fit, &
        native_johnsonsb => johnsonsb_fit, &
        native_johnsonsu => johnsonsu_fit, &
        native_trapezoid => trapezoid_fit, &
        native_mielke => mielke_fit, &
        native_gibrat => gibrat_fit, &
        native_wrapcauchy => wrapcauchy_fit, &
        native_genextreme => genextreme_fit, &
        native_kappa3 => kappa3_fit, &
        native_kappa4 => kappa4_fit, &
        native_truncweibull_min => truncweibull_min_fit, &
        native_gengamma => gengamma_fit, &
        native_halfgennorm => halfgennorm_fit, &
        native_argus => argus_fit, &
        native_erlang => erlang_fit, &
        native_crystalball => crystalball_fit, &
        native_jf_skew_t => jf_skew_t_fit, &
        native_pearson3 => pearson3_fit, &
        native_rel_breitwigner => rel_breitwigner_fit, &
        native_genexpon => genexpon_fit, &
        native_skewnorm => skewnorm_fit, &
        native_tukeylambda => tukeylambda_fit, &
        native_rice => rice_fit, &
        native_dpareto_lognorm => dpareto_lognorm_fit, &
        native_vonmises => vonmises_fit, &
        native_vonmises_line => vonmises_line_fit, &
        native_kstwobign => kstwobign_fit, &
        native_irwinhall => irwinhall_fit, &
        native_ksone => ksone_fit, &
        native_kstwo => kstwo_fit, &
        native_levy_stable => levy_stable_fit, &
        native_studentized_range => studentized_range_fit, &
        native_ncx2 => ncx2_fit, &
        native_ncf => ncf_fit, &
        native_geninvgauss => geninvgauss_fit, &
        native_norminvgauss => norminvgauss_fit, &
        native_genhyperbolic => genhyperbolic_fit, &
        native_nct => nct_fit, &
        native_gausshyper => gausshyper_fit, &
        native_landau => landau_fit, &
        native_bernoulli => bernoulli_fit, &
        native_poisson => poisson_fit, &
        native_geometric => geometric_fit, &
        native_binomial => binomial_fit, &
        native_negative_binomial => negative_binomial_fit, &
        native_randint => randint_fit, &
        native_planck => planck_fit, &
        native_dlaplace => dlaplace_fit, &
        native_logser => logser_fit, &
        native_betabinom => betabinom_fit, &
        native_hypergeom => hypergeom_fit, &
        native_nhypergeom => nhypergeom_fit, &
        native_boltzmann => boltzmann_fit, &
        native_betanbinom => betanbinom_fit, &
        native_yulesimon => yulesimon_fit, &
        native_zipf => zipf_fit, &
        native_zipfian => zipfian_fit, &
        native_skellam => skellam_fit, &
        native_nchypergeom_fisher => nchypergeom_fisher_fit, &
        native_nchypergeom_wallenius => nchypergeom_wallenius_fit, &
        native_poisson_binom => poisson_binom_fit
    implicit none
    private
    public :: fit_normal
    public :: fit_normal_censored
    public :: fit_exponential
    public :: fit_exponential_censored
    public :: fit_logistic
    public :: fit_logistic_censored
    public :: fit_laplace
    public :: fit_laplace_censored
    public :: fit_cauchy
    public :: fit_cauchy_censored
    public :: fit_rayleigh
    public :: fit_rayleigh_censored
    public :: fit_halfnorm
    public :: fit_halfnorm_censored
    public :: fit_halfcauchy
    public :: fit_halfcauchy_censored
    public :: fit_halflogistic
    public :: fit_halflogistic_censored
    public :: fit_gumbel_r
    public :: fit_gumbel_r_censored
    public :: fit_gumbel_l
    public :: fit_gumbel_l_censored
    public :: fit_uniform
    public :: fit_uniform_censored
    public :: fit_weibull
    public :: fit_weibull_censored
    public :: fit_lognormal
    public :: fit_lognormal_censored
    public :: fit_gamma
    public :: fit_gamma_censored
    public :: fit_beta
    public :: fit_beta_censored
    public :: fit_invgamma
    public :: fit_invgamma_censored
    public :: fit_betaprime
    public :: fit_betaprime_censored
    public :: fit_burr
    public :: fit_burr_censored
    public :: fit_burr12
    public :: fit_burr12_censored
    public :: fit_chi2
    public :: fit_chi2_censored
    public :: fit_t
    public :: fit_t_censored
    public :: fit_pareto
    public :: fit_pareto_censored
    public :: fit_f
    public :: fit_f_censored
    public :: fit_powerlaw
    public :: fit_powerlaw_censored
    public :: fit_triang
    public :: fit_triang_censored
    public :: fit_genpareto
    public :: fit_genpareto_censored
    public :: fit_arcsine
    public :: fit_arcsine_censored
    public :: fit_lomax
    public :: fit_lomax_censored
    public :: fit_chi
    public :: fit_chi_censored
    public :: fit_maxwell
    public :: fit_maxwell_censored
    public :: fit_cosine
    public :: fit_cosine_censored
    public :: fit_semicircular
    public :: fit_semicircular_censored
    public :: fit_anglit
    public :: fit_anglit_censored
    public :: fit_moyal
    public :: fit_moyal_censored
    public :: fit_hypsecant
    public :: fit_hypsecant_censored
    public :: fit_invgauss
    public :: fit_invgauss_censored
    public :: fit_levy
    public :: fit_levy_censored
    public :: fit_loglaplace
    public :: fit_loglaplace_censored
    public :: fit_bradford
    public :: fit_bradford_censored
    public :: fit_truncexpon
    public :: fit_truncexpon_censored
    public :: fit_fisk
    public :: fit_fisk_censored
    public :: fit_dweibull
    public :: fit_dweibull_censored
    public :: fit_alpha
    public :: fit_alpha_censored
    public :: fit_fatiguelife
    public :: fit_fatiguelife_censored
    public :: fit_genlogistic
    public :: fit_genlogistic_censored
    public :: fit_gennorm
    public :: fit_gennorm_censored
    public :: fit_nakagami
    public :: fit_nakagami_censored
    public :: fit_powernorm
    public :: fit_powernorm_censored
    public :: fit_loggamma
    public :: fit_loggamma_censored
    public :: fit_wald
    public :: fit_wald_censored
    public :: fit_gompertz
    public :: fit_gompertz_censored
    public :: fit_invweibull
    public :: fit_invweibull_censored
    public :: fit_genhalflogistic
    public :: fit_genhalflogistic_censored
    public :: fit_exponpow
    public :: fit_exponpow_censored
    public :: fit_exponweib
    public :: fit_exponweib_censored
    public :: fit_powerlognorm
    public :: fit_powerlognorm_censored
    public :: fit_levy_l
    public :: fit_levy_l_censored
    public :: fit_weibull_max
    public :: fit_weibull_max_censored
    public :: fit_rdist
    public :: fit_rdist_censored
    public :: fit_skewcauchy
    public :: fit_skewcauchy_censored
    public :: fit_dgamma
    public :: fit_dgamma_censored
    public :: fit_laplace_asymmetric
    public :: fit_laplace_asymmetric_censored
    public :: fit_truncnorm
    public :: fit_truncnorm_censored
    public :: fit_loguniform
    public :: fit_loguniform_censored
    public :: fit_foldnorm
    public :: fit_foldnorm_censored
    public :: fit_foldcauchy
    public :: fit_foldcauchy_censored
    public :: fit_recipinvgauss
    public :: fit_recipinvgauss_censored
    public :: fit_truncpareto
    public :: fit_truncpareto_censored
    public :: fit_exponnorm
    public :: fit_exponnorm_censored
    public :: fit_johnsonsb
    public :: fit_johnsonsb_censored
    public :: fit_johnsonsu
    public :: fit_johnsonsu_censored
    public :: fit_trapezoid
    public :: fit_trapezoid_censored
    public :: fit_mielke
    public :: fit_mielke_censored
    public :: fit_gibrat
    public :: fit_gibrat_censored
    public :: fit_wrapcauchy
    public :: fit_wrapcauchy_censored
    public :: fit_genextreme
    public :: fit_genextreme_censored
    public :: fit_kappa3
    public :: fit_kappa3_censored
    public :: fit_kappa4
    public :: fit_kappa4_censored
    public :: fit_truncweibull_min
    public :: fit_truncweibull_min_censored
    public :: fit_gengamma
    public :: fit_gengamma_censored
    public :: fit_halfgennorm
    public :: fit_halfgennorm_censored
    public :: fit_argus
    public :: fit_argus_censored
    public :: fit_erlang
    public :: fit_erlang_censored
    public :: fit_crystalball
    public :: fit_crystalball_censored
    public :: fit_jf_skew_t
    public :: fit_jf_skew_t_censored
    public :: fit_pearson3
    public :: fit_pearson3_censored
    public :: fit_rel_breitwigner
    public :: fit_rel_breitwigner_censored
    public :: fit_genexpon
    public :: fit_genexpon_censored
    public :: fit_skewnorm
    public :: fit_skewnorm_censored
    public :: fit_tukeylambda
    public :: fit_tukeylambda_censored
    public :: fit_rice
    public :: fit_rice_censored
    public :: fit_dpareto_lognorm
    public :: fit_dpareto_lognorm_censored
    public :: fit_vonmises
    public :: fit_vonmises_censored
    public :: fit_vonmises_line
    public :: fit_vonmises_line_censored
    public :: fit_kstwobign
    public :: fit_kstwobign_censored
    public :: fit_irwinhall
    public :: fit_irwinhall_censored
    public :: fit_ksone
    public :: fit_ksone_censored
    public :: fit_kstwo
    public :: fit_kstwo_censored
    public :: fit_levy_stable
    public :: fit_levy_stable_censored
    public :: fit_studentized_range
    public :: fit_studentized_range_censored
    public :: fit_ncx2
    public :: fit_ncx2_censored
    public :: fit_ncf
    public :: fit_ncf_censored
    public :: fit_geninvgauss
    public :: fit_geninvgauss_censored
    public :: fit_norminvgauss
    public :: fit_norminvgauss_censored
    public :: fit_genhyperbolic
    public :: fit_genhyperbolic_censored
    public :: fit_nct
    public :: fit_nct_censored
    public :: fit_gausshyper
    public :: fit_gausshyper_censored
    public :: fit_landau
    public :: fit_landau_censored
    public :: fit_bernoulli
    public :: fit_bernoulli_int
    public :: fit_poisson
    public :: fit_poisson_int
    public :: fit_geometric
    public :: fit_geometric_int
    public :: fit_binomial
    public :: fit_binomial_int
    public :: fit_negative_binomial
    public :: fit_negative_binomial_int
    public :: fit_randint
    public :: fit_randint_int
    public :: fit_planck
    public :: fit_planck_int
    public :: fit_dlaplace
    public :: fit_dlaplace_int
    public :: fit_logser
    public :: fit_logser_int
    public :: fit_betabinom
    public :: fit_betabinom_int
    public :: fit_hypergeom
    public :: fit_hypergeom_int
    public :: fit_nhypergeom
    public :: fit_nhypergeom_int
    public :: fit_boltzmann
    public :: fit_boltzmann_int
    public :: fit_betanbinom
    public :: fit_betanbinom_int
    public :: fit_yulesimon
    public :: fit_yulesimon_int
    public :: fit_zipf
    public :: fit_zipf_int
    public :: fit_zipfian
    public :: fit_zipfian_int
    public :: fit_skellam
    public :: fit_skellam_int
    public :: fit_nchypergeom_fisher
    public :: fit_nchypergeom_fisher_int
    public :: fit_nchypergeom_wallenius
    public :: fit_nchypergeom_wallenius_int
    public :: fit_poisson_binom
    public :: fit_poisson_binom_int
contains

    subroutine fit_normal(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit normal using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_normal(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_normal(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_normal

    subroutine fit_normal_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit normal using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_normal(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_normal(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_normal_censored

    subroutine fit_exponential(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponential using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_exponential(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponential(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponential

    subroutine fit_exponential_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponential using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_exponential(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponential(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponential_censored

    subroutine fit_logistic(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit logistic using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_logistic(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_logistic(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_logistic

    subroutine fit_logistic_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit logistic using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_logistic(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_logistic(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_logistic_censored

    subroutine fit_laplace(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit laplace using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_laplace(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_laplace(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_laplace

    subroutine fit_laplace_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit laplace using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_laplace(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_laplace(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_laplace_censored

    subroutine fit_cauchy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit cauchy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_cauchy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_cauchy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_cauchy

    subroutine fit_cauchy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit cauchy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_cauchy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_cauchy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_cauchy_censored

    subroutine fit_rayleigh(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rayleigh using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_rayleigh(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rayleigh(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rayleigh

    subroutine fit_rayleigh_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rayleigh using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_rayleigh(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rayleigh(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rayleigh_censored

    subroutine fit_halfnorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfnorm using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_halfnorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfnorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfnorm

    subroutine fit_halfnorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfnorm using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_halfnorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfnorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfnorm_censored

    subroutine fit_halfcauchy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfcauchy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_halfcauchy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfcauchy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfcauchy

    subroutine fit_halfcauchy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfcauchy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_halfcauchy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfcauchy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfcauchy_censored

    subroutine fit_halflogistic(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halflogistic using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_halflogistic(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halflogistic(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halflogistic

    subroutine fit_halflogistic_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halflogistic using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_halflogistic(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halflogistic(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halflogistic_censored

    subroutine fit_gumbel_r(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gumbel_r using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gumbel_r(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gumbel_r(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gumbel_r

    subroutine fit_gumbel_r_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gumbel_r using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gumbel_r(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gumbel_r(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gumbel_r_censored

    subroutine fit_gumbel_l(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gumbel_l using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gumbel_l(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gumbel_l(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gumbel_l

    subroutine fit_gumbel_l_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gumbel_l using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gumbel_l(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gumbel_l(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gumbel_l_censored

    subroutine fit_uniform(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit uniform using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_uniform(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_uniform(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_uniform

    subroutine fit_uniform_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit uniform using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_uniform(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_uniform(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_uniform_censored

    subroutine fit_weibull(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit weibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_weibull(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_weibull(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_weibull

    subroutine fit_weibull_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit weibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_weibull(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_weibull(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_weibull_censored

    subroutine fit_lognormal(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit lognormal using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_lognormal(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_lognormal(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_lognormal

    subroutine fit_lognormal_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit lognormal using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_lognormal(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_lognormal(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_lognormal_censored

    subroutine fit_gamma(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gamma(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gamma(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gamma

    subroutine fit_gamma_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gamma(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gamma(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gamma_censored

    subroutine fit_beta(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit beta using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_beta(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_beta(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_beta

    subroutine fit_beta_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit beta using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_beta(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_beta(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_beta_censored

    subroutine fit_invgamma(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invgamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_invgamma(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invgamma(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invgamma

    subroutine fit_invgamma_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invgamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_invgamma(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invgamma(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invgamma_censored

    subroutine fit_betaprime(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betaprime using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_betaprime(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betaprime(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betaprime

    subroutine fit_betaprime_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betaprime using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_betaprime(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betaprime(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betaprime_censored

    subroutine fit_burr(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit burr using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_burr(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_burr(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_burr

    subroutine fit_burr_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit burr using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_burr(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_burr(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_burr_censored

    subroutine fit_burr12(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit burr12 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_burr12(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_burr12(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_burr12

    subroutine fit_burr12_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit burr12 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_burr12(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_burr12(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_burr12_censored

    subroutine fit_chi2(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit chi2 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_chi2(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_chi2(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_chi2

    subroutine fit_chi2_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit chi2 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_chi2(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_chi2(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_chi2_censored

    subroutine fit_t(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit t using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_t(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_t(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_t

    subroutine fit_t_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit t using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_t(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_t(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_t_censored

    subroutine fit_pareto(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit pareto using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_pareto(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_pareto(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_pareto

    subroutine fit_pareto_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit pareto using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_pareto(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_pareto(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_pareto_censored

    subroutine fit_f(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit f using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_f(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_f(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_f

    subroutine fit_f_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit f using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_f(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_f(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_f_censored

    subroutine fit_powerlaw(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powerlaw using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_powerlaw(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powerlaw(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powerlaw

    subroutine fit_powerlaw_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powerlaw using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_powerlaw(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powerlaw(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powerlaw_censored

    subroutine fit_triang(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit triang using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_triang(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_triang(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_triang

    subroutine fit_triang_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit triang using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_triang(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_triang(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_triang_censored

    subroutine fit_genpareto(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genpareto using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genpareto(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genpareto(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genpareto

    subroutine fit_genpareto_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genpareto using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genpareto(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genpareto(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genpareto_censored

    subroutine fit_arcsine(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit arcsine using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_arcsine(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_arcsine(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_arcsine

    subroutine fit_arcsine_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit arcsine using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_arcsine(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_arcsine(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_arcsine_censored

    subroutine fit_lomax(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit lomax using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_lomax(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_lomax(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_lomax

    subroutine fit_lomax_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit lomax using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_lomax(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_lomax(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_lomax_censored

    subroutine fit_chi(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit chi using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_chi(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_chi(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_chi

    subroutine fit_chi_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit chi using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_chi(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_chi(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_chi_censored

    subroutine fit_maxwell(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit maxwell using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_maxwell(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_maxwell(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_maxwell

    subroutine fit_maxwell_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit maxwell using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_maxwell(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_maxwell(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_maxwell_censored

    subroutine fit_cosine(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit cosine using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_cosine(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_cosine(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_cosine

    subroutine fit_cosine_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit cosine using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_cosine(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_cosine(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_cosine_censored

    subroutine fit_semicircular(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit semicircular using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_semicircular(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_semicircular(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_semicircular

    subroutine fit_semicircular_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit semicircular using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_semicircular(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_semicircular(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_semicircular_censored

    subroutine fit_anglit(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit anglit using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_anglit(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_anglit(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_anglit

    subroutine fit_anglit_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit anglit using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_anglit(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_anglit(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_anglit_censored

    subroutine fit_moyal(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit moyal using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_moyal(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_moyal(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_moyal

    subroutine fit_moyal_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit moyal using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_moyal(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_moyal(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_moyal_censored

    subroutine fit_hypsecant(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit hypsecant using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_hypsecant(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_hypsecant(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_hypsecant

    subroutine fit_hypsecant_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit hypsecant using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_hypsecant(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_hypsecant(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_hypsecant_censored

    subroutine fit_invgauss(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invgauss using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_invgauss(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invgauss(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invgauss

    subroutine fit_invgauss_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invgauss using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_invgauss(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invgauss(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invgauss_censored

    subroutine fit_levy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_levy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy

    subroutine fit_levy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_levy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy_censored

    subroutine fit_loglaplace(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loglaplace using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_loglaplace(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loglaplace(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loglaplace

    subroutine fit_loglaplace_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loglaplace using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_loglaplace(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loglaplace(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loglaplace_censored

    subroutine fit_bradford(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit bradford using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_bradford(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_bradford(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_bradford

    subroutine fit_bradford_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit bradford using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_bradford(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_bradford(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_bradford_censored

    subroutine fit_truncexpon(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncexpon using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_truncexpon(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncexpon(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncexpon

    subroutine fit_truncexpon_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncexpon using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_truncexpon(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncexpon(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncexpon_censored

    subroutine fit_fisk(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit fisk using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_fisk(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_fisk(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_fisk

    subroutine fit_fisk_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit fisk using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_fisk(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_fisk(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_fisk_censored

    subroutine fit_dweibull(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dweibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_dweibull(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dweibull(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dweibull

    subroutine fit_dweibull_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dweibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_dweibull(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dweibull(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dweibull_censored

    subroutine fit_alpha(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit alpha using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_alpha(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_alpha(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_alpha

    subroutine fit_alpha_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit alpha using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_alpha(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_alpha(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_alpha_censored

    subroutine fit_fatiguelife(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit fatiguelife using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_fatiguelife(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_fatiguelife(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_fatiguelife

    subroutine fit_fatiguelife_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit fatiguelife using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_fatiguelife(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_fatiguelife(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_fatiguelife_censored

    subroutine fit_genlogistic(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genlogistic using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genlogistic(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genlogistic(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genlogistic

    subroutine fit_genlogistic_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genlogistic using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genlogistic(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genlogistic(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genlogistic_censored

    subroutine fit_gennorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gennorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gennorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gennorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gennorm

    subroutine fit_gennorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gennorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gennorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gennorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gennorm_censored

    subroutine fit_nakagami(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nakagami using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_nakagami(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nakagami(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nakagami

    subroutine fit_nakagami_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nakagami using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_nakagami(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nakagami(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nakagami_censored

    subroutine fit_powernorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powernorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_powernorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powernorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powernorm

    subroutine fit_powernorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powernorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_powernorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powernorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powernorm_censored

    subroutine fit_loggamma(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loggamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_loggamma(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loggamma(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loggamma

    subroutine fit_loggamma_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loggamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_loggamma(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loggamma(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loggamma_censored

    subroutine fit_wald(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit wald using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_wald(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_wald(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_wald

    subroutine fit_wald_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit wald using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_wald(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_wald(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_wald_censored

    subroutine fit_gompertz(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gompertz using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gompertz(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gompertz(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gompertz

    subroutine fit_gompertz_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gompertz using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gompertz(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gompertz(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gompertz_censored

    subroutine fit_invweibull(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invweibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_invweibull(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invweibull(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invweibull

    subroutine fit_invweibull_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit invweibull using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_invweibull(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_invweibull(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_invweibull_censored

    subroutine fit_genhalflogistic(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genhalflogistic using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genhalflogistic(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genhalflogistic(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genhalflogistic

    subroutine fit_genhalflogistic_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genhalflogistic using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genhalflogistic(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genhalflogistic(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genhalflogistic_censored

    subroutine fit_exponpow(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponpow using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_exponpow(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponpow(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponpow

    subroutine fit_exponpow_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponpow using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_exponpow(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponpow(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponpow_censored

    subroutine fit_exponweib(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponweib using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_exponweib(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponweib(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponweib

    subroutine fit_exponweib_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponweib using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_exponweib(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponweib(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponweib_censored

    subroutine fit_powerlognorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powerlognorm using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_powerlognorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powerlognorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powerlognorm

    subroutine fit_powerlognorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit powerlognorm using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_powerlognorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_powerlognorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_powerlognorm_censored

    subroutine fit_levy_l(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy_l using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_levy_l(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy_l(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy_l

    subroutine fit_levy_l_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy_l using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_levy_l(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy_l(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy_l_censored

    subroutine fit_weibull_max(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit weibull_max using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_weibull_max(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_weibull_max(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_weibull_max

    subroutine fit_weibull_max_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit weibull_max using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_weibull_max(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_weibull_max(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_weibull_max_censored

    subroutine fit_rdist(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rdist using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_rdist(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rdist(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rdist

    subroutine fit_rdist_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rdist using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_rdist(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rdist(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rdist_censored

    subroutine fit_skewcauchy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skewcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_skewcauchy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skewcauchy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skewcauchy

    subroutine fit_skewcauchy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skewcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_skewcauchy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skewcauchy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skewcauchy_censored

    subroutine fit_dgamma(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dgamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_dgamma(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dgamma(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dgamma

    subroutine fit_dgamma_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dgamma using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_dgamma(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dgamma(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dgamma_censored

    subroutine fit_laplace_asymmetric(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit laplace_asymmetric using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_laplace_asymmetric(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_laplace_asymmetric(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_laplace_asymmetric

    subroutine fit_laplace_asymmetric_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit laplace_asymmetric using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_laplace_asymmetric(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_laplace_asymmetric(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_laplace_asymmetric_censored

    subroutine fit_truncnorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncnorm using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_truncnorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncnorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncnorm

    subroutine fit_truncnorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncnorm using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_truncnorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncnorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncnorm_censored

    subroutine fit_loguniform(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loguniform using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_loguniform(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loguniform(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loguniform

    subroutine fit_loguniform_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit loguniform using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_loguniform(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_loguniform(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_loguniform_censored

    subroutine fit_foldnorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit foldnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_foldnorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_foldnorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_foldnorm

    subroutine fit_foldnorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit foldnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_foldnorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_foldnorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_foldnorm_censored

    subroutine fit_foldcauchy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit foldcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_foldcauchy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_foldcauchy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_foldcauchy

    subroutine fit_foldcauchy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit foldcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_foldcauchy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_foldcauchy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_foldcauchy_censored

    subroutine fit_recipinvgauss(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit recipinvgauss using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_recipinvgauss(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_recipinvgauss(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_recipinvgauss

    subroutine fit_recipinvgauss_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit recipinvgauss using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_recipinvgauss(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_recipinvgauss(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_recipinvgauss_censored

    subroutine fit_truncpareto(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncpareto using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_truncpareto(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncpareto(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncpareto

    subroutine fit_truncpareto_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncpareto using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_truncpareto(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncpareto(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncpareto_censored

    subroutine fit_exponnorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_exponnorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponnorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponnorm

    subroutine fit_exponnorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit exponnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_exponnorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_exponnorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_exponnorm_censored

    subroutine fit_johnsonsb(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit johnsonsb using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_johnsonsb(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_johnsonsb(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_johnsonsb

    subroutine fit_johnsonsb_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit johnsonsb using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_johnsonsb(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_johnsonsb(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_johnsonsb_censored

    subroutine fit_johnsonsu(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit johnsonsu using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_johnsonsu(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_johnsonsu(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_johnsonsu

    subroutine fit_johnsonsu_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit johnsonsu using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_johnsonsu(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_johnsonsu(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_johnsonsu_censored

    subroutine fit_trapezoid(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit trapezoid using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_trapezoid(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_trapezoid(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_trapezoid

    subroutine fit_trapezoid_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit trapezoid using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_trapezoid(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_trapezoid(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_trapezoid_censored

    subroutine fit_mielke(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit mielke using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_mielke(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_mielke(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_mielke

    subroutine fit_mielke_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit mielke using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_mielke(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_mielke(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_mielke_censored

    subroutine fit_gibrat(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gibrat using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gibrat(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gibrat(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gibrat

    subroutine fit_gibrat_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gibrat using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gibrat(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gibrat(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gibrat_censored

    subroutine fit_wrapcauchy(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit wrapcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_wrapcauchy(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_wrapcauchy(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_wrapcauchy

    subroutine fit_wrapcauchy_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit wrapcauchy using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_wrapcauchy(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_wrapcauchy(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_wrapcauchy_censored

    subroutine fit_genextreme(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genextreme using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genextreme(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genextreme(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genextreme

    subroutine fit_genextreme_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genextreme using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genextreme(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genextreme(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genextreme_censored

    subroutine fit_kappa3(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kappa3 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_kappa3(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kappa3(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kappa3

    subroutine fit_kappa3_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kappa3 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_kappa3(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kappa3(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kappa3_censored

    subroutine fit_kappa4(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kappa4 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_kappa4(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kappa4(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kappa4

    subroutine fit_kappa4_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kappa4 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_kappa4(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kappa4(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kappa4_censored

    subroutine fit_truncweibull_min(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncweibull_min using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_truncweibull_min(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncweibull_min(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncweibull_min

    subroutine fit_truncweibull_min_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit truncweibull_min using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_truncweibull_min(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_truncweibull_min(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_truncweibull_min_censored

    subroutine fit_gengamma(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gengamma using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gengamma(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gengamma(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gengamma

    subroutine fit_gengamma_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gengamma using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gengamma(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gengamma(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gengamma_censored

    subroutine fit_halfgennorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfgennorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_halfgennorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfgennorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfgennorm

    subroutine fit_halfgennorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit halfgennorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_halfgennorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_halfgennorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_halfgennorm_censored

    subroutine fit_argus(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit argus using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_argus(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_argus(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_argus

    subroutine fit_argus_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit argus using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_argus(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_argus(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_argus_censored

    subroutine fit_erlang(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit erlang using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_erlang(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_erlang(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_erlang

    subroutine fit_erlang_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit erlang using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_erlang(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_erlang(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_erlang_censored

    subroutine fit_crystalball(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit crystalball using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_crystalball(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_crystalball(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_crystalball

    subroutine fit_crystalball_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit crystalball using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_crystalball(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_crystalball(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_crystalball_censored

    subroutine fit_jf_skew_t(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit jf_skew_t using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_jf_skew_t(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_jf_skew_t(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_jf_skew_t

    subroutine fit_jf_skew_t_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit jf_skew_t using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_jf_skew_t(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_jf_skew_t(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_jf_skew_t_censored

    subroutine fit_pearson3(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit pearson3 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_pearson3(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_pearson3(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_pearson3

    subroutine fit_pearson3_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit pearson3 using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_pearson3(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_pearson3(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_pearson3_censored

    subroutine fit_rel_breitwigner(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rel_breitwigner using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_rel_breitwigner(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rel_breitwigner(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rel_breitwigner

    subroutine fit_rel_breitwigner_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rel_breitwigner using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_rel_breitwigner(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rel_breitwigner(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rel_breitwigner_censored

    subroutine fit_genexpon(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genexpon using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genexpon(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genexpon(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genexpon

    subroutine fit_genexpon_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genexpon using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genexpon(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genexpon(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genexpon_censored

    subroutine fit_skewnorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skewnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_skewnorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skewnorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skewnorm

    subroutine fit_skewnorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skewnorm using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_skewnorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skewnorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skewnorm_censored

    subroutine fit_tukeylambda(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit tukeylambda using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_tukeylambda(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_tukeylambda(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_tukeylambda

    subroutine fit_tukeylambda_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit tukeylambda using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_tukeylambda(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_tukeylambda(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_tukeylambda_censored

    subroutine fit_rice(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rice using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_rice(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rice(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rice

    subroutine fit_rice_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit rice using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_rice(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_rice(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_rice_censored

    subroutine fit_dpareto_lognorm(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dpareto_lognorm using the unchanged native bounded optimizer.
        !! np must equal 6; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 6) return
        if (size(upper) /= 6 .or. size(guess) /= 6 .or. size(params) /= 6) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_dpareto_lognorm(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dpareto_lognorm(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dpareto_lognorm

    subroutine fit_dpareto_lognorm_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dpareto_lognorm using the unchanged native bounded optimizer.
        !! np must equal 6; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 6) return
        if (size(upper) /= 6 .or. size(guess) /= 6 .or. size(params) /= 6) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_dpareto_lognorm(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dpareto_lognorm(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dpareto_lognorm_censored

    subroutine fit_vonmises(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit vonmises using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_vonmises(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_vonmises(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_vonmises

    subroutine fit_vonmises_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit vonmises using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_vonmises(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_vonmises(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_vonmises_censored

    subroutine fit_vonmises_line(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit vonmises_line using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_vonmises_line(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_vonmises_line(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_vonmises_line

    subroutine fit_vonmises_line_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit vonmises_line using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_vonmises_line(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_vonmises_line(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_vonmises_line_censored

    subroutine fit_kstwobign(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kstwobign using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_kstwobign(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kstwobign(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kstwobign

    subroutine fit_kstwobign_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kstwobign using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_kstwobign(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kstwobign(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kstwobign_censored

    subroutine fit_irwinhall(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit irwinhall using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_irwinhall(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_irwinhall(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_irwinhall

    subroutine fit_irwinhall_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit irwinhall using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_irwinhall(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_irwinhall(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_irwinhall_censored

    subroutine fit_ksone(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ksone using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_ksone(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ksone(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ksone

    subroutine fit_ksone_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ksone using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_ksone(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ksone(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ksone_censored

    subroutine fit_kstwo(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kstwo using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_kstwo(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kstwo(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kstwo

    subroutine fit_kstwo_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit kstwo using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_kstwo(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_kstwo(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_kstwo_censored

    subroutine fit_levy_stable(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy_stable using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_levy_stable(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy_stable(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy_stable

    subroutine fit_levy_stable_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit levy_stable using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_levy_stable(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_levy_stable(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_levy_stable_censored

    subroutine fit_studentized_range(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit studentized_range using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_studentized_range(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_studentized_range(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_studentized_range

    subroutine fit_studentized_range_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit studentized_range using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_studentized_range(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_studentized_range(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_studentized_range_censored

    subroutine fit_ncx2(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ncx2 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_ncx2(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ncx2(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ncx2

    subroutine fit_ncx2_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ncx2 using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_ncx2(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ncx2(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ncx2_censored

    subroutine fit_ncf(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ncf using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_ncf(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ncf(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ncf

    subroutine fit_ncf_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit ncf using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_ncf(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_ncf(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_ncf_censored

    subroutine fit_geninvgauss(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit geninvgauss using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_geninvgauss(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_geninvgauss(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_geninvgauss

    subroutine fit_geninvgauss_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit geninvgauss using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_geninvgauss(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_geninvgauss(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_geninvgauss_censored

    subroutine fit_norminvgauss(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit norminvgauss using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_norminvgauss(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_norminvgauss(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_norminvgauss

    subroutine fit_norminvgauss_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit norminvgauss using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_norminvgauss(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_norminvgauss(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_norminvgauss_censored

    subroutine fit_genhyperbolic(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genhyperbolic using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_genhyperbolic(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genhyperbolic(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genhyperbolic

    subroutine fit_genhyperbolic_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit genhyperbolic using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_genhyperbolic(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_genhyperbolic(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_genhyperbolic_censored

    subroutine fit_nct(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nct using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_nct(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nct(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nct

    subroutine fit_nct_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nct using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_nct(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nct(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nct_censored

    subroutine fit_gausshyper(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gausshyper using the unchanged native bounded optimizer.
        !! np must equal 6; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 6) return
        if (size(upper) /= 6 .or. size(guess) /= 6 .or. size(params) /= 6) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_gausshyper(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gausshyper(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gausshyper

    subroutine fit_gausshyper_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit gausshyper using the unchanged native bounded optimizer.
        !! np must equal 6; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 6) return
        if (size(upper) /= 6 .or. size(guess) /= 6 .or. size(params) /= 6) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_gausshyper(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_gausshyper(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_gausshyper_censored

    subroutine fit_landau(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit landau using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite observations; at least one required by this adapter
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_landau(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_landau(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_landau

    subroutine fit_landau_censored(uncensored, left, right, interval_lower, interval_upper, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit landau using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(interval_lower)
        !! @dimension np = size(lower)
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); ordered interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result
        type(censored_data) :: sample

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        call pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,sample,status)
        if (status /= 0) return
        if (has_guess == 1) then
            call native_landau(sample,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_landau(sample,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_landau_censored

    subroutine fit_bernoulli(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit bernoulli using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_bernoulli(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_bernoulli(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_bernoulli

    subroutine fit_bernoulli_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit bernoulli using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_bernoulli(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_bernoulli(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_bernoulli_int

    subroutine fit_poisson(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit poisson using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_poisson(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_poisson(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_poisson

    subroutine fit_poisson_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit poisson using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_poisson(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_poisson(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_poisson_int

    subroutine fit_geometric(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit geometric using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_geometric(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_geometric(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_geometric

    subroutine fit_geometric_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit geometric using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_geometric(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_geometric(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_geometric_int

    subroutine fit_binomial(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit binomial using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_binomial(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_binomial(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_binomial

    subroutine fit_binomial_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit binomial using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_binomial(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_binomial(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_binomial_int

    subroutine fit_negative_binomial(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit negative_binomial using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_negative_binomial(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_negative_binomial(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_negative_binomial

    subroutine fit_negative_binomial_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit negative_binomial using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_negative_binomial(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_negative_binomial(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_negative_binomial_int

    subroutine fit_randint(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit randint using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_randint(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_randint(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_randint

    subroutine fit_randint_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit randint using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_randint(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_randint(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_randint_int

    subroutine fit_planck(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit planck using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_planck(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_planck(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_planck

    subroutine fit_planck_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit planck using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_planck(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_planck(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_planck_int

    subroutine fit_dlaplace(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dlaplace using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_dlaplace(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dlaplace(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dlaplace

    subroutine fit_dlaplace_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit dlaplace using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_dlaplace(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_dlaplace(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_dlaplace_int

    subroutine fit_logser(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit logser using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_logser(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_logser(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_logser

    subroutine fit_logser_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit logser using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_logser(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_logser(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_logser_int

    subroutine fit_betabinom(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betabinom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_betabinom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betabinom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betabinom

    subroutine fit_betabinom_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betabinom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_betabinom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betabinom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betabinom_int

    subroutine fit_hypergeom(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit hypergeom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_hypergeom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_hypergeom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_hypergeom

    subroutine fit_hypergeom_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit hypergeom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_hypergeom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_hypergeom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_hypergeom_int

    subroutine fit_nhypergeom(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nhypergeom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_nhypergeom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nhypergeom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nhypergeom

    subroutine fit_nhypergeom_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nhypergeom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_nhypergeom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nhypergeom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nhypergeom_int

    subroutine fit_boltzmann(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit boltzmann using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_boltzmann(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_boltzmann(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_boltzmann

    subroutine fit_boltzmann_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit boltzmann using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_boltzmann(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_boltzmann(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_boltzmann_int

    subroutine fit_betanbinom(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betanbinom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_betanbinom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betanbinom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betanbinom

    subroutine fit_betanbinom_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit betanbinom using the unchanged native bounded optimizer.
        !! np must equal 4; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 4) return
        if (size(upper) /= 4 .or. size(guess) /= 4 .or. size(params) /= 4) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_betanbinom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_betanbinom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_betanbinom_int

    subroutine fit_yulesimon(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit yulesimon using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_yulesimon(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_yulesimon(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_yulesimon

    subroutine fit_yulesimon_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit yulesimon using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_yulesimon(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_yulesimon(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_yulesimon_int

    subroutine fit_zipf(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit zipf using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_zipf(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_zipf(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_zipf

    subroutine fit_zipf_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit zipf using the unchanged native bounded optimizer.
        !! np must equal 2; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 2) return
        if (size(upper) /= 2 .or. size(guess) /= 2 .or. size(params) /= 2) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_zipf(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_zipf(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_zipf_int

    subroutine fit_zipfian(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit zipfian using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_zipfian(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_zipfian(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_zipfian

    subroutine fit_zipfian_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit zipfian using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_zipfian(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_zipfian(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_zipfian_int

    subroutine fit_skellam(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skellam using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_skellam(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skellam(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skellam

    subroutine fit_skellam_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit skellam using the unchanged native bounded optimizer.
        !! np must equal 3; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 3) return
        if (size(upper) /= 3 .or. size(guess) /= 3 .or. size(params) /= 3) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_skellam(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_skellam(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_skellam_int

    subroutine fit_nchypergeom_fisher(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nchypergeom_fisher using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_nchypergeom_fisher(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nchypergeom_fisher(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nchypergeom_fisher

    subroutine fit_nchypergeom_fisher_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nchypergeom_fisher using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_nchypergeom_fisher(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nchypergeom_fisher(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nchypergeom_fisher_int

    subroutine fit_nchypergeom_wallenius(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nchypergeom_wallenius using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_nchypergeom_wallenius(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nchypergeom_wallenius(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nchypergeom_wallenius

    subroutine fit_nchypergeom_wallenius_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit nchypergeom_wallenius using the unchanged native bounded optimizer.
        !! np must equal 5; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) /= 5) return
        if (size(upper) /= 5 .or. size(guess) /= 5 .or. size(params) /= 5) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_nchypergeom_wallenius(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_nchypergeom_wallenius(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_nchypergeom_wallenius_int

    subroutine fit_poisson_binom(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit poisson_binom using the unchanged native bounded optimizer.
        !! np >= 2 is required for a finite objective; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        real(dp), intent(in) :: data(:) !! shape (n); finite lattice observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) < 1) return
        if (size(upper) /= size(lower) .or. size(guess) /= size(lower) .or. size(params) /= size(lower)) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (.not. all(ieee_is_finite(data))) return
        if (has_guess == 1) then
            call native_poisson_binom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_poisson_binom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_poisson_binom

    subroutine fit_poisson_binom_int(data, &
        lower, upper, guess, has_guess, max_iter, tolerance, params, &
        nllf, iterations, evaluations, fit_status, success, status)
        !! Fit poisson_binom using the unchanged native bounded optimizer.
        !! np >= 2 is required for a finite objective; canonical parameter order is documented in fit_shapes.md.
        !! @dimension n = size(data)
        !! @dimension np = size(lower)
        !! @require n >= 0
        !! @require np >= 1
        !! All parameter vectors have length np; guess is ignored when has_guess=0.
        !! Adapter status and native fit_status are separate; unsuccessful fits retain diagnostics.
        integer, intent(in) :: data(:) !! shape (n); integer observations; at least one required
        real(dp), intent(in) :: lower(:) !! shape (np); finite parameter lower bounds
        real(dp), intent(in) :: upper(:) !! shape (np); finite upper bounds; equality fixes a parameter
        real(dp), intent(in) :: guess(:) !! shape (np); starting parameters; ignored when has_guess=0
        integer, intent(in) :: has_guess !! 0 omit starting guess, 1 supply it
        integer, intent(in) :: max_iter !! maximum native optimizer sweeps, > 0
        real(dp), intent(in) :: tolerance !! finite positive relative parameter tolerance
        real(dp), intent(out) :: params(:) !! shape (np); fitted parameters or NaNs
        real(dp), intent(out) :: nllf !! native negative log likelihood at returned parameters
        integer, intent(out) :: iterations !! native optimizer sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native fit status, 0 through 4
        integer, intent(out) :: success !! native success flag as integer 0 or 1
        integer, intent(out) :: status !! 0 native result; 1 shape/count; 2 data/flag; 3 internal result
        type(fit_result) :: result

        params = quiet_nan(0.0_dp)
        nllf = quiet_nan(0.0_dp)
        iterations = 0
        evaluations = 0
        fit_status = 2
        success = 0
        status = 1
        if (size(lower) < 1) return
        if (size(upper) /= size(lower) .or. size(guess) /= size(lower) .or. size(params) /= size(lower)) return
        status = 2
        if (has_guess /= 0 .and. has_guess /= 1) return
        if (size(data) == 0) return
        if (has_guess == 1) then
            call native_poisson_binom(data,lower,upper,result,guess,max_iter,tolerance)
        else
            call native_poisson_binom(data,lower,upper,result, &
                max_iter=max_iter,tolerance=tolerance)
        end if
        call unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
    end subroutine fit_poisson_binom_int

    subroutine unpack_fit_result(result,params,nllf,iterations,evaluations,fit_status,success,status)
        !! np=size(params), the caller's family parameter count, >=1.
        !! A native result must own exactly np parameters; no allocation crosses the ABI.
        type(fit_result), intent(in) :: result !! completed native fit, including failure diagnostics
        real(dp), intent(out) :: params(:) !! shape (np); copied native parameter vector
        real(dp), intent(out) :: nllf !! native negative log likelihood
        integer, intent(out) :: iterations !! native sweep count
        integer, intent(out) :: evaluations !! native objective evaluation count
        integer, intent(out) :: fit_status !! native status, independent of adapter status
        integer, intent(out) :: success !! native success flag, 0 or 1
        integer, intent(out) :: status !! 0 copied; 3 missing or incorrectly sized result
        params = quiet_nan(0.0_dp)
        nllf = result%nllf
        iterations = result%iterations
        evaluations = result%evaluations
        fit_status = result%status
        success = merge(1,0,result%success)
        status = 3
        if (.not. allocated(result%params)) return
        if (size(result%params) /= size(params)) return
        params = result%params
        status = 0
    end subroutine unpack_fit_result

    subroutine pack_fit_samples(uncensored,left,right,interval_lower,interval_upper,data,status)
        !! nu=size(uncensored), nl=size(left), nr=size(right), ni=size(interval_lower).
        !! Group lengths are independent and >=0; size(interval_upper)=ni.
        !! Total count must fit a native integer and contain at least one observation.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: interval_lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: interval_upper(:) !! shape (ni); paired interval upper endpoints
        type(censored_data), intent(out) :: data !! local independent observation storage
        integer, intent(out) :: status !! 0 valid; 1 shape/count; 2 invalid or empty data
        integer(int64) :: total
        integer :: native_status
        real(dp), allocatable :: interval(:,:)
        status = 1
        if (size(interval_lower) /= size(interval_upper)) return
        total = size(uncensored,kind=int64)+size(left,kind=int64)+ &
            size(right,kind=int64)+size(interval_lower,kind=int64)
        if (total > int(huge(0),int64)) return
        allocate(interval(size(interval_lower),2))
        interval(:,1) = interval_lower
        interval(:,2) = interval_upper
        data = make_censored_data(uncensored,left,right,interval,native_status)
        status = 2
        if (native_status /= 0) return
        if (censored_size(data) == 0) return
        status = 0
    end subroutine pack_fit_samples
end module scifort_fit_bridge
