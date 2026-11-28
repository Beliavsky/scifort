! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_censored_bridge
    !! Flat, copied-data adapters for the existing native censored likelihoods.
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan, valid_loc_scale
    use scifort_censored, only : censored_data, make_censored_data, &
        native_normal_loglikelihood => normal_censored_loglikelihood, &
        native_normal_nnlf => normal_censored_nnlf, &
        native_exponential_loglikelihood => exponential_censored_loglikelihood, &
        native_exponential_nnlf => exponential_censored_nnlf, &
        native_weibull_loglikelihood => weibull_censored_loglikelihood, &
        native_weibull_nnlf => weibull_censored_nnlf, &
        native_lognormal_loglikelihood => lognormal_censored_loglikelihood, &
        native_lognormal_nnlf => lognormal_censored_nnlf, &
        native_gamma_loglikelihood => gamma_censored_loglikelihood, &
        native_gamma_nnlf => gamma_censored_nnlf, &
        native_beta_loglikelihood => beta_censored_loglikelihood, &
        native_beta_nnlf => beta_censored_nnlf, &
        native_logistic_loglikelihood => logistic_censored_loglikelihood, &
        native_logistic_nnlf => logistic_censored_nnlf, &
        native_laplace_loglikelihood => laplace_censored_loglikelihood, &
        native_laplace_nnlf => laplace_censored_nnlf, &
        native_cauchy_loglikelihood => cauchy_censored_loglikelihood, &
        native_cauchy_nnlf => cauchy_censored_nnlf, &
        native_rayleigh_loglikelihood => rayleigh_censored_loglikelihood, &
        native_rayleigh_nnlf => rayleigh_censored_nnlf, &
        native_halfnorm_loglikelihood => halfnorm_censored_loglikelihood, &
        native_halfnorm_nnlf => halfnorm_censored_nnlf, &
        native_halfcauchy_loglikelihood => halfcauchy_censored_loglikelihood, &
        native_halfcauchy_nnlf => halfcauchy_censored_nnlf, &
        native_halflogistic_loglikelihood => halflogistic_censored_loglikelihood, &
        native_halflogistic_nnlf => halflogistic_censored_nnlf, &
        native_gumbel_r_loglikelihood => gumbel_r_censored_loglikelihood, &
        native_gumbel_r_nnlf => gumbel_r_censored_nnlf, &
        native_gumbel_l_loglikelihood => gumbel_l_censored_loglikelihood, &
        native_gumbel_l_nnlf => gumbel_l_censored_nnlf, &
        native_levy_loglikelihood => levy_censored_loglikelihood, &
        native_levy_nnlf => levy_censored_nnlf, &
        native_levy_l_loglikelihood => levy_l_censored_loglikelihood, &
        native_levy_l_nnlf => levy_l_censored_nnlf, &
        native_landau_loglikelihood => landau_censored_loglikelihood, &
        native_landau_nnlf => landau_censored_nnlf, &
        native_uniform_loglikelihood => uniform_censored_loglikelihood, &
        native_uniform_nnlf => uniform_censored_nnlf, &
        native_arcsine_loglikelihood => arcsine_censored_loglikelihood, &
        native_arcsine_nnlf => arcsine_censored_nnlf, &
        native_cosine_loglikelihood => cosine_censored_loglikelihood, &
        native_cosine_nnlf => cosine_censored_nnlf, &
        native_anglit_loglikelihood => anglit_censored_loglikelihood, &
        native_anglit_nnlf => anglit_censored_nnlf, &
        native_semicircular_loglikelihood => semicircular_censored_loglikelihood, &
        native_semicircular_nnlf => semicircular_censored_nnlf, &
        native_maxwell_loglikelihood => maxwell_censored_loglikelihood, &
        native_maxwell_nnlf => maxwell_censored_nnlf, &
        native_moyal_loglikelihood => moyal_censored_loglikelihood, &
        native_moyal_nnlf => moyal_censored_nnlf, &
        native_hypsecant_loglikelihood => hypsecant_censored_loglikelihood, &
        native_hypsecant_nnlf => hypsecant_censored_nnlf, &
        native_gibrat_loglikelihood => gibrat_censored_loglikelihood, &
        native_gibrat_nnlf => gibrat_censored_nnlf, &
        native_wald_loglikelihood => wald_censored_loglikelihood, &
        native_wald_nnlf => wald_censored_nnlf, &
        native_kstwobign_loglikelihood => kstwobign_censored_loglikelihood, &
        native_kstwobign_nnlf => kstwobign_censored_nnlf
    implicit none
    private
    public :: censored_normal_loglikelihood
    public :: censored_normal_nnlf
    public :: censored_exponential_loglikelihood
    public :: censored_exponential_nnlf
    public :: censored_weibull_loglikelihood
    public :: censored_weibull_nnlf
    public :: censored_lognormal_loglikelihood
    public :: censored_lognormal_nnlf
    public :: censored_gamma_loglikelihood
    public :: censored_gamma_nnlf
    public :: censored_beta_loglikelihood
    public :: censored_beta_nnlf
    public :: censored_logistic_loglikelihood
    public :: censored_logistic_nnlf
    public :: censored_laplace_loglikelihood
    public :: censored_laplace_nnlf
    public :: censored_cauchy_loglikelihood
    public :: censored_cauchy_nnlf
    public :: censored_rayleigh_loglikelihood
    public :: censored_rayleigh_nnlf
    public :: censored_halfnorm_loglikelihood
    public :: censored_halfnorm_nnlf
    public :: censored_halfcauchy_loglikelihood
    public :: censored_halfcauchy_nnlf
    public :: censored_halflogistic_loglikelihood
    public :: censored_halflogistic_nnlf
    public :: censored_gumbel_r_loglikelihood
    public :: censored_gumbel_r_nnlf
    public :: censored_gumbel_l_loglikelihood
    public :: censored_gumbel_l_nnlf
    public :: censored_levy_loglikelihood
    public :: censored_levy_nnlf
    public :: censored_levy_l_loglikelihood
    public :: censored_levy_l_nnlf
    public :: censored_landau_loglikelihood
    public :: censored_landau_nnlf
    public :: censored_uniform_loglikelihood
    public :: censored_uniform_nnlf
    public :: censored_arcsine_loglikelihood
    public :: censored_arcsine_nnlf
    public :: censored_cosine_loglikelihood
    public :: censored_cosine_nnlf
    public :: censored_anglit_loglikelihood
    public :: censored_anglit_nnlf
    public :: censored_semicircular_loglikelihood
    public :: censored_semicircular_nnlf
    public :: censored_maxwell_loglikelihood
    public :: censored_maxwell_nnlf
    public :: censored_moyal_loglikelihood
    public :: censored_moyal_nnlf
    public :: censored_hypsecant_loglikelihood
    public :: censored_hypsecant_nnlf
    public :: censored_gibrat_loglikelihood
    public :: censored_gibrat_nnlf
    public :: censored_wald_loglikelihood
    public :: censored_wald_nnlf
    public :: censored_kstwobign_loglikelihood
    public :: censored_kstwobign_nnlf
contains
    subroutine censored_normal_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate normal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_normal_loglikelihood(data,loc, scale)
    end subroutine censored_normal_loglikelihood

    subroutine censored_normal_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate normal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_normal_nnlf(data,loc, scale)
    end subroutine censored_normal_nnlf

    subroutine censored_exponential_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate exponential log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponential_loglikelihood(data,loc, scale)
    end subroutine censored_exponential_loglikelihood

    subroutine censored_exponential_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate exponential negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponential_nnlf(data,loc, scale)
    end subroutine censored_exponential_nnlf

    subroutine censored_weibull_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_loglikelihood(data,c, loc, scale)
    end subroutine censored_weibull_loglikelihood

    subroutine censored_weibull_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_nnlf(data,c, loc, scale)
    end subroutine censored_weibull_nnlf

    subroutine censored_lognormal_loglikelihood(uncensored, left, right, lower, upper, &
            s, loc, scale, value, status)
        !! Evaluate lognormal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(s)) return
        if (s <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lognormal_loglikelihood(data,s, loc, scale)
    end subroutine censored_lognormal_loglikelihood

    subroutine censored_lognormal_nnlf(uncensored, left, right, lower, upper, &
            s, loc, scale, value, status)
        !! Evaluate lognormal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(s)) return
        if (s <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lognormal_nnlf(data,s, loc, scale)
    end subroutine censored_lognormal_nnlf

    subroutine censored_gamma_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate gamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gamma_loglikelihood(data,a, loc, scale)
    end subroutine censored_gamma_loglikelihood

    subroutine censored_gamma_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate gamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gamma_nnlf(data,a, loc, scale)
    end subroutine censored_gamma_nnlf

    subroutine censored_beta_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate beta log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve the native requirement for a finite rounded upper support edge.
        if (loc > 0.0_dp) then
            if (scale > huge(1.0_dp)-loc) return
        end if
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_beta_loglikelihood(data,a, b, loc, scale)
    end subroutine censored_beta_loglikelihood

    subroutine censored_beta_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate beta negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve the native requirement for a finite rounded upper support edge.
        if (loc > 0.0_dp) then
            if (scale > huge(1.0_dp)-loc) return
        end if
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_beta_nnlf(data,a, b, loc, scale)
    end subroutine censored_beta_nnlf

    subroutine censored_logistic_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate logistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_logistic_loglikelihood(data,loc, scale)
    end subroutine censored_logistic_loglikelihood

    subroutine censored_logistic_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate logistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_logistic_nnlf(data,loc, scale)
    end subroutine censored_logistic_nnlf

    subroutine censored_laplace_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate laplace log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_loglikelihood(data,loc, scale)
    end subroutine censored_laplace_loglikelihood

    subroutine censored_laplace_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate laplace negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_nnlf(data,loc, scale)
    end subroutine censored_laplace_nnlf

    subroutine censored_cauchy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cauchy_loglikelihood(data,loc, scale)
    end subroutine censored_cauchy_loglikelihood

    subroutine censored_cauchy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cauchy_nnlf(data,loc, scale)
    end subroutine censored_cauchy_nnlf

    subroutine censored_rayleigh_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate rayleigh log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rayleigh_loglikelihood(data,loc, scale)
    end subroutine censored_rayleigh_loglikelihood

    subroutine censored_rayleigh_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate rayleigh negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rayleigh_nnlf(data,loc, scale)
    end subroutine censored_rayleigh_nnlf

    subroutine censored_halfnorm_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfnorm_loglikelihood(data,loc, scale)
    end subroutine censored_halfnorm_loglikelihood

    subroutine censored_halfnorm_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfnorm_nnlf(data,loc, scale)
    end subroutine censored_halfnorm_nnlf

    subroutine censored_halfcauchy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfcauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfcauchy_loglikelihood(data,loc, scale)
    end subroutine censored_halfcauchy_loglikelihood

    subroutine censored_halfcauchy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfcauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfcauchy_nnlf(data,loc, scale)
    end subroutine censored_halfcauchy_nnlf

    subroutine censored_halflogistic_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halflogistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halflogistic_loglikelihood(data,loc, scale)
    end subroutine censored_halflogistic_loglikelihood

    subroutine censored_halflogistic_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halflogistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halflogistic_nnlf(data,loc, scale)
    end subroutine censored_halflogistic_nnlf

    subroutine censored_gumbel_r_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_r log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_r_loglikelihood(data,loc, scale)
    end subroutine censored_gumbel_r_loglikelihood

    subroutine censored_gumbel_r_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_r negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_r_nnlf(data,loc, scale)
    end subroutine censored_gumbel_r_nnlf

    subroutine censored_gumbel_l_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_l log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_l_loglikelihood(data,loc, scale)
    end subroutine censored_gumbel_l_loglikelihood

    subroutine censored_gumbel_l_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_l negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_l_nnlf(data,loc, scale)
    end subroutine censored_gumbel_l_nnlf

    subroutine censored_levy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_loglikelihood(data,loc, scale)
    end subroutine censored_levy_loglikelihood

    subroutine censored_levy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_nnlf(data,loc, scale)
    end subroutine censored_levy_nnlf

    subroutine censored_levy_l_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy_l log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_l_loglikelihood(data,loc, scale)
    end subroutine censored_levy_l_loglikelihood

    subroutine censored_levy_l_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy_l negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_l_nnlf(data,loc, scale)
    end subroutine censored_levy_l_nnlf

    subroutine censored_landau_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate landau log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_landau_loglikelihood(data,loc, scale)
    end subroutine censored_landau_loglikelihood

    subroutine censored_landau_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate landau negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_landau_nnlf(data,loc, scale)
    end subroutine censored_landau_nnlf

    subroutine censored_uniform_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate uniform log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_uniform_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_uniform_loglikelihood(data,loc, scale)
    end subroutine censored_uniform_loglikelihood

    subroutine censored_uniform_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate uniform negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_uniform_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_uniform_nnlf(data,loc, scale)
    end subroutine censored_uniform_nnlf

    subroutine censored_arcsine_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate arcsine log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_arcsine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_arcsine_loglikelihood(data,loc, scale)
    end subroutine censored_arcsine_loglikelihood

    subroutine censored_arcsine_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate arcsine negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_arcsine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_arcsine_nnlf(data,loc, scale)
    end subroutine censored_arcsine_nnlf

    subroutine censored_cosine_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cosine log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_cosine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cosine_loglikelihood(data,loc, scale)
    end subroutine censored_cosine_loglikelihood

    subroutine censored_cosine_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cosine negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_cosine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cosine_nnlf(data,loc, scale)
    end subroutine censored_cosine_nnlf

    subroutine censored_anglit_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate anglit log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_anglit_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_anglit_loglikelihood(data,loc, scale)
    end subroutine censored_anglit_loglikelihood

    subroutine censored_anglit_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate anglit negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_anglit_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_anglit_nnlf(data,loc, scale)
    end subroutine censored_anglit_nnlf

    subroutine censored_semicircular_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate semicircular log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_semicircular_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_semicircular_loglikelihood(data,loc, scale)
    end subroutine censored_semicircular_loglikelihood

    subroutine censored_semicircular_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate semicircular negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_semicircular_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_semicircular_nnlf(data,loc, scale)
    end subroutine censored_semicircular_nnlf

    subroutine censored_maxwell_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate maxwell log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_maxwell_loglikelihood(data,loc, scale)
    end subroutine censored_maxwell_loglikelihood

    subroutine censored_maxwell_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate maxwell negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_maxwell_nnlf(data,loc, scale)
    end subroutine censored_maxwell_nnlf

    subroutine censored_moyal_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate moyal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_moyal_loglikelihood(data,loc, scale)
    end subroutine censored_moyal_loglikelihood

    subroutine censored_moyal_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate moyal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_moyal_nnlf(data,loc, scale)
    end subroutine censored_moyal_nnlf

    subroutine censored_hypsecant_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate hypsecant log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_hypsecant_loglikelihood(data,loc, scale)
    end subroutine censored_hypsecant_loglikelihood

    subroutine censored_hypsecant_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate hypsecant negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_hypsecant_nnlf(data,loc, scale)
    end subroutine censored_hypsecant_nnlf

    subroutine censored_gibrat_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gibrat log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gibrat_loglikelihood(data,loc, scale)
    end subroutine censored_gibrat_loglikelihood

    subroutine censored_gibrat_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gibrat negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gibrat_nnlf(data,loc, scale)
    end subroutine censored_gibrat_nnlf

    subroutine censored_wald_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate wald log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wald_loglikelihood(data,loc, scale)
    end subroutine censored_wald_loglikelihood

    subroutine censored_wald_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate wald negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wald_nnlf(data,loc, scale)
    end subroutine censored_wald_nnlf

    subroutine censored_kstwobign_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate kstwobign log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwobign_loglikelihood(data,loc, scale)
    end subroutine censored_kstwobign_loglikelihood

    subroutine censored_kstwobign_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate kstwobign negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwobign_nnlf(data,loc, scale)
    end subroutine censored_kstwobign_nnlf

    subroutine pack_censored_samples(uncensored, left, right, lower, upper, data, status)
        !! Copy validated groups into a local native object; no storage is retained.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        type(censored_data), intent(out) :: data !! independent native observation storage
        integer, intent(out) :: status !! 0 valid; 1 count/shape; 2 invalid data
        integer(int64) :: total
        integer :: native_status
        real(dp), allocatable :: interval(:,:)

        status = 1
        if (size(upper) /= size(lower)) return
        total = size(uncensored,kind=int64) + size(left,kind=int64) + &
            size(right,kind=int64) + size(lower,kind=int64)
        if (total > int(huge(0),int64)) return
        allocate(interval(size(lower),2))
        interval(:,1) = lower
        interval(:,2) = upper
        data = make_censored_data(uncensored,left,right,interval,native_status)
        status = 2
        if (native_status == 0) status = 0
    end subroutine pack_censored_samples
end module scifort_censored_bridge
