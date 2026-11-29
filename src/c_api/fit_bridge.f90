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
        native_burr12 => burr12_fit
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
