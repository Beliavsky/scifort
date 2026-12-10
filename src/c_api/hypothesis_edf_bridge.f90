! SPDX-License-Identifier: MIT
module scifort_hypothesis_edf_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_normal, only : normal_cdf
    use scifort_exponential, only : exponential_cdf
    use scifort_uniform, only : uniform_cdf
    use scifort_random, only : rng_state
    use scifort_goodness_of_fit, only : ks_1samp, ks_2samp, cramervonmises, &
        cramervonmises_2samp, goodness_of_fit, kstest_result, significance_result, &
        goodness_of_fit_result
    use scifort_hypothesis_extended, only : obrientransform
    implicit none
    private
    public :: slices_ks_1samp, slices_ks_2samp, slices_cramervonmises
    public :: slices_cramervonmises_2samp, slices_obrientransform, slices_goodness_of_fit
contains

    subroutine slices_ks_1samp(x,dist_code,loc,scale,alternative_code,method_code, &
            nan_policy,statistic,pvalue,statistic_location,statistic_sign,status)
        !! Test columns against a fixed normal, exponential or uniform reference family.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: dist_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite reference location
        real(dp), intent(in) :: scale !! finite positive reference scale
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 approx; 3 asymp
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        real(dp), allocatable, intent(out) :: statistic_location(:) !! shape (n_slices); observation at the KS extremum
        integer, allocatable, intent(out) :: statistic_sign(:) !! shape (n_slices); 1 D-plus; -1 D-minus; 0 invalid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call one_sample_columns(x,1,dist_code,loc,scale,alternative_code,method_code, &
            nan_policy,statistic,pvalue,statistic_location,statistic_sign,status)
    end subroutine slices_ks_1samp

    subroutine slices_cramervonmises(x,dist_code,loc,scale, &
            nan_policy,statistic,pvalue,status)
        !! Test columns against a fixed normal, exponential or uniform reference family.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        integer, intent(in) :: dist_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite reference location
        real(dp), intent(in) :: scale !! finite positive reference scale
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        real(dp), allocatable :: location(:)
        integer, allocatable :: sign(:)
        call one_sample_columns(x,2,dist_code,loc,scale,0,0, &
            nan_policy,statistic,pvalue,location,sign,status)
    end subroutine slices_cramervonmises

    subroutine one_sample_columns(x,test,dist_code,loc,scale,alternative_code,method_code, &
            nan_policy,statistic,pvalue,location,sign,status)
        !! nr=size(x,1)>=0; ns=size(x,2)>=0. Callbacks capture only this invocation's scalars.
        real(dp), intent(in) :: x(:, :) !! shape (nr,ns); observations
        integer, intent(in) :: test !! 1 KS; 2 Cramer-von Mises
        integer, intent(in) :: dist_code !! 0 norm; 1 expon; 2 uniform
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 2 approx; 3 asymp
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (ns); test statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (ns); p-values
        real(dp), allocatable, intent(out) :: location(:) !! shape (ns); KS extremum locations
        integer, allocatable, intent(out) :: sign(:) !! shape (ns); KS extremum signs
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        real(dp), allocatable :: sample(:)
        type(kstest_result) :: k
        type(significance_result) :: c
        integer :: i

        status = 1
        if (.not. valid_options(alternative_code,method_code,nan_policy)) return
        if (dist_code < 0 .or. dist_code > 2 .or. size(x,1) > huge(0)/2) return
        if (.not. ieee_is_finite(loc) .or. .not. ieee_is_finite(scale)) return
        if (scale <= 0.0_dp) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)),location(size(x,2)),sign(size(x,2)))
        location = quiet_nan(0.0_dp)
        sign = 0
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            if (test == 1) then
                k = ks_1samp(sample,reference_cdf,alternative_name(alternative_code),trim(method_name(method_code)))
                statistic(i) = k%statistic
                pvalue(i) = k%pvalue
                location(i) = k%statistic_location
                sign(i) = k%statistic_sign
            else
                c = cramervonmises(sample,reference_cdf)
                statistic(i) = c%statistic
                pvalue(i) = c%pvalue
            end if
        end do
        status = 0
    contains
        function reference_cdf(value) result(probability)
            real(dp), intent(in) :: value !! sample observation at which to evaluate the CDF
            real(dp) :: probability
            select case (dist_code)
            case (0)
                probability = normal_cdf(value,loc,scale)
            case (1)
                probability = exponential_cdf(value,loc,scale)
            case (2)
                probability = uniform_cdf(value,loc,scale)
            end select
        end function reference_cdf
    end subroutine one_sample_columns

    subroutine slices_ks_2samp(x,y,alternative_code,method_code,nan_policy, &
            statistic,pvalue,statistic_location,statistic_sign,status)
        !! Independent sample lengths; retained columns agree; native count bounds apply.
        !! @dimension n_x = size(x,1)
        !! @dimension n_y = size(y,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_x >= 0
        !! @require n_y >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 3 asymptotic
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        real(dp), allocatable, intent(out) :: statistic_location(:) !! shape (n_slices); observation at the KS extremum
        integer, allocatable, intent(out) :: statistic_sign(:) !! shape (n_slices); 1 D-plus; -1 D-minus; 0 invalid
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        call two_sample_columns(x,y,1,alternative_code,method_code,nan_policy, &
            statistic,pvalue,statistic_location,statistic_sign,status)
    end subroutine slices_ks_2samp

    subroutine slices_cramervonmises_2samp(x,y,method_code,nan_policy, &
            statistic,pvalue,status)
        !! Independent sample lengths; retained columns agree; native count bounds apply.
        !! @dimension n_x = size(x,1)
        !! @dimension n_y = size(y,1)
        !! @dimension n_slices = size(x,2)
        !! @require n_x >= 0
        !! @require n_y >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: x(:, :) !! shape (n_x,n_slices); first observation columns
        real(dp), intent(in) :: y(:, :) !! shape (n_y,n_slices); second observation columns
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 3 asymptotic
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); native test statistic
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); native p-value
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        real(dp), allocatable :: location(:)
        integer, allocatable :: sign(:)
        call two_sample_columns(x,y,2,0,method_code,nan_policy, &
            statistic,pvalue,location,sign,status)
    end subroutine slices_cramervonmises_2samp

    subroutine two_sample_columns(x,y,test,alternative_code,method_code,nan_policy, &
            statistic,pvalue,location,sign,status)
        !! nx=size(x,1)>=0; ny=size(y,1)>=0; ns=size(x,2)=size(y,2)>=0.
        real(dp), intent(in) :: x(:, :) !! shape (nx,ns); first observations
        real(dp), intent(in) :: y(:, :) !! shape (ny,ns); second observations
        integer, intent(in) :: test !! 1 KS; 2 Cramer-von Mises
        integer, intent(in) :: alternative_code !! 0 two-sided; 1 less; 2 greater
        integer, intent(in) :: method_code !! 0 auto; 1 exact; 3 asymptotic
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit independently; 2 reject
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (ns); statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (ns); p-values
        real(dp), allocatable, intent(out) :: location(:) !! shape (ns); KS locations
        integer, allocatable, intent(out) :: sign(:) !! shape (ns); KS signs
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        real(dp), allocatable :: a(:), b(:)
        type(kstest_result) :: k
        type(significance_result) :: c
        integer :: i
        integer(int64) :: nx, ny, total, product, limit

        status = 1
        if (.not. valid_options(alternative_code,method_code,nan_policy) .or. method_code == 2) return
        if (size(y,2) /= size(x,2)) return
        nx = size(x,1)
        ny = size(y,1)
        total = nx+ny
        limit = huge(0)
        if (total > limit/2) return
        if (test == 2) then
            product = nx*ny
            if (total > 0) then
                if (product > limit/4/total) return
            end if
            if (3*(nx*nx+ny*ny)+2*product > limit) return
        end if
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
        end if
        allocate(statistic(size(x,2)),pvalue(size(x,2)),location(size(x,2)),sign(size(x,2)))
        location = quiet_nan(0.0_dp)
        sign = 0
        do i=1,size(x,2)
            a = x(:,i)
            b = y(:,i)
            if (nan_policy == 1) then
                a = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
                b = pack(y(:,i),.not. ieee_is_nan(y(:,i)))
            end if
            if (test == 1) then
                k = ks_2samp(a,b,alternative_name(alternative_code),trim(method_name(method_code)))
                statistic(i) = k%statistic
                pvalue(i) = k%pvalue
                location(i) = k%statistic_location
                sign(i) = k%statistic_sign
            else
                c = cramervonmises_2samp(a,b,trim(method_name(method_code)))
                statistic(i) = c%statistic
                pvalue(i) = c%pvalue
            end if
        end do
        status = 0
    end subroutine two_sample_columns

    subroutine slices_obrientransform(values,lengths,nan_policy,transformed,status)
        !! Groups concatenate within each column. Zero groups/lengths and empty batches are valid.
        !! @dimension n_values = size(values,1)
        !! @dimension n_groups = size(lengths)
        !! @dimension n_slices = size(values,2)
        !! @require n_values >= 0
        !! @require n_groups >= 0
        !! @require n_slices >= 0
        real(dp), intent(in) :: values(:, :) !! shape (n_values,n_slices); packed groups
        integer, intent(in) :: lengths(:) !! shape (n_groups); nonnegative lengths; sum=n_values
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit within each group; 2 reject
        real(dp), allocatable, intent(out) :: transformed(:, :) !! shape (n_values,n_slices); transformed groups
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN
        integer :: total, g, first, last, i
        real(dp), allocatable :: sample(:), result_values(:)
        logical, allocatable :: keep(:)

        status = 1
        if (nan_policy < 0 .or. nan_policy > 2 .or. size(values,1) > huge(0)/2) return
        total = 0
        do g=1,size(lengths)
            if (lengths(g) < 0 .or. lengths(g) > 46340) return
            if (lengths(g) > size(values,1)-total) return
            total = total+lengths(g)
        end do
        if (total /= size(values,1)) return
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(values))) return
        end if
        allocate(transformed(size(values,1),size(values,2)))
        transformed = quiet_nan(0.0_dp)
        do i=1,size(values,2)
            first = 1
            do g=1,size(lengths)
                last = first+lengths(g)-1
                sample = values(first:last,i)
                keep = .not. ieee_is_nan(sample)
                if (nan_policy == 1) then
                    result_values = obrientransform(pack(sample,keep))
                    transformed(first:last,i) = unpack(result_values,keep,quiet_nan(0.0_dp))
                else
                    transformed(first:last,i) = obrientransform(sample)
                end if
                first = last+1
            end do
        end do
        status = 0
    end subroutine slices_obrientransform

    subroutine slices_goodness_of_fit(x,state,dist_code,statistic_code,n_mc_samples, &
            parameter_flags,parameters,nan_policy,fit_count,statistic,pvalue,native_status,fit_params, &
            null_distribution,status)
        !! Columns consume one explicit stream in column order; call failures preserve it.
        !! n_null=n_mc_samples and n_fit=fit_count=2 are checked before decoding the stream.
        !! n_options=6: known loc/scale, prefit loc/scale, guessed loc/scale.
        !! @dimension n_obs = size(x,1)
        !! @dimension n_slices = size(x,2)
        !! @dimension n_options = size(parameter_flags)
        !! @dimension n_fit = size(fit_params,1)
        !! @dimension n_null = size(null_distribution,1)
        !! @require n_obs >= 0
        !! @require n_slices >= 0
        !! @require n_options >= 0
        !! @require n_fit >= 0
        !! @require n_null >= 1
        real(dp), intent(in) :: x(:, :) !! shape (n_obs,n_slices); observation columns
        type(rng_state), intent(inout) :: state !! explicit stream; advanced only on successful transport
        integer, intent(in) :: dist_code !! 0 norm; 1 expon; 2 uniform
        integer, intent(in) :: statistic_code !! 0 AD; 1 KS; 2 Cramer-von Mises; 3 Filliben
        integer, intent(in) :: n_mc_samples !! MC samples, 1 through huge(default integer)-1
        integer, intent(in) :: fit_count !! required fitted-parameter count, 2
        integer, intent(in) :: parameter_flags(:) !! shape (n_options); 0 absent; 1 present
        real(dp), intent(in) :: parameters(:) !! shape (n_options); values; inactive slots ignored
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit; 2 reject NaNs
        real(dp), allocatable, intent(out) :: statistic(:) !! shape (n_slices); observed statistics
        real(dp), allocatable, intent(out) :: pvalue(:) !! shape (n_slices); plus-one MC p-values
        integer, allocatable, intent(out) :: native_status(:) !! shape (n_slices); native numerical statuses
        real(dp), allocatable, intent(out) :: fit_params(:, :) !! shape (n_fit,n_slices); null location/scale
        real(dp), allocatable, intent(out) :: null_distribution(:, :) !! shape (n_null,n_slices); null statistics
        integer, intent(out) :: status !! 0 success; 1 invalid call; 2 rejected NaN; 3 native result mismatch
        type(rng_state) :: trial
        type(goodness_of_fit_result) :: r
        real(dp), allocatable :: sample(:), kl, ks, fl, fs, gl, gs
        integer :: i
        character(len=8) :: family
        character(len=8) :: test_name

        status = 1
        if (dist_code < 0 .or. dist_code > 2 .or. statistic_code < 0 .or. statistic_code > 3) return
        if (n_mc_samples < 1 .or. n_mc_samples == huge(0) .or. fit_count /= 2) return
        if (size(x,1) > huge(0)/2 .or. nan_policy < 0 .or. nan_policy > 2) return
        if (int(n_mc_samples,int64)*int(size(x,2),int64) > int(huge(0),int64)) return
        if (size(parameter_flags) /= 6 .or. size(parameters) /= 6) return
        if (any(parameter_flags < 0) .or. any(parameter_flags > 1)) return
        do i=1,6
            if (parameter_flags(i) == 0) cycle
            if (.not. ieee_is_finite(parameters(i))) return
            if (mod(i,2) == 0 .and. parameters(i) <= 0.0_dp) return
        end do
        if (parameter_flags(1) == 1) kl = parameters(1)
        if (parameter_flags(2) == 1) ks = parameters(2)
        if (parameter_flags(3) == 1) fl = parameters(3)
        if (parameter_flags(4) == 1) fs = parameters(4)
        if (parameter_flags(5) == 1) gl = parameters(5)
        if (parameter_flags(6) == 1) gs = parameters(6)
        status = 2
        if (nan_policy == 2) then
            if (any(ieee_is_nan(x))) return
        end if
        family = 'norm'
        if (dist_code == 1) family = 'expon'
        if (dist_code == 2) family = 'uniform'
        test_name = 'ad'
        if (statistic_code == 1) test_name = 'ks'
        if (statistic_code == 2) test_name = 'cvm'
        if (statistic_code == 3) test_name = 'filliben'
        trial = state
        allocate(statistic(size(x,2)),pvalue(size(x,2)),native_status(size(x,2)))
        allocate(fit_params(2,size(x,2)),null_distribution(n_mc_samples,size(x,2)))
        null_distribution = quiet_nan(0.0_dp)
        do i=1,size(x,2)
            sample = x(:,i)
            if (nan_policy == 1) sample = pack(x(:,i),.not. ieee_is_nan(x(:,i)))
            r = goodness_of_fit(sample,trim(family),trial,trim(test_name),n_mc_samples, &
                known_loc=kl,known_scale=ks,fit_loc=fl,fit_scale=fs,guess_loc=gl,guess_scale=gs)
            statistic(i) = r%statistic
            pvalue(i) = r%pvalue
            native_status(i) = r%status
            fit_params(:,i) = r%fit_params
            if (r%status /= 0) cycle
            if (.not. allocated(r%null_distribution)) then
                status = 3
                return
            end if
            if (size(r%null_distribution) /= n_mc_samples) then
                status = 3
                return
            end if
            null_distribution(:,i) = r%null_distribution
        end do
        state = trial
        status = 0
    end subroutine slices_goodness_of_fit

    pure function alternative_name(code) result(name)
        integer, intent(in) :: code !! validated alternative enumeration
        character(len=9) :: name
        name = 'two-sided'
        if (code == 1) name = 'less'
        if (code == 2) name = 'greater'
    end function alternative_name

    pure function method_name(code) result(name)
        integer, intent(in) :: code !! validated p-value-method enumeration
        character(len=10) :: name
        name = 'auto'
        if (code == 1) name = 'exact'
        if (code == 2) name = 'approx'
        if (code == 3) name = 'asymp'
    end function method_name

    pure function valid_options(alternative,method,nan_policy) result(valid)
        integer, intent(in) :: alternative !! alternative code to validate
        integer, intent(in) :: method !! method code to validate
        integer, intent(in) :: nan_policy !! missing-observation policy to validate
        logical :: valid
        valid = alternative >= 0 .and. alternative <= 2 .and. method >= 0 .and. method <= 3 &
            .and. nan_policy >= 0 .and. nan_policy <= 2
    end function valid_options
end module scifort_hypothesis_edf_bridge
