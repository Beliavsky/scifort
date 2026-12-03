! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_discrete_likelihood_nd_bridge
    !! SciFort extensions: descriptor-free reductions over existing discrete vector kernels.
    use scifort_kinds, only : dp
    use scifort_discrete_likelihood_bridge, only : &
        likelihood_bernoulli_loglikelihood, &
        likelihood_bernoulli_loglikelihood_int, &
        likelihood_bernoulli_nnlf, &
        likelihood_bernoulli_nnlf_int, &
        likelihood_poisson_loglikelihood, &
        likelihood_poisson_loglikelihood_int, &
        likelihood_poisson_nnlf, &
        likelihood_poisson_nnlf_int, &
        likelihood_geometric_loglikelihood, &
        likelihood_geometric_loglikelihood_int, &
        likelihood_geometric_nnlf, &
        likelihood_geometric_nnlf_int, &
        likelihood_binomial_loglikelihood, &
        likelihood_binomial_loglikelihood_int, &
        likelihood_binomial_nnlf, &
        likelihood_binomial_nnlf_int, &
        likelihood_negative_binomial_loglikelihood, &
        likelihood_negative_binomial_loglikelihood_int, &
        likelihood_negative_binomial_nnlf, &
        likelihood_negative_binomial_nnlf_int, &
        likelihood_randint_loglikelihood, &
        likelihood_randint_loglikelihood_int, &
        likelihood_randint_nnlf, &
        likelihood_randint_nnlf_int, &
        likelihood_planck_loglikelihood, &
        likelihood_planck_loglikelihood_int, &
        likelihood_planck_nnlf, &
        likelihood_planck_nnlf_int, &
        likelihood_dlaplace_loglikelihood, &
        likelihood_dlaplace_loglikelihood_int, &
        likelihood_dlaplace_nnlf, &
        likelihood_dlaplace_nnlf_int, &
        likelihood_logser_loglikelihood, &
        likelihood_logser_loglikelihood_int, &
        likelihood_logser_nnlf, &
        likelihood_logser_nnlf_int, &
        likelihood_betabinom_loglikelihood, &
        likelihood_betabinom_loglikelihood_int, &
        likelihood_betabinom_nnlf, &
        likelihood_betabinom_nnlf_int, &
        likelihood_hypergeom_loglikelihood, &
        likelihood_hypergeom_loglikelihood_int, &
        likelihood_hypergeom_nnlf, &
        likelihood_hypergeom_nnlf_int, &
        likelihood_nhypergeom_loglikelihood, &
        likelihood_nhypergeom_loglikelihood_int, &
        likelihood_nhypergeom_nnlf, &
        likelihood_nhypergeom_nnlf_int, &
        likelihood_boltzmann_loglikelihood, &
        likelihood_boltzmann_loglikelihood_int, &
        likelihood_boltzmann_nnlf, &
        likelihood_boltzmann_nnlf_int, &
        likelihood_betanbinom_loglikelihood, &
        likelihood_betanbinom_loglikelihood_int, &
        likelihood_betanbinom_nnlf, &
        likelihood_betanbinom_nnlf_int, &
        likelihood_yulesimon_loglikelihood, &
        likelihood_yulesimon_loglikelihood_int, &
        likelihood_yulesimon_nnlf, &
        likelihood_yulesimon_nnlf_int, &
        likelihood_zipf_loglikelihood, &
        likelihood_zipf_loglikelihood_int, &
        likelihood_zipf_nnlf, &
        likelihood_zipf_nnlf_int, &
        likelihood_zipfian_loglikelihood, &
        likelihood_zipfian_loglikelihood_int, &
        likelihood_zipfian_nnlf, &
        likelihood_zipfian_nnlf_int, &
        likelihood_skellam_loglikelihood, &
        likelihood_skellam_loglikelihood_int, &
        likelihood_skellam_nnlf, &
        likelihood_skellam_nnlf_int, &
        likelihood_nchypergeom_fisher_loglikelihood, &
        likelihood_nchypergeom_fisher_loglikelihood_int, &
        likelihood_nchypergeom_fisher_nnlf, &
        likelihood_nchypergeom_fisher_nnlf_int, &
        likelihood_nchypergeom_wallenius_loglikelihood, &
        likelihood_nchypergeom_wallenius_loglikelihood_int, &
        likelihood_nchypergeom_wallenius_nnlf, &
        likelihood_nchypergeom_wallenius_nnlf_int, &
        likelihood_poisson_binom_loglikelihood, &
        likelihood_poisson_binom_loglikelihood_int, &
        likelihood_poisson_binom_nnlf, &
        likelihood_poisson_binom_nnlf_int
    implicit none
    private
    public :: likelihood_nd_bernoulli_loglikelihood
    public :: likelihood_nd_bernoulli_loglikelihood_int
    public :: likelihood_nd_bernoulli_nnlf
    public :: likelihood_nd_bernoulli_nnlf_int
    public :: likelihood_nd_poisson_loglikelihood
    public :: likelihood_nd_poisson_loglikelihood_int
    public :: likelihood_nd_poisson_nnlf
    public :: likelihood_nd_poisson_nnlf_int
    public :: likelihood_nd_geometric_loglikelihood
    public :: likelihood_nd_geometric_loglikelihood_int
    public :: likelihood_nd_geometric_nnlf
    public :: likelihood_nd_geometric_nnlf_int
    public :: likelihood_nd_binomial_loglikelihood
    public :: likelihood_nd_binomial_loglikelihood_int
    public :: likelihood_nd_binomial_nnlf
    public :: likelihood_nd_binomial_nnlf_int
    public :: likelihood_nd_negative_binomial_loglikelihood
    public :: likelihood_nd_negative_binomial_loglikelihood_int
    public :: likelihood_nd_negative_binomial_nnlf
    public :: likelihood_nd_negative_binomial_nnlf_int
    public :: likelihood_nd_randint_loglikelihood
    public :: likelihood_nd_randint_loglikelihood_int
    public :: likelihood_nd_randint_nnlf
    public :: likelihood_nd_randint_nnlf_int
    public :: likelihood_nd_planck_loglikelihood
    public :: likelihood_nd_planck_loglikelihood_int
    public :: likelihood_nd_planck_nnlf
    public :: likelihood_nd_planck_nnlf_int
    public :: likelihood_nd_dlaplace_loglikelihood
    public :: likelihood_nd_dlaplace_loglikelihood_int
    public :: likelihood_nd_dlaplace_nnlf
    public :: likelihood_nd_dlaplace_nnlf_int
    public :: likelihood_nd_logser_loglikelihood
    public :: likelihood_nd_logser_loglikelihood_int
    public :: likelihood_nd_logser_nnlf
    public :: likelihood_nd_logser_nnlf_int
    public :: likelihood_nd_betabinom_loglikelihood
    public :: likelihood_nd_betabinom_loglikelihood_int
    public :: likelihood_nd_betabinom_nnlf
    public :: likelihood_nd_betabinom_nnlf_int
    public :: likelihood_nd_hypergeom_loglikelihood
    public :: likelihood_nd_hypergeom_loglikelihood_int
    public :: likelihood_nd_hypergeom_nnlf
    public :: likelihood_nd_hypergeom_nnlf_int
    public :: likelihood_nd_nhypergeom_loglikelihood
    public :: likelihood_nd_nhypergeom_loglikelihood_int
    public :: likelihood_nd_nhypergeom_nnlf
    public :: likelihood_nd_nhypergeom_nnlf_int
    public :: likelihood_nd_boltzmann_loglikelihood
    public :: likelihood_nd_boltzmann_loglikelihood_int
    public :: likelihood_nd_boltzmann_nnlf
    public :: likelihood_nd_boltzmann_nnlf_int
    public :: likelihood_nd_betanbinom_loglikelihood
    public :: likelihood_nd_betanbinom_loglikelihood_int
    public :: likelihood_nd_betanbinom_nnlf
    public :: likelihood_nd_betanbinom_nnlf_int
    public :: likelihood_nd_yulesimon_loglikelihood
    public :: likelihood_nd_yulesimon_loglikelihood_int
    public :: likelihood_nd_yulesimon_nnlf
    public :: likelihood_nd_yulesimon_nnlf_int
    public :: likelihood_nd_zipf_loglikelihood
    public :: likelihood_nd_zipf_loglikelihood_int
    public :: likelihood_nd_zipf_nnlf
    public :: likelihood_nd_zipf_nnlf_int
    public :: likelihood_nd_zipfian_loglikelihood
    public :: likelihood_nd_zipfian_loglikelihood_int
    public :: likelihood_nd_zipfian_nnlf
    public :: likelihood_nd_zipfian_nnlf_int
    public :: likelihood_nd_skellam_loglikelihood
    public :: likelihood_nd_skellam_loglikelihood_int
    public :: likelihood_nd_skellam_nnlf
    public :: likelihood_nd_skellam_nnlf_int
    public :: likelihood_nd_nchypergeom_fisher_loglikelihood
    public :: likelihood_nd_nchypergeom_fisher_loglikelihood_int
    public :: likelihood_nd_nchypergeom_fisher_nnlf
    public :: likelihood_nd_nchypergeom_fisher_nnlf_int
    public :: likelihood_nd_nchypergeom_wallenius_loglikelihood
    public :: likelihood_nd_nchypergeom_wallenius_loglikelihood_int
    public :: likelihood_nd_nchypergeom_wallenius_nnlf
    public :: likelihood_nd_nchypergeom_wallenius_nnlf_int
    public :: likelihood_nd_poisson_binom_loglikelihood
    public :: likelihood_nd_poisson_binom_loglikelihood_int
    public :: likelihood_nd_poisson_binom_nnlf
    public :: likelihood_nd_poisson_binom_nnlf_int
    type :: reduction_plan
        integer :: rank, axis, n_total, n_out, n_reduce
        integer :: dims(15), strides(15)
    end type reduction_plan
contains

    subroutine likelihood_nd_bernoulli_loglikelihood( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_bernoulli_loglikelihood(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_bernoulli_loglikelihood(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_bernoulli_loglikelihood

    subroutine likelihood_nd_bernoulli_loglikelihood_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_bernoulli_loglikelihood_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_bernoulli_loglikelihood_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_bernoulli_loglikelihood_int

    subroutine likelihood_nd_bernoulli_nnlf( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_bernoulli_nnlf(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_bernoulli_nnlf(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_bernoulli_nnlf

    subroutine likelihood_nd_bernoulli_nnlf_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_bernoulli_nnlf_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_bernoulli_nnlf_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_bernoulli_nnlf_int

    subroutine likelihood_nd_poisson_loglikelihood( &
            flat, dims, mu, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_loglikelihood(flat, &
                mu, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_loglikelihood(sample, &
                mu, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_loglikelihood

    subroutine likelihood_nd_poisson_loglikelihood_int( &
            flat, dims, mu, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_loglikelihood_int(flat, &
                mu, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_loglikelihood_int(sample, &
                mu, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_loglikelihood_int

    subroutine likelihood_nd_poisson_nnlf( &
            flat, dims, mu, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_nnlf(flat, &
                mu, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_nnlf(sample, &
                mu, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_nnlf

    subroutine likelihood_nd_poisson_nnlf_int( &
            flat, dims, mu, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_nnlf_int(flat, &
                mu, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_nnlf_int(sample, &
                mu, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_nnlf_int

    subroutine likelihood_nd_geometric_loglikelihood( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_geometric_loglikelihood(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_geometric_loglikelihood(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_geometric_loglikelihood

    subroutine likelihood_nd_geometric_loglikelihood_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_geometric_loglikelihood_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_geometric_loglikelihood_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_geometric_loglikelihood_int

    subroutine likelihood_nd_geometric_nnlf( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_geometric_nnlf(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_geometric_nnlf(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_geometric_nnlf

    subroutine likelihood_nd_geometric_nnlf_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_geometric_nnlf_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_geometric_nnlf_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_geometric_nnlf_int

    subroutine likelihood_nd_binomial_loglikelihood( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer value
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_binomial_loglikelihood(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_binomial_loglikelihood(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_binomial_loglikelihood

    subroutine likelihood_nd_binomial_loglikelihood_int( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! number of trials, >= 0
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_binomial_loglikelihood_int(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_binomial_loglikelihood_int(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_binomial_loglikelihood_int

    subroutine likelihood_nd_binomial_nnlf( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer value
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_binomial_nnlf(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_binomial_nnlf(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_binomial_nnlf

    subroutine likelihood_nd_binomial_nnlf_int( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! number of trials, >= 0
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_binomial_nnlf_int(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_binomial_nnlf_int(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_binomial_nnlf_int

    subroutine likelihood_nd_negative_binomial_loglikelihood( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_negative_binomial_loglikelihood(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_negative_binomial_loglikelihood(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_negative_binomial_loglikelihood

    subroutine likelihood_nd_negative_binomial_loglikelihood_int( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_negative_binomial_loglikelihood_int(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_negative_binomial_loglikelihood_int(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_negative_binomial_loglikelihood_int

    subroutine likelihood_nd_negative_binomial_nnlf( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_negative_binomial_nnlf(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_negative_binomial_nnlf(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_negative_binomial_nnlf

    subroutine likelihood_nd_negative_binomial_nnlf_int( &
            flat, dims, n, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_negative_binomial_nnlf_int(flat, &
                n, p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_negative_binomial_nnlf_int(sample, &
                n, p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_negative_binomial_nnlf_int

    subroutine likelihood_nd_randint_loglikelihood( &
            flat, dims, low, high, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_randint_loglikelihood(flat, &
                low, high, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_randint_loglikelihood(sample, &
                low, high, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_randint_loglikelihood

    subroutine likelihood_nd_randint_loglikelihood_int( &
            flat, dims, low, high, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: low !! integer lower shape bound, inclusive
        integer, intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_randint_loglikelihood_int(flat, &
                low, high, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_randint_loglikelihood_int(sample, &
                low, high, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_randint_loglikelihood_int

    subroutine likelihood_nd_randint_nnlf( &
            flat, dims, low, high, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_randint_nnlf(flat, &
                low, high, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_randint_nnlf(sample, &
                low, high, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_randint_nnlf

    subroutine likelihood_nd_randint_nnlf_int( &
            flat, dims, low, high, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: low !! integer lower shape bound, inclusive
        integer, intent(in) :: high !! integer upper shape bound, exclusive
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_randint_nnlf_int(flat, &
                low, high, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_randint_nnlf_int(sample, &
                low, high, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_randint_nnlf_int

    subroutine likelihood_nd_planck_loglikelihood( &
            flat, dims, lambda_, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_planck_loglikelihood(flat, &
                lambda_, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_planck_loglikelihood(sample, &
                lambda_, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_planck_loglikelihood

    subroutine likelihood_nd_planck_loglikelihood_int( &
            flat, dims, lambda_, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_planck_loglikelihood_int(flat, &
                lambda_, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_planck_loglikelihood_int(sample, &
                lambda_, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_planck_loglikelihood_int

    subroutine likelihood_nd_planck_nnlf( &
            flat, dims, lambda_, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_planck_nnlf(flat, &
                lambda_, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_planck_nnlf(sample, &
                lambda_, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_planck_nnlf

    subroutine likelihood_nd_planck_nnlf_int( &
            flat, dims, lambda_, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_planck_nnlf_int(flat, &
                lambda_, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_planck_nnlf_int(sample, &
                lambda_, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_planck_nnlf_int

    subroutine likelihood_nd_dlaplace_loglikelihood( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_dlaplace_loglikelihood(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_dlaplace_loglikelihood(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_dlaplace_loglikelihood

    subroutine likelihood_nd_dlaplace_loglikelihood_int( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_dlaplace_loglikelihood_int(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_dlaplace_loglikelihood_int(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_dlaplace_loglikelihood_int

    subroutine likelihood_nd_dlaplace_nnlf( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_dlaplace_nnlf(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_dlaplace_nnlf(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_dlaplace_nnlf

    subroutine likelihood_nd_dlaplace_nnlf_int( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! positive discrete-Laplace rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_dlaplace_nnlf_int(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_dlaplace_nnlf_int(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_dlaplace_nnlf_int

    subroutine likelihood_nd_logser_loglikelihood( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_logser_loglikelihood(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_logser_loglikelihood(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_logser_loglikelihood

    subroutine likelihood_nd_logser_loglikelihood_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_logser_loglikelihood_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_logser_loglikelihood_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_logser_loglikelihood_int

    subroutine likelihood_nd_logser_nnlf( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_logser_nnlf(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_logser_nnlf(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_logser_nnlf

    subroutine likelihood_nd_logser_nnlf_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_logser_nnlf_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_logser_nnlf_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_logser_nnlf_int

    subroutine likelihood_nd_betabinom_loglikelihood( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betabinom_loglikelihood(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betabinom_loglikelihood(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betabinom_loglikelihood

    subroutine likelihood_nd_betabinom_loglikelihood_int( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! nonnegative number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betabinom_loglikelihood_int(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betabinom_loglikelihood_int(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betabinom_loglikelihood_int

    subroutine likelihood_nd_betabinom_nnlf( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betabinom_nnlf(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betabinom_nnlf(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betabinom_nnlf

    subroutine likelihood_nd_betabinom_nnlf_int( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! nonnegative number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betabinom_nnlf_int(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betabinom_nnlf_int(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betabinom_nnlf_int

    subroutine likelihood_nd_hypergeom_loglikelihood( &
            flat, dims, m, n, draws, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer Type-I count
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_hypergeom_loglikelihood(flat, &
                m, n, draws, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_hypergeom_loglikelihood(sample, &
                m, n, draws, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_hypergeom_loglikelihood

    subroutine likelihood_nd_hypergeom_loglikelihood_int( &
            flat, dims, m, n, draws, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! Type-I count
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_hypergeom_loglikelihood_int(flat, &
                m, n, draws, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_hypergeom_loglikelihood_int(sample, &
                m, n, draws, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_hypergeom_loglikelihood_int

    subroutine likelihood_nd_hypergeom_nnlf( &
            flat, dims, m, n, draws, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer Type-I count
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_hypergeom_nnlf(flat, &
                m, n, draws, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_hypergeom_nnlf(sample, &
                m, n, draws, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_hypergeom_nnlf

    subroutine likelihood_nd_hypergeom_nnlf_int( &
            flat, dims, m, n, draws, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! Type-I count
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_hypergeom_nnlf_int(flat, &
                m, n, draws, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_hypergeom_nnlf_int(sample, &
                m, n, draws, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_hypergeom_nnlf_int

    subroutine likelihood_nd_nhypergeom_loglikelihood( &
            flat, dims, m, n, r, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer success count
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nhypergeom_loglikelihood(flat, &
                m, n, r, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nhypergeom_loglikelihood(sample, &
                m, n, r, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nhypergeom_loglikelihood

    subroutine likelihood_nd_nhypergeom_loglikelihood_int( &
            flat, dims, m, n, r, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! population size
        integer, intent(in) :: n !! success count
        integer, intent(in) :: r !! failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nhypergeom_loglikelihood_int(flat, &
                m, n, r, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nhypergeom_loglikelihood_int(sample, &
                m, n, r, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nhypergeom_loglikelihood_int

    subroutine likelihood_nd_nhypergeom_nnlf( &
            flat, dims, m, n, r, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer success count
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nhypergeom_nnlf(flat, &
                m, n, r, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nhypergeom_nnlf(sample, &
                m, n, r, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nhypergeom_nnlf

    subroutine likelihood_nd_nhypergeom_nnlf_int( &
            flat, dims, m, n, r, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! population size
        integer, intent(in) :: n !! success count
        integer, intent(in) :: r !! failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nhypergeom_nnlf_int(flat, &
                m, n, r, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nhypergeom_nnlf_int(sample, &
                m, n, r, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nhypergeom_nnlf_int

    subroutine likelihood_nd_boltzmann_loglikelihood( &
            flat, dims, lambda_, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_boltzmann_loglikelihood(flat, &
                lambda_, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_boltzmann_loglikelihood(sample, &
                lambda_, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_boltzmann_loglikelihood

    subroutine likelihood_nd_boltzmann_loglikelihood_int( &
            flat, dims, lambda_, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        integer, intent(in) :: n !! positive support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_boltzmann_loglikelihood_int(flat, &
                lambda_, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_boltzmann_loglikelihood_int(sample, &
                lambda_, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_boltzmann_loglikelihood_int

    subroutine likelihood_nd_boltzmann_nnlf( &
            flat, dims, lambda_, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_boltzmann_nnlf(flat, &
                lambda_, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_boltzmann_nnlf(sample, &
                lambda_, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_boltzmann_nnlf

    subroutine likelihood_nd_boltzmann_nnlf_int( &
            flat, dims, lambda_, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        integer, intent(in) :: n !! positive support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_boltzmann_nnlf_int(flat, &
                lambda_, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_boltzmann_nnlf_int(sample, &
                lambda_, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_boltzmann_nnlf_int

    subroutine likelihood_nd_betanbinom_loglikelihood( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betanbinom_loglikelihood(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betanbinom_loglikelihood(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betanbinom_loglikelihood

    subroutine likelihood_nd_betanbinom_loglikelihood_int( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betanbinom_loglikelihood_int(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betanbinom_loglikelihood_int(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betanbinom_loglikelihood_int

    subroutine likelihood_nd_betanbinom_nnlf( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betanbinom_nnlf(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betanbinom_nnlf(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betanbinom_nnlf

    subroutine likelihood_nd_betanbinom_nnlf_int( &
            flat, dims, n, a, b, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_betanbinom_nnlf_int(flat, &
                n, a, b, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_betanbinom_nnlf_int(sample, &
                n, a, b, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_betanbinom_nnlf_int

    subroutine likelihood_nd_yulesimon_loglikelihood( &
            flat, dims, alpha, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_yulesimon_loglikelihood(flat, &
                alpha, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_yulesimon_loglikelihood(sample, &
                alpha, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_yulesimon_loglikelihood

    subroutine likelihood_nd_yulesimon_loglikelihood_int( &
            flat, dims, alpha, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_yulesimon_loglikelihood_int(flat, &
                alpha, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_yulesimon_loglikelihood_int(sample, &
                alpha, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_yulesimon_loglikelihood_int

    subroutine likelihood_nd_yulesimon_nnlf( &
            flat, dims, alpha, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_yulesimon_nnlf(flat, &
                alpha, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_yulesimon_nnlf(sample, &
                alpha, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_yulesimon_nnlf

    subroutine likelihood_nd_yulesimon_nnlf_int( &
            flat, dims, alpha, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_yulesimon_nnlf_int(flat, &
                alpha, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_yulesimon_nnlf_int(sample, &
                alpha, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_yulesimon_nnlf_int

    subroutine likelihood_nd_zipf_loglikelihood( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipf_loglikelihood(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipf_loglikelihood(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipf_loglikelihood

    subroutine likelihood_nd_zipf_loglikelihood_int( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipf_loglikelihood_int(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipf_loglikelihood_int(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipf_loglikelihood_int

    subroutine likelihood_nd_zipf_nnlf( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipf_nnlf(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipf_nnlf(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipf_nnlf

    subroutine likelihood_nd_zipf_nnlf_int( &
            flat, dims, a, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipf_nnlf_int(flat, &
                a, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipf_nnlf_int(sample, &
                a, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipf_nnlf_int

    subroutine likelihood_nd_zipfian_loglikelihood( &
            flat, dims, a, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipfian_loglikelihood(flat, &
                a, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipfian_loglikelihood(sample, &
                a, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipfian_loglikelihood

    subroutine likelihood_nd_zipfian_loglikelihood_int( &
            flat, dims, a, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! nonnegative power exponent
        integer, intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipfian_loglikelihood_int(flat, &
                a, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipfian_loglikelihood_int(sample, &
                a, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipfian_loglikelihood_int

    subroutine likelihood_nd_zipfian_nnlf( &
            flat, dims, a, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! nonnegative power exponent
        real(dp), intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipfian_nnlf(flat, &
                a, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipfian_nnlf(sample, &
                a, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipfian_nnlf

    subroutine likelihood_nd_zipfian_nnlf_int( &
            flat, dims, a, n, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: a !! nonnegative power exponent
        integer, intent(in) :: n !! positive integer upper support bound
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_zipfian_nnlf_int(flat, &
                a, n, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_zipfian_nnlf_int(sample, &
                a, n, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_zipfian_nnlf_int

    subroutine likelihood_nd_skellam_loglikelihood( &
            flat, dims, mu1, mu2, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_skellam_loglikelihood(flat, &
                mu1, mu2, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_skellam_loglikelihood(sample, &
                mu1, mu2, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_skellam_loglikelihood

    subroutine likelihood_nd_skellam_loglikelihood_int( &
            flat, dims, mu1, mu2, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_skellam_loglikelihood_int(flat, &
                mu1, mu2, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_skellam_loglikelihood_int(sample, &
                mu1, mu2, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_skellam_loglikelihood_int

    subroutine likelihood_nd_skellam_nnlf( &
            flat, dims, mu1, mu2, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_skellam_nnlf(flat, &
                mu1, mu2, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_skellam_nnlf(sample, &
                mu1, mu2, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_skellam_nnlf

    subroutine likelihood_nd_skellam_nnlf_int( &
            flat, dims, mu1, mu2, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! lattice shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_skellam_nnlf_int(flat, &
                mu1, mu2, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_skellam_nnlf_int(sample, &
                mu1, mu2, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_skellam_nnlf_int

    subroutine likelihood_nd_nchypergeom_fisher_loglikelihood( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_fisher_loglikelihood(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_fisher_loglikelihood(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_fisher_loglikelihood

    subroutine likelihood_nd_nchypergeom_fisher_loglikelihood_int( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_fisher_loglikelihood_int(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_fisher_loglikelihood_int(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_fisher_loglikelihood_int

    subroutine likelihood_nd_nchypergeom_fisher_nnlf( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_fisher_nnlf(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_fisher_nnlf(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_fisher_nnlf

    subroutine likelihood_nd_nchypergeom_fisher_nnlf_int( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_fisher_nnlf_int(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_fisher_nnlf_int(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_fisher_nnlf_int

    subroutine likelihood_nd_nchypergeom_wallenius_loglikelihood( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_wallenius_loglikelihood(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_wallenius_loglikelihood(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_wallenius_loglikelihood

    subroutine likelihood_nd_nchypergeom_wallenius_loglikelihood_int( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_wallenius_loglikelihood_int(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_wallenius_loglikelihood_int(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_wallenius_loglikelihood_int

    subroutine likelihood_nd_nchypergeom_wallenius_nnlf( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_wallenius_nnlf(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_wallenius_nnlf(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_wallenius_nnlf

    subroutine likelihood_nd_nchypergeom_wallenius_nnlf_int( &
            flat, dims, m, n, draws, odds, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        integer, intent(in) :: m !! positive population size
        integer, intent(in) :: n !! number of Type-I objects
        integer, intent(in) :: draws !! sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_nchypergeom_wallenius_nnlf_int(flat, &
                m, n, draws, odds, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_nchypergeom_wallenius_nnlf_int(sample, &
                m, n, draws, odds, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_nchypergeom_wallenius_nnlf_int

    subroutine likelihood_nd_poisson_binom_loglikelihood( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! ntrials is independent of nobs, ndim and nout; empty p is permitted.
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_binom_loglikelihood(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_binom_loglikelihood(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_binom_loglikelihood

    subroutine likelihood_nd_poisson_binom_loglikelihood_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! ntrials is independent of nobs, ndim and nout; empty p is permitted.
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_binom_loglikelihood_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_binom_loglikelihood_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_binom_loglikelihood_int

    subroutine likelihood_nd_poisson_binom_nnlf( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! ntrials is independent of nobs, ndim and nout; empty p is permitted.
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        real(dp), intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        real(dp), allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_binom_nnlf(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_binom_nnlf(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_binom_nnlf

    subroutine likelihood_nd_poisson_binom_nnlf_int( &
            flat, dims, p, loc, axis, keepdims, &
            values, out_shape, rank_out, status)
        !! SciFort extension: one-axis or all-elements native discrete likelihood reduction.
        !! @dimension nobs = size(flat)
        !! @require nobs >= 0
        !! @dimension ndim = size(dims)
        !! @require ndim >= 0
        !! @dimension nout = size(values)
        !! @require nout >= 0
        !! @dimension ntrials = size(p)
        !! @require ntrials >= 0
        !! ntrials is independent of nobs, ndim and nout; empty p is permitted.
        !! Require 1<=ndim<=15; dims are nonnegative with product(dims)=nobs.
        !! nout is the exact retained product or one for all elements, without integer overflow.
        !! out_shape has ndim entries, with leading rank_out extents and a zero tail.
        !! Empty slices retain native signed zero even when model parameters are invalid.
        integer, intent(in) :: flat(:) !! shape (nobs); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (ndim); original nonnegative dimensions
        real(dp), intent(in) :: p(:) !! shape (ntrials); Bernoulli success probabilities
        real(dp), intent(in) :: loc !! support shift required at this boundary
        integer, intent(in) :: axis !! zero for all elements; otherwise one-based in [1,ndim]
        integer, intent(in) :: keepdims !! zero drops axes; one retains singleton extents
        real(dp), intent(out) :: values(:) !! shape (nout); native likelihood results
        integer, intent(out) :: out_shape(:) !! shape (ndim); result extents followed by zeros
        integer, intent(out) :: rank_out !! meaningful shape prefix length; zero denotes a scalar
        integer, intent(out) :: status !! 0 success; 1 shape/count/overflow; 2 invalid option
        type(reduction_plan) :: plan
        integer, allocatable :: sample(:)
        integer, allocatable :: indices(:)
        integer :: i
        real(dp) :: value

        call prepare_plan(size(flat), dims, axis, keepdims, size(values), &
            out_shape, rank_out, status, plan)
        if (status /= 0) return
        if (plan%n_out == 0) return
        if (axis == 0 .or. plan%n_total == 0) then
            call likelihood_poisson_binom_nnlf_int(flat, &
                p, loc, value, status)
            values = value
            return
        end if
        allocate(sample(plan%n_reduce), indices(plan%n_reduce))
        do i = 0, plan%n_out-1
            call slice_indices(plan, i, indices)
            sample = flat(indices)
            call likelihood_poisson_binom_nnlf_int(sample, &
                p, loc, values(i+1), status)
            if (status /= 0) return
        end do
    end subroutine likelihood_nd_poisson_binom_nnlf_int

    subroutine prepare_plan(nobs, dims, axis, keepdims, nout, out_shape, rank_out, status, plan)
        !! r=size(dims) in [1,15]; nobs>=0; nout is the exact retained product or one.
        !! Nonnegative dims have product nobs; out_shape has r entries. Empty extents are valid.
        integer, intent(in) :: nobs !! number of packed observations, nonnegative
        integer, intent(in) :: dims(:) !! shape (r); original extents
        integer, intent(in) :: axis !! zero for all elements, otherwise in [1,r]
        integer, intent(in) :: keepdims !! zero drops dimensions; one retains singleton extents
        integer, intent(in) :: nout !! exact output count, nonnegative
        integer, intent(out) :: out_shape(:) !! shape (r); result extents then zeros
        integer, intent(out) :: rank_out !! meaningful output shape prefix length
        integer, intent(out) :: status !! 0 success; 1 invalid shape/product/count; 2 invalid option
        type(reduction_plan), intent(out) :: plan !! validated indexing metadata, usable only on success
        integer :: rank_in, n_total, n_out, r_out, retained_rank, d
        integer :: shape_work(15), retained(15)
        logical :: ok

        status = 1
        rank_in = size(dims)
        if (rank_in < 1 .or. rank_in > 15) return
        if (size(out_shape) /= rank_in) return
        call extent_product(dims, n_total, ok)
        if (.not. ok) return
        if (n_total /= nobs) return
        status = 2
        if (axis < 0 .or. axis > rank_in) return
        if (keepdims /= 0 .and. keepdims /= 1) return

        ! Construct only validated extents; do not form overflowing products or strides.
        shape_work = 0
        retained_rank = 0
        if (axis == 0) then
            r_out = 0
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = 1
            end if
            n_out = 1
        else
            do d = 1, rank_in
                if (d == axis) cycle
                retained_rank = retained_rank + 1
                retained(retained_rank) = dims(d)
            end do
            call extent_product(retained(:retained_rank), n_out, ok)
            status = 1
            if (.not. ok) return
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = dims
                shape_work(axis) = 1
            else
                r_out = retained_rank
                shape_work(:r_out) = retained(:r_out)
            end if
        end if
        status = 1
        if (nout /= n_out) return

        out_shape = shape_work(:rank_in)
        rank_out = r_out
        status = 0
        plan%rank = rank_in
        plan%axis = axis
        plan%n_total = n_total
        plan%n_out = n_out
        plan%n_reduce = 0
        plan%dims(:rank_in) = dims
        if (n_out == 0 .or. n_total == 0 .or. axis == 0) return
        plan%n_reduce = dims(axis)
        plan%strides(1) = 1
        do d = 2, rank_in
            plan%strides(d) = plan%strides(d-1) * dims(d-1)
        end do
    end subroutine prepare_plan

    subroutine slice_indices(plan, output_index, indices)
        !! Only positive-size, one-axis plans from prepare_plan are accepted by callers.
        !! q=plan%n_reduce>=1, with plan%n_total>=1 and output_index in [0,plan%n_out-1].
        type(reduction_plan), intent(in) :: plan !! validated rank, extents, axis and strides
        integer, intent(in) :: output_index !! zero-based retained-element index
        integer, intent(out) :: indices(:) !! shape (q); one-based packed slice indices
        integer :: linear, base_index, d, coordinate, j

        linear = output_index
        base_index = 1
        do d = 1, plan%rank
            if (d == plan%axis) cycle
            coordinate = mod(linear, plan%dims(d))
            linear = linear / plan%dims(d)
            base_index = base_index + coordinate * plan%strides(d)
        end do
        do j = 0, plan%n_reduce-1
            indices(j+1) = base_index + j * plan%strides(plan%axis)
        end do
    end subroutine slice_indices

    pure subroutine extent_product(extents, count, ok)
        !! Multiply d=size(extents) in [0,15] nonnegative extents with overflow checks.
        !! An empty extent vector denotes a scalar (count=1); any zero gives count=0.
        integer, intent(in) :: extents(:) !! shape (d); nonnegative dimension candidates
        integer, intent(out) :: count !! product when ok is true; undefined otherwise
        logical, intent(out) :: ok !! false for negative extents or integer overflow
        integer :: j

        ok = .false.
        if (any(extents < 0)) return
        count = 0
        if (any(extents == 0)) then
            ok = .true.
            return
        end if
        count = 1
        do j = 1, size(extents)
            if (extents(j) > huge(count) / count) return
            count = count * extents(j)
        end do
        ok = .true.
    end subroutine extent_product
end module scifort_discrete_likelihood_nd_bridge
