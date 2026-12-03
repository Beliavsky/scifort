! SPDX-License-Identifier: MIT
program test_discrete_likelihood_nd_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_negative, &
        ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_likelihood
    use scifort_c_api_generated_discrete_likelihood_nd
    implicit none
    real(dp) :: values(3), expected, nan_value
    integer(c_int) :: dims(2), shape_out(2), rank_out, status
    integer :: axis, keep, scenario, count, nobs, i, comparisons

    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    comparisons=0
    block
        real(dp) :: data(6)
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bernoulli_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bernoulli_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=bernoulli_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=bernoulli_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'bernoulli_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,1,0,1,1]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bernoulli_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bernoulli_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=bernoulli_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=bernoulli_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'bernoulli_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bernoulli_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bernoulli_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=bernoulli_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=bernoulli_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'bernoulli_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,1,0,1,1]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_bernoulli_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=bernoulli_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=bernoulli_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=bernoulli_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'bernoulli_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: mu !! mean, >= 0
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            mu=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_loglikelihood(data(:nobs), &
                                mu, loc)
                        else if (axis==1) then
                            expected=poisson_loglikelihood(data(2*i-1:2*i), &
                                mu, loc)
                        else
                            expected=poisson_loglikelihood(data(i:6:2), &
                                mu, loc)
                        end if
                        call check_value(values(i),expected,'poisson_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: mu !! mean, >= 0
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            mu=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_loglikelihood(data(:nobs), &
                                mu, loc)
                        else if (axis==1) then
                            expected=poisson_loglikelihood(data(2*i-1:2*i), &
                                mu, loc)
                        else
                            expected=poisson_loglikelihood(data(i:6:2), &
                                mu, loc)
                        end if
                        call check_value(values(i),expected,'poisson_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: mu !! mean, >= 0
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            mu=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_nnlf(data(:nobs), &
                                mu, loc)
                        else if (axis==1) then
                            expected=poisson_nnlf(data(2*i-1:2*i), &
                                mu, loc)
                        else
                            expected=poisson_nnlf(data(i:6:2), &
                                mu, loc)
                        end if
                        call check_value(values(i),expected,'poisson_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: mu !! mean, >= 0
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            mu=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_nnlf(data(:nobs), &
                                mu, loc)
                        else if (axis==1) then
                            expected=poisson_nnlf(data(2*i-1:2*i), &
                                mu, loc)
                        else
                            expected=poisson_nnlf(data(i:6:2), &
                                mu, loc)
                        end if
                        call check_value(values(i),expected,'poisson_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geometric_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geometric_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=geometric_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=geometric_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'geometric_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geometric_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geometric_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=geometric_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=geometric_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'geometric_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geometric_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geometric_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=geometric_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=geometric_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'geometric_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_geometric_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=geometric_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=geometric_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=geometric_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'geometric_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! number of trials, a nonnegative integer value
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=5.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_binomial_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=binomial_loglikelihood(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=binomial_loglikelihood(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=binomial_loglikelihood(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'binomial_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! number of trials, >= 0
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=5
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_binomial_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=binomial_loglikelihood(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=binomial_loglikelihood(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=binomial_loglikelihood(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'binomial_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! number of trials, a nonnegative integer value
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=5.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_binomial_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=binomial_nnlf(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=binomial_nnlf(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=binomial_nnlf(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'binomial_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! number of trials, >= 0
        real(dp) :: p !! success probability in [0, 1]
        real(dp) :: loc !! integer support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=5
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_binomial_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=binomial_nnlf(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=binomial_nnlf(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=binomial_nnlf(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'binomial_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! required successes, finite and > 0
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_negative_binomial_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=negative_binomial_loglikelihood(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=negative_binomial_loglikelihood(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=negative_binomial_loglikelihood(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'negative_binomial_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: n !! required successes, finite and > 0
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_negative_binomial_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=negative_binomial_loglikelihood(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=negative_binomial_loglikelihood(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=negative_binomial_loglikelihood(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'negative_binomial_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! required successes, finite and > 0
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_negative_binomial_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=negative_binomial_nnlf(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=negative_binomial_nnlf(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=negative_binomial_nnlf(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'negative_binomial_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: n !! required successes, finite and > 0
        real(dp) :: p !! success probability in (0, 1]
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_negative_binomial_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=negative_binomial_nnlf(data(:nobs), &
                                n, p, loc)
                        else if (axis==1) then
                            expected=negative_binomial_nnlf(data(2*i-1:2*i), &
                                n, p, loc)
                        else
                            expected=negative_binomial_nnlf(data(i:6:2), &
                                n, p, loc)
                        end if
                        call check_value(values(i),expected,'negative_binomial_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: low !! integer lower shape bound, inclusive
        real(dp) :: high !! integer upper shape bound, exclusive
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            low=0.0_dp
            high=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_randint_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        low, high, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=randint_loglikelihood(data(:nobs), &
                                low, high, loc)
                        else if (axis==1) then
                            expected=randint_loglikelihood(data(2*i-1:2*i), &
                                low, high, loc)
                        else
                            expected=randint_loglikelihood(data(i:6:2), &
                                low, high, loc)
                        end if
                        call check_value(values(i),expected,'randint_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: low !! integer lower shape bound, inclusive
        integer :: high !! integer upper shape bound, exclusive
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            low=0
            high=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_randint_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        low, high, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=randint_loglikelihood(data(:nobs), &
                                low, high, loc)
                        else if (axis==1) then
                            expected=randint_loglikelihood(data(2*i-1:2*i), &
                                low, high, loc)
                        else
                            expected=randint_loglikelihood(data(i:6:2), &
                                low, high, loc)
                        end if
                        call check_value(values(i),expected,'randint_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: low !! integer lower shape bound, inclusive
        real(dp) :: high !! integer upper shape bound, exclusive
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            low=0.0_dp
            high=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_randint_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        low, high, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=randint_nnlf(data(:nobs), &
                                low, high, loc)
                        else if (axis==1) then
                            expected=randint_nnlf(data(2*i-1:2*i), &
                                low, high, loc)
                        else
                            expected=randint_nnlf(data(i:6:2), &
                                low, high, loc)
                        end if
                        call check_value(values(i),expected,'randint_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: low !! integer lower shape bound, inclusive
        integer :: high !! integer upper shape bound, exclusive
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            low=0
            high=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_randint_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        low, high, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=randint_nnlf(data(:nobs), &
                                low, high, loc)
                        else if (axis==1) then
                            expected=randint_nnlf(data(2*i-1:2*i), &
                                low, high, loc)
                        else
                            expected=randint_nnlf(data(i:6:2), &
                                low, high, loc)
                        end if
                        call check_value(values(i),expected,'randint_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_planck_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=planck_loglikelihood(data(:nobs), &
                                lambda_, loc)
                        else if (axis==1) then
                            expected=planck_loglikelihood(data(2*i-1:2*i), &
                                lambda_, loc)
                        else
                            expected=planck_loglikelihood(data(i:6:2), &
                                lambda_, loc)
                        end if
                        call check_value(values(i),expected,'planck_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_planck_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=planck_loglikelihood(data(:nobs), &
                                lambda_, loc)
                        else if (axis==1) then
                            expected=planck_loglikelihood(data(2*i-1:2*i), &
                                lambda_, loc)
                        else
                            expected=planck_loglikelihood(data(i:6:2), &
                                lambda_, loc)
                        end if
                        call check_value(values(i),expected,'planck_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_planck_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=planck_nnlf(data(:nobs), &
                                lambda_, loc)
                        else if (axis==1) then
                            expected=planck_nnlf(data(2*i-1:2*i), &
                                lambda_, loc)
                        else
                            expected=planck_nnlf(data(i:6:2), &
                                lambda_, loc)
                        end if
                        call check_value(values(i),expected,'planck_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_planck_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=planck_nnlf(data(:nobs), &
                                lambda_, loc)
                        else if (axis==1) then
                            expected=planck_nnlf(data(2*i-1:2*i), &
                                lambda_, loc)
                        else
                            expected=planck_nnlf(data(i:6:2), &
                                lambda_, loc)
                        end if
                        call check_value(values(i),expected,'planck_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! positive discrete-Laplace rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[-1.0_dp,0.0_dp,2.0_dp,-1.0_dp,0.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            a=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dlaplace_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dlaplace_loglikelihood(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=dlaplace_loglikelihood(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=dlaplace_loglikelihood(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'dlaplace_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! positive discrete-Laplace rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[-1,0,2,-1,0,2]
            dims=[2,3]
            nobs=6
            a=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dlaplace_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dlaplace_loglikelihood(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=dlaplace_loglikelihood(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=dlaplace_loglikelihood(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'dlaplace_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! positive discrete-Laplace rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[-1.0_dp,0.0_dp,2.0_dp,-1.0_dp,0.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            a=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dlaplace_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dlaplace_nnlf(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=dlaplace_nnlf(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=dlaplace_nnlf(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'dlaplace_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! positive discrete-Laplace rate
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[-1,0,2,-1,0,2]
            dims=[2,3]
            nobs=6
            a=0.7_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_dlaplace_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=dlaplace_nnlf(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=dlaplace_nnlf(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=dlaplace_nnlf(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'dlaplace_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p !! probability parameter strictly between 0 and 1
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logser_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logser_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=logser_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=logser_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'logser_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! probability parameter strictly between 0 and 1
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logser_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logser_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=logser_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=logser_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'logser_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p !! probability parameter strictly between 0 and 1
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logser_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logser_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=logser_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=logser_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'logser_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p !! probability parameter strictly between 0 and 1
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            p=0.4_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_logser_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=logser_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=logser_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=logser_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'logser_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! nonnegative integer number of trials
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=5.0_dp
            a=2.0_dp
            b=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betabinom_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betabinom_loglikelihood(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betabinom_loglikelihood(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betabinom_loglikelihood(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betabinom_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! nonnegative number of trials
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=5
            a=2.0_dp
            b=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betabinom_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betabinom_loglikelihood(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betabinom_loglikelihood(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betabinom_loglikelihood(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betabinom_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! nonnegative integer number of trials
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=5.0_dp
            a=2.0_dp
            b=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betabinom_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betabinom_nnlf(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betabinom_nnlf(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betabinom_nnlf(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betabinom_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! nonnegative number of trials
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=5
            a=2.0_dp
            b=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betabinom_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betabinom_nnlf(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betabinom_nnlf(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betabinom_nnlf(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betabinom_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer Type-I count
        real(dp) :: draws !! integer sample size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypergeom_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypergeom_loglikelihood(data(:nobs), &
                                m, n, draws, loc)
                        else if (axis==1) then
                            expected=hypergeom_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, loc)
                        else
                            expected=hypergeom_loglikelihood(data(i:6:2), &
                                m, n, draws, loc)
                        end if
                        call check_value(values(i),expected,'hypergeom_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! Type-I count
        integer :: draws !! sample size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypergeom_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypergeom_loglikelihood(data(:nobs), &
                                m, n, draws, loc)
                        else if (axis==1) then
                            expected=hypergeom_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, loc)
                        else
                            expected=hypergeom_loglikelihood(data(i:6:2), &
                                m, n, draws, loc)
                        end if
                        call check_value(values(i),expected,'hypergeom_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer Type-I count
        real(dp) :: draws !! integer sample size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypergeom_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypergeom_nnlf(data(:nobs), &
                                m, n, draws, loc)
                        else if (axis==1) then
                            expected=hypergeom_nnlf(data(2*i-1:2*i), &
                                m, n, draws, loc)
                        else
                            expected=hypergeom_nnlf(data(i:6:2), &
                                m, n, draws, loc)
                        end if
                        call check_value(values(i),expected,'hypergeom_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! Type-I count
        integer :: draws !! sample size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_hypergeom_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=hypergeom_nnlf(data(:nobs), &
                                m, n, draws, loc)
                        else if (axis==1) then
                            expected=hypergeom_nnlf(data(2*i-1:2*i), &
                                m, n, draws, loc)
                        else
                            expected=hypergeom_nnlf(data(i:6:2), &
                                m, n, draws, loc)
                        end if
                        call check_value(values(i),expected,'hypergeom_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! nonnegative integer population size
        real(dp) :: n !! integer success count
        real(dp) :: r !! integer failures required
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            r=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nhypergeom_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, r, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nhypergeom_loglikelihood(data(:nobs), &
                                m, n, r, loc)
                        else if (axis==1) then
                            expected=nhypergeom_loglikelihood(data(2*i-1:2*i), &
                                m, n, r, loc)
                        else
                            expected=nhypergeom_loglikelihood(data(i:6:2), &
                                m, n, r, loc)
                        end if
                        call check_value(values(i),expected,'nhypergeom_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! population size
        integer :: n !! success count
        integer :: r !! failures required
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            r=3
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nhypergeom_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, r, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nhypergeom_loglikelihood(data(:nobs), &
                                m, n, r, loc)
                        else if (axis==1) then
                            expected=nhypergeom_loglikelihood(data(2*i-1:2*i), &
                                m, n, r, loc)
                        else
                            expected=nhypergeom_loglikelihood(data(i:6:2), &
                                m, n, r, loc)
                        end if
                        call check_value(values(i),expected,'nhypergeom_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! nonnegative integer population size
        real(dp) :: n !! integer success count
        real(dp) :: r !! integer failures required
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            r=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nhypergeom_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, r, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nhypergeom_nnlf(data(:nobs), &
                                m, n, r, loc)
                        else if (axis==1) then
                            expected=nhypergeom_nnlf(data(2*i-1:2*i), &
                                m, n, r, loc)
                        else
                            expected=nhypergeom_nnlf(data(i:6:2), &
                                m, n, r, loc)
                        end if
                        call check_value(values(i),expected,'nhypergeom_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! population size
        integer :: n !! success count
        integer :: r !! failures required
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            r=3
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nhypergeom_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, r, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nhypergeom_nnlf(data(:nobs), &
                                m, n, r, loc)
                        else if (axis==1) then
                            expected=nhypergeom_nnlf(data(2*i-1:2*i), &
                                m, n, r, loc)
                        else
                            expected=nhypergeom_nnlf(data(i:6:2), &
                                m, n, r, loc)
                        end if
                        call check_value(values(i),expected,'nhypergeom_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: n !! positive integer support size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            n=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_boltzmann_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=boltzmann_loglikelihood(data(:nobs), &
                                lambda_, n, loc)
                        else if (axis==1) then
                            expected=boltzmann_loglikelihood(data(2*i-1:2*i), &
                                lambda_, n, loc)
                        else
                            expected=boltzmann_loglikelihood(data(i:6:2), &
                                lambda_, n, loc)
                        end if
                        call check_value(values(i),expected,'boltzmann_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        integer :: n !! positive support size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            n=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_boltzmann_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=boltzmann_loglikelihood(data(:nobs), &
                                lambda_, n, loc)
                        else if (axis==1) then
                            expected=boltzmann_loglikelihood(data(2*i-1:2*i), &
                                lambda_, n, loc)
                        else
                            expected=boltzmann_loglikelihood(data(i:6:2), &
                                lambda_, n, loc)
                        end if
                        call check_value(values(i),expected,'boltzmann_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        real(dp) :: n !! positive integer support size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            n=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_boltzmann_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=boltzmann_nnlf(data(:nobs), &
                                lambda_, n, loc)
                        else if (axis==1) then
                            expected=boltzmann_nnlf(data(2*i-1:2*i), &
                                lambda_, n, loc)
                        else
                            expected=boltzmann_nnlf(data(i:6:2), &
                                lambda_, n, loc)
                        end if
                        call check_value(values(i),expected,'boltzmann_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: lambda_ !! positive exponential rate
        integer :: n !! positive support size
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            lambda_=0.7_dp
            n=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_boltzmann_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        lambda_, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=boltzmann_nnlf(data(:nobs), &
                                lambda_, n, loc)
                        else if (axis==1) then
                            expected=boltzmann_nnlf(data(2*i-1:2*i), &
                                lambda_, n, loc)
                        else
                            expected=boltzmann_nnlf(data(i:6:2), &
                                lambda_, n, loc)
                        end if
                        call check_value(values(i),expected,'boltzmann_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! positive integer success count
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            a=2.0_dp
            b=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betanbinom_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betanbinom_loglikelihood(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betanbinom_loglikelihood(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betanbinom_loglikelihood(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betanbinom_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! positive integer success count
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=3
            a=2.0_dp
            b=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betanbinom_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betanbinom_loglikelihood(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betanbinom_loglikelihood(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betanbinom_loglikelihood(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betanbinom_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: n !! positive integer success count
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            n=3.0_dp
            a=2.0_dp
            b=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betanbinom_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betanbinom_nnlf(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betanbinom_nnlf(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betanbinom_nnlf(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betanbinom_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: n !! positive integer success count
        real(dp) :: a !! positive first beta shape
        real(dp) :: b !! positive second beta shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            n=3
            a=2.0_dp
            b=4.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_betanbinom_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        n, a, b, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=betanbinom_nnlf(data(:nobs), &
                                n, a, b, loc)
                        else if (axis==1) then
                            expected=betanbinom_nnlf(data(2*i-1:2*i), &
                                n, a, b, loc)
                        else
                            expected=betanbinom_nnlf(data(i:6:2), &
                                n, a, b, loc)
                        end if
                        call check_value(values(i),expected,'betanbinom_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: alpha !! positive Yule-Simon shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            alpha=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_yulesimon_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        alpha, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=yulesimon_loglikelihood(data(:nobs), &
                                alpha, loc)
                        else if (axis==1) then
                            expected=yulesimon_loglikelihood(data(2*i-1:2*i), &
                                alpha, loc)
                        else
                            expected=yulesimon_loglikelihood(data(i:6:2), &
                                alpha, loc)
                        end if
                        call check_value(values(i),expected,'yulesimon_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: alpha !! positive Yule-Simon shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            alpha=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_yulesimon_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        alpha, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=yulesimon_loglikelihood(data(:nobs), &
                                alpha, loc)
                        else if (axis==1) then
                            expected=yulesimon_loglikelihood(data(2*i-1:2*i), &
                                alpha, loc)
                        else
                            expected=yulesimon_loglikelihood(data(i:6:2), &
                                alpha, loc)
                        end if
                        call check_value(values(i),expected,'yulesimon_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: alpha !! positive Yule-Simon shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            alpha=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_yulesimon_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        alpha, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=yulesimon_nnlf(data(:nobs), &
                                alpha, loc)
                        else if (axis==1) then
                            expected=yulesimon_nnlf(data(2*i-1:2*i), &
                                alpha, loc)
                        else
                            expected=yulesimon_nnlf(data(i:6:2), &
                                alpha, loc)
                        end if
                        call check_value(values(i),expected,'yulesimon_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: alpha !! positive Yule-Simon shape
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            alpha=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_yulesimon_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        alpha, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=yulesimon_nnlf(data(:nobs), &
                                alpha, loc)
                        else if (axis==1) then
                            expected=yulesimon_nnlf(data(2*i-1:2*i), &
                                alpha, loc)
                        else
                            expected=yulesimon_nnlf(data(i:6:2), &
                                alpha, loc)
                        end if
                        call check_value(values(i),expected,'yulesimon_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! power exponent, strictly greater than one
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipf_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipf_loglikelihood(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=zipf_loglikelihood(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=zipf_loglikelihood(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'zipf_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! power exponent, strictly greater than one
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipf_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipf_loglikelihood(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=zipf_loglikelihood(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=zipf_loglikelihood(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'zipf_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! power exponent, strictly greater than one
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipf_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipf_nnlf(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=zipf_nnlf(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=zipf_nnlf(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'zipf_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! power exponent, strictly greater than one
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipf_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipf_nnlf(data(:nobs), &
                                a, loc)
                        else if (axis==1) then
                            expected=zipf_nnlf(data(2*i-1:2*i), &
                                a, loc)
                        else
                            expected=zipf_nnlf(data(i:6:2), &
                                a, loc)
                        end if
                        call check_value(values(i),expected,'zipf_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! nonnegative power exponent
        real(dp) :: n !! positive integer upper support bound
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            n=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipfian_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipfian_loglikelihood(data(:nobs), &
                                a, n, loc)
                        else if (axis==1) then
                            expected=zipfian_loglikelihood(data(2*i-1:2*i), &
                                a, n, loc)
                        else
                            expected=zipfian_loglikelihood(data(i:6:2), &
                                a, n, loc)
                        end if
                        call check_value(values(i),expected,'zipfian_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! nonnegative power exponent
        integer :: n !! positive integer upper support bound
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            n=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipfian_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipfian_loglikelihood(data(:nobs), &
                                a, n, loc)
                        else if (axis==1) then
                            expected=zipfian_loglikelihood(data(2*i-1:2*i), &
                                a, n, loc)
                        else
                            expected=zipfian_loglikelihood(data(i:6:2), &
                                a, n, loc)
                        end if
                        call check_value(values(i),expected,'zipfian_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: a !! nonnegative power exponent
        real(dp) :: n !! positive integer upper support bound
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            n=5.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipfian_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipfian_nnlf(data(:nobs), &
                                a, n, loc)
                        else if (axis==1) then
                            expected=zipfian_nnlf(data(2*i-1:2*i), &
                                a, n, loc)
                        else
                            expected=zipfian_nnlf(data(i:6:2), &
                                a, n, loc)
                        end if
                        call check_value(values(i),expected,'zipfian_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: a !! nonnegative power exponent
        integer :: n !! positive integer upper support bound
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[1,2,3,1,2,3]
            dims=[2,3]
            nobs=6
            a=2.0_dp
            n=5
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_zipfian_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        a, n, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=zipfian_nnlf(data(:nobs), &
                                a, n, loc)
                        else if (axis==1) then
                            expected=zipfian_nnlf(data(2*i-1:2*i), &
                                a, n, loc)
                        else
                            expected=zipfian_nnlf(data(i:6:2), &
                                a, n, loc)
                        end if
                        call check_value(values(i),expected,'zipfian_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: mu1 !! positive first Poisson mean
        real(dp) :: mu2 !! positive second Poisson mean
        real(dp) :: loc !! lattice shift required at this boundary
        do scenario=0,3
            data=[-1.0_dp,0.0_dp,2.0_dp,-1.0_dp,0.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            mu1=2.0_dp
            mu2=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skellam_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu1, mu2, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skellam_loglikelihood(data(:nobs), &
                                mu1, mu2, loc)
                        else if (axis==1) then
                            expected=skellam_loglikelihood(data(2*i-1:2*i), &
                                mu1, mu2, loc)
                        else
                            expected=skellam_loglikelihood(data(i:6:2), &
                                mu1, mu2, loc)
                        end if
                        call check_value(values(i),expected,'skellam_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: mu1 !! positive first Poisson mean
        real(dp) :: mu2 !! positive second Poisson mean
        real(dp) :: loc !! lattice shift required at this boundary
        do scenario=0,3
            data=[-1,0,2,-1,0,2]
            dims=[2,3]
            nobs=6
            mu1=2.0_dp
            mu2=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skellam_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu1, mu2, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skellam_loglikelihood(data(:nobs), &
                                mu1, mu2, loc)
                        else if (axis==1) then
                            expected=skellam_loglikelihood(data(2*i-1:2*i), &
                                mu1, mu2, loc)
                        else
                            expected=skellam_loglikelihood(data(i:6:2), &
                                mu1, mu2, loc)
                        end if
                        call check_value(values(i),expected,'skellam_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: mu1 !! positive first Poisson mean
        real(dp) :: mu2 !! positive second Poisson mean
        real(dp) :: loc !! lattice shift required at this boundary
        do scenario=0,3
            data=[-1.0_dp,0.0_dp,2.0_dp,-1.0_dp,0.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            mu1=2.0_dp
            mu2=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skellam_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu1, mu2, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skellam_nnlf(data(:nobs), &
                                mu1, mu2, loc)
                        else if (axis==1) then
                            expected=skellam_nnlf(data(2*i-1:2*i), &
                                mu1, mu2, loc)
                        else
                            expected=skellam_nnlf(data(i:6:2), &
                                mu1, mu2, loc)
                        end if
                        call check_value(values(i),expected,'skellam_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: mu1 !! positive first Poisson mean
        real(dp) :: mu2 !! positive second Poisson mean
        real(dp) :: loc !! lattice shift required at this boundary
        do scenario=0,3
            data=[-1,0,2,-1,0,2]
            dims=[2,3]
            nobs=6
            mu1=2.0_dp
            mu2=3.0_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_skellam_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        mu1, mu2, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=skellam_nnlf(data(:nobs), &
                                mu1, mu2, loc)
                        else if (axis==1) then
                            expected=skellam_nnlf(data(2*i-1:2*i), &
                                mu1, mu2, loc)
                        else
                            expected=skellam_nnlf(data(i:6:2), &
                                mu1, mu2, loc)
                        end if
                        call check_value(values(i),expected,'skellam_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer number of Type-I objects
        real(dp) :: draws !! integer sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_fisher_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_fisher_loglikelihood(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_fisher_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_fisher_loglikelihood(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_fisher_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! number of Type-I objects
        integer :: draws !! sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_fisher_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_fisher_loglikelihood(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_fisher_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_fisher_loglikelihood(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_fisher_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer number of Type-I objects
        real(dp) :: draws !! integer sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_fisher_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_fisher_nnlf(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_fisher_nnlf(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_fisher_nnlf(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_fisher_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! number of Type-I objects
        integer :: draws !! sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_fisher_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_fisher_nnlf(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_fisher_nnlf(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_fisher_nnlf(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_fisher_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer number of Type-I objects
        real(dp) :: draws !! integer sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_wallenius_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_wallenius_loglikelihood(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_wallenius_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_wallenius_loglikelihood(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_wallenius_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! number of Type-I objects
        integer :: draws !! sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_wallenius_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_wallenius_loglikelihood(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_wallenius_loglikelihood(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_wallenius_loglikelihood(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_wallenius_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: m !! positive integer population size
        real(dp) :: n !! integer number of Type-I objects
        real(dp) :: draws !! integer sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            m=12.0_dp
            n=5.0_dp
            draws=4.0_dp
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_wallenius_nnlf_reduce_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_wallenius_nnlf(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_wallenius_nnlf(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_wallenius_nnlf(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_wallenius_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        integer :: m !! positive population size
        integer :: n !! number of Type-I objects
        integer :: draws !! sample size
        real(dp) :: odds !! strictly positive Type-I odds ratio
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            m=12
            n=5
            draws=4
            odds=1.5_dp
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_nchypergeom_wallenius_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,data(:nobs),dims, &
                        m, n, draws, odds, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=nchypergeom_wallenius_nnlf(data(:nobs), &
                                m, n, draws, odds, loc)
                        else if (axis==1) then
                            expected=nchypergeom_wallenius_nnlf(data(2*i-1:2*i), &
                                m, n, draws, odds, loc)
                        else
                            expected=nchypergeom_wallenius_nnlf(data(i:6:2), &
                                m, n, draws, odds, loc)
                        end if
                        call check_value(values(i),expected,'nchypergeom_wallenius_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p(3) !! shape (ntrials); Bernoulli success probabilities
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            p=[0.2_dp,0.4_dp,0.7_dp]
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_binom_loglikelihood_reduce_f64( &
                        nobs,2_c_int,count,3_c_int,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_binom_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=poisson_binom_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=poisson_binom_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'poisson_binom_loglikelihood')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p(3) !! shape (ntrials); Bernoulli success probabilities
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            p=[0.2_dp,0.4_dp,0.7_dp]
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_binom_loglikelihood_reduce_int_f64( &
                        nobs,2_c_int,count,3_c_int,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_binom_loglikelihood(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=poisson_binom_loglikelihood(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=poisson_binom_loglikelihood(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'poisson_binom_loglikelihood_int')
                    end do
                end do
            end do
        end do
    end block
    block
        real(dp) :: data(6)
        real(dp) :: p(3) !! shape (ntrials); Bernoulli success probabilities
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
            dims=[2,3]
            nobs=6
            p=[0.2_dp,0.4_dp,0.7_dp]
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=data(1)+0.25_dp
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_binom_nnlf_reduce_f64( &
                        nobs,2_c_int,count,3_c_int,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_binom_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=poisson_binom_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=poisson_binom_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'poisson_binom_nnlf')
                    end do
                end do
            end do
        end do
    end block
    block
        integer :: data(6)
        real(dp) :: p(3) !! shape (ntrials); Bernoulli success probabilities
        real(dp) :: loc !! support shift required at this boundary
        do scenario=0,3
            data=[0,1,2,0,1,2]
            dims=[2,3]
            nobs=6
            p=[0.2_dp,0.4_dp,0.7_dp]
            loc=0.0_dp
            if (scenario==1) then
                dims(1)=0
                nobs=0
            end if
            if (scenario==2) loc=nan_value
            if (scenario==3) data(1)=huge(0)
            do axis=0,2
                count=1
                if (axis==1) count=3
                if (axis==2) count=dims(1)
                do keep=0,1
                    call scifort_poisson_binom_nnlf_reduce_int_f64( &
                        nobs,2_c_int,count,3_c_int,data(:nobs),dims, &
                        p, loc,axis,keep,values(:count),shape_out,rank_out,status)
                    if (status/=0) stop 1
                    do i=1,count
                        if (axis==0 .or. nobs==0) then
                            expected=poisson_binom_nnlf(data(:nobs), &
                                p, loc)
                        else if (axis==1) then
                            expected=poisson_binom_nnlf(data(2*i-1:2*i), &
                                p, loc)
                        else
                            expected=poisson_binom_nnlf(data(i:6:2), &
                                p, loc)
                        end if
                        call check_value(values(i),expected,'poisson_binom_nnlf_int')
                    end do
                end do
            end do
        end do
    end block
    print '(a,i0)', 'native discrete reduction comparisons: ',comparisons
contains
    subroutine check_value(actual,want,label)
        real(dp), intent(in) :: actual !! C adapter result
        real(dp), intent(in) :: want !! native vector result
        character(len=*), intent(in) :: label !! typed family and method under test
        if (ieee_is_nan(want)) then
            if (.not. ieee_is_nan(actual)) then
                print *, label,actual,want
                stop 2
            end if
        else
            if (actual/=want) then
                print *, label,actual,want
                stop 3
            end if
            if (actual==0.0_dp) then
                if (ieee_is_negative(actual) .neqv. ieee_is_negative(want)) stop 4
            end if
        end if
        comparisons=comparisons+1
    end subroutine check_value
end program test_discrete_likelihood_nd_c_api
